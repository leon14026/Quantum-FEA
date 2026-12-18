"""Execution infrastructure (Decision 12), validated on synthetic jobs only: no instance data,
no solver. Covers completion, licence limits, forced interruption and resume, concurrent
runners, graceful shutdown, window deadlines, retries, corruption, config mismatch, durable
storage across an environment restart, and refusal of evaluation work."""

import json
import os
import signal
import subprocess
import sys
import time
from pathlib import Path

import pytest

from qfea import durable, runner
from qfea.experiment import EvaluationNotAuthorized, job_id

ROOT = Path(__file__).resolve().parents[1]
CFG = ROOT / "configs" / "experiment-v1.0-rc2.json"
CLI = ROOT / "scripts" / "run_experiment.py"


def synthetic(n, seconds=0.2, trace_dir=None, gurobi_every=0, **extra):
    jobs = []
    for i in range(n):
        ident = {"experiment": "synthetic", "type": "synthetic", "split": "synthetic", "case": "none",
                 "seconds": seconds, "seed": i, "trace_dir": str(trace_dir) if trace_dir else None, **extra}
        jobs.append({**ident, "id": job_id(ident), "requires_gurobi": bool(gurobi_every and i % gurobi_every == 0)})
    return jobs


def traces(trace_dir):
    out = {}
    for p in Path(trace_dir).iterdir():
        jid = p.name.split(".")[0]
        t0, t1 = map(float, p.read_text().split())
        out.setdefault(jid, []).append((t0, t1))
    return out


def results(d):
    return {p.stem: p.read_bytes() for p in (Path(d) / "runs").glob("*.json")}


def cli_run(d, *args, cfg=CFG):
    return subprocess.Popen([sys.executable, str(CLI), "run", "--campaign-dir", str(d), "--config", str(cfg), *args],
                            cwd=ROOT, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, start_new_session=True, text=True)


def wait_for(cond, timeout=60.0):
    t = time.time() + timeout
    while time.time() < t:
        if cond():
            return True
        time.sleep(0.1)
    return False


# ---------------------------------------------------------------------- basics
def test_records_are_sealed_and_tampering_is_detected():
    rec = runner.seal({"a": 1, "b": [1.5, "x"]})
    assert runner.verify_record(rec)
    assert not runner.verify_record({**rec, "a": 2})
    assert not runner.verify_record({k: v for k, v in rec.items() if k != "content_sha256"})


def test_worker_count_respects_cores_memory_and_the_cap():
    res = {"cpus": 16, "mem_available_mb": 64000}
    assert runner.choose_workers(None, res) == 4  # never more than 4
    assert runner.choose_workers(8, res) == 4
    assert runner.choose_workers(None, {"cpus": 2, "mem_available_mb": 64000}) == 2
    assert runner.choose_workers(None, {"cpus": 4, "mem_available_mb": 900}) == 1  # memory-bound
    r = runner.detect_resources()
    assert r["cpus"] >= 1 and r["mem_available_mb"] > 0


def test_a_campaign_completes_and_gurobi_slots_are_never_exceeded(tmp_path):
    cfg = json.loads(CFG.read_text())
    cfg["execution"]["licences_config"]["gurobi"]["max_concurrent"] = 1
    cfg_path = tmp_path / "cfg.json"
    cfg_path.write_text(json.dumps(cfg))
    tr = tmp_path / "trace"
    tr.mkdir()
    jobs = synthetic(10, seconds=0.3, trace_dir=tr, gurobi_every=2)
    d = runner.init_campaign(tmp_path, "c", cfg_path, ["synthetic"], jobs=jobs)
    s = runner.run(d, cfg_path, workers=2, window=120, margin=1, log=None)
    assert s["exit_reason"] == "all jobs done" and s["completed_in_session"] == 10 and s["gurobi_slots"] == 1
    a = runner.audit(d, cfg_path)
    assert a["complete"] and a["completed"] == 10 and not a["claims_live"] and not a["temp_files"]
    t = traces(tr)
    assert all(len(v) == 1 for v in t.values()) and len(t) == 10
    g = sorted(t[j["id"]][0] for j in jobs if j["requires_gurobi"])
    assert all(g[i][1] <= g[i + 1][0] + 0.05 for i in range(len(g) - 1))  # licence jobs never overlap
    assert not list((d / "licences").iterdir())
    prog = json.loads((d / "progress.json").read_text())
    assert prog["completed"] == 10 and prog["remaining"] == 0
    sess = json.loads(next((d / "sessions").glob("*.json")).read_text())
    assert sess["resources"]["cpus"] >= 1 and "hardware" in sess and sess["workers"] == 2


# ---------------------------------------------------------------------- interruption and resume
def test_forced_interruption_then_resume_keeps_every_finished_result(tmp_path):
    tr = tmp_path / "trace"
    tr.mkdir()
    jobs = synthetic(16, seconds=0.5, trace_dir=tr)
    d = runner.init_campaign(tmp_path, "c", CFG, ["synthetic"], jobs=jobs)
    p = cli_run(d, "--workers", "2", "--window", "300", "--margin", "1")
    assert wait_for(lambda: len(list((d / "runs").glob("*.json"))) >= 4)
    os.killpg(p.pid, signal.SIGKILL)  # the whole process group: runner and workers, no cleanup
    p.wait()
    before = results(d)
    assert 4 <= len(before) < 16
    assert all(runner.verify_record(json.loads(b)) for b in before.values())  # atomic: nothing half-written
    a = runner.audit(d)
    assert not a["complete"] and a["missing"] == 16 - len(before)
    s = runner.run(d, CFG, workers=2, window=120, margin=1, log=None)
    assert s["exit_reason"] == "all jobs done" and s["completed_in_session"] == 16 - len(before)
    after = results(d)
    assert len(after) == 16
    assert all(after[k] == v for k, v in before.items())  # finished results untouched
    t = traces(tr)
    assert all(len(t[k]) == 1 for k in before)  # finished jobs never re-run
    assert runner.audit(d)["complete"] and not list((d / "claims").iterdir())


def test_two_concurrent_runners_never_duplicate_a_job(tmp_path):
    tr = tmp_path / "trace"
    tr.mkdir()
    jobs = synthetic(20, seconds=0.3, trace_dir=tr)
    d = runner.init_campaign(tmp_path, "c", CFG, ["synthetic"], jobs=jobs)
    ps = [cli_run(d, "--workers", "1", "--window", "120", "--margin", "1") for _ in range(2)]
    for p in ps:
        p.wait(timeout=120)
        assert p.returncode in (0, 3), p.stdout.read()  # 3: campaign not complete when this runner ended
    t = traces(tr)
    assert len(t) == 20 and all(len(v) == 1 for v in t.values())  # each job ran exactly once
    assert len(results(d)) == 20 and runner.audit(d)["complete"]
    sessions = [json.loads(p.read_text()) for p in (d / "sessions").glob("*.json")]
    assert len(sessions) == 2 and sum(s["completed_in_session"] for s in sessions) == 20
    for s in sessions:
        assert s["exit_reason"] == "all jobs done" or s["exit_reason"].startswith("nothing left to dispatch")


def test_sigterm_stops_dispatch_and_lets_running_jobs_finish(tmp_path):
    jobs = synthetic(12, seconds=1.0)
    d = runner.init_campaign(tmp_path, "c", CFG, ["synthetic"], jobs=jobs)
    p = cli_run(d, "--workers", "2", "--window", "300", "--margin", "1")
    assert wait_for(lambda: len(list((d / "runs").glob("*.json"))) >= 2)
    os.killpg(p.pid, signal.SIGTERM)  # workers ignore it; the runner stops dispatching
    p.wait(timeout=30)
    sess = json.loads(next((d / "sessions").glob("*.json")).read_text())
    assert sess["exit_reason"] == f"signal {int(signal.SIGTERM)}"
    done = len(results(d))
    assert 2 <= done < 12 and sess["completed_in_session"] == done
    assert not list((d / "claims").iterdir()) and not list((d / "failures").iterdir())
    assert runner.audit(d)["missing"] == 12 - done


def test_the_window_deadline_stops_dispatch_and_terminates_overruns(tmp_path):
    d = runner.init_campaign(tmp_path, "a", CFG, ["synthetic"], jobs=synthetic(10, seconds=1.0))
    s = runner.run(d, CFG, workers=1, window=4.0, margin=0.5, log=None)
    assert s["exit_reason"] == "window deadline" and 0 < s["completed_in_session"] < 10
    # a job that overruns its expected time is terminated past deadline + margin and stays pending
    over = synthetic(1, seconds=0.1, actual_seconds=60)
    d2 = runner.init_campaign(tmp_path, "b", CFG, ["synthetic"], jobs=over)
    t0 = time.time()
    s2 = runner.run(d2, CFG, workers=1, window=3.0, margin=1.0, log=None)
    assert time.time() - t0 < 15
    assert s2["terminated_at_deadline"] == [over[0]["id"]] and "terminated" in s2["exit_reason"]
    assert not list((d2 / "runs").iterdir()) and not list((d2 / "failures").iterdir())  # pending, not failed
    assert not list((d2 / "claims").iterdir())


# ---------------------------------------------------------------------- failures and corruption
def test_failures_are_recorded_and_retried_within_the_limit(tmp_path):
    j1 = synthetic(1, seconds=0.05, fail_marker=str(tmp_path / "m1"), fail_attempts=1)
    j2 = synthetic(1, seconds=0.05, fail_marker=str(tmp_path / "m2"), fail_attempts=99)
    j2[0]["seed"] = 7
    j2[0]["id"] = job_id({k: v for k, v in j2[0].items() if k not in ("id", "requires_gurobi")})
    d = runner.init_campaign(tmp_path, "c", CFG, ["synthetic"], jobs=j1 + j2)
    s = runner.run(d, CFG, workers=1, window=60, margin=1, max_retries=2, log=None)
    a = runner.audit(d)
    assert a["completed"] == 1 and a["missing"] == 1
    assert a["failed_attempts"] == {j1[0]["id"]: 1, j2[0]["id"]: 3}  # 1 retry succeeded; 1 + 2 retries
    rec = json.loads((d / "runs" / f"{j1[0]['id']}.json").read_text())
    assert rec["attempt"] == 2
    f = json.loads(next((d / "failures").glob(f"{j2[0]['id']}.3.json")).read_text())
    assert "synthetic failure" in f["error"] and "Traceback" in f["traceback"]
    s2 = runner.run(d, CFG, workers=1, window=60, margin=1, max_retries=2, log=None)
    assert s2["pending_at_start"] == 0  # exhausted jobs are not retried silently
    assert s2["exit_reason"] == "nothing left to dispatch: 0 held by other runners, 1 exhausted their retries"
    del s


def test_corrupted_missing_and_partial_outputs_are_detected_and_redone(tmp_path):
    jobs = synthetic(6, seconds=0.05)
    d = runner.init_campaign(tmp_path, "c", CFG, ["synthetic"], jobs=jobs)
    runner.run(d, CFG, workers=2, window=60, margin=1, log=None)
    ids = [j["id"] for j in jobs]
    p0 = d / "runs" / f"{ids[0]}.json"
    rec = json.loads(p0.read_text())
    rec["payload"]["value"] += 1  # silent edit
    p0.write_text(json.dumps(rec))
    (d / "runs" / f"{ids[1]}.json").write_text('{"truncated": ')  # partial write
    (d / "runs" / f"{ids[2]}.json").unlink()  # lost file
    (d / "runs" / ".tmp-leftover").write_text("x")
    a = runner.audit(d)
    assert not a["complete"] and a["missing"] == 3 and a["temp_files"] == [".tmp-leftover"]
    assert {c["id"] for c in a["corrupted"]} == {ids[0], ids[1]}
    s = runner.run(d, CFG, workers=2, window=60, margin=1, log=None)
    assert s["quarantined_at_start"] == 2 and s["completed_in_session"] == 3
    assert runner.audit(d)["complete"]
    assert len(list((d / "quarantine").glob("*.note.json"))) == 2  # kept for inspection, not deleted


def test_a_changed_config_record_or_job_list_is_rejected(tmp_path):
    jobs = synthetic(2, seconds=0.01)
    d = runner.init_campaign(tmp_path, "c", CFG, ["synthetic"], jobs=jobs)
    other = tmp_path / "other.json"
    other.write_text(CFG.read_text().replace('"1.0-rc2"', '"1.0-rc2x"', 1))
    with pytest.raises(runner.ConfigMismatch, match="config"):
        runner.run(d, other, workers=1, window=30, margin=1, log=None)
    rec = tmp_path / "record.json"
    rec.write_text("{}")
    with pytest.raises(runner.ConfigMismatch, match="calibration record"):
        runner.run(d, CFG, record_path=rec, workers=1, window=30, margin=1, log=None)
    (d / "jobs.jsonl").write_text((d / "jobs.jsonl").read_text().replace('"seconds": 0.01', '"seconds": 0.02', 1))
    with pytest.raises(runner.ConfigMismatch, match="jobs.jsonl"):
        runner.run(d, CFG, workers=1, window=30, margin=1, log=None)
    with pytest.raises(FileExistsError):
        runner.init_campaign(tmp_path, "c", CFG, ["synthetic"], jobs=jobs)  # never silently replaced


def test_results_from_another_configuration_are_not_counted(tmp_path):
    jobs = synthetic(2, seconds=0.01)
    d1 = runner.init_campaign(tmp_path, "a", CFG, ["synthetic"], jobs=jobs)
    runner.run(d1, CFG, workers=1, window=30, margin=1, log=None)
    other = tmp_path / "other.json"
    other.write_text(CFG.read_text().replace('"1.0-rc2"', '"1.0-rc2x"', 1))
    d2 = runner.init_campaign(tmp_path, "b", other, ["synthetic"], jobs=jobs)
    for p in (d1 / "runs").glob("*.json"):  # copy results across campaigns
        (d2 / "runs" / p.name).write_bytes(p.read_bytes())
    a = runner.audit(d2)
    assert a["completed"] == 0 and all(c["problem"] == "written under a different configuration" for c in a["corrupted"])


# ---------------------------------------------------------------------- durable storage
def test_results_survive_losing_the_environment(tmp_path):
    remote = tmp_path / "remote.git"
    subprocess.run(["git", "init", "-q", "--bare", str(remote)], check=True)
    jobs = synthetic(8, seconds=0.05)
    d = runner.init_campaign(tmp_path / "env1", "c", CFG, ["synthetic"], jobs=jobs)
    runner.run(d, CFG, workers=2, window=60, margin=1, log=None, max_jobs=5)
    first = results(d)
    st = durable.sync(d, str(remote))
    assert st["stored_total"] == len(first) == 5 and st["branch"] == "results/c"
    assert durable.sync(d, str(remote))["new"] == 0  # idempotent
    import shutil

    shutil.rmtree(tmp_path / "env1")  # the workspace is gone
    d2 = tmp_path / "env2" / "c"
    r = durable.restore(d2, str(remote), "results/c")
    assert r == {"restored": 5, "already_present": 0, "rejected": 0}
    assert results(d2) == {k: v for k, v in first.items()} or all(
        runner.verify_record(json.loads(v)) for v in results(d2).values())
    a = runner.audit(d2, CFG)
    assert a["completed"] == 5 and a["config_matches"]
    s = runner.run(d2, CFG, workers=2, window=60, margin=1, log=None)
    assert s["completed_in_session"] == 3 and runner.audit(d2)["complete"]
    assert durable.sync(d2, str(remote))["stored_total"] == 8
    d3 = tmp_path / "env3" / "c"
    durable.restore(d3, str(remote), "results/c")
    assert runner.audit(d3)["complete"]


def test_restore_rejects_tampered_or_unsafe_archive_members(tmp_path):
    import io
    import tarfile

    remote = tmp_path / "remote.git"
    subprocess.run(["git", "init", "-q", "--bare", str(remote)], check=True)
    d = runner.init_campaign(tmp_path / "e", "c", CFG, ["synthetic"], jobs=synthetic(2, seconds=0.01))
    runner.run(d, CFG, workers=1, window=30, margin=1, log=None)
    durable.sync(d, str(remote))
    store = d / ".durable" / "c" / "archives"
    bad = store / "zz-bad.tar.gz"
    with tarfile.open(bad, "w:gz") as tar:
        for name, data in (("../escape.json", b"{}"), ("x.json", b'{"job": {"id": "x"}, "content_sha256": "0"}')):
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    subprocess.run(["git", "-C", str(d / ".durable"), "add", "-A"], check=True)
    subprocess.run(["git", "-C", str(d / ".durable"), "commit", "-qm", "tamper"], check=True)
    subprocess.run(["git", "-C", str(d / ".durable"), "push", "-q", "origin", "HEAD:refs/heads/results/c"], check=True)
    out = tmp_path / "r" / "c"
    r = durable.restore(out, str(remote), "results/c")
    assert r["restored"] == 2 and r["rejected"] == 2
    assert not (tmp_path / "r" / "escape.json").exists() and not (out / "escape.json").exists()


# ---------------------------------------------------------------------- research-integrity guard
def test_the_runner_refuses_evaluation_jobs_before_doing_anything(tmp_path):
    d = runner.init_campaign(tmp_path, "c", CFG, ["main"], limit=3)
    with pytest.raises(EvaluationNotAuthorized):
        runner.run(d, CFG, workers=1, window=30, margin=1, log=None)
    assert not list((d / "runs").iterdir()) and not list((d / "sessions").iterdir())
    m = json.loads((d / "manifest.json").read_text())
    assert m["smoke"]  # a limited job list is always marked as a smoke campaign


def test_a_type_split_is_a_complete_part_not_a_smoke_campaign(tmp_path):
    from qfea import experiment as X

    d = runner.init_campaign(tmp_path, "c", CFG, ["quantization_noise"], types=["perturbed_certification"])
    m = json.loads((d / "manifest.json").read_text())
    assert not m["smoke"] and m["part"] == {"types": ["perturbed_certification"]} and m["n_jobs"] == 324
    cfg, _ = X.load_config(CFG)
    ids = {j["id"] for j in X.enumerate_jobs(cfg, "quantization_noise") if j["type"] == "perturbed_certification"}
    assert {j["id"] for j in runner.load_jobs(d)} == ids  # same ids as the full experiment


# ---------------------------------------------------------------------- strict windows (review of PR #4)
def test_the_shutdown_margin_is_reserved_inside_the_window_and_restart_keeps_work_pending(tmp_path):
    marker = tmp_path / "fast"
    over = synthetic(1, seconds=0.1, actual_seconds=60, fast_marker=str(marker))
    quick = synthetic(2, seconds=0.1, tag="quick")
    d = runner.init_campaign(tmp_path, "c", CFG, ["synthetic"], jobs=over + quick)
    window, margin = 6.0, 2.0
    t0 = time.time()
    s = runner.run(d, CFG, workers=2, window=window, margin=margin, log=None, started_at=t0)
    outside = time.time() - t0
    assert s["session_seconds"] <= window and outside <= window and s["window_overrun_seconds"] == 0.0
    assert s["hard_stop_epoch"] == pytest.approx(t0 + window - margin)
    stop_at = s["terminated_at_epoch"] - t0
    assert window - margin <= stop_at <= window - margin + 0.2  # terminated at the hard stop, not after the window
    assert s["terminated_at_deadline"] == [over[0]["id"]] and s["shutdown_seconds"] < margin
    a = runner.audit(d)
    assert over[0]["id"] not in {p.stem for p in (d / "runs").glob("*.json")}  # unfinished: pending
    assert not a["failed_attempts"] and not a["claims_live"] and not list((d / "claims").iterdir())
    # restart: the unfinished job is still pending and runs again; it is not a failure or a retry
    marker.write_text("")
    s2 = runner.run(d, CFG, workers=1, window=60, margin=1, log=None)
    assert s2["pending_at_start"] == 3 - s["completed_in_session"] and s2["exit_reason"] == "all jobs done"
    rec = json.loads((d / "runs" / f"{over[0]['id']}.json").read_text())
    assert rec["attempt"] == 1 and runner.audit(d)["complete"] and not list((d / "failures").iterdir())


def test_a_job_whose_maximum_does_not_fit_is_not_started(tmp_path):
    bounded = synthetic(1, seconds=0.1, bound_seconds=10.0)
    d = runner.init_campaign(tmp_path, "c", CFG, ["synthetic"], jobs=bounded)
    s = runner.run(d, CFG, workers=1, window=5.0, margin=1.0, log=None)
    assert s["exit_reason"] == "window deadline" and s["completed_in_session"] == 0
    assert "terminated_at_deadline" not in s and s["session_seconds"] < 5.0
    assert runner.audit(d)["missing"] == 1  # still pending for a longer window


def test_the_margin_must_lie_inside_the_window(tmp_path):
    d = runner.init_campaign(tmp_path, "c", CFG, ["synthetic"], jobs=synthetic(1, seconds=0.01))
    with pytest.raises(runner.WindowError):
        runner.run(d, CFG, workers=1, window=10, margin=10, log=None)
    with pytest.raises(runner.WindowError):
        runner.run(d, CFG, workers=1, window=10, margin=-1, log=None)
    with pytest.raises(runner.WindowError):
        runner.run(d, CFG, workers=1, window=10, margin=1, log=None, started_at=time.time() - 9.5)


def test_the_cli_session_including_its_sync_ends_inside_the_window(tmp_path):
    remote = tmp_path / "remote.git"
    subprocess.run(["git", "init", "-q", "--bare", str(remote)], check=True)
    over = synthetic(1, seconds=0.1, actual_seconds=60)
    d = runner.init_campaign(tmp_path, "c", CFG, ["synthetic"], jobs=over + synthetic(3, seconds=0.1, tag="q"))
    t0 = time.time()
    p = cli_run(d, "--workers", "2", "--window", "9", "--margin", "1", "--sync-remote", str(remote), "--sync-reserve", "3")
    out, _ = p.communicate(timeout=60)
    wall = time.time() - t0
    assert wall <= 9.0 + 0.5, out  # 0.5 s: interpreter start-up before the command's clock starts
    assert p.returncode == 3  # the overrunning job is still pending
    summary = json.loads(out[out.rindex("{"):])
    assert summary["window_overrun_seconds"] == 0.0 and summary["command_seconds"] <= 9.0
    assert '"stored_total"' in out  # the sync ran inside the reserve
    sess = json.loads(next((d / "sessions").glob("*.json")).read_text())
    assert sess["shutdown_reserve_seconds"] == 4.0 and sess["terminated_at_deadline"] == [over[0]["id"]]


def test_a_sync_that_cannot_finish_before_the_deadline_is_deferred_without_losing_results(tmp_path):
    remote = tmp_path / "remote.git"
    subprocess.run(["git", "init", "-q", "--bare", str(remote)], check=True)
    d = runner.init_campaign(tmp_path, "c", CFG, ["synthetic"], jobs=synthetic(2, seconds=0.01))
    runner.run(d, CFG, workers=1, window=30, margin=1, log=None)
    before = results(d)
    with pytest.raises(durable.SyncTimeout):
        durable.sync(d, str(remote), deadline=time.time() - 1)
    assert results(d) == before
    assert durable.sync(d, str(remote))["stored_total"] == 2  # the next sync stores everything
