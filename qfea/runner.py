"""Resumable, checkpointed experiment runner (Decision 12).

A campaign is a directory:
    manifest.json        campaign name, experiments, config and calibration-record SHA-256,
                         job-list SHA-256, overrides (smoke campaigns only)
    jobs.jsonl           the frozen job list (one JSON per line)
    runs/<id>.json       one result per completed job, written atomically, self-hashed
    claims/<id>.claim    exclusive claim of a job being run (pid, host, runner, time)
    failures/<id>.<n>.json   every failed attempt with its traceback
    quarantine/          corrupted result files moved aside, with a note
    licences/            file-based slots limiting concurrent Gurobi jobs
    sessions/<ts>.json   one record per execution window: hardware, resources, counts, exit reason
    progress.json        live progress and remaining-time estimate
    cache/               exact solves keyed by model hash

Guarantees
  - At most one result per job id: ids are deterministic, a job is run only after its claim
    file is created exclusively (O_CREAT|O_EXCL), and a completed result is never rerun.
  - A result file is either complete or absent: temp file, fsync, atomic rename, fsync dir.
  - Every result carries the config SHA-256, the job-list SHA-256 and its own content SHA-256;
    a run with a different config is refused, corrupted results are quarantined and rerun.
  - A killed runner loses only the jobs that were running; its claims are released on resume
    (same host and dead process, or older than stale_seconds).
  - Strict windows: a session ends within `window` seconds of its start (the command's start
    when started from the CLI). The last `margin` seconds are reserved for shutdown: no job
    starts unless its expected duration (for policy-bounded jobs, their maximum) ends before
    the hard stop at start + window - margin; jobs still running at the hard stop are
    terminated and stay pending, never counted as failures. Each session records its length,
    its shutdown time and any overrun of the window.
  - SIGTERM/SIGINT stop dispatching and let running jobs finish, up to the hard stop.
  - Evaluation jobs are refused unless authorized (qfea.experiment.assert_authorized).
  - Failures are recorded, retried up to max_retries, and never replaced by made-up results.
"""

from __future__ import annotations

import concurrent.futures as cf
import hashlib
import json
import multiprocessing as mp
import os
import signal
import socket
import statistics
import time
import traceback
import uuid
from datetime import datetime, timezone
from pathlib import Path

from .experiment import ROOT, assert_authorized, enumerate_jobs, job_id, sha256_file

MAX_WORKERS = 4
MAX_WINDOW = 7200.0
SCHEMA = 1
DEFAULT_SECONDS = {"anneal": 15.0, "perturbed_anneal": 15.0, "random_sampling": 2.0, "local_search": 10.0,
                   "engineering_reference": 60.0, "encoded_minimum": 30.0, "perturbed_certification": 330.0,
                   "embedding": 400.0, "synthetic": 1.0}


def policy_bound(job: dict, cfg: dict) -> float | None:
    """Longest a job can take under its own policy, or None when no policy bounds it.

    Perturbed certification: up to 2 distinct models (SA- and SQA-calibrated), each up to the
    cumulative solver cap (stage 1 plus stage 2, enforced by qfea.certify), plus model building
    per model and job overhead (config certification.perturbed_models)."""
    if job["type"] == "perturbed_certification":
        c = cfg["certification"]["perturbed_models"]
        return (c["max_models_per_job"] * (c["max_cumulative_seconds"] + c["model_overhead_seconds"])
                + c["job_overhead_seconds"])
    if job["type"] == "synthetic" and job.get("bound_seconds") is not None:
        return float(job["bound_seconds"])
    return None


class WindowError(ValueError):
    pass


class ConfigMismatch(RuntimeError):
    pass


def now_iso() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def canonical(obj) -> bytes:
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), default=str).encode()


def atomic_write_json(path, obj) -> None:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f".tmp-{path.name}-{os.getpid()}-{uuid.uuid4().hex[:8]}")
    with open(tmp, "wb") as fh:
        fh.write(json.dumps(obj, indent=1, default=str).encode())
        fh.flush()
        os.fsync(fh.fileno())
    os.replace(tmp, path)
    try:
        dfd = os.open(path.parent, os.O_RDONLY)
        os.fsync(dfd)
        os.close(dfd)
    except OSError:
        pass


def seal(record: dict) -> dict:
    record = {k: v for k, v in record.items() if k != "content_sha256"}
    record["content_sha256"] = hashlib.sha256(canonical(record)).hexdigest()
    return record


def verify_record(record: dict) -> bool:
    want = record.get("content_sha256")
    body = {k: v for k, v in record.items() if k != "content_sha256"}
    return want == hashlib.sha256(canonical(body)).hexdigest()


# ---------------------------------------------------------------------- resources
def detect_resources() -> dict:
    cpus = len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else (os.cpu_count() or 1)
    quota = None
    try:
        q, p = Path("/sys/fs/cgroup/cpu.max").read_text().split()
        if q != "max":
            quota = int(q) / int(p)
            cpus = min(cpus, max(1, int(quota)))
    except (OSError, ValueError):
        pass
    mem = None
    try:
        for line in Path("/proc/meminfo").read_text().splitlines():
            if line.startswith("MemAvailable:"):
                mem = int(line.split()[1]) / 1024
        lim = Path("/sys/fs/cgroup/memory.max").read_text().strip()
        if lim != "max":
            used = int(Path("/sys/fs/cgroup/memory.current").read_text())
            mem = min(mem or 1e12, (int(lim) - used) / 2**20)
    except (OSError, ValueError):
        pass
    return {"cpus": cpus, "cgroup_cpu_quota": quota, "mem_available_mb": mem}


def choose_workers(requested: int | None, res: dict, per_worker_mb: float = 400.0) -> int:
    w = min(requested or MAX_WORKERS, MAX_WORKERS, res["cpus"])
    if res.get("mem_available_mb"):
        w = min(w, max(1, int(0.8 * res["mem_available_mb"] // per_worker_mb)))
    return max(1, w)


# ---------------------------------------------------------------------- campaign
def init_campaign(root, name: str, cfg_path, experiments, record_path=None, overrides: dict | None = None,
                  filters: dict | None = None, limit: int | None = None, jobs: list | None = None,
                  types: list | None = None) -> Path:
    """Create a campaign directory with its frozen job list. overrides (e.g. reads, sweeps) and
    filters/limit mark the campaign as a smoke test: its results are never confirmatory. types
    splits an experiment by job type into complete parts (e.g. perturbed certification in its own
    long-margin sessions); a part is not a smoke campaign and is recorded in the manifest."""
    cfg_path = Path(cfg_path)
    cfg = json.loads(cfg_path.read_text())
    d = Path(root) / name
    if (d / "manifest.json").exists():
        raise FileExistsError(f"campaign {d} exists; resume it instead")
    if jobs is None:
        jobs = [j for e in experiments for j in enumerate_jobs(cfg, e)]
    if types:
        jobs = [j for j in jobs if j["type"] in set(types)]
    if filters:
        jobs = [j for j in jobs if all(_match(j, k, v) for k, v in filters.items())]
    if limit:
        jobs = jobs[:limit]
    if overrides:
        out = []
        for j in jobs:
            ident = {k: v for k, v in j.items() if k not in ("id", "requires_gurobi")}
            ident.update(overrides)
            ident["smoke"] = True
            nj = dict(ident)
            nj["id"] = job_id(ident)
            nj["requires_gurobi"] = j["requires_gurobi"]
            out.append(nj)
        jobs = out
    smoke = bool(overrides or filters or limit)
    d.mkdir(parents=True)
    for sub in ("runs", "claims", "failures", "quarantine", "licences", "sessions", "cache"):
        (d / sub).mkdir()
    lines = "".join(json.dumps(j, sort_keys=True) + "\n" for j in jobs)
    (d / "jobs.jsonl").write_text(lines)
    manifest = {"schema": SCHEMA, "campaign": name, "experiments": list(experiments), "created": now_iso(),
                "config_path": str(cfg_path), "config_sha256": sha256_file(cfg_path), "config_version": cfg.get("version"),
                "record_sha256": sha256_file(record_path) if record_path else None,
                "jobs_sha256": hashlib.sha256(lines.encode()).hexdigest(), "n_jobs": len(jobs),
                "smoke": smoke, "overrides": overrides, "filters": filters, "limit": limit,
                "part": {"types": sorted(types)} if types else None}
    atomic_write_json(d / "manifest.json", manifest)
    return d


def _match(job, key, value):
    if key in job:
        return str(job[key]) == str(value)
    conf = job.get("config")
    return isinstance(conf, dict) and str(conf.get(key)) == str(value)


def load_jobs(d: Path) -> list[dict]:
    return [json.loads(x) for x in (d / "jobs.jsonl").read_text().splitlines() if x.strip()]


def check_campaign(d: Path, cfg_path, record_path=None) -> dict:
    m = json.loads((d / "manifest.json").read_text())
    if sha256_file(cfg_path) != m["config_sha256"]:
        raise ConfigMismatch(f"config {cfg_path} does not match the campaign's config (SHA-256 {m['config_sha256'][:12]}...)")
    rec = sha256_file(record_path) if record_path else None
    if rec != m.get("record_sha256"):
        raise ConfigMismatch("calibration record does not match the one the campaign was created with")
    if hashlib.sha256((d / "jobs.jsonl").read_bytes()).hexdigest() != m["jobs_sha256"]:
        raise ConfigMismatch("jobs.jsonl was changed after the campaign was created")
    return m


# ---------------------------------------------------------------------- state
def _pid_alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
        return True
    except ProcessLookupError:
        return False
    except PermissionError:
        return True


def _is_stale(path: Path, stale_seconds: float) -> bool:
    try:
        info = json.loads(path.read_text())
    except (OSError, ValueError):
        return True
    if info.get("host") == socket.gethostname() and not _pid_alive(int(info.get("pid", -1))):
        return True
    return time.time() - path.stat().st_mtime > stale_seconds


def scan(d: Path, jobs: list[dict] | None = None, manifest: dict | None = None, fix: bool = False,
         stale_seconds: float = 900.0) -> dict:
    """Completed, corrupted, failed and claimed jobs. With fix=True, corrupted results are
    quarantined and stale claims released."""
    jobs = jobs if jobs is not None else load_jobs(d)
    manifest = manifest or json.loads((d / "manifest.json").read_text())
    byid = {j["id"]: j for j in jobs}
    completed, corrupted, extra = set(), [], []
    for f in sorted((d / "runs").glob("*.json")):
        jid = f.stem
        problem = None
        try:
            rec = json.loads(f.read_text())
            if not verify_record(rec):
                problem = "content hash mismatch"
            elif rec.get("job", {}).get("id") != jid:
                problem = "job id does not match the file name"
            elif rec.get("config_sha256") != manifest["config_sha256"] or rec.get("jobs_sha256") != manifest["jobs_sha256"]:
                problem = "written under a different configuration"
            elif jid in byid and canonical(rec["job"]) != canonical(byid[jid]):
                problem = "job content differs from the job list"
        except (OSError, ValueError) as e:
            problem = f"unreadable: {e}"
        if jid not in byid:
            extra.append(jid)
            continue
        if problem:
            corrupted.append({"id": jid, "problem": problem})
            if fix:
                q = d / "quarantine" / f"{jid}.{int(time.time())}.json"
                os.replace(f, q)
                atomic_write_json(q.with_suffix(".note.json"), {"id": jid, "problem": problem, "time": now_iso()})
        else:
            completed.add(jid)
    failures = {}
    for f in (d / "failures").glob("*.json"):
        failures[f.name.split(".")[0]] = failures.get(f.name.split(".")[0], 0) + 1
    claims_live, claims_stale = [], []
    for c in (d / "claims").glob("*.claim"):
        (claims_stale if _is_stale(c, stale_seconds) else claims_live).append(c.stem)
        if fix and c.stem in claims_stale:
            c.unlink(missing_ok=True)
    if fix:
        for c in (d / "licences").glob("*.lock"):
            if _is_stale(c, stale_seconds):
                c.unlink(missing_ok=True)
    tmp = [p.name for p in (d / "runs").glob(".tmp-*")]
    if fix:
        for p in (d / "runs").glob(".tmp-*"):
            p.unlink(missing_ok=True)
    return {"completed": completed, "corrupted": corrupted, "extra_results": extra, "failures": failures,
            "claims_live": claims_live, "claims_stale": claims_stale, "temp_files": tmp}


def audit(d: Path, cfg_path=None) -> dict:
    """Completeness audit (read-only): what is done, missing, corrupted, failed or in flight."""
    d = Path(d)
    m = json.loads((d / "manifest.json").read_text())
    jobs = load_jobs(d)
    s = scan(d, jobs, m)
    missing = [j["id"] for j in jobs if j["id"] not in s["completed"]]
    by_type = {}
    for j in jobs:
        t = by_type.setdefault(f"{j['experiment']}/{j['type']}", {"total": 0, "done": 0})
        t["total"] += 1
        t["done"] += j["id"] in s["completed"]
    rep = {"campaign": m["campaign"], "smoke": m.get("smoke"), "n_jobs": len(jobs), "completed": len(s["completed"]),
           "missing": len(missing), "corrupted": s["corrupted"], "extra_results": s["extra_results"],
           "failed_attempts": s["failures"], "claims_live": s["claims_live"], "claims_stale": s["claims_stale"],
           "temp_files": s["temp_files"], "by_type": by_type, "config_sha256": m["config_sha256"],
           "complete": not missing and not s["corrupted"] and not s["extra_results"]}
    if cfg_path is not None:
        rep["config_matches"] = sha256_file(cfg_path) == m["config_sha256"]
        rep["complete"] = rep["complete"] and rep["config_matches"]
    return rep


# ---------------------------------------------------------------------- workers
_WORKER = {}


def _worker_init(cfg_path, record_path, cache_dir, auth_path):
    # Workers ignore SIGINT/SIGTERM: a signal to the process group makes the parent stop
    # dispatching while running jobs finish (the parent kills workers only past the deadline).
    signal.signal(signal.SIGINT, signal.SIG_IGN)
    signal.signal(signal.SIGTERM, signal.SIG_IGN)
    for v in ("OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
        os.environ[v] = "1"
    from .experiment import load_config
    from .jobs import JobContext

    cfg, sha = load_config(cfg_path)
    record = json.loads(Path(record_path).read_text()) if record_path else None
    rec_sha = sha256_file(record_path) if record_path else None
    _WORKER.update(cfg=cfg, sha=sha, ctx=JobContext(cfg, sha, record, cache_dir), auth=auth_path, rec_sha=rec_sha)


def _execute(job: dict) -> dict:
    from .jobs import HANDLERS

    assert_authorized(job, _WORKER["cfg"], _WORKER["sha"], _WORKER["auth"], _WORKER["rec_sha"])  # defensive second guard
    t0, c0 = time.perf_counter(), time.process_time()
    started = now_iso()
    payload = HANDLERS[job["type"]](job, _WORKER["ctx"])
    return {"payload": payload, "started": started, "finished": now_iso(), "wall_seconds": time.perf_counter() - t0,
            "cpu_seconds": time.process_time() - c0, "worker_pid": os.getpid()}


# ---------------------------------------------------------------------- slots and claims
def _create_exclusive(path: Path, info: dict) -> bool:
    try:
        fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o644)
    except FileExistsError:
        return False
    with os.fdopen(fd, "w") as fh:
        fh.write(json.dumps(info))
    return True


def _git_commit() -> str | None:
    import subprocess

    try:
        return subprocess.run(["git", "-C", str(ROOT), "rev-parse", "HEAD"], capture_output=True, text=True, timeout=10).stdout.strip() or None
    except (OSError, subprocess.SubprocessError):
        return None


def run(d, cfg_path, record_path=None, workers: int | None = None, window: float = MAX_WINDOW, margin: float = 60.0,
        max_retries: int = 2, auth_path=None, stale_seconds: float = 900.0, log=print, max_jobs: int | None = None,
        started_at: float | None = None) -> dict:
    """Execute pending jobs of a campaign until done, the window closes, or a signal arrives.

    The session ends within `window` seconds of `started_at` (default: now). `margin` seconds
    at the end are reserved for shutdown, so the hard stop for running jobs is
    started_at + window - margin."""
    d = Path(d)
    window = min(float(window), MAX_WINDOW)
    margin = float(margin)
    if not 0.0 <= margin < window:
        raise WindowError(f"the shutdown margin ({margin} s) must be at least 0 and smaller than the window ({window} s)")
    t_start = float(started_at) if started_at is not None else time.time()
    deadline = t_start + window  # the session must be over by here
    hard_stop = deadline - margin  # running jobs are terminated here; the rest is for shutdown
    if time.time() >= hard_stop:
        raise WindowError("the window is already used up before the session starts")
    m = check_campaign(d, cfg_path, record_path)
    from .experiment import load_config

    cfg, cfg_sha = load_config(cfg_path)
    jobs = load_jobs(d)
    rec_sha = sha256_file(record_path) if record_path else None
    for j in jobs:  # refuse before spending anything
        assert_authorized(j, cfg, cfg_sha, auth_path, rec_sha)
    state = scan(d, jobs, m, fix=True, stale_seconds=stale_seconds)
    res = detect_resources()
    nworkers = choose_workers(workers, res)
    lic_max = int(cfg.get("execution", {}).get("licences_config", {}).get("gurobi", {}).get("max_concurrent", nworkers))
    runner_id = uuid.uuid4().hex[:12]
    host = socket.gethostname()
    pending = [j for j in jobs if j["id"] not in state["completed"] and j["id"] not in state["claims_live"]
               and state["failures"].get(j["id"], 0) <= max_retries]
    session = {"runner": runner_id, "host": host, "pid": os.getpid(), "started": now_iso(), "window_seconds": window,
               "shutdown_reserve_seconds": margin, "started_epoch": t_start, "hard_stop_epoch": hard_stop,
               "resources": res, "workers": nworkers, "gurobi_slots": lic_max, "git_commit": _git_commit(),
               "pending_at_start": len(pending), "completed_at_start": len(state["completed"]),
               "quarantined_at_start": len(state["corrupted"]), "stale_claims_released": len(state["claims_stale"])}
    try:
        from .timing import hardware_info

        session["hardware"] = hardware_info()
    except Exception as e:  # noqa: BLE001 - hardware logging must never stop a run
        session["hardware"] = {"error": repr(e)}
    stop = {"flag": False, "reason": None}

    def on_signal(signum, _frame):
        stop["flag"], stop["reason"] = True, f"signal {signum}"

    old = {s: signal.signal(s, on_signal) for s in (signal.SIGTERM, signal.SIGINT)}
    durations: dict[str, list[float]] = {}
    attempts = {jid: n for jid, n in state["failures"].items()}
    done_session, failed_session = 0, 0
    inflight: dict[cf.Future, tuple[dict, Path, Path | None]] = {}
    last_beat = 0.0
    ctx = mp.get_context("spawn")
    pool = cf.ProcessPoolExecutor(max_workers=nworkers, mp_context=ctx, initializer=_worker_init,
                                  initargs=(str(cfg_path), str(record_path) if record_path else None, str(d / "cache"),
                                            str(auth_path) if auth_path else None))
    queue = list(pending)
    total = len(jobs)
    completed_total = len(state["completed"])
    dispatched = 0

    def expected(job):
        vals = durations.get(job["type"])
        if vals:
            est = statistics.median(vals) * 1.5
        else:
            base = DEFAULT_SECONDS.get(job["type"], 60.0)
            est = float(job.get("seconds", base)) + 1.0 if job["type"] == "synthetic" else base
        bound = policy_bound(job, cfg)
        return max(est, bound) if bound is not None else est  # a policy-bounded job is never cut by the window

    def acquire_slot():
        for k in range(lic_max):
            p = d / "licences" / f"gurobi-{k}.lock"
            if _create_exclusive(p, {"pid": os.getpid(), "host": host, "runner": runner_id, "time": now_iso()}):
                return p
        return None

    def write_progress():
        rate = done_session / max(1e-9, time.time() - t_start)
        remaining = total - completed_total
        atomic_write_json(d / "progress.json", {"time": now_iso(), "completed": completed_total, "total": total,
                                                "remaining": remaining, "in_flight": len(inflight),
                                                "session_rate_per_s": rate,
                                                "eta_seconds": (remaining / rate) if rate > 0 else None,
                                                "window_left_seconds": max(0.0, deadline - time.time()),
                                                "hard_stop_in_seconds": max(0.0, hard_stop - time.time())})

    exit_reason = "all jobs done"
    last_log = [0.0]
    try:
        while queue or inflight:
            now = time.time()
            if now - last_beat > 5:  # heartbeat: keep our claims and slots fresh
                for _, (_, cl, sl) in inflight.items():
                    for p in (cl, sl):
                        if p is not None and p.exists():
                            os.utime(p)
                last_beat = now
            # dispatch
            while (queue and len(inflight) < nworkers and not stop["flag"]
                   and (max_jobs is None or dispatched < max_jobs)):
                job = queue[0]
                if time.time() + expected(job) > hard_stop:
                    stop["flag"], stop["reason"] = True, "window deadline"
                    break
                if (d / "runs" / f"{job['id']}.json").exists():
                    queue.pop(0)
                    continue
                claim = d / "claims" / f"{job['id']}.claim"
                if not _create_exclusive(claim, {"pid": os.getpid(), "host": host, "runner": runner_id, "time": now_iso()}):
                    queue.pop(0)  # another runner has it
                    continue
                if (d / "runs" / f"{job['id']}.json").exists():  # finished between our checks
                    claim.unlink(missing_ok=True)
                    queue.pop(0)
                    continue
                slot = None
                if job.get("requires_gurobi"):
                    slot = acquire_slot()
                    if slot is None:
                        claim.unlink(missing_ok=True)
                        # rotate: try a non-Gurobi job first
                        alt = next((i for i, x in enumerate(queue) if not x.get("requires_gurobi")), None)
                        if alt is None:
                            break
                        queue.append(queue.pop(0))
                        continue
                queue.pop(0)
                fut = pool.submit(_execute, job)
                inflight[fut] = (job, claim, slot)
                dispatched += 1
            if not inflight:
                if stop["flag"] or (max_jobs is not None and dispatched >= max_jobs):
                    break
                if queue:
                    time.sleep(0.2)
                    continue
                break
            if time.time() >= hard_stop and inflight:
                # the hard stop: terminate the workers; their jobs stay pending (not failures)
                session["terminated_at_epoch"] = time.time()
                for proc in list(getattr(pool, "_processes", {}).values()):  # no public API for this
                    proc.kill()
                for _, (job, claim, slot) in inflight.items():
                    claim.unlink(missing_ok=True)
                    if slot is not None:
                        slot.unlink(missing_ok=True)
                session["terminated_at_deadline"] = [j["id"] for j, _, _ in inflight.values()]
                inflight.clear()
                stop["flag"], stop["reason"] = True, "hard stop reached; running jobs terminated and left pending"
                break
            wait_s = min(1.0, max(0.02, hard_stop - time.time()))  # wake at the hard stop, not after it
            finished, _ = cf.wait(list(inflight), timeout=wait_s, return_when=cf.FIRST_COMPLETED)
            for fut in finished:
                job, claim, slot = inflight.pop(fut)
                try:
                    out = fut.result()
                    rec = seal({"schema": SCHEMA, "job": job, "config_sha256": m["config_sha256"],
                                "jobs_sha256": m["jobs_sha256"], "record_sha256": m.get("record_sha256"),
                                "campaign": m["campaign"], "smoke": m.get("smoke", False), "runner": runner_id,
                                "host": host, "attempt": attempts.get(job["id"], 0) + 1, **out})
                    atomic_write_json(d / "runs" / f"{job['id']}.json", rec)
                    durations.setdefault(job["type"], []).append(out["wall_seconds"])
                    done_session += 1
                    completed_total += 1
                except Exception as e:  # noqa: BLE001 - every failure is recorded, never hidden
                    n = attempts.get(job["id"], 0) + 1
                    attempts[job["id"]] = n
                    failed_session += 1
                    atomic_write_json(d / "failures" / f"{job['id']}.{n}.json",
                                      {"id": job["id"], "attempt": n, "time": now_iso(), "error": repr(e),
                                       "traceback": "".join(traceback.format_exception(e)), "runner": runner_id})
                    if isinstance(e, cf.process.BrokenProcessPool):
                        pool.shutdown(wait=False, cancel_futures=True)
                        pool = cf.ProcessPoolExecutor(max_workers=nworkers, mp_context=ctx, initializer=_worker_init,
                                                      initargs=(str(cfg_path), str(record_path) if record_path else None,
                                                                str(d / "cache"), str(auth_path) if auth_path else None))
                    if n <= max_retries and not stop["flag"]:
                        queue.append(job)
                finally:
                    claim.unlink(missing_ok=True)
                    if slot is not None:
                        slot.unlink(missing_ok=True)
                write_progress()
                if log and (total <= 200 or completed_total % max(1, total // 200) == 0 or time.time() - last_log[0] > 30):
                    last_log[0] = time.time()
                    log(f"[{completed_total}/{total}] {job['id']} {job['type']} "
                        f"({len(inflight)} running, {max(0.0, deadline - time.time()):.0f} s left in window)")
        if stop["flag"]:
            exit_reason = stop["reason"]
        elif max_jobs is not None and dispatched >= max_jobs and queue:
            exit_reason = "max_jobs reached"
    finally:
        t_shutdown = time.time()
        pool.shutdown(wait=True, cancel_futures=True)
        for s, h in old.items():
            signal.signal(s, h)
        # release anything still claimed by this runner (cancelled before it started)
        for c in (d / "claims").glob("*.claim"):
            try:
                if json.loads(c.read_text()).get("runner") == runner_id:
                    c.unlink(missing_ok=True)
            except (OSError, ValueError):
                pass
        for c in (d / "licences").glob("*.lock"):
            try:
                if json.loads(c.read_text()).get("runner") == runner_id:
                    c.unlink(missing_ok=True)
            except (OSError, ValueError):
                pass
        final = scan(d, jobs, m, stale_seconds=stale_seconds)  # the campaign's state, not just this runner's view
        completed_total = len(final["completed"])
        if exit_reason == "all jobs done" and completed_total < total:
            exhausted = sum(1 for j in jobs if j["id"] not in final["completed"]
                            and final["failures"].get(j["id"], 0) > max_retries)
            exit_reason = (f"nothing left to dispatch: {len(final['claims_live'])} held by other runners, "
                           f"{exhausted} exhausted their retries")
        write_progress()
        t_end = time.time()
        session.update(finished=now_iso(), exit_reason=exit_reason, completed_in_session=done_session,
                       failed_attempts_in_session=failed_session, completed_total=completed_total, total=total,
                       finished_epoch=t_end, session_seconds=t_end - t_start, shutdown_seconds=t_end - t_shutdown,
                       window_overrun_seconds=max(0.0, t_end - deadline))
        atomic_write_json(d / "sessions" / f"{session['started'].replace(':', '')}-{runner_id}.json", session)
    return session
