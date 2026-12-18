"""Build the frozen calibration record from completed pilot campaigns (Decisions 4 and 6).

Two stages, both from pilot data only:

  calibration  scores every calibration run's strategy-C pick against the pilot instance's
               certified engineering optimum (computed in the same campaign), selects one
               configuration per formulation x annealer (qfea.calibration.select) and fixes the
               showcase formulation. The runtime-matching campaign runs with this record.
  final        adds the runtime-matching budgets (qfea.runtime_match.build_record) measured on
               the production hardware. This record is frozen with the protocol and named in the
               evaluation authorization.

Every input is checked: the campaign must be complete and audited, not a smoke campaign
(unless allow_smoke, which marks the record unusable for a freeze), every result's content
hash valid, and every pilot engineering optimum certified by both MILP solvers.
"""

from __future__ import annotations

import json
from pathlib import Path

from .calibration import build_record, config_id, select
from .runner import audit, load_jobs, verify_record
from .runtime_match import build_record as build_matching
from .runtime_match import size_of
from .selection import score_selection


def _load(d: Path, allow_smoke: bool) -> tuple[dict, list[dict]]:
    d = Path(d)
    a = audit(d)
    m = json.loads((d / "manifest.json").read_text())
    if not a["complete"]:
        raise ValueError(f"campaign {d} is not complete: {a['missing']} missing, {len(a['corrupted'])} corrupted")
    if m.get("smoke") and not allow_smoke:
        raise ValueError(f"campaign {d} is a smoke campaign; its results are not confirmatory")
    recs = []
    for j in load_jobs(d):
        r = json.loads((d / "runs" / f"{j['id']}.json").read_text())
        if not verify_record(r):
            raise ValueError(f"{j['id']}: content hash mismatch")
        recs.append(r)
    return m, recs


def _inputs(m: dict, d: Path) -> dict:
    return {"campaign": m["campaign"], "dir": str(d), "config_sha256": m["config_sha256"], "jobs_sha256": m["jobs_sha256"],
            "record_sha256": m.get("record_sha256"), "n_jobs": m["n_jobs"], "smoke": bool(m.get("smoke"))}


def optima(recs: list[dict]) -> dict:
    out = {}
    for r in recs:
        j = r["job"]
        if j["type"] == "engineering_reference" and not j.get("setting"):
            p = r["payload"]
            if not p["resolved"]:
                raise ValueError(f"pilot optimum unresolved for {j['case']}@{j['level']}: solvers disagree or uncertified")
            out[f"{j['case']}@{j['level']}"] = p["m_opt"]
    return out


def calibration_rows(recs: list[dict], threshold: float) -> list[dict]:
    m_opt = optima(recs)
    rows = []
    for r in recs:
        j = r["job"]
        if j["type"] != "anneal":
            continue
        inst = f"{j['case']}@{j['level']}"
        sc = score_selection(r["payload"]["selection"], m_opt[inst], thresholds=(threshold,))
        rows.append({"kind": j["formulation"], "solver": j["solver"], "config": config_id(j["formulation"], j["config"]),
                     "instance": inst, "seed": j["replicate"], "success": sc["strategies"]["C"]["success"][str(threshold)]})
    return rows


def calibration_record(cfg: dict, cfg_sha: str, campaign_dir, allow_smoke: bool = False, cal: dict | None = None) -> dict:
    m, recs = _load(campaign_dir, allow_smoke)
    if m["config_sha256"] != cfg_sha:
        raise ValueError("the calibration campaign ran under a different configuration")
    cal = cal or cfg["calibration"]
    rows = calibration_rows(recs, cfg["metrics"]["primary"]["threshold"])
    instances = sorted({r["instance"] for r in rows})
    seeds = cal["seeds_per_configuration_instance"] if cal is cfg["calibration"] else max(r["seed"] for r in rows) + 1
    sizes = {i: size_of(i.split("@")[0]) for i in instances}
    sel = select(rows, cal, instances, seeds, sizes=sizes)
    rec = build_record(sel, cfg_sha, {"calibration": _inputs(m, Path(campaign_dir)), "n_runs_scored": len(rows)})
    rec["usable_for_freeze"] = not m.get("smoke")
    return rec


def final_record(cal_record: dict, cal_record_sha: str, cfg_sha: str, matching_dir, allow_smoke: bool = False) -> dict:
    m, recs = _load(matching_dir, allow_smoke)
    if m["config_sha256"] != cfg_sha:
        raise ValueError("the runtime-matching campaign ran under a different configuration")
    if m.get("record_sha256") != cal_record_sha:
        raise ValueError("the runtime-matching campaign did not run with this calibration record")
    anneal = [{"case": r["job"]["case"], "solver": r["job"]["solver"], "seconds": r["payload"]["timing"]["end_to_end"]}
              for r in recs if r["job"]["type"] == "anneal"]
    ls = [{"case": r["job"]["case"], "seconds": r["payload"]["seconds"], "evaluations": r["payload"]["evaluations"]}
          for r in recs if r["job"]["type"] == "local_search"]
    hosts = sorted({r["host"] for r in recs})
    sessions = sorted(Path(matching_dir, "sessions").glob("*.json"))
    hw = json.loads(sessions[-1].read_text()).get("hardware") if sessions else None
    matching = build_matching(anneal, ls, {"hosts": hosts, "hardware": hw}, cfg_sha)
    if len(hosts) != 1:
        matching["warning"] = "timings come from more than one host; runtime matching needs consistent hardware"
    rec = dict(cal_record)
    rec["stage"] = "final"
    rec["runtime_matching"] = matching
    rec["inputs"] = {**cal_record["inputs"], "calibration_record_sha256": cal_record_sha,
                     "runtime_matching": _inputs(m, Path(matching_dir))}
    rec["usable_for_freeze"] = bool(cal_record.get("usable_for_freeze")) and not m.get("smoke") and len(hosts) == 1
    return rec
