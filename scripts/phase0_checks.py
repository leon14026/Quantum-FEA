"""Reproduce the Phase 0 checks and save them to results/phase0/checks.json.

Usage: python scripts/phase0_checks.py
"""

from __future__ import annotations

import json
from dataclasses import replace
import platform
import sys
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from qfea import fea, verify  # noqa: E402
from qfea.exact import enumerate_all, milp_lightest  # noqa: E402
from qfea.inputs import EngineeringInputs  # noqa: E402
from qfea.problem import load_instance  # noqa: E402
from qfea.targets import instance_at, share, success_baseline, weight_needed, z_distribution  # noqa: E402
from qfea.qubo import Formulation, build_bqm, decode, logical_size, midpoint_centre  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "phase0" / "checks.json"


def mechanics(inst, n_random=50, seed=0):
    rng = np.random.default_rng(seed)
    statics = inst.truss.solve_statics()
    worst = {"deflection_rel": 0.0, "bar_force_abs": 0.0, "reaction_abs": 0.0}
    for _ in range(n_random):
        A = inst.design_areas(rng.integers(0, len(inst.areas), inst.truss.n_bars))
        ref = fea.solve(inst.truss, A)
        worst["deflection_rel"] = max(worst["deflection_rel"], abs(ref["deflection"] / inst.truss.deflection(A) - 1))
        worst["bar_force_abs"] = max(worst["bar_force_abs"], float(np.max(np.abs(ref["bar_forces"] - statics["bar_forces"]))))
        worst["reaction_abs"] = max(worst["reaction_abs"], float(np.max(np.abs(ref["reactions"] - statics["reactions"]))))
    return {
        "determinacy": inst.truss.determinacy_report(),
        "equilibrium_residual": statics["residual"],
        "bar_forces": statics["bar_forces"].round(6).tolist(),
        "fea_agreement_worst": worst,
    }


def references(inst):
    ref = enumerate_all(inst)
    milps = {s: milp_lightest(inst, s) for s in ("cbc", "gurobi")}
    return {
        "designs": ref["n_designs"],
        "feasible": ref["n_feasible"],
        "feasible_fraction": round(ref["feasible_fraction"], 6),
        "lightest_feasible": ref["lightest_feasible"],
        "lightest_mass": ref["lightest_mass"],
        "closest": ref["closest"],
        "closest_stiffness_error": ref["closest_error"],
        "milp": {s: {k: m[k] for k in ("status", "certified", "objective", "bound", "gap", "design")} for s, m in milps.items()},
    }


def lattice_checks():
    """Mechanics checks for every storey-lattice case; exact references for pilots only
    (evaluation optima stay unopened until the target-selection rules are set)."""
    out = {}
    for path in sorted((ROOT / "cases" / "eval").glob("*.json")) + sorted((ROOT / "cases" / "pilot").glob("*.json")):
        inst = load_instance(path)
        mech = mechanics(inst, n_random=20)
        entry = {
            "bars": inst.truss.n_bars,
            "determinate": bool(mech["determinacy"]["count_ok"] and mech["determinacy"]["full_rank"]),
            "condition_number": mech["determinacy"]["condition_number"],
            "fea_agreement_worst": mech["fea_agreement_worst"],
            "checks": json.loads(path.read_text())["notes"]["checks"],
        }
        if path.parent.name == "pilot":
            milps = {sv: milp_lightest(inst, sv) for sv in ("cbc", "gurobi")}
            entry["milp_bone_target"] = {sv: {k: m[k] for k in ("status", "certified", "objective", "gap", "design")} for sv, m in milps.items()}
            entry["targets"] = {}
            seed = json.loads(path.read_text())["notes"]["seed"]
            z_ref, _ = z_distribution(inst, seed)  # population relative to the bone target
            for level in ("easy", "medium", "hard", "bone"):
                ti = instance_at(path, level)
                refs = {sv: milp_lightest(ti, sv) for sv in ("cbc", "gurobi")}
                g = refs["gurobi"]
                v = g["validation"]
                t = {
                    "K": ti.K_target,
                    "lightest_mass": g["objective"],
                    "lightest_over_m_ref": g["objective"] / ti.heaviest_mass(),
                    "certified": {sv: r["certified"] for sv, r in refs.items()},
                    "rejected_by_validation": {sv: len(r["rejected"]) for sv, r in refs.items()},
                    "cbc_gurobi_mass_diff": abs(refs["cbc"]["objective"] - g["objective"]),
                    "design": g["design"],
                    "z_opt": v["z"],
                    "band_margins": {"lower": v["lower_margin"], "upper": v["upper_margin"]},
                    "weight_needed": weight_needed(ti, g["objective"]),
                    # Sensitivity: the same geometry with the target moved 0.1% either way.
                    "sensitivity": {},
                }
                for label, f in (("-0.1%", 0.999), ("+0.1%", 1.001)):
                    tp = replace(ti, K_target=ti.K_target * f)
                    rp = milp_lightest(tp, "gurobi")
                    t["sensitivity"][label] = {
                        "share": share(z_ref, inst.lower, inst.upper, inst.K_target / tp.K_target),
                        "lightest_mass": rp["objective"],
                        "certified": rp["certified"],
                        "weight_needed": weight_needed(tp, rp["objective"])["weight"],
                    }
                if ti.n_valid_designs() <= 1_000_000:
                    t["success_baseline"] = success_baseline(ti, g["objective"], (0.005, 0.01, 0.02, 0.05))
                entry["targets"][level] = t
            if inst.n_valid_designs() <= 1_000_000:
                ref = enumerate_all(inst)
                entry["enumeration_bone_target"] = {k: ref[k] for k in ("n_designs", "n_feasible", "lightest_feasible", "lightest_mass")}
        out[path.stem] = entry
    return out


def formulation_checks(inst, forms, brute=False):
    rows = []
    for form in forms:
        bqm = build_bqm(inst, form)
        cert = verify.certified_valid_minimum(inst, form)
        gur = verify.gurobi_minimum(bqm)
        row = {
            "formulation": form.name,
            "lam_one": form.lam_one,
            "lam_target": form.lam_target,
            "bits": form.bits,
            "centre": form.centre,
            **logical_size(bqm),
            "energy_check_max_abs": verify.energy_check(inst, form, bqm, n_samples=500),
            "certified_valid_minimum": cert["objective"],
            "certificate_holds": cert["certified"],
            "minimum_designs": cert["designs"],
            "minimum_feasible": cert["feasible"],
            "gurobi_energy": gur["energy"],
            "gurobi_design": decode(inst, form, gur["sample"])["design"],
        }
        if brute:
            bf = verify.brute_force(bqm)
            row["brute_force_energy"] = bf["energy"]
            row["brute_force_designs"] = sorted({decode(inst, form, s)["design"] for s in bf["samples"]}, key=str)
        rows.append(row)
    return rows


def calibration_scan(inst):
    """Does the exact QUBO minimum recover the true lightest feasible design?"""
    best = enumerate_all(inst)["lightest_feasible"]
    table = []
    for bits in (3, 5, 7):
        for lam in (50, 100, 200, 400, 800, 1600, 3200):
            for kind, weight in (("Q4", lam), ("Q2", lam / 2)):
                cert = verify.certified_valid_minimum(inst, Formulation(kind, 1e4, weight, bits=bits))
                if set(cert["designs"]) <= set(best):
                    outcome = "optimal"
                elif all(cert["feasible"]):
                    outcome = "feasible, not optimal"
                else:
                    outcome = "infeasible"
                table.append({"formulation": kind, "bits": bits, "lam_target_Q4_equiv": lam, "outcome": outcome})
    return table


def main():
    tri = load_instance(ROOT / "cases" / "triangle.json")
    pilot = load_instance(ROOT / "cases" / "pilot7.json")
    report = {
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "environment": {
            "python": platform.python_version(),
            "platform": platform.platform(),
            "packages": {p: version(p) for p in ("numpy", "dimod", "dwave-samplers", "openjij", "pulp", "gurobipy")},
        },
        "engineering_inputs": EngineeringInputs.load(ROOT / "inputs" / "engineering_v1.json").summary(),
        "triangle": {
            "mechanics": mechanics(tri),
            "references": references(tri),
            "formulations": formulation_checks(
                tri,
                [
                    Formulation("Q1", 10, 1000),
                    Formulation("Q2", 10, 25, bits=4),
                    Formulation("Q3", 10, 1000, centre=1.0, label="Q3a"),
                    Formulation("Q3", 10, 1000, centre=midpoint_centre(tri), label="Q3b"),
                    Formulation("Q4", 10, 50, bits=4),
                ],
                brute=True,
            ),
        },
        "lattice_cases": lattice_checks(),
        "pilot7": {
            "mechanics": mechanics(pilot),
            "admissible_diameters_mm": [[round(float((4 * pilot.areas[k] / 3.141592653589793) ** 0.5), 3) for k in adm] for adm in pilot.admissible],
            "references": references(pilot),
            "formulations": formulation_checks(
                pilot,
                [
                    Formulation("Q1", 10, 100),
                    Formulation("Q2", 10, 25, bits=5),
                    Formulation("Q3", 10, 100, centre=midpoint_centre(pilot), label="Q3b"),
                    Formulation("Q4", 10, 50, bits=5),
                ],
            ),
            "calibration_scan": calibration_scan(pilot),
        },
    }
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(report, indent=2, default=lambda o: o.item() if hasattr(o, "item") else str(o)))
    print(f"wrote {OUT.relative_to(ROOT)}")
    for name, e in report["lattice_cases"].items():
        print(f"{name}: determinate={e['determinate']} fea_rel_err={e['fea_agreement_worst']['deflection_rel']:.1e}")
        for level, t in e.get("targets", {}).items():
            w = t["weight_needed"]
            sens = " ".join(f"{k}: share {v['share']:.2e} weight {v['weight_needed']:.3g}" for k, v in t["sensitivity"].items())
            print(f"    {level:6s} K={t['K']:7.0f} lightest={t['lightest_mass']:.4f} g ({t['lightest_over_m_ref']:.2f} m_ref) "
                  f"certified={t['certified']} weight needed={w['weight']:.3g} | {sens}"
                  + (f" | baseline {t['success_baseline']}" if "success_baseline" in t else ""))
            print(f"           "
                  + (f" near miss {w['near_miss_mass_saving']:.1%} lighter, {w['near_miss_stiffness_outside_band']:.3%} outside band" if "near_miss_design" in w else f" ({w.get('note')})"))
    for case in ("triangle", "pilot7"):
        r = report[case]["references"]
        print(f"{case}: {r['feasible']}/{r['designs']} feasible, lightest {r['lightest_feasible']}, closest {r['closest']}")
        for row in report[case]["formulations"]:
            print(
                f"  {row['formulation']:4s} vars={row['variables']:3d} energy_err={row['energy_check_max_abs']:.1e} "
                f"min={row['certified_valid_minimum']:.6f} cert={row['certificate_holds']} gurobi={row['gurobi_energy']:.6f} "
                f"designs={row['minimum_designs']} feasible={row['minimum_feasible']}"
            )


if __name__ == "__main__":
    main()
