"""Exact encoded minima on the pilot instances across the calibration weight grid.

Exploratory, pilot geometries only. For every pilot instance, formulation and target weight in the
proposed calibration grid, the encoded model's minimum is certified by convex MIQP
(qfea.verify.encoded_minimum_miqp) with slack bits from the precision rule at g = 0.001 and
lam_one from the proposed rule (kappa = 1.5). Reported per model:
  - whether the minimizer is feasible, and its mass gap to the certified engineering optimum;
  - whether continuous-slack analysis predicts a feasible minimum (lam >= weight needed).

Every design that ties with the certified minimum is enumerated (qfea.verify.encoded_minimizers),
because one optimizer certifies the minimum energy but not the classification of all minimizers.

These are exact properties of the encodings. They are computed so that encoding limits can be told
apart from sampler behaviour later; nothing here samples, and nothing here is used to choose g, a
success threshold or a calibration setting. Output: results/phase0/encoded_minima_pilot.json and
docs/figures/encoded_minima_pilot.png.
"""

from __future__ import annotations

import dataclasses
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "scripts"))

from budget_report import required_bits

from qfea import timing as TM
from qfea.attribution import model_ground_class
from qfea.exact import milp_lightest
from qfea.qubo import Formulation, lam_one_by_rule, midpoint_centre
from qfea.targets import weight_needed
from qfea.verify import encoded_minimizers

G = 0.001
KAPPA = 1.5
THRESHOLDS = (0.005, 0.01, 0.02)
OUT = ROOT / "results" / "phase0" / "encoded_minima_pilot.json"
FIG = ROOT / "docs" / "figures" / "encoded_minima_pilot.png"


def load_grid() -> list[float]:
    cfg = json.loads((ROOT / "configs" / "experiment-v1.0-rc2.json").read_text())
    return [float(x) for x in cfg["calibration"]["lam_target_grid"]]


def models(inst, lam: float) -> dict:
    """Formulations as the proposed configuration defines them (Q2 at half the weight; Q3 at the
    band midpoint and at f = 0.75 of the band)."""
    l, u = inst.lower, inst.upper
    forms = {
        "Q1": Formulation("Q1", 1.0, lam),
        "Q2": Formulation("Q2", 1.0, lam / 2, bits=required_bits(G, lam / 2, "Q2")),
        "Q3 f=0.5": Formulation("Q3", 1.0, lam, centre=midpoint_centre(inst), label="Q3 f=0.5"),
        "Q3 f=0.75": Formulation("Q3", 1.0, lam, centre=l + 0.75 * (u - l), label="Q3 f=0.75"),
        "Q4": Formulation("Q4", 1.0, lam, bits=required_bits(G, lam, "Q4")),
    }
    return {k: dataclasses.replace(f, lam_one=lam_one_by_rule(inst, f, KAPPA)) for k, f in forms.items()}


def numerics(inst, form) -> dict:
    """Floating-point resolution of this model's energies: eps * (sum |h| + sum |J| + |offset|)
    bounds the rounding scale of one energy evaluation; compare it with TIE_TOL (1e-9). Also the
    observed spread of three evaluations of the MIQP's minimizer (direct formula, solver
    objective, expanded BQM)."""
    import numpy as np

    from qfea.qubo import build_bqm
    from qfea.verify import TIE_TOL, encoded_minimum_miqp

    bqm = build_bqm(inst, form)
    scale = sum(abs(v) for v in bqm.linear.values()) + sum(abs(v) for v in bqm.quadratic.values()) + abs(bqm.offset)
    r = encoded_minimum_miqp(inst, form, threads=1)
    vals = [r["objective"], r.get("solver_objective"), float(bqm.energy(r["sample"]))] if r.get("sample") else []
    vals = [v for v in vals if v is not None]
    return {"energy_scale": scale, "resolution": float(np.finfo(float).eps * scale),
            "resolution_over_tie_tol": float(np.finfo(float).eps * scale / TIE_TOL),
            "observed_spread": (max(vals) - min(vals)) if vals else None, "miqp_status": r["status"],
            "miqp_agreement_certified": r["certified"]}


def main(merge: bool = False):
    """merge=True: keep the existing file and certify only the grid weights it lacks."""
    grid = load_grid()
    old = json.loads(OUT.read_text()) if merge and OUT.exists() else None
    todo = [lam for lam in grid if not old or lam not in old["lam_grid"]]
    out = old or {"note": __doc__.split("\n\n")[1].replace("\n", " "), "g": G, "kappa": KAPPA, "lam_grid": [], "instances": {}}
    out["lam_grid"] = sorted(set(out["lam_grid"]) | set(grid))
    if merge:
        out.setdefault("merges", []).append({"added_lam": todo, "time": time.strftime("%Y-%m-%dT%H:%M:%S")})
    for size in TM.PILOTS:
        for level in ("easy", "medium", "hard"):
            inst = TM.load_pilot(size, level)
            opt, cross = milp_lightest(inst, "gurobi"), milp_lightest(inst, "cbc")
            m_opt = inst.mass(opt["design"])
            if not (opt["certified"] and cross["certified"] and abs(inst.mass(cross["design"]) - m_opt) <= 1e-12 * m_opt):
                raise RuntimeError(f"{size}b {level}: Gurobi and CBC references disagree")
            wn = weight_needed(inst, m_opt)
            rec = out["instances"].get(f"{size}b-{level}") or {
                "m_opt": m_opt, "weight_needed": wn["weight"], "weight_needed_info": {k: v for k, v in wn.items() if k != "weight"}, "models": {}}
            if abs(rec["m_opt"] - m_opt) > 1e-12 * m_opt:
                raise RuntimeError(f"{size}b {level}: optimum differs from the stored one")
            for lam in todo:
                for name, form in models(inst, lam).items():
                    t = time.perf_counter()
                    g = encoded_minimizers(inst, form, m_opt=m_opt, thresholds=THRESHOLDS, threads=1)
                    secs = time.perf_counter() - t
                    num = numerics(inst, form)
                    if not g["certified"]:  # recorded as unresolved, never dropped or filled in
                        rec["models"][f"{name},lam={lam:g}"] = {
                            "kind": name, "lam_target": lam, "bits": form.bits, "lam_one": form.lam_one,
                            "certified": False, "unrestricted": False, "domain": g["domain"], "energy": g["energy"],
                            "solves": g["solves"], "minimizers": [], "n_minimizers": None, "feasible": None,
                            "ground_class": {str(th): "unresolved" for th in THRESHOLDS}, "numerics": num, "seconds": secs}
                        continue
                    first = g["minimizers"][0]  # the design a single optimizer returned
                    d = first["design"]
                    rec["models"][f"{name},lam={lam:g}"] = {
                        "numerics": num,
                        "kind": name, "lam_target": lam, "bits": form.bits, "lam_one": form.lam_one,
                        "certified": g["certified"], "unrestricted": g["unrestricted"], "domain": g["domain"],
                        "energy": g["energy"], "complete": g["complete"], "next_gap": g["next_gap"],
                        "n_minimizers": g["n_minimizers"], "minimizers": g["minimizers"], "near_ties": g["near_ties"],
                        "solves": g["solves"],
                        # first minimizer, as reported before tie enumeration
                        "feasible": first["feasible"], "z": inst.z(d), "mass_gap": first["mass_gap"],
                        "band_excess": max(0.0, inst.z(d) - inst.upper, inst.lower - inst.z(d)),
                        # over all tied minimizers
                        "any_feasible": g["any_feasible"], "all_feasible": g["all_feasible"],
                        "any_success": g["any_success"], "all_success": g["all_success"],
                        "ground_class": {str(th): model_ground_class(g, th) for th in THRESHOLDS},
                        "seconds": secs}
            out["instances"][f"{size}b-{level}"] = rec
            print(f"{size}b {level}: weight needed {rec['weight_needed']}", flush=True)
    # Full-model check (follow-up review): the MIQP covers valid one-hot designs; ground-state
    # claims need every invalid state above E* + NEAR_TIE_WINDOW. Record every exception.
    recs = [(n, k, m) for n, r in out["instances"].items() for k, m in r["models"].items()]
    out["uncertified"] = [f"{n} {k}" for n, k, m in recs if not m["certified"]]
    recs_c = [(n, k, m) for n, k, m in recs if m["certified"]]
    exc = [f"{n} {k}" for n, k, m in recs if not (m["unrestricted"] and m["domain"]["method"] == "penalty bound")]
    out["unrestricted_check"] = {
        "condition": "lam_one - E* > NEAR_TIE_WINDOW (1e-7): every invalid one-hot state costs at least lam_one",
        "models": len(recs), "proved_by_penalty_bound": len(recs) - len(exc), "exceptions": exc,
        "min_margin": min(m["lam_one"] - m["energy"] for _, _, m in recs_c),
        "min_ratio_lam_one_over_energy": min(m["lam_one"] / m["energy"] for _, _, m in recs_c),
    }
    print("unrestricted check:", {k: v for k, v in out["unrestricted_check"].items() if k != "condition"})
    out["unrestricted_check"]["min_margin_new_weights"] = min(
        (m["lam_one"] - m["energy"] for _, _, m in recs_c if m["lam_target"] in todo), default=None)
    OUT.write_text(json.dumps(out, indent=1, default=float) + "\n")
    print("wrote", OUT)


def plot(data: dict) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap

    ink, ink2 = "#191919", "#666666"
    ramp = LinearSegmentedColormap.from_list("blue", ["#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "text.color": ink, "axes.labelcolor": ink2,
                         "xtick.color": ink2, "ytick.color": ink2})
    grid = data["lam_grid"]
    names = list(data["instances"])
    panels = [("Q1", "Q1"), ("Q3 f=0.5", "Q3, centre at band midpoint"), ("Q3 f=0.75", "Q3, centre at 0.75 of band"),
              ("Q4", "Q4 (Q2 at half weight is identical)")]
    vmax = 25.0
    fig, axes = plt.subplots(1, 4, figsize=(13.5, 4.6), dpi=160, sharey=True)
    for ax, (kind, title) in zip(axes, panels):
        for r, name in enumerate(names):
            rec = data["instances"][name]
            for c, lam in enumerate(grid):
                m = rec["models"][f"{kind},lam={lam:g}"]
                gap = 100 * m["mass_gap"]
                if m["feasible"]:
                    col = ramp(min(gap, vmax) / vmax)
                    ax.add_patch(plt.Rectangle((c, r), 1, 1, color=col, ec="white", lw=1.0))
                    txt = "opt" if abs(gap) < 1e-6 else f"{gap:.0f}" if gap >= 1 else f"{gap:.1f}"
                    lum = 0.299 * col[0] + 0.587 * col[1] + 0.114 * col[2]
                    ax.text(c + 0.5, r + 0.5, txt, ha="center", va="center", fontsize=6.2, color="white" if lum < 0.55 else ink)
                else:
                    ax.add_patch(plt.Rectangle((c, r), 1, 1, color="#efefef", ec="white", lw=1.0))
                    ax.text(c + 0.5, r + 0.5, "×", ha="center", va="center", fontsize=8, color=ink2)
            wn = rec["weight_needed"]
            if kind == "Q4":  # where continuous-slack analysis says the minimum becomes feasible
                import numpy as np
                x = float(np.interp(np.log10(wn), np.log10(grid), np.arange(len(grid)))) + 0.5 if wn <= grid[-1] else len(grid)
                ax.plot([x, x], [r + 0.08, r + 0.92], color="#f47230", lw=1.6, solid_capstyle="butt")
        ax.set_xlim(0, len(grid)); ax.set_ylim(len(names), 0)
        ax.set_xticks([i + 0.5 for i in range(len(grid))], [f"{g:g}" if g < 1e4 else {1e4: "1e4", 3.16e4: "3.16e4", 1e5: "1e5", 3.16e5: "3.16e5", 1e6: "1e6"}.get(g, f"{g:.3g}") for g in grid], rotation=60)
        ax.set_title(title, loc="left", fontsize=8.5)
        for s_ in ax.spines.values():
            s_.set_visible(False)
        ax.tick_params(length=0)
        ax.set_xlabel("target weight λ")
    axes[0].set_yticks([i + 0.5 for i in range(len(names))], [n.replace("b-", " bars, ") for n in names])
    q13 = [m for r in data["instances"].values() for k, m in r["models"].items()
           if k.split(",")[0] in ("Q1", "Q3 f=0.5", "Q3 f=0.75") and m.get("certified")]
    within = sum(1 for m in q13 if m["feasible"] and m["mass_gap"] <= 0.01 + 1e-12)
    fig.suptitle("Exact ground states on the pilots: Q4 and Q2 reach the optimum once λ passes the instance's weight needed (orange tick); "
                 f"Q1 and Q3 minima are within 1% in {within} of {len(q13)} cells", x=0.01, ha="left", fontsize=9.5)
    unc = data.get("uncertified") or []
    fig.text(0.01, 0.005, "Cell: mass gap of the certified encoded minimum to the engineering optimum, % (blue, darker = heavier; 'opt' = the optimum). "
             "× = minimum is infeasible (outside the stiffness band).\nTies enumerated: every certified minimum is unique. Slack bits from the precision rule at g = 0.001; λ_one = 1.5 U_ref."
             + (f" Not certified (1e-9 agreement check, floating-point resolution): {'; '.join(unc)}." if unc else ""),
             fontsize=7, color=ink2)
    fig.tight_layout(rect=(0, 0.05, 1, 0.95))
    fig.savefig(FIG, facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    if "--plots-only" in sys.argv:
        plot(json.loads(OUT.read_text()))
    else:
        main(merge="--merge" in sys.argv)
        plot(json.loads(OUT.read_text()))
