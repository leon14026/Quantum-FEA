"""Pilot study of the proposed thresholds: mass resolution g and the near-optimal success threshold.

Pilot geometries only (cases/pilot), easy/medium/hard targets. The evidence is solver-independent:
it uses the engineering problem, exact references and the encodings' arithmetic, never sampler
results, so the thresholds cannot be tuned towards any solver or formulation.

For each pilot instance it records
  - mass scales: m_ref (heaviest admissible design), m_opt (certified lightest feasible design),
    the smallest single-bar size-step mass change, and the gap from the optimum to the next
    lightest feasible design, all relative to m_ref and to m_opt;
  - success-set sizes: how many feasible designs are within 0.5%, 1%, 2% and 5% of m_opt,
    counted exactly (enumeration on the 9-bar pilot, Gurobi solution pools elsewhere, every pool
    member re-validated exactly), and the chance that one uniformly random valid design succeeds;
  - near-ties at resolution g: feasible designs within g * m_ref of the optimum;
  - slack precision: bits needed for Q2 and Q4 by the protocol rule at several g and weights,
    the verified worst weighted residual on enumerable cases, and the resulting logical sizes
    and coefficient dynamic ranges.
Writes results/phase0/threshold_study.json.

Usage: python scripts/threshold_study.py
"""

from __future__ import annotations

import json
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from qfea import timing as TM
from qfea.exact import milp_lightest
from qfea.qubo import Formulation, build_bqm, min_residual, slack_step

LEVELS = ("easy", "medium", "hard")
GAPS = (0.005, 0.01, 0.02, 0.05)  # relative mass gap thresholds studied (0.5%, 1%, 2%, plus 5% for context)
G_VALUES = (0.0005, 0.001, 0.002, 0.005)  # normalized mass resolution values studied
WEIGHTS = (10.0, 100.0, 1e3, 1e4, 1e5)  # representative Q4 target weights (Q2 matched at half)
POOL_CAP = 20_000
POOL_TIME = 30.0


def required_bits(g: float, lam: float, width: float, kind: str, max_bits: int = 30) -> int | None:
    """Protocol rule: smallest B with lam * Delta^2 / 4 (Q4) or lam * Delta^2 / 2 (Q2) <= 0.1 g,
    Delta = width / (2^B - 1)."""
    factor = 4.0 if kind == "Q4" else 2.0
    for b in range(1, max_bits + 1):
        d = width / (2**b - 1)
        if lam * d * d / factor <= 0.1 * g:
            return b
    return None


def mass_steps(inst) -> np.ndarray:
    """Mass change of every single-bar move to the next larger admissible size."""
    steps = []
    for i, adm in enumerate(inst.admissible):
        ks = sorted(int(k) for k in adm)
        for a, b in zip(ks, ks[1:]):
            steps.append(inst.mcoef[i, b] - inst.mcoef[i, a])
    return np.array(steps)


def count_within(inst, m_opt: float, limit_mass: float, cap: int = POOL_CAP, time_limit: float = POOL_TIME) -> dict:
    """Exact count of feasible designs with mass <= limit_mass.

    Enumeration when the design space is small; otherwise a Gurobi solution pool over the
    feasible set with the mass cap, every member re-checked with exact arithmetic. A count that
    hits the cap or the time limit is reported as a lower bound."""
    if inst.n_valid_designs() <= 1_000_000:
        rows = np.arange(inst.truss.n_bars)
        grids = np.meshgrid(*inst.admissible, indexing="ij")
        d = np.stack([g.ravel() for g in grids], axis=1)
        z = inst.a[rows, d].sum(axis=1)
        m = inst.mcoef[rows, d].sum(axis=1)
        ok = (z >= inst.lower) & (z <= inst.upper) & (m <= limit_mass)
        return {"count": int(ok.sum()), "exact": True, "method": "enumeration"}
    import gurobipy as gp

    bars = range(inst.truss.n_bars)
    md = gp.Model(env=gp.Env(params={"OutputFlag": 0}))
    md.Params.Threads = 1
    md.Params.FeasibilityTol = 1e-9
    md.Params.IntFeasTol = 1e-9
    md.Params.PoolSearchMode = 2
    md.Params.PoolSolutions = cap
    md.Params.TimeLimit = time_limit
    # Slightly loosened model so the pool is a superset; exact filtering follows.
    eps = 1e-7
    x = {(i, k): md.addVar(vtype=gp.GRB.BINARY) for i in bars for k in inst.admissible[i]}
    for i in bars:
        md.addConstr(gp.quicksum(x[i, k] for k in inst.admissible[i]) == 1)
    z = gp.quicksum(float(inst.a[i, k]) * v for (i, k), v in x.items())
    m = gp.quicksum(float(inst.mcoef[i, k]) * v for (i, k), v in x.items())
    md.addConstr(z >= inst.lower - eps)
    md.addConstr(z <= inst.upper + eps)
    md.addConstr(m <= limit_mass * (1 + eps))
    md.setObjective(m)
    t = time.perf_counter()
    md.optimize()
    seconds = time.perf_counter() - t
    seen, count = set(), 0
    for s in range(md.SolCount):
        md.Params.SolutionNumber = s
        des = tuple(max(inst.admissible[i], key=lambda k: x[i, k].Xn) for i in bars)
        if des in seen:
            continue
        seen.add(des)
        if inst.feasible(des) and inst.mass(des) <= limit_mass:
            count += 1
    complete = md.Status == gp.GRB.OPTIMAL and md.SolCount < cap
    return {"count": count, "exact": bool(complete), "method": "gurobi pool", "pool_size": md.SolCount,
            "status": md.Status, "seconds": seconds}


def second_lightest(inst, opt_design) -> float | None:
    """Mass of the lightest feasible design other than the optimum (ties included)."""
    import gurobipy as gp

    bars = range(inst.truss.n_bars)
    md = gp.Model(env=gp.Env(params={"OutputFlag": 0}))
    md.Params.Threads = 1
    md.Params.FeasibilityTol = 1e-9
    md.Params.IntFeasTol = 1e-9
    md.Params.MIPGap = 0
    x = {(i, k): md.addVar(vtype=gp.GRB.BINARY) for i in bars for k in inst.admissible[i]}
    for i in bars:
        md.addConstr(gp.quicksum(x[i, k] for k in inst.admissible[i]) == 1)
    z = gp.quicksum(float(inst.a[i, k]) * v for (i, k), v in x.items())
    md.addConstr(z >= inst.lower)
    md.addConstr(z <= inst.upper)
    md.addConstr(gp.quicksum(x[i, int(k)] for i, k in enumerate(opt_design)) <= len(opt_design) - 1)
    md.setObjective(gp.quicksum(float(inst.mcoef[i, k]) * v for (i, k), v in x.items()))
    for _ in range(20):
        md.optimize()
        if md.SolCount == 0:
            return None
        des = tuple(max(inst.admissible[i], key=lambda k: x[i, k].X) for i in bars)
        if inst.feasible(des):
            return inst.mass(des)
        md.addConstr(gp.quicksum(x[i, int(k)] for i, k in enumerate(des)) <= len(des) - 1)
    return None


def main():
    out = {"note": "Pilot geometries only; solver-independent evidence.", "gaps": GAPS, "g_values": G_VALUES,
           "weights": WEIGHTS, "pool_cap": POOL_CAP, "pool_time_limit": POOL_TIME, "instances": {}}
    for size in TM.PILOTS:
        for level in LEVELS:
            inst = TM.load_pilot(size, level)
            name = f"{size}b-{level}"
            ref = milp_lightest(inst, "gurobi")
            assert ref["certified"], name
            m_opt, design = ref["objective"], tuple(ref["design"])
            m_ref = inst.heaviest_mass()
            steps = mass_steps(inst)
            m2 = second_lightest(inst, design)
            n_valid = inst.n_valid_designs()
            entry = {
                "bars": inst.truss.n_bars,
                "valid_designs": n_valid,
                "log10_valid_designs": math.log10(n_valid),
                "K_target": inst.K_target,
                "m_ref": m_ref,
                "m_opt": m_opt,
                "m_opt_over_m_ref": m_opt / m_ref,
                "min_step_over_m_ref": float(steps.min() / m_ref),
                "median_step_over_m_ref": float(np.median(steps) / m_ref),
                "min_step_over_m_opt": float(steps.min() / m_opt),
                "second_gap_over_m_opt": None if m2 is None else (m2 - m_opt) / m_opt,
                "second_gap_over_m_ref": None if m2 is None else (m2 - m_opt) / m_ref,
                "success": {},
                "near_ties_at_g": {},
            }
            for gap in GAPS:
                c = count_within(inst, m_opt, m_opt * (1 + gap))
                c["chance_per_random_design"] = c["count"] / n_valid
                entry["success"][str(gap)] = c
            for g in G_VALUES:
                c = count_within(inst, m_opt, m_opt + g * m_ref)
                entry["near_ties_at_g"][str(g)] = c
            out["instances"][name] = entry
            s = entry["success"]
            print(f"{name}: m_opt/m_ref {entry['m_opt_over_m_ref']:.3f}, min step/m_ref {entry['min_step_over_m_ref']:.4f}, "
                  f"2nd gap {entry['second_gap_over_m_opt']:.4%} of m_opt | within 0.5/1/2/5%: "
                  + " / ".join(f"{s[str(g)]['count']}{'' if s[str(g)]['exact'] else '+'}" for g in GAPS), flush=True)

    # Slack precision: required bits, verified residuals, sizes and dynamic ranges.
    prec = {"rule": "smallest B with lam*Delta^2/4 (Q4) or lam_Q2*Delta^2/2 (Q2) <= 0.1 g; Q2 matched at lam/2",
            "bits": {}, "models": {}, "verified_residuals": {}}
    any_inst = TM.load_pilot(9, "medium")
    width = any_inst.upper - any_inst.lower
    for g in G_VALUES:
        for lam in WEIGHTS:
            prec["bits"][f"g={g},lam={lam:g}"] = {"Q4": required_bits(g, lam, width, "Q4"),
                                                  "Q2_matched": required_bits(g, lam / 2, width, "Q2"),
                                                  "Q2_same_weight": required_bits(g, lam, width, "Q2")}
    for size in TM.PILOTS:
        inst = TM.load_pilot(size, "medium")
        for lam in WEIGHTS:
            b = required_bits(0.001, lam, width, "Q4")
            for kind, lam_k in (("Q4", lam), ("Q2", lam / 2)):
                bq = b if kind == "Q4" else required_bits(0.001, lam_k, width, "Q2")
                bqm = build_bqm(inst, Formulation(kind, TM.LAM_ONE, lam_k, bits=bq))
                st = TM.bqm_stats(bqm)
                prec["models"][f"{size}b,{kind},lam={lam:g}"] = {"bits": bq, **{k: st[k] for k in (
                    "variables", "couplings", "density", "dynamic_range", "max_abs_coefficient", "min_abs_nonzero_coefficient")}}
    # Verified worst weighted residual over all feasible designs, 9-bar pilot (exact enumeration).
    for level in LEVELS:
        inst = TM.load_pilot(9, level)
        rows = np.arange(inst.truss.n_bars)
        grids = np.meshgrid(*inst.admissible, indexing="ij")
        d = np.stack([g.ravel() for g in grids], axis=1)
        z = inst.a[rows, d].sum(axis=1)
        z = z[(z >= inst.lower) & (z <= inst.upper)]
        for lam in WEIGHTS:
            for kind, lam_k in (("Q4", lam), ("Q2", lam / 2)):
                bq = required_bits(0.001, lam_k, width, kind)
                form = Formulation(kind, TM.LAM_ONE, lam_k, bits=bq)
                worst = float(lam_k * min_residual(inst, form, z).max())
                bound = lam_k * slack_step(inst, bq) ** 2 / (4 if kind == "Q4" else 2)
                prec["verified_residuals"][f"9b-{level},{kind},lam={lam:g}"] = {
                    "bits": bq, "worst_weighted_residual": worst, "bound": bound, "target_0.1g": 1e-4,
                    "within_bound": worst <= bound * (1 + 1e-12)}
    out["precision"] = prec
    path = ROOT / "results" / "phase0" / "threshold_study.json"
    path.write_text(json.dumps(out, indent=1) + "\n")
    print("wrote", path)
    plots(out)


def plots(out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    figs = ROOT / "docs" / "figures"
    figs.mkdir(parents=True, exist_ok=True)
    ink, ink2, grid = "#191919", "#666666", "#e7e7e7"
    shades = {0.005: "#9ec5f4", 0.01: "#257de0", 0.02: "#0b4a99", 0.05: "#9a9a9a"}
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "text.color": ink, "axes.labelcolor": ink2,
                         "xtick.color": ink2, "ytick.color": ink2})
    sizes = list(TM.PILOTS)
    # 1. How many designs each success threshold accepts, by size and level.
    fig, axs = plt.subplots(1, 3, figsize=(10.5, 3.6), dpi=160, sharey=True)
    for ax, level in zip(axs, LEVELS):
        for gap in GAPS:
            ys, lower = [], []
            for size in sizes:
                c = out["instances"][f"{size}b-{level}"]["success"][str(gap)]
                ys.append(c["count"])
                lower.append(not c["exact"])
            ax.plot(range(len(sizes)), ys, marker="o", ms=4, lw=2, color=shades[gap], label=f"{gap:.1%}".replace(".0%", "%"))
            for i, lb in enumerate(lower):
                if lb:
                    ax.annotate("≥", (i, ys[i]), textcoords="offset points", xytext=(-9, 3), color=shades[gap], fontsize=8)
        ax.set_yscale("log"); ax.set_xticks(range(len(sizes)), [f"{s} bars" for s in sizes])
        ax.set_title(f"{level} target", loc="left", fontsize=9.5)
        ax.grid(axis="y", color=grid, lw=0.6); ax.set_axisbelow(True)
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    axs[0].set_ylabel("feasible designs within the gap")
    axs[-1].legend(title="mass gap", frameon=False, fontsize=8, title_fontsize=8, loc="upper left")
    fig.suptitle("The same 1% gap admits 1–5 designs at 9 bars and up to 20,000 or more at 44 bars (≥ marks counts stopped at the pool cap)", x=0.01, ha="left", fontsize=10)
    fig.tight_layout(rect=(0, 0, 1, 0.93)); fig.savefig(figs / "threshold_success_sets.png", facecolor="white"); plt.close(fig)
    # 2. Slack bits required by the precision rule.
    fig, ax = plt.subplots(figsize=(6.4, 3.8), dpi=160)
    gshade = {0.0005: "#0b4a99", 0.001: "#257de0", 0.002: "#9ec5f4", 0.005: "#c9c9c9"}
    for g in G_VALUES:
        ys = [out["precision"]["bits"][f"g={g},lam={lam:g}"]["Q4"] for lam in WEIGHTS]
        ax.plot(WEIGHTS, ys, marker="o", ms=4, lw=2, color=gshade[g], label=f"g = {g:g}")
    ax.set_xscale("log"); ax.set_xlabel("Q4 target weight (Q2 matched at half needs the same bits)")
    ax.set_ylabel("slack bits required")
    ax.grid(color=grid, lw=0.6); ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    ax.legend(frameon=False, fontsize=8)
    ax.set_title("Each tenfold weight increase costs about 1.7 slack bits", loc="left", fontsize=10)
    fig.tight_layout(); fig.savefig(figs / "threshold_slack_bits.png", facecolor="white"); plt.close(fig)


if __name__ == "__main__":
    if "--plots-only" in sys.argv:
        plots(json.loads((ROOT / "results" / "phase0" / "threshold_study.json").read_text()))
    else:
        main()
