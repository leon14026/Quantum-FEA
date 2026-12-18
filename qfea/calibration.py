"""Calibration grid, formulation construction and configuration selection (Decisions 1, 6, 7).

Grid (Decision 7): every formulation gets the same number of configurations.
  Q1, Q2, Q4: lam_target x kappa (Q2 runs at half the listed weight: the matched convention)
  Q3c:        lam_target x centre fraction f, kappa fixed at the first kappa value
With 11 weights and 2 kappas (or 2 centres) that is 22 configurations each.

Formulations (Decision 1): slack bits for Q2 and Q4 by the precision rule at g; the rule's bits
are capped at max_bits and the cap is flagged; lam_one = kappa * U_ref.

Selection (Decision 6): one configuration per formulation x solver, the highest mean success
rate at the primary threshold over the 12 pilot instances with equal instance weight (each
instance's rate is the share of its seeds that succeed). Means are compared exactly
(fractions), and ties go to the smaller lam_target, then the smaller kappa (or f).
Diagnostics, which never override the selection: the mean rank of each configuration across
lattice sizes, and the configuration each size would have chosen on its own.
"""

from __future__ import annotations

import dataclasses
from collections import defaultdict
from fractions import Fraction

from .problem import Instance
from .qubo import Formulation, lam_one_by_rule

KINDS = ("Q1", "Q2", "Q3c", "Q4")


def slack_bits(inst: Instance, lam: float, kind: str, g: float, max_bits: int = 16) -> tuple[int, bool]:
    """Smallest B with lam*Delta^2/4 (Q4) or lam*Delta^2/2 (Q2) <= 0.1 g, Delta = (u-l)/(2^B-1).
    Returns (bits, capped)."""
    factor = 4.0 if kind == "Q4" else 2.0
    width = inst.upper - inst.lower
    for b in range(1, max_bits + 1):
        d = width / (2**b - 1)
        if lam * d * d / factor <= 0.1 * g:
            return b, False
    return max_bits, True


def configurations(cal: dict, kind: str) -> list[dict]:
    """The calibration configurations of one formulation, in tie-break order."""
    lams = [float(x) for x in cal["lam_target_grid"]]
    if kind == "Q3c":
        kappa = float(cal["kappa_grid"][0])
        return [{"lam_target": lam, "kappa": kappa, "centre_fraction": float(f)}
                for lam in lams for f in cal["q3_centre_fractions"]]
    return [{"lam_target": lam, "kappa": float(k)} for lam in lams for k in cal["kappa_grid"]]


def config_id(kind: str, conf: dict) -> str:
    extra = f",f={conf['centre_fraction']:g}" if "centre_fraction" in conf else f",kappa={conf['kappa']:g}"
    return f"{kind},lam={conf['lam_target']:g}{extra}"


def check_equal_budgets(cal: dict) -> int:
    counts = {k: len(configurations(cal, k)) for k in KINDS}
    if len(set(counts.values())) != 1:
        raise ValueError(f"unequal calibration budgets: {counts}")
    return next(iter(counts.values()))


def build_formulation(inst: Instance, kind: str, conf: dict, g: float, max_bits: int = 16) -> tuple[Formulation, dict]:
    """The formulation for one configuration, with lam_one by rule and bits by the precision rule."""
    lam = float(conf["lam_target"])
    info = {"capped_bits": False}
    if kind == "Q1":
        base = Formulation("Q1", 1.0, lam)
    elif kind == "Q3c":
        f = float(conf["centre_fraction"])
        base = Formulation("Q3", 1.0, lam, centre=inst.lower + f * (inst.upper - inst.lower), label=f"Q3c(f={f:g})")
    elif kind == "Q4":
        b, capped = slack_bits(inst, lam, "Q4", g, max_bits)
        base = Formulation("Q4", 1.0, lam, bits=b)
        info["capped_bits"] = capped
    elif kind == "Q2":
        b, capped = slack_bits(inst, lam / 2, "Q2", g, max_bits)
        base = Formulation("Q2", 1.0, lam / 2, bits=b)  # matched: half the Q4-equivalent weight
        info["capped_bits"] = capped
    else:
        raise ValueError(f"unknown formulation {kind}")
    form = dataclasses.replace(base, lam_one=lam_one_by_rule(inst, base, float(conf["kappa"])))
    return form, info


# ---------------------------------------------------------------------- selection
def _instance_rates(rows) -> dict:
    """rows: dicts with kind, solver, config (id), instance, seed, success. Returns
    {(kind, solver, config): {instance: Fraction}} after checking every cell is complete."""
    cells = defaultdict(lambda: defaultdict(list))
    for r in rows:
        cells[(r["kind"], r["solver"], r["config"])][r["instance"]].append(bool(r["success"]))
    return {k: {i: Fraction(sum(v), len(v)) for i, v in inst.items()} for k, inst in cells.items()}


def select(rows, cal: dict, instances: list[str], seeds: int, sizes: dict | None = None) -> dict:
    """Pick one configuration per formulation x solver. rows as in _instance_rates; instances:
    the 12 pilot instance ids; seeds: seeds per configuration and instance (checked).
    sizes: instance -> lattice size, for the diagnostics."""
    rates = _instance_rates(rows)
    counts = defaultdict(int)
    for r in rows:
        counts[(r["kind"], r["solver"], r["config"], r["instance"])] += 1
    chosen, diagnostics = {}, {}
    for kind in KINDS:
        confs = configurations(cal, kind)
        order = {config_id(kind, c): n for n, c in enumerate(confs)}  # tie-break order
        for solver in sorted({k[1] for k in rates if k[0] == kind}):
            table = {}
            for cid in order:
                per = rates.get((kind, solver, cid))
                if per is None or set(per) != set(instances):
                    raise ValueError(f"incomplete calibration cell {kind} {solver} {cid}")
                for i in instances:
                    cnt = counts[(kind, solver, cid, i)]
                    if cnt != seeds:
                        raise ValueError(f"{kind} {solver} {cid} {i}: {cnt} runs, expected {seeds}")
                table[cid] = sum(per.values(), Fraction(0)) / len(instances)  # equal instance weight
            best = max(table.values())
            winner = min((c for c, v in table.items() if v == best), key=lambda c: order[c])
            params = next(c for c in confs if config_id(kind, c) == winner)
            chosen[(kind, solver)] = {"config": winner, "parameters": dict(params), "mean_success": float(best),
                                      "mean_success_fraction": str(best), "table": {c: float(v) for c, v in table.items()}}
            if sizes:
                diagnostics[(kind, solver)] = _diagnostics(rates, kind, solver, order, instances, sizes)
    return {"selected": {f"{k},{s}": v for (k, s), v in chosen.items()},
            "diagnostics": {f"{k},{s}": v for (k, s), v in diagnostics.items()},
            "criterion": "highest mean primary-threshold success over the pilot instances, equal instance weight; ties to smaller lam_target, then smaller kappa or f"}


def _diagnostics(rates, kind, solver, order, instances, sizes) -> dict:
    by_size = defaultdict(list)
    for i in instances:
        by_size[sizes[i]].append(i)
    per_size_best, ranks = {}, defaultdict(list)
    for size, insts in sorted(by_size.items()):
        vals = {c: sum((rates[(kind, solver, c)][i] for i in insts), Fraction(0)) / len(insts) for c in order}
        top = max(vals.values())
        per_size_best[str(size)] = min((c for c, v in vals.items() if v == top), key=lambda c: order[c])
        # average ranks for ties (1 = best)
        sorted_vals = sorted(vals.values(), reverse=True)
        for c, v in vals.items():
            first = sorted_vals.index(v) + 1
            last = len(sorted_vals) - sorted_vals[::-1].index(v)
            ranks[c].append((first + last) / 2)
    mean_rank = {c: sum(r) / len(r) for c, r in ranks.items()}
    best_rank = min(mean_rank.values())
    return {"per_size_selection": per_size_best,
            "mean_rank_across_sizes": mean_rank,
            "best_by_mean_rank": min((c for c, v in mean_rank.items() if v == best_rank), key=lambda c: order[c]),
            "note": "diagnostic only; never overrides the global selection"}


# ---------------------------------------------------------------------- frozen record
BEST_RULE = ("showcase formulation: the formulation with the highest mean of its SA and SQA selected "
             "calibration success (equal weight to the two annealers, exact fractions); ties to the order Q1, Q2, Q3c, Q4")


def best_formulation(selected: dict) -> str:
    """selected: select()['selected']. Needs both annealers for every formulation."""
    score = {}
    for kind in KINDS:
        vals = [Fraction(selected[f"{kind},{a}"]["mean_success_fraction"]) for a in ("SA", "SQA")]
        score[kind] = sum(vals, Fraction(0)) / 2
    top = max(score.values())
    return next(k for k in KINDS if score[k] == top)


def build_record(selection: dict, config_sha: str, inputs: dict, runtime_matching: dict | None = None) -> dict:
    """The calibration record frozen before evaluation. 'selected' maps 'kind,annealer' to the
    configuration parameters the job handlers use; everything else is provenance."""
    rec = {"schema": 1, "config_sha256": config_sha,
           "selected": {k: v["parameters"] for k, v in sorted(selection["selected"].items())},
           "best_formulation": best_formulation(selection["selected"]), "best_formulation_rule": BEST_RULE,
           "selection": selection, "inputs": inputs,
           "stage": "final" if runtime_matching else "calibration"}
    if runtime_matching:
        rec["runtime_matching"] = runtime_matching
    return rec
