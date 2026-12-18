"""Selection strategies A, B and C (Decision 5) on constructed reads (triangle)."""

import dataclasses

import pytest

from qfea.exact import milp_lightest
from qfea.problem import load_instance
from qfea.qubo import Formulation, build_bqm, lam_one_by_rule, xvar
from qfea.selection import pack_reads, score_selection, select_reads, unpack_reads
from qfea.verify import encoded_minimizers

OPT = (1, 1, 1)


@pytest.fixture(scope="module")
def tri():
    inst = load_instance("cases/triangle.json")
    base = Formulation("Q1", 1.0, 10.0)
    form = dataclasses.replace(base, lam_one=lam_one_by_rule(inst, base, 1.5))
    m_opt = inst.mass(milp_lightest(inst, "gurobi")["design"])
    return inst, form, build_bqm(inst, form), m_opt


def S(inst, design=None, counts=None):
    """A read: a valid design, or per-bar sets of chosen sizes (invalid when not one each)."""
    s = {xvar(i, k): 0 for i, adm in enumerate(inst.admissible) for k in adm}
    if design is not None:
        for i, k in enumerate(design):
            s[xvar(i, k)] = 1
    for i, ks in (counts or {}).items():
        for k in ks:
            s[xvar(i, k)] = 1
    return s


def test_three_strategies_pick_different_reads(tri):
    inst, form, bqm, m_opt = tri
    reads = [S(inst, (2, 2, 2)), S(inst, OPT), S(inst, (0, 1, 1)), S(inst, counts={0: [], 1: [1], 2: [1]})]
    sel = select_reads(inst, form, bqm, reads)
    e = [bqm.energy(r) for r in reads]
    a, b, c = sel["selections"]["A"], sel["selections"]["B"], sel["selections"]["C"]
    assert a["energy"] == pytest.approx(min(e))
    assert b["feasible"] and c["feasible"]
    assert c["design"] == list(OPT)  # the lightest feasible design
    assert b["energy"] <= min(r["energy"] for r in [b, c])


def test_infeasible_or_invalid_reads_never_succeed(tri):
    inst, form, bqm, m_opt = tri
    light_infeasible = (0, 1, 1)  # lighter than the optimum but outside the band
    assert not inst.feasible(light_infeasible) and inst.mass(light_infeasible) < m_opt
    invalid = S(inst, counts={0: [], 1: [], 2: []})  # all zeros: lowest mass of all, not one-hot
    sel = select_reads(inst, form, bqm, [S(inst, light_infeasible), invalid])
    sc = score_selection(sel, m_opt)
    assert sel["selections"]["B"] is None and sel["selections"]["C"] is None
    for s in "ABC":
        assert not any(sc["strategies"][s]["success"].values())
        assert not sc["strategies"][s]["exact_optimum"]
    assert sc["strategies"]["A"]["exists"] and not sc["strategies"]["A"]["feasible"]


def test_ties_are_broken_deterministically(tri):
    inst, form, bqm, m_opt = tri
    # mirror designs have identical mass and energy: the smaller design wins, then the read index
    r1, r2 = S(inst, (0, 2, 1)), S(inst, (0, 1, 2))
    assert bqm.energy(r1) == pytest.approx(bqm.energy(r2))
    for order in ([r1, r2], [r2, r1]):
        sel = select_reads(inst, form, bqm, order)
        for s in "ABC":
            assert sel["selections"][s]["design"] == [0, 1, 2]
    same = select_reads(inst, form, bqm, [r2, r2])
    assert same["selections"]["C"]["read"] == 0


def test_ground_state_status_follows_the_certificate(tri):
    inst, form, bqm, m_opt = tri
    g = encoded_minimizers(inst, form, m_opt=m_opt)
    gmin = tuple(g["minimizers"][0]["design"])
    sel = select_reads(inst, form, bqm, [S(inst, gmin), S(inst, (2, 2, 2))])
    full = score_selection(sel, m_opt, g)
    assert full["strategies"]["A"]["state"] == "ground"
    assert full["lowest_energy_gap"] == pytest.approx(0.0, abs=1e-9)
    valid_only = score_selection(sel, m_opt, {**g, "unrestricted": False})
    assert valid_only["strategies"]["A"]["state"] == "unresolved" and valid_only["strategies"]["A"]["energy_gap"] is None
    assert valid_only["strategies"]["C"]["success"] == full["strategies"]["C"]["success"]  # success unaffected
    none = score_selection(sel, m_opt, None)
    assert none["strategies"]["A"]["state"] == "not certified"
    sel2 = select_reads(inst, form, bqm, [S(inst, (2, 2, 2))])
    assert score_selection(sel2, m_opt, g)["strategies"]["A"]["state"] == "excited"


def test_stiffness_error_is_signed_relative_stiffness(tri):
    inst, form, bqm, _ = tri
    sel = select_reads(inst, form, bqm, [S(inst, OPT)])
    c = sel["selections"]["C"]
    assert c["stiffness_error"] == pytest.approx(1.0 / inst.z(OPT) - 1.0)
    assert c["band_violation"] == 0.0


def test_reads_pack_and_unpack(tri):
    inst, form, bqm, _ = tri
    reads = [S(inst, OPT), S(inst, (2, 2, 2)), S(inst, counts={0: [0, 1]})]
    packed = pack_reads(reads, None, bqm)
    back = unpack_reads(packed, bqm)
    assert back == [{v: r[v] for v in back[0]} for r in reads]
    assert packed["energies"] == [pytest.approx(bqm.energy(r)) for r in reads]


# ---------------------------------------------------------------------- certificate contradictions
def _sel(energies, valid=(True, True, True), feasible=(True, True, True), lowest=None):
    """A constructed selection: picks A, B, C with the given energies (synthetic, no model)."""
    picks = {}
    for k, (s, e) in enumerate(zip("ABC", energies)):
        picks[s] = {"read": k, "valid": valid[k], "feasible": feasible[k], "design": [k], "mass": 1.0 + 0.001 * k,
                    "energy": e, "stiffness_error": 0.0, "band_violation": 0.0}
    return {"selections": picks, "valid_rate": 1.0, "feasible_rate": 1.0,
            "lowest_observed_energy": min(energies) if lowest is None else lowest}


FULL = {"certified": True, "unrestricted": True, "energy": 1.0}
VALID_ONLY = {"certified": True, "unrestricted": False, "energy": 1.0}


def test_reviewer_repro_energy_below_a_full_certificate_is_a_contradiction():
    # E* = 1, certified for the full model, a read at 0.9: previously state 'ground', gap -0.1
    sc = score_selection(_sel([0.9, 1.2, 1.3]), m_opt=1.0, ground=FULL)
    chk = sc["certificate_check"]
    assert chk["status"] == "contradiction" and chk["domain"] == "full binary model"
    assert {c["what"] for c in chk["contradictions"]} == {"lowest observed energy", "strategy A pick"}
    for s in "ABC":  # every energy diagnostic of the run is unresolved, not just the offending pick
        assert sc["strategies"][s]["state"] == "unresolved: certificate contradiction"
        assert sc["strategies"][s]["energy_gap"] is None
    assert sc["lowest_energy_gap"] is None
    # engineering scores do not depend on energies and are kept
    assert sc["strategies"]["A"]["success"] == {"0.005": True, "0.01": True, "0.02": True}
    assert sc["strategies"]["C"]["mass_gap"] == pytest.approx(0.002) and sc["strategies"]["A"]["exact_optimum"]


def test_both_sides_of_the_tie_tolerance():
    from qfea.verify import TIE_TOL

    inside = score_selection(_sel([1.0 - 0.5 * TIE_TOL, 1.1, 1.2]), m_opt=1.0, ground=FULL)
    assert inside["certificate_check"]["status"] == "consistent"
    assert inside["strategies"]["A"]["state"] == "ground"  # within tolerance counts as E*
    assert inside["strategies"]["B"]["state"] == "excited"
    assert inside["lowest_energy_gap"] == pytest.approx(-0.5 * TIE_TOL, abs=1e-15)
    at = score_selection(_sel([1.0 - TIE_TOL, 1.1, 1.2]), m_opt=1.0, ground=FULL)
    assert at["certificate_check"]["status"] == "consistent"  # exactly at the boundary: allowed
    outside = score_selection(_sel([1.0 - 2 * TIE_TOL, 1.1, 1.2]), m_opt=1.0, ground=FULL)
    assert outside["certificate_check"]["status"] == "contradiction"
    assert outside["strategies"]["A"]["state"] == "unresolved: certificate contradiction"
    # a selected pick below E* is caught even when the reported lowest energy is not
    sneaky = score_selection(_sel([1.1, 1.1, 0.9], lowest=1.1), m_opt=1.0, ground=FULL)
    assert [c["what"] for c in sneaky["certificate_check"]["contradictions"]] == ["strategy C pick"]


def test_valid_designs_only_certificate_allows_invalid_reads_below_it():
    # an invalid read below the valid-design minimum is what such a certificate permits
    ok = score_selection(_sel([0.8, 1.1, 1.2], valid=(False, True, True), feasible=(False, True, True)), m_opt=1.0,
                         ground=VALID_ONLY)
    assert ok["certificate_check"]["status"] == "consistent" and ok["sampled_below_valid_minimum"]
    assert ok["strategies"]["B"]["state"] == "unresolved" and ok["strategies"]["B"]["energy_gap_to_valid_minimum"] == pytest.approx(0.1)
    # a VALID pick below it contradicts the certificate
    bad = score_selection(_sel([0.8, 0.8, 1.2]), m_opt=1.0, ground=VALID_ONLY)
    assert bad["certificate_check"]["status"] == "contradiction"
    assert {c["what"] for c in bad["certificate_check"]["contradictions"]} == {"strategy A pick", "strategy B pick"}
    assert bad["strategies"]["C"]["success"]["0.01"]  # engineering scores kept
    none = score_selection(_sel([0.5, 0.6, 0.7]), m_opt=1.0, ground=None)
    assert none["certificate_check"]["status"] == "not certified" and none["strategies"]["A"]["state"] == "not certified"
