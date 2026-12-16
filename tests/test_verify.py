import pytest

from qfea.problem import load_instance
from qfea.qubo import Formulation, build_bqm, decode, midpoint_centre
from qfea import verify

TRI = "cases/triangle.json"
PILOT = "cases/pilot7.json"

# Triangle catalogue indices: 0, 1, 2 -> areas 1, 2, 4.
CLOSEST = {(2, 0, 2), (2, 2, 0)}  # areas (4,1,4), (4,4,1)
LIGHTEST = {(1, 1, 1)}  # areas (2,2,2)

TRIANGLE_CASES = [
    (Formulation("Q1", 10, 1000), CLOSEST),
    (Formulation("Q3", 10, 1000, centre=1.0, label="Q3a"), CLOSEST),
    (Formulation("Q2", 10, 25, bits=4), LIGHTEST),  # half of Q4's target weight
    (Formulation("Q4", 10, 50, bits=4), LIGHTEST),
]


@pytest.mark.parametrize("form,expected", TRIANGLE_CASES, ids=lambda x: getattr(x, "name", ""))
def test_triangle_exact_minima_agree(form, expected):
    inst = load_instance(TRI)
    bqm = build_bqm(inst, form)
    brute = verify.brute_force(bqm)
    cert = verify.certified_valid_minimum(inst, form)
    gur = verify.gurobi_minimum(bqm)
    cbc = verify.cbc_linearized_minimum(bqm)

    assert cert["certified"]
    for other in (brute["energy"], gur["energy"], cbc["energy"]):
        assert other == pytest.approx(cert["objective"], abs=1e-9)
    decoded = {decode(inst, form, s)["design"] for s in brute["samples"]}
    assert decoded == expected == set(cert["designs"])  # ties preserved


def test_q2_at_half_weight_matches_q4_on_triangle():
    inst = load_instance(TRI)
    q2 = verify.certified_valid_minimum(inst, Formulation("Q2", 10, 25, bits=4))
    q4 = verify.certified_valid_minimum(inst, Formulation("Q4", 10, 50, bits=4))
    assert q2["objective"] == pytest.approx(q4["objective"], abs=1e-12)


def test_certificate_fails_when_one_hot_weight_is_too_small():
    inst = load_instance(TRI)
    form = Formulation("Q1", 0.01, 1000)
    cert = verify.certified_valid_minimum(inst, form)
    assert not cert["certified"]
    # Unrestricted search can only match or beat the valid-only minimum.
    assert verify.brute_force(build_bqm(inst, form))["energy"] <= cert["objective"] + 1e-12


@pytest.mark.parametrize(
    "form",
    [
        Formulation("Q1", 10, 100),
        Formulation("Q2", 10, 25, bits=5),
        Formulation("Q3", 10, 100, centre=1.0101010101, label="Q3b"),
        Formulation("Q4", 10, 50, bits=5),
    ],
    ids=lambda f: f.name,
)
def test_pilot_certified_minimum_matches_gurobi(form):
    inst = load_instance(PILOT)
    bqm = build_bqm(inst, form)
    cert = verify.certified_valid_minimum(inst, form)
    gur = verify.gurobi_minimum(bqm)
    assert cert["certified"] and gur["certified"]
    assert gur["energy"] == pytest.approx(cert["objective"], abs=1e-9)
    assert decode(inst, form, gur["sample"])["design"] in cert["designs"]


def test_pilot_cbc_linearization_matches_gurobi():
    inst = load_instance(PILOT)
    form = Formulation("Q1", 10, 100)
    bqm = build_bqm(inst, form)
    assert verify.cbc_linearized_minimum(bqm)["energy"] == pytest.approx(
        verify.gurobi_minimum(bqm)["energy"], abs=1e-9
    )


# ---------------------------------------------------------------------- convex MIQP encoded minima
@pytest.mark.parametrize("level", ["easy", "medium", "hard"])
@pytest.mark.parametrize("kind", ["Q1", "Q2", "Q3", "Q4"])
def test_encoded_minimum_miqp_matches_enumeration(kind, level):
    """The convex MIQP over valid assignments (integer slack) equals exhaustive enumeration with
    analytically minimized slack, on every target of the enumerable 9-bar pilot."""
    from qfea import timing as TM
    from qfea.verify import certified_valid_minimum, encoded_minimum_miqp

    inst = TM.load_pilot(9, level)
    for lam, bits in ((1000.0, 8), (50.0, 3)):
        form = TM.formulation(kind, inst, lam, bits)
        r = encoded_minimum_miqp(inst, form)
        c = certified_valid_minimum(inst, form)
        assert r["certified"]
        assert r["objective"] == pytest.approx(c["objective"], abs=1e-9)
        assert tuple(r["design"]) in set(c["designs"])  # one of the (possibly tied) minimizers
        assert r["unrestricted"] == (form.lam_one > r["objective"])


def test_encoded_minimum_miqp_matches_unrestricted_bqp_on_triangle():
    """Where the unrestricted binary QP certifies, it agrees with the MIQP (lam_one large enough)."""
    from qfea.verify import encoded_minimum_miqp

    inst = load_instance("cases/triangle.json")
    for form in (Formulation("Q4", 100.0, 50.0, bits=4), Formulation("Q2", 100.0, 25.0, bits=4), Formulation("Q1", 100.0, 1000.0)):
        r = encoded_minimum_miqp(inst, form)
        g = verify.gurobi_minimum(build_bqm(inst, form))
        assert r["certified"] and g["certified"] and r["unrestricted"]
        assert r["objective"] == pytest.approx(g["energy"], abs=1e-9)
