"""The lam_one rule (lam_one = kappa * U_ref) keeps every invalid assignment above the valid minimum."""

import dataclasses

import numpy as np

from qfea.problem import load_instance
from qfea.qubo import Formulation, build_bqm, heaviest_design, lam_one_by_rule, u_ref
from qfea.verify import brute_force


def test_heaviest_design_is_heaviest():
    inst = load_instance("cases/triangle.json")
    d = heaviest_design(inst)
    assert np.isclose(inst.mass(d), inst.heaviest_mass())


def test_rule_makes_the_unrestricted_minimum_valid():
    inst = load_instance("cases/triangle.json")
    for kind, extra in (("Q1", {}), ("Q4", {"bits": 3}), ("Q2", {"bits": 3})):
        base = Formulation(kind, 1.0, 50.0, **extra)
        form = dataclasses.replace(base, lam_one=lam_one_by_rule(inst, base, 1.5))
        assert form.lam_one > u_ref(inst, base)
        res = brute_force(build_bqm(inst, form))
        assert res["samples"]
        for sample in res["samples"]:  # every tied minimum
            groups = {}
            for v, val in sample.items():
                if isinstance(v, tuple) and v[0] == "x":
                    groups[v[1]] = groups.get(v[1], 0) + val
            assert groups and all(c == 1 for c in groups.values()), (kind, groups)
