import pytest

from qfea.problem import load_instance
from qfea.qubo import Formulation, build_bqm, decode
from qfea.solvers import SAMPLERS


@pytest.mark.parametrize("name", sorted(SAMPLERS))
def test_samplers_find_triangle_optimum(name):
    """Smoke test: both samplers accept the mixed tuple labels and find the known optimum."""
    inst = load_instance("cases/triangle.json")
    form = Formulation("Q4", 10, 50, bits=4)
    bqm = build_bqm(inst, form)
    result = SAMPLERS[name](bqm, num_reads=100, num_sweeps=1000, seed=1)
    assert len(result["reads"]) == 100
    best = min(result["reads"], key=lambda r: r["energy"])
    assert best["energy"] == pytest.approx(bqm.energy(best["sample"]), abs=1e-9)
    assert decode(inst, form, best["sample"])["design"] == (1, 1, 1)


def test_sqa_is_single_threaded_by_default_and_thread_count_does_not_change_samples():
    """OpenJij would otherwise use every core; with a fixed seed its samples are identical."""
    import inspect

    import openjij as oj

    from qfea.solvers import SQA_DEFAULT_TROTTER, _relabelled, simulated_quantum_annealing

    sig = inspect.signature(simulated_quantum_annealing)
    assert sig.parameters["num_threads"].default == 1
    assert sig.parameters["trotter"].default == SQA_DEFAULT_TROTTER == 8
    inst = load_instance("cases/triangle.json")
    bqm, _ = _relabelled(build_bqm(inst, Formulation("Q4", 2.0, 50.0, bits=4)))
    runs = [oj.SQASampler().sample(bqm, num_reads=6, num_sweeps=200, seed=11, trotter=8, num_threads=t) for t in (1, 2)]
    assert runs[0].record.energy.tolist() == runs[1].record.energy.tolist()
