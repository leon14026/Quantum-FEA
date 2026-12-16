import json
import subprocess
import sys
from pathlib import Path

import pytest

from qfea.catalogue import circular_areas
from qfea.exact import enumerate_all
from qfea.catalogue import admissible_sizes
from qfea.inputs import EngineeringInputs
from qfea.problem import Instance, load_instance
from qfea.truss import Truss

ROOT = Path(__file__).resolve().parents[1]
INPUTS = ROOT / "inputs" / "engineering_v1.json"


def test_derived_quantities():
    inp = EngineeringInputs.load(INPUTS)
    assert inp.reference_area == pytest.approx(100.0)  # 10 mm x 10 mm
    assert inp.K_target == pytest.approx(344 * 100 / 10)  # 3440 N/mm
    assert inp.design_load == pytest.approx(344 * 0.003 * 100)  # 103.2 N
    assert inp.allowable_strain == pytest.approx(760 / 1.5 / 110000)  # 0.46 %


def test_pilot_case_file_is_reproducible():
    before = (ROOT / "cases" / "pilot7.json").read_text()
    subprocess.run([sys.executable, str(ROOT / "scripts" / "build_cases.py")], check=True, cwd=ROOT, capture_output=True)
    assert (ROOT / "cases" / "pilot7.json").read_text() == before


def test_pilot_reference_target_is_inside_the_screened_range():
    inst = load_instance(ROOT / "cases" / "pilot7.json")
    ref = enumerate_all(inst)
    # Stress plus Johnson/Euler buckling screening. Johnson removes 0.5 mm from bars 2 and 6
    # (Euler alone left 5184 designs, 2069 feasible, with the same lightest design).
    assert ref["n_designs"] == 2304
    assert ref["n_feasible"] == 399
    assert ref["lightest_feasible"] == [(0, 1, 2, 0, 0, 1, 2)]  # 0.4, 0.5, 0.6, 0.4, 0.4, 0.5, 0.6 mm


def test_bone_yield_load_leaves_no_feasible_design():
    """The rejected alternative: designing to bone yield strain (0.85%) screens out every
    design soft enough to match the bone (see FUTURE_WORK.md)."""
    raw = json.loads(INPUTS.read_text())
    raw["design_load"]["apparent_strain"] = 0.0085
    inp = EngineeringInputs(raw)
    case = json.loads((ROOT / "cases" / "pilot7.json").read_text())
    case["truss"]["load"] = [0.0, -inp.design_load]
    truss = Truss.from_dict(case["truss"])
    adm = admissible_sizes(truss.bar_forces(), truss.lengths, inp.diameters, inp.material())
    inst = Instance(truss, circular_areas(inp.diameters), inp.K_target, inp.tolerance, admissible=adm)
    assert enumerate_all(inst)["n_feasible"] == 0
