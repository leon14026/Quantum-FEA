"""Approved engineering inputs (inputs/engineering_v*.json) and the quantities derived from them.

Units: mm, N, MPa (N/mm^2), g. The stiffness target follows PLAN.md:

    A_ref = width x depth,   K* = E_bone A_ref / H,   P = E_bone x strain x A_ref
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from .catalogue import Material


@dataclass(frozen=True)
class EngineeringInputs:
    raw: dict

    @classmethod
    def load(cls, path: str | Path) -> "EngineeringInputs":
        return cls(json.loads(Path(path).read_text()))

    # ------------------------------------------------------------------ bone and specimen
    @property
    def bone_modulus(self) -> float:
        return float(self.raw["bone"]["modulus_MPa"])

    @property
    def height(self) -> float:
        return float(self.raw["specimen"]["height_mm"])

    @property
    def width(self) -> float:
        return float(self.raw["specimen"]["width_mm"])

    @property
    def depth(self) -> float:
        return float(self.raw["specimen"]["out_of_plane_depth_mm"])

    @property
    def reference_area(self) -> float:
        return self.width * self.depth

    @property
    def K_target(self) -> float:
        return self.bone_modulus * self.reference_area / self.height

    @property
    def design_strain(self) -> float:
        return float(self.raw["design_load"]["apparent_strain"])

    @property
    def design_load(self) -> float:
        return self.bone_modulus * self.design_strain * self.reference_area

    @property
    def tolerance(self) -> float:
        return float(self.raw["tolerance"]["relative_stiffness"])

    # ------------------------------------------------------------------ material and struts
    @property
    def diameters(self) -> np.ndarray:
        return np.asarray(self.raw["struts"]["diameters_mm"], dtype=float)

    def material(self) -> Material:
        m = self.raw["material"]
        return Material(
            name=m["name"],
            E=float(m["E_MPa"]),
            rho=float(m["density_g_per_mm3"]),
            sigma_allow=float(m["yield_MPa"]) / float(m["stress_safety_factor"]),
            buckling_k=float(m["buckling"]["effective_length_factor"]),
            buckling_fos=float(m["buckling"]["safety_factor"]),
            sigma_yield=float(m["yield_MPa"]),
        )

    @property
    def allowable_strain(self) -> float:
        mat = self.material()
        return mat.sigma_allow / mat.E

    def summary(self) -> dict:
        return {
            "bone_modulus_MPa": self.bone_modulus,
            "reference_area_mm2": self.reference_area,
            "K_target_N_per_mm": self.K_target,
            "design_strain": self.design_strain,
            "design_load_N": self.design_load,
            "allowable_strut_strain": self.allowable_strain,
            "tolerance": self.tolerance,
            "diameters_mm": self.diameters.tolist(),
        }


def scaled_case(name: str, shape: dict, inputs: EngineeringInputs, notes: dict | None = None) -> dict:
    """Instance JSON for a unit-free truss shape stretched to the specimen's width and height.

    shape: {"nodes", "bars", "supports", "load_node"}; the load acts downward (compression)
    with the design load magnitude.
    """
    nodes = np.asarray(shape["nodes"], dtype=float)
    span = nodes.max(axis=0) - nodes.min(axis=0)
    scaled = (nodes - nodes.min(axis=0)) * np.array([inputs.width / span[0], inputs.height / span[1]])
    scaled[:, 0] -= inputs.width / 2.0  # centre horizontally
    mat = inputs.material()
    return {
        "name": name,
        "notes": {
            "inputs": f"inputs/engineering_{inputs.raw['version']}.json",
            "units": "mm, N, MPa, g",
            **(notes or {}),
        },
        "truss": {
            "name": name,
            "nodes": np.round(scaled, 10).tolist(),
            "bars": shape["bars"],
            "supports": shape["supports"],
            "load_node": shape["load_node"],
            "load": [0.0, -round(inputs.design_load, 10)],
            "E": mat.E,
            "rho": mat.rho,
        },
        "catalogue": {"diameters": inputs.diameters.tolist()},
        "material": {
            "name": mat.name,
            "E": mat.E,
            "rho": mat.rho,
            "sigma_allow": mat.sigma_allow,
            "buckling_k": mat.buckling_k,
            "buckling_fos": mat.buckling_fos,
            "sigma_yield": mat.sigma_yield,
        },
        "target": {"K": inputs.K_target, "tol": inputs.tolerance},
    }
