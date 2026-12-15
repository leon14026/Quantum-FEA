"""Strut size catalogues and admissibility screening (axial stress and Euler buckling)."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class Material:
    name: str
    E: float
    rho: float
    sigma_allow: float  # allowable axial stress, same force/area units as the model
    buckling_k: float = 1.0  # effective length factor (1.0 = pinned-pinned)
    buckling_fos: float = 1.0  # factor of safety applied to the Euler load


def circular_areas(diameters) -> np.ndarray:
    d = np.asarray(diameters, dtype=float)
    return np.pi * d**2 / 4.0


def euler_load(material: Material, diameter: float, length: float) -> float:
    I = np.pi * diameter**4 / 64.0
    return np.pi**2 * material.E * I / (material.buckling_k * length) ** 2


def admissible_sizes(bar_forces, lengths, diameters, material: Material | None) -> list[np.ndarray]:
    """Catalogue indices each bar may use. With material=None no screening is applied."""
    diameters = np.asarray(diameters, dtype=float)
    areas = circular_areas(diameters)
    out = []
    for F, L in zip(bar_forces, lengths):
        keep = []
        for k, (d, A) in enumerate(zip(diameters, areas)):
            if material is not None:
                if abs(F) / A > material.sigma_allow:
                    continue
                if F < 0 and -F > euler_load(material, d, L) / material.buckling_fos:
                    continue
            keep.append(k)
        out.append(np.array(keep, dtype=int))
    return out
