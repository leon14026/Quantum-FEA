"""Strut size catalogues and admissibility screening (axial stress and column buckling).

Buckling of a solid circular strut (radius of gyration r = d/4, slenderness lam = K L / r):

    lam >= lam_c = pi sqrt(2 E / sigma_y):  Euler,    P_cr = pi^2 E I / (K L)^2
    lam <  lam_c:                           Johnson,  P_cr = A sigma_y (1 - sigma_y lam^2 / (4 pi^2 E))

The two curves meet at lam_c, where the Euler stress is sigma_y / 2. Without a yield stress
the check falls back to Euler alone, which overstates the capacity of stocky struts.
"""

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
    buckling_fos: float = 1.0  # factor of safety applied to the critical buckling load
    sigma_yield: float | None = None  # yield stress; enables the Johnson curve for stocky struts

    @property
    def johnson_slenderness(self) -> float | None:
        """lam_c = pi sqrt(2E / sigma_y): Euler applies at or above it, Johnson below."""
        if self.sigma_yield is None:
            return None
        return float(np.pi * np.sqrt(2.0 * self.E / self.sigma_yield))


def circular_areas(diameters) -> np.ndarray:
    d = np.asarray(diameters, dtype=float)
    return np.pi * d**2 / 4.0


def euler_load(material: Material, diameter: float, length: float) -> float:
    I = np.pi * diameter**4 / 64.0
    return np.pi**2 * material.E * I / (material.buckling_k * length) ** 2


def slenderness(material: Material, diameter: float, length: float) -> float:
    return float(material.buckling_k * length / (diameter / 4.0))


def critical_load(material: Material, diameter: float, length: float) -> float:
    """Critical compressive load: Johnson below lam_c when a yield stress is given, else Euler."""
    lam_c = material.johnson_slenderness
    lam = slenderness(material, diameter, length)
    if lam_c is None or lam >= lam_c:
        return euler_load(material, diameter, length)
    A = np.pi * diameter**2 / 4.0
    sy = material.sigma_yield
    return float(A * sy * (1.0 - sy * lam**2 / (4.0 * np.pi**2 * material.E)))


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
                if F < 0 and -F > critical_load(material, d, L) / material.buckling_fos:
                    continue
            keep.append(k)
        out.append(np.array(keep, dtype=int))
    return out
