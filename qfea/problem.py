"""A sizing instance: truss + size catalogue + stiffness target and tolerance.

Designs are tuples of catalogue indices, one per bar. Normalized deflection is
z = delta / delta*, where delta* = P / K*. Stiffness within relative tolerance t of K*
is equivalent to l <= z <= u with l = 1/(1+t) and u = 1/(1-t).
"""

from __future__ import annotations

import itertools
import json
import math
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

from .catalogue import Material, admissible_sizes
from .truss import Truss


@dataclass
class Instance:
    truss: Truss
    areas: np.ndarray  # catalogue areas, indexed by k
    K_target: float
    tol: float
    admissible: list[np.ndarray] | None = None  # per bar: allowed catalogue indices
    name: str = ""
    notes: dict = field(default_factory=dict)

    def __post_init__(self):
        self.areas = np.asarray(self.areas, dtype=float)
        if self.admissible is None:
            self.admissible = [np.arange(len(self.areas)) for _ in range(self.truss.n_bars)]
        self.admissible = [np.asarray(a, dtype=int) for a in self.admissible]
        empty = [i for i, a in enumerate(self.admissible) if len(a) == 0]
        if empty:
            raise ValueError(f"bars with no admissible size: {empty}")
        self.name = self.name or self.truss.name
        flex = self.truss.flexibility_terms()  # F f L / E per bar
        L = self.truss.lengths
        # c[i][k] = deflection contribution of bar i at catalogue size k (all catalogue sizes)
        self.c = flex[:, None] / self.areas[None, :]
        self.mcoef = self.truss.rho * L[:, None] * self.areas[None, :]
        self.a = self.c / self.delta_star  # normalized deflection coefficients

    # ------------------------------------------------------------------ targets
    @property
    def P(self) -> float:
        return self.truss.load_magnitude

    @property
    def delta_star(self) -> float:
        return self.P / self.K_target

    @property
    def lower(self) -> float:
        return 1.0 / (1.0 + self.tol)

    @property
    def upper(self) -> float:
        return 1.0 / (1.0 - self.tol)

    # ------------------------------------------------------------------ designs
    def design_areas(self, design) -> np.ndarray:
        return self.areas[np.asarray(design, dtype=int)]

    def z(self, design) -> float:
        d = np.asarray(design, dtype=int)
        return float(self.a[np.arange(len(d)), d].sum())

    def mass(self, design) -> float:
        d = np.asarray(design, dtype=int)
        return float(self.mcoef[np.arange(len(d)), d].sum())

    def stiffness(self, design) -> float:
        return self.P / (self.z(design) * self.delta_star)

    def feasible(self, design) -> bool:
        return self.lower <= self.z(design) <= self.upper

    def n_valid_designs(self) -> int:
        # Exact Python integer: numpy's int64 product wraps around beyond about 31 bars.
        return math.prod(len(a) for a in self.admissible)

    def heaviest_mass(self) -> float:
        return float(sum(self.mcoef[i, adm].max() for i, adm in enumerate(self.admissible)))

    def valid_designs(self):
        return itertools.product(*[a.tolist() for a in self.admissible])


def load_instance(path: str | Path) -> Instance:
    """Load an instance JSON: truss geometry plus catalogue and target."""
    d = json.loads(Path(path).read_text())
    truss = Truss.from_dict(d["truss"])
    cat = d["catalogue"]
    if "areas" in cat:
        areas = np.asarray(cat["areas"], dtype=float)
        diameters = None
    else:
        diameters = np.asarray(cat["diameters"], dtype=float)
        areas = np.pi * diameters**2 / 4.0
    material = None
    if d.get("material"):
        material = Material(**d["material"])
    admissible = None
    if material is not None:
        if diameters is None:
            raise ValueError("screening needs diameters")
        admissible = admissible_sizes(truss.bar_forces(), truss.lengths, diameters, material)
    return Instance(
        truss=truss,
        areas=areas,
        K_target=float(d["target"]["K"]),
        tol=float(d["target"]["tol"]),
        admissible=admissible,
        name=d.get("name", truss.name),
        notes=d.get("notes", {}),
    )
