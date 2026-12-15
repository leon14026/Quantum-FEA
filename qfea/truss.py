"""Statically determinate 2D pin-jointed trusses: geometry, statics and unit-load deflection.

Sign convention: bar forces are positive in tension. The equilibrium matrix A maps the
unknowns [bar forces, reactions] to nodal forces so that A @ unknowns + P = 0 at every
degree of freedom, where P holds the applied loads.
"""

from __future__ import annotations

import json
from dataclasses import dataclass
from pathlib import Path

import numpy as np

RANK_TOL = 1e-9


@dataclass(frozen=True)
class Truss:
    name: str
    nodes: np.ndarray  # (j, 2) coordinates
    bars: tuple[tuple[int, int], ...]
    supports: dict[int, tuple[bool, bool]]  # node -> (x restrained, y restrained)
    load_node: int
    load: np.ndarray  # (2,) applied force vector at load_node
    E: float = 1.0
    rho: float = 1.0

    # ------------------------------------------------------------------ construction
    @classmethod
    def from_dict(cls, d: dict) -> "Truss":
        return cls(
            name=d["name"],
            nodes=np.asarray(d["nodes"], dtype=float),
            bars=tuple(tuple(b) for b in d["bars"]),
            supports={int(k): tuple(bool(x) for x in v) for k, v in d["supports"].items()},
            load_node=int(d["load_node"]),
            load=np.asarray(d["load"], dtype=float),
            E=float(d.get("E", 1.0)),
            rho=float(d.get("rho", 1.0)),
        )

    @classmethod
    def from_json(cls, path: str | Path) -> "Truss":
        return cls.from_dict(json.loads(Path(path).read_text()))

    # ------------------------------------------------------------------ geometry
    @property
    def n_joints(self) -> int:
        return len(self.nodes)

    @property
    def n_bars(self) -> int:
        return len(self.bars)

    @property
    def reaction_dofs(self) -> list[int]:
        dofs = []
        for node in sorted(self.supports):
            fx, fy = self.supports[node]
            if fx:
                dofs.append(2 * node)
            if fy:
                dofs.append(2 * node + 1)
        return dofs

    @property
    def lengths(self) -> np.ndarray:
        return np.array([np.linalg.norm(self.nodes[b] - self.nodes[a]) for a, b in self.bars])

    @property
    def unit_vectors(self) -> np.ndarray:
        """Unit vector of each bar, pointing from its first node to its second."""
        return np.array([(self.nodes[b] - self.nodes[a]) / L for (a, b), L in zip(self.bars, self.lengths)])

    @property
    def load_direction(self) -> np.ndarray:
        return self.load / np.linalg.norm(self.load)

    @property
    def load_magnitude(self) -> float:
        return float(np.linalg.norm(self.load))

    # ------------------------------------------------------------------ statics
    def equilibrium_matrix(self) -> np.ndarray:
        j, m = self.n_joints, self.n_bars
        r_dofs = self.reaction_dofs
        A = np.zeros((2 * j, m + len(r_dofs)))
        for i, ((a, b), e) in enumerate(zip(self.bars, self.unit_vectors)):
            # A tension t pulls node a towards b (+e) and node b towards a (-e).
            A[2 * a : 2 * a + 2, i] = e
            A[2 * b : 2 * b + 2, i] = -e
        for col, dof in enumerate(r_dofs, start=m):
            A[dof, col] = 1.0
        return A

    def determinacy_report(self) -> dict:
        A = self.equilibrium_matrix()
        m, r, j = self.n_bars, len(self.reaction_dofs), self.n_joints
        rank = int(np.linalg.matrix_rank(A, tol=RANK_TOL))
        return {
            "bars": m,
            "reactions": r,
            "joints": j,
            "count_ok": m + r == 2 * j,
            "rank": rank,
            "full_rank": rank == 2 * j and A.shape[0] == A.shape[1],
            "condition_number": float(np.linalg.cond(A)) if A.shape[0] == A.shape[1] else float("inf"),
        }

    def is_determinate(self) -> bool:
        rep = self.determinacy_report()
        return rep["count_ok"] and rep["full_rank"]

    def nodal_load_vector(self, force: np.ndarray | None = None, node: int | None = None) -> np.ndarray:
        P = np.zeros(2 * self.n_joints)
        node = self.load_node if node is None else node
        force = self.load if force is None else np.asarray(force, dtype=float)
        P[2 * node : 2 * node + 2] = force
        return P

    def solve_statics(self, force: np.ndarray | None = None) -> dict:
        """Bar forces and reactions for a load at the load node (default: the applied load)."""
        if not self.is_determinate():
            raise ValueError(f"{self.name} is not statically determinate and stable: {self.determinacy_report()}")
        A = self.equilibrium_matrix()
        P = self.nodal_load_vector(force)
        x = np.linalg.solve(A, -P)
        residual = float(np.max(np.abs(A @ x + P)))
        m = self.n_bars
        return {"bar_forces": x[:m], "reactions": x[m:], "residual": residual}

    def bar_forces(self) -> np.ndarray:
        return self.solve_statics()["bar_forces"]

    def unit_load_forces(self) -> np.ndarray:
        """Bar forces from a unit load at the load node, along the applied load."""
        return self.solve_statics(self.load_direction)["bar_forces"]

    # ------------------------------------------------------------------ deflection
    def flexibility_terms(self) -> np.ndarray:
        """F_i f_i L_i / E for each bar: deflection contribution per unit of 1/A_i.

        For a single load measured along its own direction f = F / P, so every term is
        F_i^2 L_i / (P E) >= 0.
        """
        return self.bar_forces() * self.unit_load_forces() * self.lengths / self.E

    def deflection(self, areas) -> float:
        """Displacement of the load node along the load, by the unit load method."""
        areas = np.asarray(areas, dtype=float)
        return float(np.sum(self.flexibility_terms() / areas))

    def mass(self, areas) -> float:
        return float(self.rho * np.sum(self.lengths * np.asarray(areas, dtype=float)))
