"""Independent direct-stiffness finite element solver for pin-jointed trusses.

Kept deliberately separate from qfea.truss: it never uses the equilibrium matrix or the
unit load method, so agreement between the two is a genuine check.
"""

from __future__ import annotations

import numpy as np

from .truss import Truss


def solve(truss: Truss, areas) -> dict:
    areas = np.asarray(areas, dtype=float)
    j = truss.n_joints
    K = np.zeros((2 * j, 2 * j))
    for (a, b), A in zip(truss.bars, areas):
        d = truss.nodes[b] - truss.nodes[a]
        L = np.hypot(*d)
        c, s = d / L
        v = np.array([-c, -s, c, s])
        idx = [2 * a, 2 * a + 1, 2 * b, 2 * b + 1]
        K[np.ix_(idx, idx)] += truss.E * A / L * np.outer(v, v)

    f = np.zeros(2 * j)
    f[2 * truss.load_node : 2 * truss.load_node + 2] = truss.load

    fixed = []
    for node, (fx, fy) in truss.supports.items():
        if fx:
            fixed.append(2 * node)
        if fy:
            fixed.append(2 * node + 1)
    fixed = sorted(fixed)
    free = [k for k in range(2 * j) if k not in fixed]

    u = np.zeros(2 * j)
    u[free] = np.linalg.solve(K[np.ix_(free, free)], f[free])
    reactions_full = K @ u - f

    forces = []
    for (a, b), A in zip(truss.bars, areas):
        d = truss.nodes[b] - truss.nodes[a]
        L = np.hypot(*d)
        e = d / L
        forces.append(truss.E * A / L * e @ (u[2 * b : 2 * b + 2] - u[2 * a : 2 * a + 2]))

    load_disp = u[2 * truss.load_node : 2 * truss.load_node + 2]
    return {
        "displacements": u,
        "reactions": reactions_full[fixed],
        "reaction_dofs": fixed,
        "bar_forces": np.array(forces),
        "deflection": float(load_disp @ truss.load_direction),
    }
