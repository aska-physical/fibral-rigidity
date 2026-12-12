"""Finite examples and two different stress paths on the fully braced cells."""

from fractions import Fraction as Q
from itertools import combinations

from .exact import Framework, scalar
from .lattice import fibral


def layers(tension):
    """Fixed cross stress -2, pore-tie stress tension, t=3/5."""
    w = scalar(tension)
    return fibral(3, 4, (7 * w - 2) / 3, w, Q(7, 3), 1)


def examples():
    square = [(0, 0), (2, 0), (0, 2), (2, 2)]
    cycle = Framework(square, [(0, 1), (1, 3), (2, 3), (0, 2)])
    yield "square_flex", (cycle, (0,) * 4)

    triangle = Framework(square[:3] + [(1, 0)], [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3)])
    yield "midpoint_flat", (triangle, (0,) * 5)
    yield "midpoint_negative", (triangle, (1, 0, -2, 0, -2))

    # The indefinite vertex stress in RIGID_REALIZATIONS_BRIDGE.md.
    edges = list(combinations(range(4), 2)) + [(0, 4), (1, 4)]
    u, z = (1, 1, 0, 0, -2), (1, -1, -1, 1, 0)
    w = tuple(z[i] * z[j] - u[i] * u[j] for i, j in edges)
    yield "bridge", (Framework(square + [(1, 0)], edges), w)

    tetra = [(0, 0, 0), (2, 0, 0), (0, 2, 0), (0, 0, 2), (1, 0, 0)]
    yield "spatial", (Framework(tetra, edges), (-1, 0, 0, 0, 0, 0, 2, 2))

    yield "f2_primitive", fibral(2, 1, 0, -1)
    yield "f2_parity", fibral(2, 2, 0, -1, 1, 0)
    yield "f2_flat", fibral(2, 4, 1, -1, 1, -1)
    yield "f3_layers", layers(0)
    yield "f3_checker_zero", layers(Q(1, 5))
    yield "f3_gap", layers(Q(1, 3))
    yield "f3_uniform_zero", layers(Q(1, 2))
    yield "f3_stable", layers(1)
