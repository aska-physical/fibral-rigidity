"""Fully braced F_d(t) cells, their fixed periods and alternating flexes."""

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, product

from .exact import Framework, Vector, dot, require, scalar, vector


@dataclass(frozen=True)
class Checker:
    cells: int
    velocity: Vector
    direction: Vector

    def energy(self, frame, weights):
        """Return A, B and the root of Q_(weights + lambda direction)(v) = A + B lambda."""
        d, n = frame.d, len(frame.points)
        require(
            frame.periodic
            and type(self.cells) is int
            and self.cells in (2, 4)
            and n % self.cells == 0,
            "invalid checker period",
        )
        for _, _, shift in frame.edges:
            require(all(x % 2 == 0 for x in shift) and sum(shift) % 4 == 0, "shift reverses parity")
            if self.cells == 4:
                require(shift[-1] % 4 == 0, "shift violates doubled period")
        v = vector(self.velocity, frame.width)
        motif = n // self.cells
        for block in range(1, self.cells):
            z, x = divmod(block, 2)
            offset = (2 * x,) + (0,) * (d - 2) + (2 * z,)
            sign = 0 if d == 3 and z else (-1) ** (x + z)
            for i in range(motif):
                j = block * motif + i
                require(
                    frame.points[j] == tuple(a + b for a, b in zip(frame.points[i], offset)),
                    "misplaced checker motif",
                )
                require(
                    v[j * d : (j + 1) * d] == tuple(sign * a for a in v[i * d : (i + 1) * d]),
                    "broken checker pattern",
                )
        b = frame.speeds(v)
        intercept = dot(frame.stress(weights), b)
        slope = dot(frame.stress(self.direction), b)
        return intercept, slope, -intercept / slope if slope else None


def fibral(d, cells, intra, tie, delta_intra=0, delta_tie=0, t=Q(3, 5)):
    """Build (framework, weights, optional checker) for an affine stress pencil.

    The period index is 1, 2 (total parity), or 4 (2x2 in 2D, xy parity
    and two layers in 3D). Cross weights follow from nodal equilibrium.
    """
    require(
        type(d) is int and d in (2, 3) and type(cells) is int and cells in (1, 2, 4),
        "invalid dimension or period index",
    )
    t = scalar(t)
    require(0 < t < 1, "expected 0 < t < 1")

    def stress_classes(u, w):
        u, w = scalar(u), scalar(w)
        cross = (d - 1) * (t * u - (2 - t) * w) / (1 - t)
        return u, cross, w

    base = stress_classes(intra, tie)
    step = stress_classes(delta_intra, delta_tie)
    # Integer cell coordinates, with physical lattice pitch 2.
    reps = [(c % 2,) + (0,) * (d - 2) + (c // 2,) for c in range(cells)]

    def coset(z):
        if cells == 1:
            return 0
        if cells == 2:
            return sum(z) % 2
        return sum(z[:-1]) % 2 + 2 * (z[-1] % 2)

    points, edges, weights, direction, v = [], [], [], [], []
    axes = range(d)

    def add(c, i, j, delta, kind):
        target = tuple(a + b for a, b in zip(reps[c], delta))
        other = coset(target)
        shift = tuple(2 * (a - b) for a, b in zip(target, reps[other]))
        i, j = i + 2 * d * c, j + 2 * d * other
        if i > j:
            i, j, shift = j, i, tuple(-x for x in shift)
        edges.append((i, j, shift))
        weights.append(base[kind])
        direction.append(step[kind])

    for c, z in enumerate(reps):
        sign = 0 if d == 3 and c >= 2 else (-1) ** sum(z)
        for i, s in product(axes, (-1, 1)):
            points.append(tuple(2 * z[k] + (s * t if i == k else 0) for k in axes))
            # J e_x = e_y, J e_y = -e_x, J e_z = 0.
            v.extend((Q(-sign * s if i == 1 else 0), Q(sign * s if i == 0 else 0)))
            if d == 3:
                v.append(Q(0))

        for i, j in combinations(axes, 2):
            for s, r in product((-1, 1), repeat=2):
                a, b = 2 * i + (s > 0), 2 * j + (r > 0)
                add(c, a, b, (0,) * d, 0)
                # The pore tie at the same pair of motif labels spans s e_i - r e_j.
                add(c, a, b, tuple(s * (k == i) - r * (k == j) for k in axes), 2)
        for i in axes:
            add(c, 2 * i + 1, 2 * i, tuple(int(k == i) for k in axes), 1)
    checker = Checker(cells, tuple(v), tuple(direction)) if cells > 1 else None
    return Framework(points, edges), tuple(weights), checker
