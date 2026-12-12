"""Exact first and second variations of half squared bar lengths.

Vectors are flat, vertex-major tuples. A basis is a tuple of vectors (rows).
All elimination, including the choice of a quotient representative, is over Q.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from functools import cached_property
from itertools import combinations

Vector = tuple[Q, ...]
Matrix = tuple[Vector, ...]
ZERO = Q(0)
ONE = Q(1)


def require(ok, why):
    if not ok:
        raise ValueError(why)


def scalar(x):
    require(type(x) in (int, Q), "expected int or Fraction")
    return Q(x)


def vector(values, length):
    row = tuple(map(scalar, values))
    require(len(row) == length, "wrong vector length")
    return row


def dot(u, v):
    return sum((x * y for x, y in zip(u, v, strict=True) if x and y), ZERO)


def combine(coefficients, rows, width):
    """Linear combination of rows, including the empty sum."""
    out = [ZERO] * width
    for c, row in zip(coefficients, rows, strict=True):
        if c:
            for j, x in enumerate(row):
                if x:
                    out[j] += c * x
    return tuple(out)


def rref(rows, width):
    a = [list(vector(row, width)) for row in rows]
    pivots = []
    for j in range(width):
        k = len(pivots)
        i = next((i for i in range(k, len(a)) if a[i][j]), None)
        if i is None:
            continue
        a[k], a[i] = a[i], a[k]
        p = a[k][j]
        nonzero = [l for l in range(j, width) if a[k][l]]
        for l in nonzero:
            a[k][l] /= p
        for i, row in enumerate(a):
            c = row[j]
            if i != k and c:
                for l in nonzero:
                    row[l] -= c * a[k][l]
        pivots.append(j)
    return tuple(map(tuple, a[: len(pivots)])), tuple(pivots)


def kernel(rows, width):
    reduced, pivots = rref(rows, width)
    basis = []
    for free in range(width):
        if free not in pivots:
            v = [ZERO] * width
            v[free] = ONE
            for row, j in zip(reduced, pivots):
                v[j] = -row[free]
            basis.append(tuple(v))
    return tuple(basis)


def inertia(diagonal):
    return (
        sum(x > 0 for x in diagonal),
        sum(x < 0 for x in diagonal),
        sum(x == 0 for x in diagonal),
    )


def ldl(form):
    """Return elimination rows U and pivots D with U form U^T = diag(D).

    A nonzero off-diagonal in a zero-diagonal trailing block supplies a
    nonisotropic sum of two basis vectors. This avoids division by zero
    without misclassifying a hyperbolic plane as a pair of null directions.
    """
    n = len(form)
    a = [list(vector(row, n)) for row in form]
    require(all(a[i][j] == a[j][i] for i, j in combinations(range(n), 2)), "asymmetric form")
    u = [[ONE if i == j else ZERO for j in range(n)] for i in range(n)]
    for k in range(n):
        i = next((i for i in range(k, n) if a[i][i]), None)
        if i is None:
            pair = next(((i, j) for i, j in combinations(range(k, n), 2) if a[i][j]), None)
            if pair is None:
                break
            i, j = pair
            for l in range(n):
                u[i][l] += u[j][l]
                a[i][l] += a[j][l]
            for row in a:
                row[i] += row[j]
        u[k], u[i] = u[i], u[k]
        a[k], a[i] = a[i], a[k]
        for row in a:
            row[k], row[i] = row[i], row[k]
        for i in range(k + 1, n):
            if a[i][k]:
                c = a[i][k] / a[k][k]
                for l in range(n):
                    u[i][l] -= c * u[k][l]
                for l in range(k + 1, n):
                    a[i][l] -= c * a[k][l]
        for i in range(k + 1, n):
            a[i][k] = a[k][i] = ZERO
    return tuple(map(tuple, u)), tuple(a[i][i] for i in range(n))


@dataclass(frozen=True)
class Witness:
    kind: str
    velocity: Vector
    acceleration: Vector
    residual: Vector  # R a + b(v), the unique least-squares residual


@dataclass(frozen=True, init=False)
class Framework:
    points: Matrix
    edges: tuple[tuple[int, int, Vector], ...]

    def __init__(self, points, edges):
        """Use (i,j) or (i,j,shift) edges with i < j. Shifts are physical offsets."""
        points = tuple(tuple(p) for p in points)
        require(points and len(points[0]) in (2, 3), "expected 2D or 3D points")
        d = len(points[0])
        points = tuple(vector(p, d) for p in points)
        bars = []
        for edge in edges:
            require(len(edge) in (2, 3), "invalid edge record")
            i, j = edge[:2]
            require(
                type(i) is int and type(j) is int and 0 <= i < j < len(points),
                "expected ordered distinct endpoints",
            )
            shift = vector(edge[2], d) if len(edge) == 3 else (ZERO,) * d
            require(
                any(points[i][k] != points[j][k] + shift[k] for k in range(d)), "zero length bar"
            )
            bars.append((i, j, shift))
        require(len(set(bars)) == len(bars), "duplicate bar")
        object.__setattr__(self, "points", points)
        object.__setattr__(self, "edges", tuple(bars))

    @property
    def d(self):
        return len(self.points[0])

    @property
    def width(self):
        return self.d * len(self.points)

    @property
    def periodic(self):
        return any(any(shift) for _, _, shift in self.edges)

    @cached_property
    def rigidity(self) -> Matrix:
        rows = []
        for i, j, shift in self.edges:
            row = [ZERO] * self.width
            for k, s in enumerate(shift):
                delta = self.points[j][k] + s - self.points[i][k]
                row[self.d * i + k], row[self.d * j + k] = -delta, delta
            rows.append(tuple(row))
        return tuple(rows)

    @cached_property
    def trivial(self) -> Matrix:
        d = self.d
        rows = [tuple(ONE if j % d == k else ZERO for j in range(self.width)) for k in range(d)]
        if not self.periodic:
            for k, l in combinations(range(d), 2):
                rows.append(
                    tuple(
                        -p[l] if a == k else p[k] if a == l else ZERO
                        for p in self.points
                        for a in range(d)
                    )
                )
        return rref(rows, self.width)[0]  # rank can drop on a proper affine subspace

    @cached_property
    def flexes(self) -> Matrix:
        return kernel(self.rigidity, self.width)

    @cached_property
    def mechanisms(self) -> Matrix:
        return kernel(self.rigidity + self.trivial, self.width)

    @cached_property
    def self_stresses(self) -> Matrix:
        return kernel(zip(*self.rigidity), len(self.edges))

    @property
    def dimensions(self):
        rank = self.width - len(self.flexes)
        return (
            rank,
            len(self.trivial),
            self.width - rank - len(self.trivial),
            len(self.edges) - rank,
        )

    def stress(self, weights) -> Vector:
        w = vector(weights, len(self.edges))
        require(not any(combine(w, self.rigidity, self.width)), "unbalanced stress")
        return w

    def omega(self, weights) -> Matrix:
        n = len(self.points)
        matrix = [[ZERO] * n for _ in self.points]
        for (i, j, _), w in zip(self.edges, self.stress(weights)):
            matrix[i][i] += w
            matrix[j][j] += w
            matrix[i][j] -= w
            matrix[j][i] -= w
        return tuple(map(tuple, matrix))

    def differences(self, v):
        d = self.d
        return tuple(v[j * d + k] - v[i * d + k] for i, j, _ in self.edges for k in range(d))

    def form(self, weights, basis=None, stiffness=0) -> Matrix:
        """Compress Omega x I + stiffness R^T R onto basis (default M)."""
        w = self.stress(weights)
        k = scalar(stiffness)
        require(k >= 0, "negative axial coefficient")
        rows = self.mechanisms if basis is None else tuple(vector(v, self.width) for v in basis)
        delta = [self.differences(v) for v in rows]
        strains = [tuple(dot(r, v) for r in self.rigidity) for v in rows] if k else None
        out = []
        for i, x in enumerate(delta):
            wx = tuple(a * w[j // self.d] for j, a in enumerate(x))
            out.append(
                tuple(
                    dot(wx, y) + (k * dot(strains[i], strains[j]) if k else ZERO)
                    for j, y in enumerate(delta)
                )
            )
        return tuple(out)

    def speeds(self, velocity) -> Vector:
        """Squared relative speeds b(v) of a nontrivial, gauge-fixed flex."""
        v = vector(velocity, self.width)
        require(
            any(v) and not any(dot(r, v) for r in self.rigidity + self.trivial),
            "expected nonzero mechanism orthogonal to rigid motions",
        )
        x = self.differences(v)
        return tuple(dot(x[i : i + self.d], x[i : i + self.d]) for i in range(0, len(x), self.d))

    def extend(self, velocity) -> Witness:
        """Solve R^T (R a + b(v)) = 0 exactly, leaving free coordinates zero.

        A nonzero residual y is a separating stress with y.b = y.y > 0.
        This supplies a best acceleration even for a blocked soft mode.
        """
        v = vector(velocity, self.width)
        b = self.speeds(v)
        augmented = (
            combine(col, self.rigidity, self.width) + (-dot(col, b),) for col in zip(*self.rigidity)
        )
        rows, pivots = rref(augmented, self.width + 1)
        a = [ZERO] * self.width
        for row, j in zip(rows, pivots):
            require(j < self.width, "inconsistent second variation")
            a[j] = row[-1]
        y = tuple(dot(r, a) + q for r, q in zip(self.rigidity, b))
        return Witness("blocked" if any(y) else "flex", v, tuple(a), y)
