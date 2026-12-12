"""Local octahedral certificates and rational Bloch symbols. No grid decisions."""
from dataclasses import dataclass
from itertools import product
from fractions import Fraction as Q

import sympy as sp


def require(condition, message):
    if not condition:
        raise ValueError(message)


@dataclass(frozen=True)
class Cell:
    # p,q are direction cosines. Springs are relative to an internal spring.
    p: Q
    q: Q
    weights: tuple
    reverse: bool
    pore: Q = Q(0)
    axial: Q = Q(1, 2)

    def __post_init__(self):
        require(len(self.weights) == 3 and all(type(a) in (Q, int) and a >= 0
                for a in (self.p, self.q, self.pore, self.axial, *self.weights)),
                "nonnegative rational springs required")
        require(self.p > self.q > 0 and self.p**2 + self.q**2 == 1, "bad direction")

    @property
    def t(self):
        return 2*self.q/(self.p+self.q)


P, R = Q(4, 5), Q(3, 5)
QUARTER = Q(1, 4)
CELLS = {
    "pore": Cell(P, R, (0,)*3, False, QUARTER),
    "cyclic": Cell(P, R, (2*QUARTER,)*3, False, QUARTER),
    "double": Cell(P, R, (QUARTER,)*3, True),
    "graded": Cell(P, R, (QUARTER, Q(1, 3), 2*QUARTER), True),
    "extra": Cell(Q(12, 13), Q(5, 13), (QUARTER,)*3, True, Q(1, 5)),
}
POINTS = {"G": (1, 1, 1), "X": (-1, 1, 1), "M": (-1, -1, 1), "R": (-1,)*3}


def bars(cell):
    """(tail, head, periods, direction, multiplier), multiplier includes 1/|dir|²."""
    axes = range(3)
    signs = (-1, 1)

    def unit(i, s):
        return tuple(s if i == j else 0 for j in axes)

    def node(i, s):
        return 2*i + int(s > 0)

    for i in axes:
        yield node(i, 1), node(i, -1), unit(i, 1), unit(i, 1), cell.axial
        j = (i+1) % 3
        for s, r in product(signs, repeat=2):
            d = tuple(s*(a == i) - r*(a == j) for a in axes)
            yield node(i, s), node(j, r), (0,)*3, d, Q(1, 2)
            if cell.pore:
                yield node(i, s), node(j, r), d, d, Q(cell.pore, 2)
            for a, b in ((i, j), (j, i)) if cell.reverse else ((i, j),):
                v = tuple(cell.p*s*(l == a) + cell.q*r*(l == b) for l in axes)
                yield node(a, s), node(b, r), unit(a, s), v, cell.weights[i]


def symbol(cell, phases, select=lambda shift: True):
    """Laurent symbol. Inversion implements complex conjugation on the torus."""
    h = sp.zeros(18)
    for a, b, shift, v, w in bars(cell):
        if not select(shift):
            continue
        z = sp.prod(sp.sympify(t)**n for t, n in zip(phases, shift))
        for i, j in product(range(3), repeat=2):
            x = sp.Rational(w*v[i]*v[j])
            h[3*a+i, 3*a+j] += x
            h[3*b+i, 3*b+j] += x
            h[3*a+i, 3*b+j] -= x*z
            h[3*b+i, 3*a+j] -= x/z
    return h


def modes():
    r = sp.zeros(18, 3)
    for i in range(3):
        j = (i+1) % 3
        for sign in (-1, 1):
            r[3*(2*i+int(sign > 0))+j, i] = sp.Rational(sign, 2)
            r[3*(2*j+int(sign > 0))+i, i] = -sp.Rational(sign, 2)
    tr = sp.Matrix.vstack(*([sp.eye(3)]*6))
    return r, sp.eye(18) - r*r.T - tr*tr.T/6


def moments(p, q):
    """Squared projections onto patch levels 1, 2, 3 before multiplying by w²."""
    return (p*q)**2, (p*p-q*q)**2, (p*q-2*q*q)**2/3


def check_patch(cell):
    """Verify Laurent identities entry by entry, including all mixed terms."""
    r, projector = modes()
    h = symbol(cell, (1,)*3, lambda n: not any(n))
    require(h.eigenvals() == {0: 6, 1: 5, 2: 3, 3: 3, 4: 1}
            and h*projector == h and r.T*r == sp.eye(3), "wrong local spectrum")
    z = sp.symbols("x y z", nonzero=True)
    p, q = cell.p, cell.q
    # Cyclic patches in either orientation are related by coordinate permutation.
    b = symbol(Cell(p, q, cell.weights, False), z, lambda n: any(n))
    y = projector*b*r
    adj = y.T.xreplace({v: 1/v for v in z})
    a = sp.diag(*(sp.Rational(w)*(1+p*q*(v+1/v)) for w, v in zip(cell.weights, z)))
    require((r.T*b*r-a).applyfunc(sp.expand).is_zero_matrix, "rotation block")
    u, d, v = moments(p, q)
    for power in range(4):
        expected = sp.diag(*(sp.Rational(w*w)*(2**power*d -
            (u+3**power*v)*(x-1/x)**2/4) for w, x in zip(cell.weights, z)))
        require((adj*h**power*y-expected).applyfunc(sp.expand).is_zero_matrix,
                "incorrect local moment")


def critical(m, second, scale, upper):
    """Least lower endpoint sufficient for the Schur test at a given shift."""
    require(upper > 0 and upper*scale > m, "no positive denominator")
    return Q(m*upper-second, upper*scale-m)


def floor(cell, endpoint=True, radius=4):
    """Return a closed rational bound on lambda_4 for all Bloch phases."""
    require(radius in (3, 4), "unsupported patch endpoint")
    p, q = cell.p, cell.q
    u, d, v = moments(p, q)
    r = 2*p*q
    bounds = []
    for w in cell.weights:
        w *= 2 if cell.reverse else 1
        if not w:
            return Q(0)
        a = w*(1-r)
        require(a < 1, "shift above patch gap")
        g, upper = 1-a, radius-a
        # Upper affine envelope for (h-aI)^(-1) on the support.
        def cost(level):
            return (1-(level-1)/upper)/g if endpoint else 1/g
        base = d*cost(2)
        slope = u*cost(1)+v*cost(3)
        require(2*(1-r)*slope <= r*base, "phase comparison inconclusive")
        bounds.append(a/(1+w*base/(1-r)))
    # Use the same shift bound on a common complement, channel by channel.
    return min(bounds)


def fourth(cell, phase):
    """Fourth algebraic root with multiplicities and a rational isolating interval."""
    poly = symbol(cell, phase).charpoly().as_poly()
    count = 0
    for (lo, hi), multiplicity in poly.intervals(eps=sp.Rational(1, 10**10)):
        if count + multiplicity >= 4:
            return sp.CRootOf(poly, 3), lo, hi
        count += multiplicity
    raise ValueError("missing real roots")


if __name__ == "__main__":
    for label, cell in CELLS.items():
        check_patch(cell)
        print(label, "one endpoint", floor(cell, False), "two endpoints", floor(cell),
              "projected", floor(cell, radius=3))
        for name, phase in POINTS.items():
            print(name, *fourth(cell, phase))
