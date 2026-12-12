"""Rational Bloch enclosures for prestressed Bravais trusses of unit period."""

from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import product

AXES = range(3)
LOAD = Q(1, 1024)
WITNESS = ((Q(51, 149), Q(140, 149)), (1, 0), (1, 0))
CUT = 1 - Q(1, 2**22)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rational(x):
    require(type(x) in (int, Q), "expected an integer or Fraction")
    return Q(x)


@dataclass(frozen=True)
class Interval:
    lo: Q
    hi: Q

    def __post_init__(self):
        object.__setattr__(self, "lo", rational(self.lo))
        object.__setattr__(self, "hi", rational(self.hi))
        require(self.lo <= self.hi, "reversed interval")

    def __add__(self, other):
        y = enclose(other)
        return Interval(self.lo + y.lo, self.hi + y.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        y = enclose(other)
        ends = [u*v for u in (self.lo, self.hi) for v in (y.lo, y.hi)]
        return Interval(min(ends), max(ends))

    __rmul__ = __mul__

    def square(self):
        lo = 0 if self.lo <= 0 <= self.hi else min(self.lo**2, self.hi**2)
        return Interval(lo, max(self.lo**2, self.hi**2))

    def trig(self):
        return Interval(max(-1, self.lo), min(1, self.hi))


def enclose(x):
    return x if type(x) is Interval else Interval(x, x)


def inertia(matrix):
    """Symmetric congruences with 1x1 pivots and a 2x2 exchange pivot."""
    a = [list(map(rational, row)) for row in matrix]
    require(a and all(len(r) == len(a) for r in a) and
            a == list(map(list, zip(*a))), "need a nonempty symmetric matrix")
    pos = neg = 0
    while a:
        indices = range(len(a))
        i = next((i for i in indices if a[i][i]), None)
        if i is not None:
            pivot = a[i][i]
            pos += pivot > 0
            neg += pivot < 0
            keep = [j for j in indices if j != i]
            a = [[a[j][k] - a[j][i]*a[i][k]/pivot for k in keep] for j in keep]
            continue
        pair = next(((i, j) for i in indices for j in range(i) if a[i][j]), None)
        if pair is None:
            break
        i, j = pair
        pos += 1
        neg += 1
        keep = [k for k in indices if k not in pair]
        a = [[a[p][r] - (a[p][i]*a[j][r] + a[p][j]*a[i][r])/a[i][j]
              for r in keep] for p in keep]
    return pos, neg, len(a)


@dataclass(frozen=True)
class Bar:
    d: tuple[int, int, int]
    k: Q
    q: Q

    def __post_init__(self):
        require(type(self.d) is tuple and len(self.d) == 3 and any(self.d)
                and all(type(i) is int for i in self.d), "invalid lattice vector")
        require(rational(self.k) > 0, "nonpositive axial stiffness")
        rational(self.q)

    @property
    def length2(self):
        return sum(i*i for i in self.d)

    def tangent(self, i, j):
        return self.q*(i == j) + Q(self.k - self.q, self.length2)*self.d[i]*self.d[j]


def lattice(e):
    """One representative per opposite pair. Compression has q < 0."""
    require(abs(rational(e)) <= LOAD, "detuning outside the study range")
    return (Bar((1, 0, 0), 2048, Q(55, 36) - e),
            Bar((0, 1, 0), 2048, 2), Bar((0, 0, 1), 2048, 1),
            *(Bar((2, s, 0), 2048, -Q(5, 12)) for s in (-1, 1)),
            *(Bar((3, s, 0), 2048, Q(1, 8)) for s in (-1, 1)))


def skew_lattice(e):
    """A crossing-free variant with the same transverse dispersion on the x axis."""
    require(-Q(1, 2) <= rational(e) <= LOAD, "detuning outside the study range")
    return (Bar((1, 0, 0), 2048, Q(55, 36) - e),
            Bar((2, 1, 0), 2048, -Q(5, 6)), Bar((3, 1, 0), 2048, Q(1, 4)),
            Bar((0, 1, 1), 32768, 32), Bar((0, 0, 1), 32768, 32))


def symbol(bars, phases):
    """Enclose D on a product of three (cos,sin) rectangles on the circle."""
    require(len(phases) == 3, "need three phase pairs")
    pairs = [(enclose(c).trig(), enclose(s).trig()) for c, s in phases]
    for c, s in pairs:
        norm = c.square() + s.square()
        require(norm.lo <= 1 <= norm.hi, "phase misses the unit circle")
    h = [[Interval(0, 0) for _ in AXES] for _ in AXES]
    for b in bars:
        re, im = Interval(1, 1), Interval(0, 0)
        for n, (c, s) in zip(b.d, pairs):
            if n < 0:
                s = -s
            for _ in range(abs(n)):
                re, im = (re*c - im*s).trig(), (im*c + re*s).trig()
        for i, j in product(AXES, repeat=2):
            h[i][j] += 2*(1 - re)*b.tangent(i, j)
    return h


def box_inertias(bars, phases):
    """Return inertias of Loewner lower and upper matrices, in that order."""
    h = symbol(bars, phases)
    center = [[(z.lo + z.hi)/2 for z in row] for row in h]
    radii = [sum(z.hi - z.lo for z in row)/2 for row in h]
    return tuple(inertia([[center[i][j] + (sign*radii[i] if i == j else 0)
                           for j in AXES] for i in AXES]) for sign in (-1, 1))


def acoustic_tensor(bars):
    """Full gradient tangent C[3*i+p,3*j+r], with no internal site to relax."""
    return [[sum(b.tangent(i, j)*b.d[p]*b.d[r] for b in bars)
             for j, r in product(AXES, repeat=2)] for i, p in product(AXES, repeat=2)]


def acoustic_floor(bars, cut=CUT, a=Q(2, 5)):
    """Certify D >= result |k|^2 I when every cos(k_j) >= cut."""
    require(-1 <= rational(cut) < 1 and rational(a) > 0, "invalid acoustic input")
    c = acoustic_tensor(bars)
    for i in range(9):
        c[i][i] -= a
    require(inertia(c) == (9, 0, 0), "acoustic tensor bound failed")
    remainder = sum(max(abs(b.q), b.k)*b.length2**2 for b in bars)*Q(1, 12)
    floor = a - remainder*15*(1 - cut)
    require(floor > 0, "Taylor bound does not cover this neighbourhood")
    return floor


def transverse_factor(x, y, z, e, z_weight=1):
    """Lower bound on D/2 for z_weight=1. Exact zz entry for z_weight=2048."""
    t2 = (2*x.square() - 1).trig()
    t3 = (x*(4*x.square() - 3)).trig()
    return ((1 - x)*((x - Q(1, 3)).square() - e)
            + (1 - y)*(2 - Q(5, 6)*t2 + t3*Q(1, 4)) + (1 - z)*z_weight)


def check_factorisation(bars, e):
    """Interpolate the scalar prestress polynomial on a unisolvent tensor grid."""
    weights = {b.d: b.q for b in bars}
    require(len(weights) == len(bars) and all(b.k >= b.q for b in bars),
            "non-PSD axial remainder or duplicate direction")
    for b in bars:
        x, y, z = b.d
        require(0 <= x <= 3 and abs(y) <= 1 and 0 <= z <= 1
                and (z == 0 or b == Bar((0, 0, 1), 2048, 1))
                and (x == 0 or weights.get((x, -y, z)) == b.q),
                "wrong reflection orbit, degree or vertical bar")
    require((0, 0, 1) in weights, "missing vertical bar")
    for x, y, z in product((-1, 0, Q(1, 2), 1), (-1, 1), (-1, 1)):
        tx = (1, x, 2*x*x - 1, 4*x**3 - 3*x)
        scalar = sum(q*(1 - tx[i]*y**abs(j)*z**k) for (i, j, k), q in weights.items())
        require(transverse_factor(enclose(x), enclose(y), enclose(z), e)
                == enclose(scalar), "prestress polynomial mismatch")


def stable_cover(e=-LOAD):
    """One acoustic cube plus seven closed cosine boxes cover the 3-torus."""
    bars = lattice(e)
    check_factorisation(bars, e)
    acoustic = acoustic_floor(bars)
    outer, inner = Interval(-1, CUT), Interval(CUT, 1)
    bounds = []
    for box in product((outer, inner), repeat=3):
        if outer in box:
            floor = 2*transverse_factor(*box, e).lo
            require(floor > 0, "unresolved exterior box")
            bounds.append(floor)
    return acoustic, tuple(bounds)


def instability(e=LOAD):
    """Certify a nonempty open unstable set and the inertia at a rational phase."""
    bars = lattice(e)
    check_factorisation(bars, e)
    acoustic_floor(bars)
    x, yz = Interval(Q(17, 50), Q(69, 200)), Interval(1 - Q(1, 2**24), 1)
    upper = 2*transverse_factor(x, yz, yz, e, 2048).hi
    require(upper < 0, "negative box unresolved")
    lower_i, upper_i = box_inertias(bars, WITNESS)
    require(lower_i == upper_i == (2, 1, 0), "incorrect witness inertia")
    return upper, symbol(bars, WITNESS)[2][2].lo


if __name__ == "__main__":
    acoustic, exterior = stable_cover()
    print("STABLE", "acoustic coefficient", acoustic, "exterior floor", min(exterior))
    for detuning in (LOAD/2, LOAD):
        cap, eigenvalue = instability(detuning)
        print("UNSTABLE", detuning, "box upper", cap, "witness eigenvalue", eigenvalue)
