"""Continuum Schur complements and rational enclosures for reflected bridge designs."""
from collections import namedtuple
from fractions import Fraction as Q
from math import isqrt

import sympy as sp


def require(ok, message):
    if not ok:
        raise ValueError(message)


class Box:
    """Closed rational interval. Only positive divisors are needed here."""

    def __init__(self, lo, hi=None):
        if hi is None:
            hi = lo
        require(all(type(i) in (int, Q) for i in (lo, hi)) and lo <= hi, "invalid interval")
        self.lo, self.hi = Q(lo), Q(hi)

    def __add__(self, other):
        other = box(other)
        return Box(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        other = box(other)
        ends = [x * y for x in (self.lo, self.hi) for y in (other.lo, other.hi)]
        return Box(min(ends), max(ends))

    __rmul__ = __mul__

    def __truediv__(self, other):
        other = box(other)
        require(other.lo > 0, "nonpositive denominator")
        return self * Box(1 / other.hi, 1 / other.lo)

    def __rtruediv__(self, other):
        return box(other) / self

    def __pow__(self, power):
        require(power == 2, "expected a square")
        return self * self

    def sqrt(self):
        N = 10**18

        def down(q):
            return isqrt(q.numerator * N * N // q.denominator)

        return Box(Q(down(self.lo), N), Q(down(self.hi) + 1, N))


def box(x):
    return x if isinstance(x, Box) else Box(x)


# D = C11-C12, G = C44. Each member triple is (relative area, length,
# compressive strain under unit macroscopic hydrostatic compression).
Response = namedtuple('Response', 'K D G volume members')
Cell = namedtuple('Cell', 'C K GV GR GH Z P')


def response(kind, t, alpha, beta):
    """Eliminate internal nodes by symmetry. Works also on interval inputs."""
    require(kind in ('none', 'half', 'double', 'extra', 'spokes'), "unknown geometry")
    if isinstance(t, Box):
        alpha, beta = box(alpha), box(beta)
        require(0 < t.lo <= t.hi < 1 and alpha.lo > 0 and beta.lo > 0, "invalid design box")
        root = Box.sqrt
    else:
        require(all(type(v) in (int, Q) or isinstance(v, sp.Expr) and not v.has(sp.Float)
                    for v in (t, alpha, beta)), "expected exact parameters")
        t, alpha, beta = map(sp.sympify, (t, alpha, beta))
        root = sp.sqrt
    s = root(t*0 + 2)
    x = 1/(t*s)
    z = alpha/(2*(1-t))
    skew = kind in ('double', 'extra', 'spokes')
    if skew:
        L = root((2-t)**2 + t**2)
        a, b, w = (2-t)/L, t/L, beta/L
    else:
        L = a = b = w = 0
    T = (2-t)*s
    u = beta/T if kind in ('half', 'extra', 'spokes') else 0
    v = x*u/(2*x+u) if kind == 'half' else u
    V = 12*t*s + 6*(1-t)*alpha + 24*L*beta + {'half': 6, 'extra': 12, 'spokes': 12}.get(kind, 0)*T*beta

    j = t*0
    if kind == 'spokes':
        V = V + 6*t
        j = 1/t

    f = z + 4*w*a*(a-b) + 4*v
    y = f/(2*x + j/2 + z + 2*w*(a-b)**2 + 2*v)
    K = 4*(z + 8*w*a*a + 8*v - f*y)/(3*V)
    D = (4*z + 32*w*a*a + 8*v
         - (4*z + 16*w*a*a + 8*w*a*b + 4*v)**2/(2*x + 2*j + 4*z + 8*w*(1+a*b) + 2*v))/V
    G = 8*(w*b*b + v - (v-w*b*(a-b))**2/(x + w*(a-b)**2 + v))/V

    bars = [(alpha, 2*(1-t), (1-y)/(1-t))]
    if kind == 'half':
        bars.extend([(1, t*s, 2*(x*y+u)/((2*x+u)*t)),
                     (1, t*s, 2*((x+u)*y-u)/((2*x+u)*t)),
                     (beta, T, 2*x*(2-y)/((2*x+u)*(2-t)))])
    else:
        bars.append((1, t*s, y/t))
    if skew:
        bars.append((beta, L, (2*a-(a-b)*y)/L))
    if kind == 'spokes':
        bars.append((1, t, y/t))
    if kind in ('extra', 'spokes'):
        bars.append((beta, T, (2-y)/(2-t)))
    return Response(K, D, G, V, bars)


def cell(kind, t, alpha=1, beta=1):
    """Exact tensor and kink-only specific pressure. See pressure() for tube checks."""
    for v in (t, alpha, beta):
        require(type(v) in (int, Q) or isinstance(v, sp.Expr) and v.is_algebraic,
                "expected exact algebraic parameters")
    require(0 < t < 1 and alpha > 0 and beta > 0, "inadmissible geometry")
    K, D, G, _, bars = response(kind, t, alpha, beta)
    C = sp.diag(D*sp.eye(3) + (K-D/3)*sp.ones(3), G*sp.eye(3))
    GV = (D+3*G)/5
    GR = 5*D*G/(4*G+3*D)
    return Cell(C, K, GV, GR, (GV+GR)/2, 2*G/D, 1050*K/max(row[2] for row in bars))


def hs():
    """Solid/void HS reference per relative density and E1, isotropic nu=3/10."""
    k, g, p = Q(5, 6), Q(5, 13), Q(1, 20)
    return (4*k*g/(4*g+3*k*(1-p)),
            g*(9*k+8*g)/(9*k+8*g+6*(k+2*g)*(1-p)))


def shell(eta):
    """Enclose the repository's knocked-down orthotropic shell estimate in MPa."""
    require(type(eta) is Q and 0 < eta < 1, "invalid radius ratio")
    r = (1+eta)/(2*(1-eta))
    require(10 <= r <= 256, "outside thin-wall or exponential certificate range")
    x = Box(r).sqrt()/16
    # Alternating Taylor bounds for exp(-x), x <= 1.
    total = term = Box(1)
    for j in range(1, 16):
        term = -term*x/j
        total = total + term
    exp = Box(total.lo, (total-term).hi)
    factor = Box(562400*8000/(3*(1-Q(9, 100)*8000/562400))).sqrt()
    return (99+901*exp)*factor/(1000*r)


def pressure(data, eta=Q(19, 21)):
    """Bound specific pressure by comparing all three member caps at rho=1/20."""
    kd = shell(eta)
    limit = Box(min(350, kd.lo), min(350, kd.hi))
    factors = []
    for area, length, strain in data.members:
        # Use pi > 3. The Euler cap must clear both candidate active limits.
        A = Q(2, 5)*area/data.volume
        euler = 3*562400*A*(1+eta**2)/(4*length**2*(1-eta**2))
        require(euler.lo > limit.hi and strain.lo > 0, "unresolved Euler or strain")
        factors.append(strain)
    return 3*data.K*limit/Box(max(f.lo for f in factors), max(f.hi for f in factors))


def isotropic(kind, left, right):
    """Bracket existence by opposite signs. Return enclosures valid on the whole interval."""
    def evaluate(value):
        if kind in ('double', 'spokes'):
            return response(kind, value, Box(1), Box(1))
        require(kind == 'extra', "unknown isotropy case")
        return response(kind, Box(Q(10, 17)), value, value)

    def residual(value):
        d = evaluate(Box(value))
        return d.D - 2*d.G

    require(residual(left).lo > 0 and residual(right).hi < 0, "unproved crossing")
    return evaluate(Box(left, right))


def obstruction():
    """Symbolic elimination of the trial-energies parameter W. See MATERIALS.md."""
    p, W = sp.symbols('p W')
    r = 1+p
    R = 1+r**2
    A = sp.expand(21*(r+1)**2*(R+4*W*(R-r))-96*R*(1+R*W))
    B = sp.expand(21*(r+1)**2*W-12*R*(1+R*W))
    a, b = A.coeff(W), B.coeff(W)
    require(a == -12*p**4+36*p**3-12*p**2-96*p-48, "normal slope")
    require(b == -12*p**4-48*p**3-75*p**2-12*p+36, "shear slope")
    require(sp.expand(A*b-B*a+63*(p+2)**3*R*(4*p**3+8*p**2-7*p+2)) == 0,
            "trial bound resultant")


def escape_polynomial():
    """The unique positive common external area at t=10/17 giving isotropy."""
    h = sp.symbols('h')
    d = response('extra', sp.Rational(10, 17), h, h)
    num, den = sp.cancel((d.D-2*d.G)*d.volume/h).as_numer_denom()
    poly = sp.Poly(num, h)
    require(poly.degree() == 2 and poly.LC()*poly.TC() < 0, "lost opposite root signs")
    require(all(c > 0 for c in sp.Poly(den, h).all_coeffs()), "possible positive pole")
    return poly


def equal_extra(t):
    """Regular form of D,G at equal area, extending continuously to both endpoints."""
    s = (0*t + 2).sqrt()
    L = ((2-t)**2+t**2).sqrt()
    a, b = (2-t)/L, t/L
    w, v = 1/L, 1/((2-t)*s)
    V = 24*s + 6*(1-t) + 24*L
    B = 32*w*a*a + 8*v
    C = 16*w*a*a + 8*w*a*b + 4*v
    F = 8*w*(1+a*b) + 2*v
    D = ((2+B*(1-t))*(s+t*F) + t*(2*(B-2*C)-(1-t)*C**2))/((1-t)*(s+t*F)+2*t)
    G = 8*(w*b*b+v-t*(v-w*b*(a-b))**2/(1/s+t*(w*(a-b)**2+v)))
    return D/V, G/V


def exclude_equal_extra():
    """An isotropic all-equal extra-orbit cell has specific G below 53/1000."""
    stack = [Box(0, 1)]
    while stack:
        t = stack.pop()
        if t.hi-t.lo <= Q(1, 4):
            D, G = equal_extra(t)
            if G.hi < Q(53, 1000) or D.hi < 2*G.lo or D.lo > 2*G.hi:
                continue
        require(t.hi-t.lo > Q(1, 4096), "unresolved isotropic cell")
        m = (t.hi+t.lo)/2
        stack.extend([Box(t.lo, m), Box(m, t.hi)])
