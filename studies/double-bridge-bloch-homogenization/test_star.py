"""Exact comparison cell with eight body diagonals and three axial orbits."""

import sys
import unittest
from fractions import Fraction as Q
from itertools import product
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import materials

R = sp.Rational
SIGNS = list(product((-1, 1), repeat=3))


def relaxed(r):
    # Pin A. Unknowns are B's periodic correction and six engineering strains.
    h = sp.zeros(9)
    for signs in SIGNS:
        x, y, z = [R(s, 2) for s in signs]
        row = sp.Matrix([x, y, z, x*x, y*y, z*z, x*y, x*z, y*z])
        h += R(4, 3)*row*row.T
    h[3:6, 3:6] += r*sp.eye(3)
    p, b = h[:3, :3], h[:3, 3:]
    return p, b, (h[3:, 3:] - b.T*p.inv()*b)/(6 + 3*r)


class TestStar(unittest.TestCase):
    def test_exact_relaxation(self):
        r = sp.Symbol("r", positive=True)
        p, b, c = relaxed(r)
        self.assertEqual(p, R(8, 3)*sp.eye(3))
        self.assertEqual(b, sp.zeros(3, 6))
        self.assertEqual(sp.cancel(c[0, 0]-c[0, 1]-2*c[3, 3]-(r-R(4, 3))/(6+3*r)), 0)
        target = sp.diag(2*sp.eye(3) + sp.ones(3), sp.eye(3))/15
        self.assertEqual(c.subs(r, R(4, 3)), target)
        self.assertEqual(target.rank(), 6)
        self.assertEqual(sp.trace(target[:3, :3]) + 2*sp.trace(target[3:, 3:]), 1)
        self.assertNotEqual(c.subs(r, sp.sqrt(3)/2), target)

    def test_projected_traces(self):
        x, y, z = sp.symbols("x y z", real=True)
        m = sp.Matrix([x*x, y*y, z*z, sp.sqrt(2)*x*y, sp.sqrt(2)*x*z, sp.sqrt(2)*y*z])
        dilation = sp.Matrix([1, 1, 1, 0, 0, 0])/sp.sqrt(3)
        self.assertEqual(sp.expand(m.dot(m) - (x*x + y*y + z*z)**2), 0)
        self.assertEqual(sp.expand(m.dot(dilation)**2 - m.dot(m)/3), 0)

    def test_pressure_and_baselines(self):
        # The smaller A/L² exceeds 1/200, pi exceeds 3 and R/t=10.
        self.assertGreater(R(3*562400, 4*200)*(21**2+19**2)/(21**2-19**2), 350)
        self.assertGreater(materials.shell(Q(19, 21)).lo, 350)
        k, g, pressure = R(1, 9), R(1, 15), R(350, 3)
        kh, gh = materials.hs()
        self.assertEqual((k/kh, g/gh), (R(407, 1200), R(533, 1650)))
        for kind in ("none", "half"):
            base = materials.cell(kind, 2 - sp.sqrt(2))
            for cap, value in zip((k, g, pressure), (base.K, base.GH, base.P)):
                self.assertTrue(sp.cancel(cap-value).is_positive)

    def test_tight_optical_floor(self):
        def bloch(phase):
            h = sp.zeros(6)
            for s in SIGNS:
                factor = sp.prod(z for z, sign in zip(phase, s) if sign < 0)
                v = sp.Matrix([*s, *(-factor*i for i in s)])
                u = sp.Matrix([*s, *(-sp.Integer(i)/factor for i in s)])
                h += v*u.T/3
            for i, z in enumerate(phase):
                h[i, i] += R(4, 3)*(1-z)*(1-sp.Integer(1)/z)
            return h
        phases = sp.symbols("x y z", nonzero=True)
        self.assertEqual(bloch(phases)[3:, 3:], R(8, 3)*sp.eye(3))
        self.assertEqual(bloch((1, 1, 1)).eigenvals(), {0: 3, R(16, 3): 3})
        self.assertEqual(bloch((-1, 1, 1)).eigenvals(), {R(8, 3): 5, 8: 1})
        for phase in product((-1, 1), repeat=3):
            h = bloch(phase)
            self.assertEqual(h[3:, 3:], R(8, 3)*sp.eye(3))
            self.assertEqual(h.rank(), 3 if phase == (1, 1, 1) else 6)


if __name__ == "__main__":
    unittest.main()
