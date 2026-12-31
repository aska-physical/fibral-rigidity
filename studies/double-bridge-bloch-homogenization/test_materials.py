"""Independent Cartesian assembly, algebraic controls and matched-budget comparisons."""
from fractions import Fraction as Q
import hashlib
from pathlib import Path
import sys
import unittest

import sympy as sp
from sympy.polys.matrices import DomainMatrix

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from materials import (Box, cell, escape_polynomial, exclude_equal_extra, hs,
                       isotropic, obstruction, pressure, response, shell)


def direct(kind, t, alpha, beta):
    """Full nodal Hessian from Cartesian coordinates, independent of symmetry reduction."""
    n = 21 if kind == 'spokes' else 18
    h = sp.zeros(n+6)
    e = sp.eye(3)
    volume = 0

    def bar(i, s, j, r, shift, area):
        nonlocal h, volume
        d = r*t*e[:, j] + 2*shift - s*t*e[:, i]
        length = sp.sqrt(d.dot(d))
        row = sp.zeros(n+6, 1)
        for k in range(3):
            row[3*(2*i+(s+1)//2)+k] -= d[k]
            row[3*(2*j+(r+1)//2)+k] += d[k]
        for k, (a, b) in enumerate(((0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2))):
            row[n+k] = d[a]*d[b]
        h += row*row.T*area/length**3
        volume += area*length

    for i in range(3):
        bar(i, 1, i, -1, e[:, i], alpha)
        if kind == 'spokes':
            for s in (-1, 1):
                row = sp.zeros(n+6, 1)
                row[3*(2*i+(s+1)//2)+i] = s*t
                row[18+i] = -s*t
                row[n+i] = t*t
                h += row*row.T/t**3
                volume += t
        for j in range(3):
            if i == j:
                continue
            for s in (-1, 1):
                for r in (-1, 1):
                    if i < j:
                        bar(i, s, j, r, sp.zeros(3, 1), 1)
                        if kind in ('extra', 'spokes') or kind == 'half' and r == -1:
                            bar(i, s, j, r, s*e[:, i]-r*e[:, j], beta)
                    if kind in ('double', 'extra', 'spokes'):
                        bar(i, s, j, r, s*e[:, i], beta)

    # Row-reduction uses any independent displacement columns, dropping only gauges.
    rows, pivots = DomainMatrix.from_Matrix(h[:n, :], extension=True).rref()
    if any(p >= n for p in pivots):
        raise ArithmeticError("inconsistent normal equations")
    U = sp.zeros(n, 6)
    reduced = rows.to_Matrix()
    for j, p in enumerate(pivots):
        U[p, :] = -reduced[j, n:]
    return (h[n:, n:] + h[n:, :n]*U)/volume


class Materials(unittest.TestCase):
    def test_full_hessian(self):
        for kind in ('none', 'half', 'double', 'extra', 'spokes'):
            t = sp.Rational(10, 17)
            c = cell(kind, t, 2, 3)
            raw = direct(kind, t, 2, 3)
            self.assertEqual((raw-c.C).applyfunc(sp.cancel), sp.zeros(6))
            self.assertEqual(c.C[:3, 3:], sp.zeros(3))
            self.assertFalse(c.C.has(sp.Float))
            self.assertGreater(c.K, 0)
            self.assertGreater(c.C[0, 0], c.C[0, 1])
            self.assertEqual(bool(c.C[3, 3] > 0), kind != 'none')

    def test_obstructions(self):
        obstruction()
        exclude_equal_extra()
        self.assertLess(8/(sp.sqrt(8)*(36*sp.sqrt(2)+6)), Q(53, 1000))
        self.assertEqual(escape_polynomial().degree(), 2)

    def test_matched_budget(self):
        # The K13D2U and epoxy inputs are part of this conditional model.
        data = HERE.parents[1] / 'data' / 'carbon_fibers.json'
        self.assertEqual(hashlib.sha256(data.read_bytes()).hexdigest(),
                         'a1d6346588061781b951d869928012841c30ace1181fb12e6772167e2d2ecbdf')
        s = sp.sqrt(2)
        for kind, k, g, p in [
            ('none', (6+4*s)/135, (3+2*s)/450, (1+s)/15),
            ('half', (1208+428*s)/18081, (74687+24821*s)/2057790, (20+6*s)/123)
        ]:
            c = cell(kind, 2-s)
            for actual, target in [(c.K, k), (c.GH, g), (c.P, 350*p)]:
                self.assertEqual(sp.cancel(actual-target), 0)
            self.assertLess(k, Q(101, 1000))
            self.assertLess(g, Q(54, 1000))
            self.assertLess(350*p, 82)
            if kind == 'half':
                self.assertGreater(g, Q(53, 1000))
            d = response(kind, 2-Box(2).sqrt(), Box(1), Box(1))
            self.assertLess(pressure(d).hi, 82)
            self.assertLess(pressure(d, Q(99, 100)).hi, 53)
        self.assertEqual(hs(), (Q(400, 1221), Q(110, 533)))
        self.assertGreater(shell(Q(19, 21)).lo, 350)
        self.assertLess(shell(Q(99, 100)).hi, Q('226.68'))
        self.assertGreater(shell(Q(99, 100)).lo, Q('226.67'))

    def test_crossings(self):
        for kind, left, limits in [
            ('double', 89993456, ('0.1094927', '0.1094928', '0.0443615', '0.0443617',
                                  '58.7043', '58.7044', '38.0194', '38.0196')),
            ('extra', 53942444, ('0.11079504', '0.11079506', '0.05407413', '0.05407414',
                                 '106.82170', '106.82172', '69.18241', '69.18242')),
            ('spokes', 67711060, ('0.10877375', '0.10877377', '0.06134918', '0.06134920',
                                  '93.21709', '93.21712', '60.37146', '60.37148'))
        ]:
            d = isotropic(kind, Q(left, 10**8), Q(left+1, 10**8))
            for v, low, high in zip((d.K, d.G, pressure(d), pressure(d, Q(99, 100))),
                                    limits[::2], limits[1::2], strict=True):
                self.assertGreater(v.lo, Q(low))
                self.assertLess(v.hi, Q(high))
            if kind in ('spokes', 'extra'):
                f = d.members[1][2]
                self.assertTrue(all(v.hi < f.lo or (v.lo, v.hi) == (f.lo, f.hi)
                                    for _, _, v in d.members))
                base = cell('half', 2-sp.sqrt(2))
                gains = (1084, 1149, 1150) if kind == 'spokes' else (1104, 1013, 1317)
                for actual, bound, ref in zip((d.K, d.G, pressure(d)), gains,
                                              (base.K, base.GH, base.P), strict=True):
                    self.assertGreater(sp.Rational(actual.lo)*1000, bound*ref)
            self.assertLess(d.K.hi, hs()[0])
            self.assertLess(d.G.hi, hs()[1])

    def test_reject(self):
        for fn, args in [
            (cell, ('half', 0)), (cell, ('extra', Q(1, 2), -1)),
            (cell, ('double', 0.5)), (Box, (0.5,)), (shell, (Q(4, 5),)),
            (isotropic, ('spokes', Q(1, 2), Q(3, 5))),
            (pressure, (response('double', Box(Q(1, 2)), Box(1), Box(Q(1, 10**6))),)),
        ]:
            with self.assertRaises(ValueError):
                fn(*args)


if __name__ == '__main__':
    unittest.main()
