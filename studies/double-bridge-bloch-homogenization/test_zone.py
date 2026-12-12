"""Independent floating samples and exact sign, coverage and mutation tests."""

import ast
import sys
from itertools import combinations
from math import gcd
import unittest
from dataclasses import replace
from fractions import Fraction as Q
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import zone as z


def sampled(bars, k):
    matrix = np.zeros((len(k), 3, 3))
    for b in bars:
        d = np.array(b.d)
        n = d / np.linalg.norm(d)
        axial = np.outer(n, n)
        tangent = float(b.k)*axial + float(b.q)*(np.eye(3) - axial)
        matrix += (2 - 2*np.cos(k @ d))[:, None, None]*tangent
    return np.linalg.eigvalsh(matrix)[:, 0]


def grid_minimum(n, e, build=z.lattice):
    # Gamma is the first row. Each other point is included once, modulo 2 pi.
    k = np.indices((n, n, n)).reshape(3, -1).T[1:]*(2*np.pi/n)
    return float(sampled(build(e), k).min())


class TestZone(unittest.TestCase):
    def test_phase_and_inertia_guards(self):
        self.assertEqual(z.inertia([[0, 2, 0], [2, 0, 0], [0, 0, 0]]), (1, 1, 1))
        self.assertEqual(z.inertia([[0, 2, 1], [2, 0, 1], [1, 1, 0]]), (1, 2, 0))
        self.assertEqual(z.inertia([[0, 2], [2, -1]]), (1, 1, 0))
        for bad in ([[0, 1], [0, 1]], [[0.0]], [[True]], [], [[1, 2]]):
            with self.assertRaises(ValueError):
                z.inertia(bad)
        for bad in ((0, 0), (1, 1), (1, 0.0)):
            with self.assertRaises(ValueError):
                z.symbol(z.lattice(0), (bad,)*3)
        with self.assertRaises(ValueError):
            z.Interval(1, 0)
        tree = ast.parse(Path(z.__file__).read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            self.assertNotIsInstance(node, ast.Assert)
            if isinstance(node, ast.Constant):
                self.assertNotIsInstance(node.value, (float, complex))

    def test_acoustic_and_exterior(self):
        bars = z.lattice(-z.LOAD)
        self.assertEqual(z.box_inertias(bars, ((1, 0),)*3), ((0, 0, 3),)*2)
        a, bounds = z.stable_cover()
        self.assertEqual((a, len(bounds), min(bounds)), (Q(10059, 40960), 7, Q(1, 2**31)))
        with self.assertRaisesRegex(ValueError, "Taylor"):
            z.acoustic_floor(bars, cut=0)
        with self.assertRaisesRegex(ValueError, "acoustic tensor"):
            z.acoustic_floor(bars, a=1)
        for e in (0, z.LOAD):
            with self.assertRaisesRegex(ValueError, "unresolved"):
                z.stable_cover(e)
        with self.assertRaisesRegex(ValueError, "unresolved"):
            z.instability(-z.LOAD)
        # Preserve the axial terms but break either a reflection or a coefficient.
        for i in (3, 0):
            altered = list(bars)
            altered[i] = replace(bars[i], q=bars[i].q + Q(1, 10**12))
            with self.assertRaises(ValueError):
                z.check_factorisation(altered, -z.LOAD)

    def test_off_grid(self):
        for e, lam in ((z.LOAD, -Q(8987825, 7621514496)),
                       (z.LOAD/2, -Q(8185009, 15243028992))):
            upper, eig = z.instability(e)
            self.assertLessEqual(eig, upper)
            self.assertLess(upper, 0)
            self.assertEqual(eig, lam)
            # Independent, unexpanded trigonometric interval matrix.
            radius = Q(1, 2**30)
            box = [tuple(z.Interval(p-radius, p+radius) for p in cs) for cs in z.WITNESS]
            self.assertEqual(z.box_inertias(z.lattice(e), box), ((2, 1, 0),)*2)
            skew = z.skew_lattice(e)
            self.assertEqual(z.acoustic_floor(skew, a=Q(1, 3)), Q(2551, 12288))
            self.assertEqual(z.symbol(skew, z.WITNESS)[2][2], z.enclose(lam))
            self.assertEqual(z.box_inertias(skew, box), ((2, 1, 0),)*2)
            self.assertEqual(z.box_inertias(z.lattice(-e), box), ((3, 0, 0),)*2)
            k = np.array([[2*np.arctan(7/10), 0, 0]])
            self.assertAlmostEqual(sampled(z.lattice(e), k)[0], float(lam), places=11)

    def test_positive_grids(self):
        # The 32-grid brackets 1/3 between cos(7pi/16) and cos(3pi/8).
        self.assertLess(2, Q(10, 7)**2)
        self.assertGreater((2 - Q(10, 7))/4, Q(3, 8)**2)
        self.assertGreater((2 + Q(7, 5))/4, Q(7, 8)**2)
        self.assertLess(Q(7, 5)**2, 2)
        floor = 2*Q(1, 128)*((Q(3, 8) - Q(1, 3))**2 - z.LOAD)
        self.assertEqual(floor, Q(7, 589824))
        for e, expected in ((z.LOAD, (0.08126616879, 0.00180116896)),
                            (z.LOAD/2, (0.08155219732, 0.00240401717))):
            for n in (8, 16, 32):
                for build in (z.lattice, z.skew_lattice):
                    observed = grid_minimum(n, e, build)
                    self.assertGreater(observed, float(floor))
                    self.assertAlmostEqual(observed, expected[int(n != 8)], places=9)

    def test_skew_geometry_and_bounds(self):
        bars = z.skew_lattice(-Q(1, 2))
        for b, g in combinations(bars, 2):
            minors = [b.d[i]*g.d[j] - b.d[j]*g.d[i] for i, j in combinations(range(3), 2)]
            self.assertEqual(gcd(*minors), 1)
        self.assertEqual(sum(b.length2*b.k for b in bars), 64*2048)
        self.assertLess(-min(Q(b.q, b.k) for b in bars)*562400, 229)
        bound = bars[3].q*Q(1, 2) - abs(bars[1].q) - bars[2].q
        cross = 2*abs(bars[1].q) + 3*bars[2].q
        self.assertGreater(bound/2, cross**2)
        self.assertLess((2 + Q(10, 7))/4, Q(13, 14)**2)
        self.assertLess((1 + Q(13, 14))/2, Q(63, 64)**2)
        self.assertGreater(bound, 12*(abs(bars[1].q) + bars[2].q))

    def test_stress_scale(self):
        # K13D2U, eta = 19/20. Use pi > 3 and sqrt(39/2) < 5.
        bars = z.lattice(z.LOAD)
        self.assertEqual(sum(b.length2 for b in bars), 33)
        stress = -min(b.q for b in bars)*562400/2048
        self.assertLess(stress, 115)
        self.assertEqual([b.length2 for b in bars if b.q < 0], [5, 5])
        eta = Q(19, 20)
        gain = (1 + eta**2)/(1 - eta**2)
        self.assertGreater(Q(3*562400, 4*1280*3)*gain, 350)
        ratio = (1 + eta)/(2*(1 - eta))
        self.assertEqual(ratio, Q(39, 2))
        gamma_min = 1 - Q(901, 1000)*Q(5, 16)
        self.assertGreater(gamma_min**2 * 562400*8000/(3*ratio**2), 350**2)


if __name__ == "__main__":
    unittest.main()
