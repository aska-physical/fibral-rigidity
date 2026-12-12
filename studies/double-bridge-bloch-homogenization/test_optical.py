"""Exact patch algebra, sharpness controls and floating Bloch comparisons."""
import sys
import unittest
from dataclasses import replace
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parent))
import optical as op
from materials import Box, isotropic


def grid(cell, n=32):
    # Accumulate coefficients once, then evaluate one plane at a time.
    coeff = {}
    for i, j, shift, v, w in op.bars(cell):
        a, b = slice(3*i, 3*i+3), slice(3*j, 3*j+3)
        m = float(w)*np.outer(np.array(v, float), np.array(v, float))
        c = coeff.setdefault((0, 0, 0), np.zeros((18, 18)))
        c[a, a] += m
        c[b, b] += m
        coeff.setdefault(shift, np.zeros_like(c))[a, b] -= m
        coeff.setdefault(tuple(-x for x in shift), np.zeros_like(c))[b, a] -= m
    count = n*n
    plane = np.indices((1, n, n)).reshape(3, -1).T
    matrices = np.array(list(coeff.values())).reshape(len(coeff), -1)
    best = np.inf
    for x in range(n):
        plane[:, 0] = x
        phases = np.exp((2j*np.pi/n)*(plane @ np.array(list(coeff)).T))
        d = (phases @ matrices).reshape(count, 18, 18)
        eig = np.linalg.eigvalsh(d)
        if not np.isfinite(eig).all() or eig.min() < -1e-11:
            raise ValueError("invalid elastic grid")
        best = min(best, float(eig[:, 3].min()))
    return best


def spoke_floor():
    # Uniform on a whole rational bracket including the isotropic root.
    lo, hi = Q(67711060, 10**8), Q(67711061, 10**8)
    isotropic("spokes", lo, hi)
    t = Box(lo, hi)
    length = ((2-t)**2+t**2).sqrt()
    p, q = (2-t)/length, t/length
    r, w = 2*p*q, 2*t*Box(2).sqrt()/length
    u, d, v = op.moments(p, q)
    a = w*(1-r)
    base = d*(1-1/(4-a))/(1-a)
    slope = (u+v*(1-2/(4-a)))/(1-a)
    op.require((2*(1-r)*slope).hi < (r*base).lo, "phase maximum")
    return a/(1+w*base/(1-r))/2


class Optical(unittest.TestCase):
    def test_patch(self):
        for name, cell in op.CELLS.items():
            op.check_patch(cell)
            one, two = op.floor(cell, False), op.floor(cell)
            if name == "pore":
                self.assertEqual((one, two), (0, 0))
                self.assertEqual(op.symbol(cell, (1,)*3).rank(), 12)
                continue
            expected = ((Q(49, 676), Q(9121, 109512)) if name == "extra"
                        else (Q(1, 100), Q(199, 17400)))
            self.assertEqual((one, two), expected)
            projected = op.floor(cell, radius=3)
            self.assertEqual(projected, Q(47285, 538096) if name == "extra" else Q(149, 12400))
            self.assertGreater(projected, two)
            self.assertGreater(two, one)
            w = min(cell.weights)*(2 if cell.reverse else 1)
            a = w*(1-2*cell.p*cell.q)
            m = w**2*op.moments(cell.p, cell.q)[1]
            # Even a one-endpoint test which pays no shift cost cannot match it.
            self.assertGreater(two, a/(1+m/a))
            self.assertEqual(op.critical(m, (2-a)*m, a*(a/two-1), 4-a), 1-a)
        self.assertGreater(spoke_floor().lo, Q(37, 1000))
        # Lower the external springs to the rational minorant in the table.
        t, beta = Q(10, 17), Q(53942444, 10**8)
        internal = t*Box(2).sqrt()
        self.assertGreater((beta*internal/(2*(1-t))).lo, Q(1, 2))
        self.assertGreater((beta*internal/Q(26, 17)).lo, Q(1, 4))
        self.assertGreater(beta*t/(2-t), Q(1, 5))

    def test_exact_samples_and_grid(self):
        for name, cell in op.CELLS.items():
            lower = op.floor(cell, radius=3)
            ceilings = []
            for phase in op.POINTS.values():
                exact, lo, hi = op.fourth(cell, phase)
                self.assertLessEqual(lo, exact)
                self.assertLessEqual(exact, hi)
                self.assertGreaterEqual(lo, lower)
                ceilings.append(float(hi))
            measured = grid(cell)
            self.assertGreaterEqual(measured, float(lower)-1e-11)
            self.assertLessEqual(measured, min(ceilings)+1e-11)
            print(name, "grid minimum %.8f" % measured)

    def test_limits(self):
        # Second moment saturated on {g,M}, no improvement on g alone.
        for high in (0, 1, 3):
            m, second, scale = Q(1+high), Q(1+4*high), Q(1)+Q(high, 4)
            self.assertEqual(op.critical(m, second, scale, 4), 1)
            self.assertEqual(m/scale == 1, high == 0)
        with self.assertRaises(ValueError):
            op.critical(4, 16, 1, 4)
        with self.assertRaises(ValueError):
            op.floor(op.CELLS["double"], radius=2)
        # At p=q the axial bridge length would vanish.
        x = sp.sqrt(2)/2
        with self.assertRaises(ValueError):
            replace(op.CELLS["double"], p=x, q=x)
        with self.assertRaises(ValueError):
            replace(op.CELLS["double"], weights=(0.25,)*3)
        with self.assertRaises(ValueError):
            op.floor(replace(op.CELLS["cyclic"], weights=(30,)*3))
        # Removing a whole plane destroys the optical floor at Gamma.
        cut = replace(op.CELLS["double"], weights=(0, Q(1, 4), Q(1, 4)))
        self.assertEqual(op.floor(cut), 0)
        self.assertEqual(op.fourth(cut, (1,)*3)[0], 0)


if __name__ == "__main__":
    unittest.main()
