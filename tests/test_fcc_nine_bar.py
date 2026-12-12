"""Check the existing periodic solver on a moving-pin FCC cell at zero wave vector.

Exact construction and tensor, sections 3–4 of the Foundation-0 research note:
https://github.com/Foundation-0/incentre-lattices/blob/2425547ae2f45db45ceb5a89c5af696662f46bc9/results/bulk-shear/PROOF.md
Run with python3 -I -B -O tests/test_fcc_nine_bar.py. No network or second repo needed.
"""

from itertools import combinations
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import verify


# Solver engineering order xx, yy, zz, xy, xz, yz. The yz couplings test ordering.
REFERENCE = np.array([
    [42, 31, 31, 0, 0, -6],
    [31, 43, 30, 0, 0,  3],
    [31, 30, 43, 0, 0,  3],
    [ 0,  0,  0, 13, 0, 0],
    [ 0,  0,  0, 0, 13, 0],
    [-6,  3,  3, 0, 0, 12],
]) / 312
DILATION = np.array([1., 1., 1., 0., 0., 0.])
TOL = 1e-11


def solve(*, drop_outer=False, double_arm=False):
    # All four terminals are periodic images of site 0. Site 1 is free to move.
    b = np.array([[0., 0., 0.], [0., 1., 1.], [1., 0., 1.], [1., 1., 0.]])
    coords = np.array([b[0], [2/3, 1/2, 1/2]])
    bars = []
    for i, j in combinations(range(4), 2):
        if (i, j) == (2, 3) or (drop_outer and (i, j) == (0, 1)):
            continue
        k = 3/16 if (i, j) == (0, 1) else 1/8
        bars.append((0, 0, b[j] - b[i], k))
    for i in range(4):
        k = 3/8 if i < 2 else 3/4
        bars.append((1, 0, b[i], 2*k if double_arm and i == 3 else k))

    # Convert k = EA/L to EA, including a common rescaling to the same budget
    # for the reference and both controls. Raw sum(EA L) is 3 for the reference.
    lengths = [float(np.linalg.norm(coords[j] + shift - coords[i]))
               for i, j, shift, _ in bars]
    budget = sum(bar[3]*length**2 for bar, length in zip(bars, lengths))
    members = [(i, j, shift, 3*k*length/budget)
               for (i, j, shift, k), length in zip(bars, lengths)]
    # Cartesian shifts carry the true lattice. cell_edge enters only via its cube.
    volume = abs(float(np.linalg.det(b[1:])))
    c, density = verify.homogenize_periodic_truss(3, coords, members, volume**(1/3))
    verify.require(abs(density - 1.5) < TOL, "material budget changed")
    return c/density


def check_response(c):
    verify.require(abs(DILATION @ c @ DILATION - 1) < TOL, "bulk gap")
    verify.require(np.linalg.eigvalsh(c)[0] > TOL, "mixed zero mode")
    verify.require(np.max(np.abs(c - REFERENCE)) < TOL, "tensor mismatch")


class TestNineBarFCC(unittest.TestCase):
    def test_relaxed_tensor(self):
        c = solve()
        check_response(c)
        # The bulk eigenvalue 1/3 exceeds all five deviatoric Kelvin eigenvalues.
        kelvin = np.diag([1., 1., 1.] + [np.sqrt(2.)]*3)
        weakest = np.linalg.eigvalsh(kelvin @ c @ kelvin)[0]
        self.assertAlmostEqual(weakest, (35 - np.sqrt(601))/624, delta=TOL)

    def test_unequal_arm_breaks_dilation_equilibrium(self):
        c = solve(double_arm=True)
        self.assertLess(DILATION @ c @ DILATION, 1 - TOL)
        with self.assertRaisesRegex(verify.CheckFailure, "bulk gap"):
            check_response(c)

    def test_outer_bar_loss_evades_pure_shear_check(self):
        c = solve(drop_outer=True)
        # A basis of all five trace-free strains still gives a positive form.
        dev = np.eye(6)[1:]
        dev[0, 0] = dev[1, 0] = -1
        self.assertGreater(np.linalg.eigvalsh(dev @ c @ dev.T)[0], TOL)
        mixed = np.array([-3., 3., 3., 0., 0., 10.])
        self.assertLess(np.linalg.norm(c @ mixed), TOL)
        with self.assertRaisesRegex(verify.CheckFailure, "mixed zero mode"):
            check_response(c)


if __name__ == "__main__":
    unittest.main()
