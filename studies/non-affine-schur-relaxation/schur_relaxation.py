#!/usr/bin/env python3
"""Exact-Q non-affine Schur relaxation for periodic spring networks.

Unifies the variational form C_A = (B_e + B_u U)^T diag(s) (B_e + B_u U) / V
with the Schur form C_B = (K_ee - K_eu K_uu^-1 K_ue) / V, where U solves
K_uu U = -K_ue.  Singular internal blocks are classified and disclosed,
never silently pseudoinverted.  The certification path uses only int and
Fraction arithmetic: no floats, no RNG, no bare asserts.
"""

from __future__ import annotations

from fractions import Fraction as F
import argparse
import json
from pathlib import Path
from math import gcd
import sys


class SchurError(Exception):
    """Raised when an exact check or a disclosure gate fails."""


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise SchurError(msg)


def transpose(a):
    return [list(c) for c in zip(*a)]


def mul(a, b):
    bt = transpose(b)
    return [[sum(x * y for x, y in zip(row, col)) for col in bt] for row in a]


def add(a, b):
    return [[x + y for x, y in zip(ra, rb)] for ra, rb in zip(a, b)]


def sub(a, b):
    return [[x - y for x, y in zip(ra, rb)] for ra, rb in zip(a, b)]


def scale(a, f):
    return [[x * f for x in r] for r in a]


def neg(a):
    return [[-x for x in r] for r in a]


def rat_mat(m):
    return [[str(x) for x in r] for r in m]


def int_mat(m):
    require(all(x.denominator == 1 for r in m for x in r), "expected integer matrix")
    return [[int(x) for x in r] for r in m]


def rref(m):
    a = [row[:] for row in m]
    rows = len(a)
    cols = len(a[0]) if a else 0
    pivots, r = [], 0
    for c in range(cols):
        p = next((i for i in range(r, rows) if a[i][c] != 0), None)
        if p is None:
            continue
        a[r], a[p] = a[p], a[r]
        inv = F(1) / a[r][c]
        a[r] = [x * inv for x in a[r]]
        for i in range(rows):
            if i != r and a[i][c] != 0:
                f = a[i][c]
                a[i] = [x - f * y for x, y in zip(a[i], a[r])]
        pivots.append(c)
        r += 1
        if r == rows:
            break
    return a, pivots


def nullspace_int(m):
    a, pivots = rref(m)
    n = len(m[0]) if m else 0
    basis = []
    for fc in [c for c in range(n) if c not in pivots]:
        vec = [F(0)] * n
        vec[fc] = F(1)
        for ri, pc in enumerate(pivots):
            vec[pc] = -a[ri][fc]
        den = 1
        for x in vec:
            den = den * x.denominator // gcd(den, x.denominator)
        iv = [int(x * den) for x in vec]
        g = 0
        for x in iv:
            g = gcd(g, abs(x))
        iv = [x // g for x in iv]
        if next(x for x in iv if x) < 0:
            iv = [-x for x in iv]
        basis.append(iv)
    return basis


def solve_compatible(kuu, rhs):
    n = len(kuu)
    aug = [kuu[i][:] + rhs[i][:] for i in range(n)]
    a, pivots = rref(aug)
    require(all(p < n for p in pivots), "incompatible linear system")
    x = [[F(0)] * len(rhs[0]) for _ in range(n)]
    for ri, pc in enumerate(pivots):
        for j in range(len(rhs[0])):
            x[pc][j] = a[ri][n + j]
    return x


def bareiss_det(m):
    """Fraction-free determinant of an integer matrix."""
    a = [row[:] for row in m]
    n = len(a)
    if n == 0:
        return 1
    sign, prev = 1, 1
    for k in range(n - 1):
        if a[k][k] == 0:
            p = next((i for i in range(k + 1, n) if a[i][k] != 0), None)
            if p is None:
                return 0
            a[k], a[p] = a[p], a[k]
            sign = -sign
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = a[i][j] * a[k][k] - a[i][k] * a[k][j]
                require(num % prev == 0, "bareiss division failed")
                a[i][j] = num // prev
            a[i][k] = 0
        prev = a[k][k]
    return sign * a[n - 1][n - 1]


def inertia(m):
    """Exact Sylvester inertia (pos, neg, zero) by symmetric congruence."""
    require(m == transpose(m), "inertia requires symmetry")
    a = [[F(x) for x in row] for row in m]
    n = len(a)
    pos = neg = zero = 0
    i = 0
    while i < n:
        if a[i][i] == 0:
            d = next((j for j in range(i + 1, n) if a[j][j] != 0), None)
            if d is not None:
                a[i], a[d] = a[d], a[i]
                for row in a:
                    row[i], row[d] = row[d], row[i]
            else:
                off = next(
                    ((j, k) for j in range(i, n) for k in range(j + 1, n) if a[j][k] != 0), None
                )
                if off is None:
                    zero += n - i
                    break
                j, k = off
                for t in range(n):
                    a[j][t] += a[k][t]
                for t in range(n):
                    a[t][j] += a[t][k]
                a[i], a[j] = a[j], a[i]
                for row in a:
                    row[i], row[j] = row[j], row[i]
        piv = a[i][i]
        pos += piv > 0
        neg += piv < 0
        for j in range(i + 1, n):
            f = a[j][i] / piv
            for k in range(i + 1, n):
                a[j][k] -= f * a[i][k]
            a[j][i] = F(0)
        for j in range(i + 1, n):
            a[i][j] = F(0)
        i += 1
    return pos, neg, zero


def shear_pairs(d):
    return [(a, b) for a in range(d) for b in range(a + 1, d)]


def build_framework(dim, cell, nodes, bars, pinned=0):
    """Rows of B_e/B_u use unnormalized bar vectors; s_b = k_b / |ell_b|^2."""
    v = abs(bareiss_det(cell))
    require(v > 0, "degenerate cell")
    slot = {node: s for s, node in enumerate(i for i in range(len(nodes)) if i != pinned)}
    n_u = dim * len(slot)
    pairs = shear_pairs(dim)
    be, bu, s = [], [], []
    for i, j, shift, k in bars:
        ell = [nodes[j][a] + shift[a] - nodes[i][a] for a in range(dim)]
        n2 = sum(x * x for x in ell)
        require(n2 > 0 and k > 0, "bar needs positive length and stiffness")
        row_u = [F(0)] * n_u
        for node, sign in ((j, 1), (i, -1)):
            if node in slot:
                for a in range(dim):
                    row_u[slot[node] * dim + a] += sign * ell[a]
        be.append([F(x * x) for x in ell] + [F(ell[a] * ell[b]) for a, b in pairs])
        bu.append(row_u)
        s.append(F(k) / n2)
    return be, bu, s, v


def blocks(be, bu, s):
    sbu = [[s[t] * x for x in row] for t, row in enumerate(bu)]
    sbe = [[s[t] * x for x in row] for t, row in enumerate(be)]
    return mul(transpose(bu), sbu), mul(transpose(bu), sbe), mul(transpose(be), sbe)


def classify(kuu, kue):
    n_u = len(kuu)
    r = len(rref(kuu)[1])
    if r == n_u:
        return "FULL_RANK_SCHUR", r, []
    basis = nullspace_int(kuu)
    nb = mul(basis, kue)
    compat = all(x == 0 for row in nb for x in row)
    status = "COMPATIBLE_FLOPPY_MODE" if compat else "INCOMPATIBLE_MECHANISM"
    return status, r, basis


def certify(name, dim, be, bu, s, v):
    kuu, kue, kee = blocks(be, bu, s)
    n_u = len(kuu)
    status, r, basis = classify(kuu, kue)
    c_aff = scale(kee, F(1, v))
    rec = {
        "name": name,
        "dim": dim,
        "n_u": n_u,
        "rank_Kuu": r,
        "nullity": n_u - r,
        "nullspace_basis": basis,
        "status": status,
        "volume": v,
        "C_affine": rat_mat(c_aff),
    }
    if status == "INCOMPATIBLE_MECHANISM":
        rec.update({"C_eff_A": None, "C_eff_B": None, "drop": None, "checks": {}})
        return rec
    u = solve_compatible(kuu, neg(kue))
    res = add(be, mul(bu, u))
    sres = [[s[t] * x for x in row] for t, row in enumerate(res)]
    c_a = scale(mul(transpose(res), sres), F(1, v))
    drop = neg(mul(transpose(kue), u))
    c_b = scale(sub(kee, drop), F(1, v))
    delta = sub(c_aff, c_b)
    loss, eff = inertia(delta), inertia(c_b)
    checks = {
        "c_a_equals_c_b": c_a == c_b,
        "drop_psd": loss[1] == 0,
        "eff_psd": eff[1] == 0,
        "equilibrium": mul(kuu, u) == neg(kue),
        "softening": delta == scale(drop, F(1, v)) and loss[1] == 0,
    }
    rec.update(
        {
            "C_eff_A": rat_mat(c_a),
            "C_eff_B": rat_mat(c_b),
            "drop": rat_mat(delta),
            "checks": checks,
            "inertia_drop": loss,
            "inertia_eff": eff,
            "strict_softening": loss == (len(delta), 0, 0),
        }
    )
    return rec


def rounded_integer(x):
    """Nearest binary64 integer for the diagnostic blocks, ties to even."""
    require(x.denominator == 1, "integer diagnostic only")
    step = 1 << max(0, abs(x.numerator).bit_length() - 53)
    q, r = divmod(x.numerator, step)
    return step * (q + (2 * r > step or (2 * r == step and q % 2 == 1)))


def cliff_analysis(be, bu, s, v):
    """Diagnostic only. Round assembled entries before the first Gauss pivot."""
    kuu = int_mat(blocks(be, bu, s)[0])
    rounded = [[rounded_integer(x) for x in row] for row in kuu]
    exact_rank = len(rref(kuu)[1])
    seen = len(rref(rounded)[1])
    return {
        "exact_Kuu": rat_mat(kuu),
        "exact_det_Kuu": str(bareiss_det(kuu)),
        "exact_rank_Kuu": exact_rank,
        "rounded_Kuu": rat_mat(rounded),
        "rounded_det_Kuu": str(bareiss_det(rounded)),
        "rounded_rank_Kuu": seen,
        "rank_loss": seen < exact_rank,
    }


def kagome_bars(kd):
    bars = [
        (0, 1, (0, 0), 1),
        (0, 2, (0, 0), 1),
        (1, 2, (0, 0), 1),
        (0, 2, (-2, -4), 1),
        (0, 1, (2, -4), 1),
        (1, 2, (-4, 0), 1),
    ]
    if kd > 0:
        bars += [(1, 1, (4, 0), kd), (2, 2, (2, 4), kd), (1, 2, (2, -4), kd)]
    return bars


def octet_bars():
    nodes = [(0, 0, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1)]
    bars = []
    for i in range(4):
        for j in range(i + 1, 4):
            for sx in (-2, 0, 2):
                for sy in (-2, 0, 2):
                    for sz in (-2, 0, 2):
                        sh = (sx, sy, sz)
                        ell = [nodes[j][a] + sh[a] - nodes[i][a] for a in range(3)]
                        if sum(x * x for x in ell) == 2:
                            bars.append((i, j, sh, 1))
    return bars


GATE_PROBES = [
    ("probe_full_rank", [[2, 0], [0, 2]], [[1, 0], [0, 1]], "FULL_RANK_SCHUR"),
    ("probe_compatible", [[1, 1], [1, 1]], [[1, 2], [1, 2]], "COMPATIBLE_FLOPPY_MODE"),
    ("probe_incompatible", [[1, 1], [1, 1]], [[1, 0], [0, 0]], "INCOMPATIBLE_MECHANISM"),
]

CONGRUENCE_PS = [
    [[1, 1, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0], [0, 0, 1, 1]],
    [[0, 1, 0, 0], [1, 0, 0, 0], [0, 0, 1, 1], [0, 0, 0, 1]],
]


def frameworks():
    cell2 = [[2, 0], [0, 2]]
    braced = build_framework(
        2,
        cell2,
        [(0, 0), (1, 0), (0, 1)],
        [
            (0, 1, (0, 0), 1),
            (1, 0, (2, 0), 2),
            (0, 2, (0, 0), 1),
            (2, 0, (0, 2), 2),
            (1, 2, (0, 0), 1),
            (2, 1, (0, 2), 1),
            (1, 2, (2, 0), 1),
            (1, 1, (2, 0), 1),
            (2, 2, (0, 2), 1),
        ],
    )
    kag_nodes = [(2, 0), (1, 2), (3, 2)]
    kag_cell = [[4, 0], [2, 4]]
    oct_nodes = [(0, 0, 0), (1, 1, 0), (1, 0, 1), (0, 1, 1)]
    cliff = build_framework(
        2,
        cell2,
        [(0, 0), (1, 1)],
        [(0, 1, (0, 0), 1 << 55), (0, 1, (-2, 0), 1), (0, 1, (0, -2), 1)],
    )
    return [
        ("braced_square_2d", braced, "FULL_RANK_SCHUR"),
        (
            "kagome_kd_0",
            build_framework(2, kag_cell, kag_nodes, kagome_bars(0)),
            "COMPATIBLE_FLOPPY_MODE",
        ),
        ("kagome_kd_1", build_framework(2, kag_cell, kag_nodes, kagome_bars(1)), "FULL_RANK_SCHUR"),
        (
            "kagome_kd_1_1000",
            build_framework(2, kag_cell, kag_nodes, kagome_bars(F(1, 1000))),
            "FULL_RANK_SCHUR",
        ),
        (
            "octet_3d",
            build_framework(3, [[2, 0, 0], [0, 2, 0], [0, 0, 2]], oct_nodes, octet_bars()),
            "FULL_RANK_SCHUR",
        ),
        ("stiff_soft_cliff", cliff, "FULL_RANK_SCHUR"),
    ]


def build_payload():
    # Strict softening is specific to the square. Other cells may retain affine modes.
    specs = frameworks()
    braced, cliff = specs[0][1], specs[-1][1]
    bench, ok = [], True
    for name, fw, expected in specs:
        dim = 3 if name == "octet_3d" else 2
        rec = certify(name, dim, *fw)
        bench.append(rec)
        ok = ok and rec["status"] == expected and all(rec["checks"].values())
    ok = ok and bench[0]["strict_softening"]
    cliff_rec = cliff_analysis(*cliff)
    ok = ok and cliff_rec["rank_loss"]
    congr = []
    for p in CONGRUENCE_PS:
        pf = [[F(x) for x in row] for row in p]
        det_p = bareiss_det(p)
        require(abs(det_p) == 1, "congruence matrix must be unimodular")
        rec = certify("congruence_probe", 2, braced[0], mul(braced[1], pf), braced[2], braced[3])
        kuu, kue, _ = blocks(*braced[:3])
        transformed = blocks(braced[0], mul(braced[1], pf), braced[2])
        require(
            transformed[:2] == (mul(transpose(pf), mul(kuu, pf)), mul(transpose(pf), kue)),
            "congruence mismatch",
        )
        ok = ok and rec["status"] == "FULL_RANK_SCHUR" and all(rec["checks"].values())
        congr.append(
            {
                "P": p,
                "det_P": det_p,
                "status": rec["status"],
                "invariant": rec["C_eff_B"] == bench[0]["C_eff_B"],
            }
        )
        ok = ok and congr[-1]["invariant"]
    probes = []
    for name, kuu, kue, expected in GATE_PROBES:
        status, _, basis = classify(
            [[F(x) for x in r] for r in kuu], [[F(x) for x in r] for r in kue]
        )
        probes.append({"name": name, "status": status, "nullity": len(basis)})
        ok = ok and status == expected
    return {
        "schema": "schur-relaxation-cert/1",
        "all_checks_passed": ok,
        "benchmarks": bench,
        "float64_cliff": cliff_rec,
        "congruence_null": congr,
        "gate_probes": probes,
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()
    payload = build_payload()
    data = (json.dumps(payload, separators=(",", ":"), sort_keys=True) + "\n").encode("ascii")
    if args.out:
        args.out.write_bytes(data)
    else:
        sys.stdout.buffer.write(data)
    return 0 if payload["all_checks_passed"] else 1


if __name__ == "__main__":
    sys.exit(main())
