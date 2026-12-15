"""Independent identities, exact parity, and optimized semantic mutation tests."""

from fractions import Fraction as F
from itertools import combinations
import importlib.util
import json
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "schur_relaxation.py"
CERT = ROOT / "SCHUR_RELAXATION_CERT.json"
FULL = "FULL_RANK_SCHUR"
FLOPPY = "COMPATIBLE_FLOPPY_MODE"
BAD = "INCOMPATIBLE_MECHANISM"


def load(path):
    spec = importlib.util.spec_from_file_location("study", path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


study = load(SOURCE)


def rational(rows):
    return [[F(x) for x in row] for row in rows]


def determinant(m):
    # Laplace expansion, independent of Bareiss and elimination.
    if not m:
        return 1
    return sum(
        (-1) ** j * x * determinant([r[:j] + r[j + 1 :] for r in m[1:]])
        for j, x in enumerate(m[0])
        if x
    )


def binary64_gauss_diagnostic(k):
    """Only native floating-point operations in the study, outside certification."""
    (a, b), (c, d) = [[float(x) for x in row] for row in k]
    return d - (c / a) * b


class Semantics(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.data = study.build_payload()
        cls.cells = cls.data["benchmarks"]

    def test_equilibrium_and_energy(self):
        self.assertIs(self.data["all_checks_passed"], True)
        self.assertEqual(len(self.cells), 6)
        for record, (name, fw, _) in zip(self.cells, study.frameworks()):
            self.assertEqual(record["name"], name)
            self.assertTrue(all(record["checks"].values()))
            self.assertEqual(record["C_eff_A"], record["C_eff_B"])
            be, bu, weights, volume = fw
            k, l, h = study.blocks(be, bu, weights)
            u = study.solve_compatible(k, study.neg(l))
            self.assertEqual(study.mul(k, u), study.neg(l))
            for i, row in enumerate(h):
                for j, value in enumerate(row):
                    relaxed = value + sum(l[t][i] * u[t][j] for t in range(len(k)))
                    self.assertEqual(F(record["C_eff_A"][i][j]), relaxed / volume)

    def check_psd(self, m, inertia):
        self.assertEqual(m, list(map(list, zip(*m))))
        rank = 0
        for n in range(1, len(m) + 1):
            for indices in combinations(range(len(m)), n):
                minor = determinant([[m[i][j] for j in indices] for i in indices])
                self.assertGreaterEqual(minor, 0)
                if minor:
                    rank = n
        self.assertEqual(tuple(inertia), (rank, 0, len(m) - rank))

    def test_principal_minors(self):
        for record in self.cells:
            eff = rational(record["C_eff_A"])
            delta = [[F(x) - y for x, y in zip(a, b)] for a, b in zip(record["C_affine"], eff)]
            self.assertEqual(delta, rational(record["drop"]))
            self.check_psd(delta, record["inertia_drop"])
            self.check_psd(eff, record["inertia_eff"])
            self.assertEqual(record["strict_softening"], determinant(delta) > 0)

    def test_symmetric_pivots(self):
        for m, expected in [
            ([[0, 2], [2, 0]], (1, 1, 0)),
            ([[0, 0, 0], [0, 0, 1], [0, 1, 0]], (1, 1, 1)),
            ([[0, 1], [1, 2]], (1, 1, 0)),
            ([[1, 1, 1], [1, 1, 1], [1, 1, 1]], (1, 0, 2)),
            ([[1, 1], [1, 0]], (1, 1, 0)),
        ]:
            self.assertEqual(study.inertia(m), expected)

    def test_square(self):
        square = self.cells[0]
        self.assertEqual((square["status"], square["rank_Kuu"]), (FULL, 4))
        self.assertTrue(square["strict_softening"])
        self.assertEqual(determinant(rational(square["drop"])), F(1, 1152))
        self.assertEqual(square["C_eff_A"][0], ["23/12", "1/4", "1/4"])

    def test_kagome(self):
        for i, kd in enumerate([0, 1, F(1, 1000)], 1):
            r = self.cells[i]
            self.assertEqual(r["status"], FULL if kd else FLOPPY)
            self.assertEqual(r["rank_Kuu"], 4 if kd else 3)
            self.assertEqual(F(r["drop"][0][0]), F(kd) / 2)
            self.assertEqual(r["volume"], 16)
        basis = self.cells[1]["nullspace_basis"]
        self.assertEqual(basis, [[2, 1, 2, -1]])
        k, l, _ = study.blocks(*study.frameworks()[1][1][:3])
        self.assertEqual(study.mul(basis, k), [[0] * 4])
        self.assertEqual(study.mul(basis, l), [[0] * 3])

    def test_singularity_disclosure(self):
        self.assertEqual([p["status"] for p in self.data["gate_probes"]], [FULL, FLOPPY, BAD])
        k = [[1, 2], [2, 4]]
        self.assertEqual(study.classify(k, [[1], [2]]), (FLOPPY, 1, [[2, -1]]))
        self.assertEqual(study.classify(k, [[1], [1]])[0], BAD)
        with self.assertRaises(study.SchurError):
            study.solve_compatible(k, [[1], [1]])

    def test_octet(self):
        r = self.cells[4]
        self.assertEqual((r["dim"], r["volume"], r["rank_Kuu"], r["status"]), (3, 8, 9, FULL))
        self.assertEqual(r["C_eff_A"], r["C_affine"])
        self.assertEqual(r["C_eff_A"][0], ["1", "1/2", "1/2", "0", "0", "0"])
        self.assertEqual(r["C_eff_A"][5][5], "1/2")

    def test_cliff(self):
        d = self.data["float64_cliff"]
        k = rational(d["exact_Kuu"])
        a = 1 << 54
        self.assertEqual(k, [[a + 1, a - 1], [a - 1, a + 1]])
        self.assertEqual(determinant(k), 4 * a)
        self.assertEqual(d["exact_det_Kuu"], str(4 * a))
        self.assertEqual(binary64_gauss_diagnostic(k), 0)
        self.assertEqual(rational(d["rounded_Kuu"]), [[a, a], [a, a]])
        self.assertEqual((d["exact_rank_Kuu"], d["rounded_rank_Kuu"]), (2, 1))
        self.assertTrue(d["rank_loss"])
        self.assertEqual(self.cells[-1]["C_eff_A"][0], ["1/4", "1/4", "-1/4"])
        self.assertEqual(study.rounded_integer(a + 6), a + 8)

    def test_congruence(self):
        probes = self.data["congruence_null"]
        self.assertEqual([p["det_P"] for p in probes], [1, -1])
        k, l, h = study.blocks(*study.frameworks()[0][1][:3])
        for probe in probes:
            p = probe["P"]
            self.assertEqual(determinant(p), probe["det_P"])
            self.assertTrue(probe["invariant"])
            pt = study.transpose(p)
            kp = study.mul(pt, study.mul(k, p))
            lp = study.mul(pt, l)
            u = study.solve_compatible(kp, study.neg(lp))
            result = study.add(h, study.mul(study.transpose(lp), u))
            self.assertEqual(study.scale(result, F(1, 4)), rational(self.cells[0]["C_eff_B"]))


# Mutate the actual source, then rerun only mathematical tests, without a golden file.
MUTATIONS = [
    ("F(k) / n2", "F(k)"),
    ("F(ell[a] * ell[b])", "F(2 * ell[a] * ell[b])"),
    ("v = abs(bareiss_det(cell))", "v = 1"),
    ("sign * ell[a]", "sign * abs(ell[a])"),
    ("neg(mul(transpose(kue), u))", "mul(transpose(kue), u)"),
    ("res = add(be, mul(bu, u))", "res = be"),
    ("u = solve_compatible(kuu, neg(kue))", "u = solve_compatible(kuu, kue)"),
    ("compat = all(", "compat = any("),
    ("for j in range(i, n) for k", "for j in range(i + 1, n) for k"),
    ("neg += piv < 0", "neg += piv > 0"),
    ("F(1, 1000)", "F(1, 100)"),
    ("1 << 55", "1 << 54"),
    ("bit_length() - 53", "bit_length() - 54"),
    ("q % 2 == 1", "q % 2 == 0"),
    ("return sign * a[n - 1][n - 1]", "return a[n - 1][n - 1]"),
    ("(1, 0, (2, 0), 2)", "(1, 0, (2, 0), 1)"),
]


class Reproduction(unittest.TestCase):
    def clean(self, command):
        result = subprocess.run(command, capture_output=True, cwd=ROOT)
        self.assertEqual(result.stderr, b"", command)
        self.assertEqual(result.returncode, 0, command)
        return result.stdout

    def test_five_way_parity(self):
        expected = CERT.read_bytes()
        self.assertTrue(json.loads(expected)["all_checks_passed"])
        for flags in ([], ["-O"], ["-W", "error"]):
            self.assertEqual(self.clean([sys.executable, "-I", "-B", *flags, SOURCE]), expected)
        with tempfile.TemporaryDirectory() as directory:
            exe = Path(directory) / "oracle"
            for flags in (["-O3"], ["-O1", "-g", "-fsanitize=address,undefined"]):
                self.clean(
                    [
                        "cc",
                        "-std=c11",
                        *flags,
                        "-Wall",
                        "-Wextra",
                        "-Werror",
                        "schur_relaxation_oracle.c",
                        "-o",
                        exe,
                    ]
                )
                self.assertEqual(self.clean([exe]), expected)
            output = Path(directory) / "cert.json"
            self.assertEqual(self.clean([sys.executable, "-I", "-B", SOURCE, "--out", output]), b"")
            self.assertEqual(output.read_bytes(), expected)

    def test_optimized_mutants(self):
        original = SOURCE.read_text()
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "variant.py"
            for old, new in MUTATIONS:
                with self.subTest(change=old):
                    self.assertEqual(original.count(old), 1)
                    path.write_text(original.replace(old, new))
                    result = subprocess.run(
                        [sys.executable, "-I", "-O", "-B", __file__, "--variant", path],
                        capture_output=True,
                    )
                    self.assertEqual(result.returncode, 1, result.stderr)
                    self.assertIn(b"FAIL:", result.stderr)
                    self.assertNotIn(b"ERROR:", result.stderr)


if __name__ == "__main__":
    if sys.argv[1:2] == ["--variant"]:
        study = load(Path(sys.argv[2]))
        unittest.main(argv=[sys.argv[0], "Semantics"])
    else:
        unittest.main()
