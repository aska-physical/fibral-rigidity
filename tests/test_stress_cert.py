"""Exact algebra, sharp modal thresholds and paired Python/C rejection tests."""

import os
import subprocess
import sys
import tempfile
import unittest
from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from prestress.certificate import MAX_BYTES, export, verify
from prestress.exact import Framework, combine, dot, inertia, kernel, ldl, rref
from prestress.examples import examples, layers
from prestress.lattice import fibral

RESULTS = ROOT / "results" / "prestress"


def diagonal(values):
    return tuple(
        tuple(x if i == j else 0 for j in range(len(values))) for i, x in enumerate(values)
    )


class ExactMechanics(unittest.TestCase):
    def test_all_small_symmetric_forms(self):
        for a, b, c, d, e, f in product((-1, 0, 1), repeat=6):
            form = ((a, b, c), (b, d, e), (c, e, f))
            transform, pivots = ldl(form)
            self.assertEqual(len(rref(transform, 3)[1]), 3)
            actual = tuple(tuple(dot(combine(u, form, 3), v) for v in transform) for u in transform)
            self.assertEqual(actual, diagonal(pivots))
        self.assertEqual(inertia(ldl(((0, 1), (1, 0)))[1]), (1, 1, 0))
        with self.assertRaises(ValueError):
            ldl(((0, 1), (0, 0)))

    def test_nullspaces(self):
        for name, (frame, *_) in examples():
            with self.subTest(name=name):
                r, t, m, s = frame.dimensions
                self.assertEqual(t, frame.d if frame.periodic else frame.d * (frame.d + 1) // 2)
                self.assertEqual(
                    (len(frame.flexes), len(frame.mechanisms), len(frame.self_stresses)),
                    (m + t, m, s),
                )
                self.assertEqual(r + s, len(frame.edges))
                self.assertEqual(len(rref(frame.self_stresses, len(frame.edges))[1]), s)
                self.assertEqual(len(rref(frame.flexes, frame.width)[1]), m + t)
                for v in frame.flexes:
                    self.assertFalse(any(dot(v, row) for row in frame.rigidity))
                for w in frame.self_stresses:
                    self.assertEqual(frame.stress(w), w)

    def test_degenerate_span(self):
        line = Framework([(0, 0, 0), (1, 0, 0), (2, 0, 0)], [(0, 1), (0, 2), (1, 2)])
        self.assertEqual(line.dimensions, (2, 5, 2, 1))
        self.assertEqual(verify(export(line, (2, -1, 2))).inertia, (2, 0, 0))
        point = Framework([(0, 0)], [])
        self.assertEqual(point.dimensions, (0, 2, 0, 0))
        self.assertTrue(verify(export(point, ())).stable)

    def test_finite_hessian(self):
        f, w = dict(examples())["bridge"]
        self.assertEqual(inertia(ldl(f.omega(w))[1]), (1, 1, 3))
        self.assertEqual(f.form(w), ((Q(25, 4),),))
        complement = kernel(f.trivial, f.width)
        self.assertEqual(inertia(ldl(f.form(w, complement, Q(1, 10)))[1]), (5, 2, 0))
        self.assertEqual(inertia(ldl(f.form(w, complement, 1))[1]), (7, 0, 0))
        self.assertEqual(f.form(w, stiffness=1), f.form(w))

    def test_acceleration_alternative(self):
        cases = dict(examples())
        f, w = cases["square_flex"]
        result = f.extend(f.mechanisms[0])
        self.assertEqual(result.kind, "flex")
        self.assertEqual(result.acceleration, (2, 2, 0, 2, 2, 0, 0, 0))
        self.assertEqual(tuple(dot(r, result.acceleration) for r in f.rigidity), (-4,) * 4)
        for name in ("midpoint_negative", "midpoint_flat"):
            f, w = cases[name]
            result = f.extend(f.mechanisms[0])
            self.assertEqual(result.kind, "blocked")
            self.assertNotEqual(dot(f.stress(result.residual), f.speeds(result.velocity)), 0)
            self.assertFalse(verify(export(f, w)).stable)
            self.assertTrue(verify(export(f, (-1, 0, 2, 0, 2))).stable)

    def test_local_stability_does_not_give_global_uniqueness(self):
        # Two rigid triangles share their base. Flip just the fourth corner.
        edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (0, 4), (1, 4)]
        weights = (-1, 0, 2, 0, 2, 0, 0)
        frames = [Framework([(0, 0), (2, 0), (0, 2), (1, 0), (2, y)], edges) for y in (2, -2)]
        for frame in frames:
            self.assertEqual(verify(export(frame, weights)).inertia, (1, 0, 0))
        self.assertEqual(*[tuple(dot(r, r) for r in f.rigidity) for f in frames])
        self.assertNotEqual(
            *[sum((x - y) ** 2 for x, y in zip(f.points[2], f.points[4])) for f in frames]
        )

    def test_exact_input(self):
        with self.assertRaises(ValueError):
            Framework([(True, 0)], [])
        with self.assertRaises(ValueError):
            Framework([(float(1), 0)], [])
        with self.assertRaises(ValueError):
            Framework([(0, 0)] * 2, [(0, 1)])
        f, w = dict(examples())["bridge"]
        for bad in (w[:-1], (True,) * len(w), (1,) * len(w)):
            with self.assertRaises(ValueError):
                export(f, bad)


def physical_modes(d, cells):
    """Independent signed rotations, plus the alternating planar squeeze."""
    for alternating, layer in product((0, 1), repeat=2):
        if cells == 1 and alternating:
            continue
        if (cells < 4 or d == 2) and layer:
            continue
        signs = [alternating] * d
        if cells == 4 and d == 3:
            signs[2] = layer
        for a, b in combinations(range(d), 2):
            if signs[a] != signs[b]:
                continue
            for squeeze in range(1 + int(d == 2 and alternating)):
                v = []
                for block in range(cells):
                    z, x = divmod(block, 2)
                    for i, s in product(range(d), (-1, 1)):
                        scale = s * (-1) ** (x * alternating + z * signs[-1])
                        if squeeze:
                            v.extend((scale if i == 0 else 0, -scale if i == 1 else 0))
                        else:
                            v.extend(
                                scale * ((i == a and j == b) - (i == b and j == a))
                                for j in range(d)
                            )
                yield tuple(v), signs[a]


class Localization(unittest.TestCase):
    def test_simultaneous_diagonalization(self):
        # Two independent coefficients prove the entire affine stress law.
        for d, cells in product((2, 3), (1, 2, 4)):
            basis, alternating = zip(*physical_modes(d, cells))
            for u, w in ((1, 0), (0, 1)):
                frame, weights, _ = fibral(d, cells, u, w)
                self.assertEqual(len(basis), frame.dimensions[2])
                self.assertEqual(len(rref(basis, frame.width)[1]), len(basis))
                for v in basis:
                    frame.speeds(v)
                energies = [
                    cells * 8 * (d - 1) * (u + w if alt else Q(5, 2) * (u - w))
                    for alt in alternating
                ]
                self.assertEqual(frame.form(weights, basis), diagonal(energies))

    def test_counterexample_and_flat_pencil(self):
        primitive = verify(export(*fibral(2, 1, 0, -1)))
        self.assertEqual(primitive.inertia, (1, 0, 0))
        for cells in (2, 4):
            f, w, probe = fibral(2, cells, 0, -1, 1, 0)
            self.assertEqual(probe.energy(f, w), (-8 * cells, 8 * cells, 1))
            self.assertEqual(verify(export(f, w, probe)).inertia, (1, 2, 0))
            f, w, probe = fibral(2, cells, 1, -1, 1, -1)
            self.assertEqual(probe.energy(f, w), (0, 0, None))
            self.assertEqual(verify(export(f, w, probe)).inertia, (1, 0, 2))

    def test_silent_layer_and_full_threshold(self):
        for tension, expected in (
            (0, (0, 8, 0)),
            (Q(1, 5), (0, 4, 4)),
            (Q(1, 3), (4, 4, 0)),
            (Q(1, 2), (4, 0, 4)),
            (1, (8, 0, 0)),
        ):
            f, w, probe = layers(tension)
            self.assertEqual(f.dimensions, (61, 3, 8, 47))
            self.assertTrue(any(probe.velocity[:36]))
            self.assertFalse(any(probe.velocity[36:]))
            self.assertEqual(
                probe.energy(f, w), ((320 * tension - 64) / Q(3), Q(320, 3), Q(1, 5) - tension)
            )
            self.assertEqual(inertia(ldl(f.form(w))[1]), expected)


def mutants():
    """Alter one claim per example. Keep algebraic mutants syntactically valid."""

    def tokens(name):
        return (RESULTS / (name + ".cert")).read_text(encoding="ascii").split()

    def change(source, tag, offset, replacement):
        out = source.copy()
        index = out.index(tag) + 1 + offset
        out[index] = str(replacement)
        return " ".join(out).encode("ascii")

    base = tokens("bridge")
    for label, tag, offset, value in (
        ("stress imbalance", "edges", 4, -1),
        ("wrong diagonal", "omega", 0, 1),
        ("wrong off-diagonal", "omega", 1, 1),
        ("wrong rank", "dimensions", 0, 5),
        ("wrong rigid dimension", "dimensions", 1, 2),
        ("missing mode", "dimensions", 2, 0),
        ("wrong stress dimension", "dimensions", 3, 1),
        ("stretched mode", "modes", 0, 1),
        ("form entry", "form", 0, 6),
        ("singular transform", "transform", 0, 0),
        ("sign-flipped pivot", "pivots", 0, "-25/4"),
        ("false inertia", "inertia", 0, 0),
        ("shifted flag", "stress-v1", 3, 1),
        ("bad endpoint", "edges", 1, 5),
        ("moved point", "points", 0, "1/7"),
        ("unexpected witness", "witness", 0, "flex"),
        ("noncanonical", "pivots", 0, "50/8"),
        ("zero denominator", "form", 0, "1/0"),
        ("padded zero denominator", "form", 0, "1/00"),
        ("checked product overflow", "transform", 0, (1 << 127) - 1),
        ("checked difference overflow", "points", 0, -((1 << 127) - 1)),
        ("overflow", "points", 0, 1 << 127),
        ("negative zero", "omega", 0, "-0"),
    ):
        yield label, change(base, tag, offset, value)
    out = base.copy()
    out[3] = "7"
    del out[out.index("edges") + 1 : out.index("edges") + 6]
    yield "missing edge", " ".join(out).encode()
    for name, rigid in (
        ("translation", (1, 0) * 5),
        ("rotation", (0, 0, 0, 2, -2, 0, -2, 2, 0, 1)),
    ):
        out = base.copy()
        i = out.index("modes") + 1
        out[i : i + 10] = [str(Q(x) + y) for x, y in zip(out[i : i + 10], rigid)]
        yield name, " ".join(out).encode()
    spatial = tokens("spatial")
    i = spatial.index("modes") + 1
    spatial[i + 15 : i + 30] = spatial[i : i + 15]
    yield "dependent basis", " ".join(spatial).encode()

    cycle = tokens("square_flex")
    yield "acceleration", change(cycle, "witness", 9, 0)
    yield "velocity", change(cycle, "witness", 1, 1)
    flat = tokens("midpoint_flat")
    yield "omitted witness", change(flat, "witness", 0, "none")
    yield "wrong least-squares acceleration", change(flat, "witness", 9, 7)
    i = flat.index("witness") + 18
    flat[i : i + 5] = ["0"] * 5
    yield "vanishing separator", " ".join(flat).encode()
    # Scale the nonzero separator without changing the acceleration.
    residual = tokens("midpoint_flat")
    i = residual.index("witness") + 18
    residual[i : i + 5] = [str(2 * Q(x)) for x in residual[i : i + 5]]
    yield "wrong residual scale", " ".join(residual).encode()
    parity = tokens("f2_parity")
    for label, offset, value in (
        ("period", 0, 4),
        ("checker velocity", 2, 0),
        ("direction imbalance", 17, 2),
        ("intercept", 37, -15),
        ("slope", 38, 15),
        ("root", 39, 2),
    ):
        yield label, change(parity, "checker", offset, value)
    # A uniform rotation is itself a valid flex, but has the wrong parity.
    i = parity.index("checker") + 2
    parity[i + 8 : i + 16] = parity[i : i + 8]
    yield "nonalternating rotation", " ".join(parity).encode()
    yield "spurious root on flat path", change(tokens("f2_flat"), "checker", 75, 0)
    layers_case = tokens("f3_layers")
    i = layers_case.index("checker") + 2
    layers_case[i + 36 : i + 72] = layers_case[i : i + 36]
    yield "leak into silent layer", " ".join(layers_case).encode()
    raw = " ".join(base).encode()
    yield "truncated", raw[:-4]
    yield "trailing", raw + b" 1"
    yield "embedded NUL", raw + b"\0"
    yield "oversized file", raw.ljust(MAX_BYTES + 1)


class PairedReplay(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(temp.cleanup)
        cls.directory = Path(temp.name)
        cls.exe = os.environ.get("STRESS_VERIFY")
        if not cls.exe:
            cls.exe = cls.directory / "stress-verify"
            subprocess.run(
                [
                    "gcc",
                    "-std=c11",
                    "-Wall",
                    "-Wextra",
                    "-Werror",
                    "-O3",
                    ROOT / "c/stress_cert_verify.c",
                    "-o",
                    cls.exe,
                ],
                check=True,
            )

    def replay(self, data, valid):
        path = self.directory / "test.cert"
        path.write_bytes(data)
        result = subprocess.run([self.exe, path], capture_output=True, timeout=10, check=False)
        self.assertEqual(result.returncode, 0 if valid else 1, result.stderr)
        if valid:
            self.assertFalse(result.stderr)
            self.assertTrue(result.stdout.startswith(b"PASS "))
        else:
            self.assertFalse(result.stdout)
            self.assertTrue(result.stderr.startswith(os.fsencode(path) + b": "), result.stderr)
            self.assertEqual(len(result.stderr.splitlines()), 1)

    def test_committed(self):
        for name, case in examples():
            with self.subTest(name=name):
                data = (RESULTS / (name + ".cert")).read_bytes()
                self.assertEqual(export(*case), data)
                self.replay(data, True)

    def test_extra_valid_cases(self):
        cases = [
            (Framework([(0, 0)], []), ()),
            (Framework([(0, 0), (1, 0)], [(0, 1)]), (0,)),
            fibral(2, 2, 3, 7),  # requires the zero-diagonal pivot rule
            fibral(3, 2, 2, -1, -1, 0),
        ]
        for case in cases:
            self.replay(export(*case), True)

    def test_mutants(self):
        seen = set()
        for name, data in mutants():
            with self.subTest(name=name):
                self.assertNotIn(data, seen)
                seen.add(data)
                with self.assertRaises(ValueError):
                    verify(data)
                self.replay(data, False)
        self.assertGreaterEqual(len(seen), 20)


if __name__ == "__main__":
    result = unittest.main(exit=False).result
    if not result.wasSuccessful():
        sys.exit(1)
    print(
        f"PASS tests={result.testsRun} examples={len(list(examples()))} "
        f"mutants rejected by both={len(list(mutants()))}"
    )
