"""Build both C11 configurations in temporary directories and replay every command."""
from fractions import Fraction as Q
from itertools import product
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import materials as m
import zone as z
from test_zone import grid_minimum


def frontier():
    """Decide dominance by strict interval separation on all 45 designs."""
    records = {}
    for t, a, b in product([Q(i, 5) for i in range(1, 5)]+[Q(6, 7)],
                           (1, 2, 3), (Q(1, 2), 1, 2)):
        r = m.response("double", *map(m.Box, (t, a, b)))
        d, g = r.D, r.G
        hill = ((d+3*g)/5 + 5*d*g/(4*g+3*d))/2
        records[t, a, b] = r.K, hill, m.pressure(r)
    for point, values in records.items():
        rivals = [v for key, v in records.items() if key != point]
        if any(all(a.hi < b.lo for a, b in zip(values, v)) for v in rivals):
            continue
        if not all(any(a.lo > b.hi for a, b in zip(values, v)) for v in rivals):
            raise ArithmeticError("could not decide frontier")
        yield point, values


def invoke(exe, *args, reject=False):
    result = subprocess.run([exe, *map(str, args)], capture_output=True, text=True,
                            timeout=30, env=dict(os.environ, UBSAN_OPTIONS="halt_on_error=1",
                                                 ASAN_OPTIONS="halt_on_error=1"))
    if reject:
        if result.returncode == 1 and result.stderr.strip() in {
            "expected a finite number", "parameters outside screen range",
            "unknown family", "invalid cosine box"
        }:
            return
        raise ValueError((args, result))
    result.check_returncode()
    if result.stderr:
        raise ValueError(result.stderr)
    return result.stdout.strip().splitlines()


class Engine(unittest.TestCase):
    def compare(self, fields, targets):
        for actual, expected in zip(map(float, fields), targets, strict=True):
            if isinstance(expected, m.Box):
                self.assertLessEqual(float(expected.hi-expected.lo), 1e-10)
                expected = (expected.lo+expected.hi)/2
            self.assertTrue(math.isfinite(actual))
            self.assertAlmostEqual(actual, float(expected), delta=1e-11)

    def check_box(self, coords, fields):
        box = [z.Interval(Q(a), Q(b)) for a, b in zip(coords[::2], coords[1::2])]
        for v in box:
            self.assertTrue(-1 <= v.lo < v.hi <= 1)
        target = 2*z.transverse_factor(*box, z.LOAD, 2048)
        lo, hi = map(float, fields)
        self.assertTrue(lo <= target.lo <= target.hi <= hi < 0)
        self.compare(fields, [target.lo, target.hi])

    def replay(self, exe, cases, front):
        for args, tensor in cases:
            row, = invoke(exe, "tensor", *args)
            self.compare(row.split(), tensor)
        for line, (point, values) in zip(invoke(exe, "sweep"), front, strict=True):
            self.compare(line.split(), (*point, *values))
        rows = [r.split() for r in invoke(exe, "zone")]
        self.assertEqual([r[0] for r in rows], ["grid"]*3+["point", "box", "stable"])
        for row, n in zip(rows[:3], (8, 16, 32)):
            self.compare(row[1:], [n, grid_minimum(n, z.LOAD)])
        self.compare(rows[3][1:], [z.instability()[1]])
        cut = 1-Q(1, 2**24)
        self.check_box([Q(17, 50), Q(69, 200), cut, 1, cut, 1], rows[4][1:])
        self.compare(rows[5][1:], [z.LOAD])
        result, = invoke(exe, "search")
        fields = result.split()
        coords = list(map(float, fields[:6]))
        self.check_box(coords, fields[6:])
        replay, = invoke(exe, "box", *coords)
        self.assertEqual(replay.split(), fields[6:])
        for bad in [("tensor", "double", "nan", 1, 1), ("tensor", "none", 1, 1, 0),
                    ("tensor", "half", .5, 0, 1), ("tensor", "other", .5, 1, 1),
                    ("box", 1, 0, 0, 1, 0, 1), ("box", 0, 1, 0, 1, 0, "inf")]:
            invoke(exe, *bad, reject=True)
        bench, = invoke(exe, "bench")
        count, seconds, rate = map(float, bench.split())
        self.assertEqual(count, 45000)
        self.assertTrue(seconds > 0 and rate > 0 and abs(seconds*rate-count) < 1)
        print("C11", bench)

    def test_engine(self):
        front = list(frontier())
        self.assertEqual(len(front), 4)
        cases = []
        for kind in ("none", "half", "double", "extra", "spokes"):
            for t, a, b in [(Q(6, 7), 1, 1), (Q(10, 17), 2, Q(1, 2))]:
                cases.append(((kind, float(t), a, float(b)), list(m.cell(kind, t, a, b).C)))
        with tempfile.TemporaryDirectory() as tmp:
            exe = Path(tmp) / "engine"
            for flags in [["-O3"], ["-O1", "-g", "-fsanitize=address,undefined",
                                    "-fno-omit-frame-pointer"]]:
                subprocess.run([os.environ.get("CC", "cc"), "-std=c11", "-Wall", "-Wextra",
                                "-Werror", "-pedantic", *flags, HERE/"engine.c", "-lm",
                                "-o", exe], check=True, timeout=60)
                self.replay(exe, cases, front)


if __name__ == "__main__":
    unittest.main()
