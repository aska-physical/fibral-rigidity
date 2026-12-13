#!/usr/bin/env python3
"""
Assertion-free R5 tests for scaffold_window.py.
Part 1: unit tests with independently written expected values.
Part 2: mutation isolation. Each guard is deleted or flipped in a scratch copy and the
unit tests must then fail. Zero bare `assert`s, so behaviour is identical under python3 -O.
"""
from __future__ import annotations

import copy
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import scaffold_window as mod

INNER = os.environ.get("SW_R5_INNER") == "1"


def _win(payload, solid, band, law):
    for w in payload["windows"]:
        if (w["solid"], w["band"], w["law"]) == (solid, band, law):
            return w
    raise KeyError((solid, band, law))


class TestUnits(unittest.TestCase):
    def setUp(self) -> None:
        self.inp = mod.load_inputs()
        self.pay = mod.build_payload(self.inp)

    def test_strict_types_and_porosity(self) -> None:
        for bad in (0.5, True, "1/2", None):
            with self.assertRaises(mod.ScaffoldWindowError):
                mod.require_rat(bad, "x")
        for bad in (Fraction(0), Fraction(1), Fraction(-1, 3), Fraction(3, 2)):
            with self.assertRaises(mod.ScaffoldWindowError) as cm:
                mod.require_porosity(bad)
            self.assertEqual(cm.exception.code, "POROSITY_RANGE")
        self.assertEqual(mod.require_porosity(Fraction(1, 2)), Fraction(1, 2))
        with self.assertRaises(mod.ScaffoldWindowError):
            mod.parse_decimal("1e3", "x")

    def test_voigt(self) -> None:
        mod.require_within_voigt(1200, Fraction(1, 2), 2400)
        with self.assertRaises(mod.ScaffoldWindowError) as cm:
            mod.require_within_voigt(1201, Fraction(1, 2), 2400)
        self.assertEqual(cm.exception.code, "VOIGT_EXCEEDED")
        with self.assertRaises(mod.ScaffoldWindowError):
            mod.require_within_voigt(1, Fraction(1, 2), 0)

    def test_inputs_hash_and_json_floats(self) -> None:
        raw = mod.INPUTS_PATH.read_bytes()
        mod.load_inputs_bytes(raw)
        with self.assertRaises(mod.ScaffoldWindowError) as cm:
            mod.load_inputs_bytes(raw.replace(b'"E_MPa": "2400"', b'"E_MPa": "2401"', 1))
        self.assertEqual(cm.exception.code, "INPUTS_SHA_MISMATCH")
        with self.assertRaises(mod.ScaffoldWindowError) as cm2:
            mod.loads_strict(b'{"a": 1.5}')
        self.assertEqual(cm2.exception.code, "FLOAT_REJECTED")
        with self.assertRaises(mod.ScaffoldWindowError) as cm3:
            mod.loads_strict(b'{"a": NaN}')
        self.assertEqual(cm3.exception.code, "FLOAT_REJECTED")

    def test_window_values_against_independent_arithmetic(self) -> None:
        c = Fraction(12805, 100000)
        # ABS-M30i, trabecular band, stretch law: rho = E / (c Es)
        w = _win(self.pay, "ABS_M30i", "trabecular_human_apparent", "stretch_F3plus")
        self.assertEqual(w["full"]["rho_lo"]["rho_exact"], mod.fmt_q(Fraction(10) / (c * 2400)))
        self.assertEqual(w["full"]["rho_lo"]["rho_exact"], "250/7683")
        self.assertTrue(w["full"]["top_open_at_rho_1"])
        # bending law: rho = sqrt(E / Es)
        wb = _win(self.pay, "ABS_M30i", "trabecular_human_apparent", "bending_foam")
        self.assertEqual(wb["full"]["rho_lo"]["rho_exact"], "sqrt(1/240)")
        self.assertEqual(wb["full"]["rho_lo"]["rho_floor"], "0.064549")
        # Ti, trabecular band hi: stretch rho = 3000 / (c * 113800)
        wt = _win(self.pay, "Ti_6Al_4V", "trabecular_human_apparent", "stretch_F3plus")
        self.assertEqual(wt["full"]["rho_hi"]["rho_exact"], mod.fmt_q(Fraction(3000) / (c * 113800)))
        # laws are not interchangeable
        self.assertNotEqual(w["full"]["rho_lo"]["rho_exact"], wb["full"]["rho_lo"]["rho_exact"])

    def test_regime_labels_and_voigt_flags(self) -> None:
        self.assertEqual(_win(self.pay, "ABS_M30i", "trabecular_human_apparent", "stretch_F3plus")["regime_label"], "SPLIT")
        self.assertEqual(_win(self.pay, "Ti_6Al_4V", "cortical_human_femoral_longitudinal", "bending_foam")["regime_label"], "OUTSIDE_REGIME")
        self.assertEqual(_win(self.pay, "Ti_6Al_4V", "cortical_human_femoral_longitudinal", "stretch_F3plus")["regime_label"], "OUTSIDE_REGIME")
        for solid in ("ABS_M30i", "MED610_low", "MED610_high"):
            for law in mod.LAW_ORDER:
                w = _win(self.pay, solid, "cortical_human_femoral_longitudinal", law)
                self.assertEqual(w["voigt_verdict"], "BAND_UNREACHABLE")
                self.assertEqual(w["window_status"], "EMPTY")
        wt = _win(self.pay, "Ti_6Al_4V", "trabecular_human_apparent", "stretch_F3plus")
        self.assertEqual(wt["in_regime"]["rho_hi"]["rho_exact"], "1/10")
        self.assertEqual(wt["outside_regime"]["rho_lo"]["rho_exact"], "1/10")

    def test_sqrt_bounds_outward(self) -> None:
        fl, ce = mod.sqrt_bounds(Fraction(2))
        self.assertEqual((fl, ce), (Fraction(1414213, 10**6), Fraction(1414214, 10**6)))
        fl, ce = mod.sqrt_bounds(Fraction(1, 4))
        self.assertEqual(fl, ce)
        self.assertLess(mod.sqrt_bounds(Fraction(1, 240))[0], mod.sqrt_bounds(Fraction(1, 240))[1])

    def test_lattice_coefficient_guard(self) -> None:
        with self.assertRaises(mod.ScaffoldWindowError) as cm:
            mod.check_c(Fraction(3, 2))
        self.assertEqual(cm.exception.code, "C_ABOVE_VOIGT")
        mod.check_c(Fraction(1))
        self.assertLess(abs(self.inp["c9"] / self.inp["c"] - 1), Fraction(1, 10000))

    def test_law_comparison_crossover(self) -> None:
        c = self.inp["c"]
        abs_row = next(r for r in self.pay["law_comparison"] if r["solid"] == "ABS_M30i")
        self.assertEqual(abs_row["crossover_E_MPa_exact"], mod.fmt_q(c * c * 2400))
        self.assertTrue(abs_row["edges"][0]["lattice_needs_lower_rho_than_foam"])
        self.assertFalse(abs_row["edges"][1]["lattice_needs_lower_rho_than_foam"])

    def test_h2(self) -> None:
        h = self.pay["h2_josr2017_table4"]
        self.assertEqual(h["verdict"], "NOT_SHOWN")
        self.assertEqual(h["treated_value_possible_only_if_porosity_at_most_exact"], "76999/120000")
        self.assertEqual(h["voigt_cap_at_context_porosity_MPa"], "1200")
        self.assertTrue(h["cap_at_context_porosity_exceeds_treated_value"])
        mod.h2_require_consistent(self.inp, Fraction(1, 2))
        with self.assertRaises(mod.ScaffoldWindowError):
            mod.h2_require_consistent(self.inp, Fraction(7, 10))

    def test_certificate_roundtrip_and_tamper(self) -> None:
        payload = mod.build_payload(self.inp, mod.run_controls(self.inp))
        raw = mod.CERT_PATH.read_bytes()
        self.assertNotIn(b"\r", raw)
        cert = mod.loads_strict(raw)
        mod.validate_json_value(cert)
        mod.verify_cert(cert, payload)
        bad = copy.deepcopy(cert)
        bad["payload"]["windows"][0]["regime_label"] = "IN_REGIME"
        with self.assertRaises(mod.ScaffoldWindowError):
            mod.verify_cert(bad, payload)
        bad2 = mod.make_cert(bad["payload"])
        with self.assertRaises(mod.ScaffoldWindowError) as cm:
            mod.verify_cert(bad2, payload)
        self.assertEqual(cm.exception.code, "CERT_MISMATCH")
        with self.assertRaises(mod.ScaffoldWindowError):
            mod.canonical_json_bytes({"x": 0.5})

    def test_controls_and_determinism(self) -> None:
        ctl = mod.run_controls(self.inp)
        self.assertGreaterEqual(len(ctl), 4)
        for c in ctl:
            self.assertTrue(c["rejected"])
        a = mod.canonical_json_bytes(mod.build_payload(self.inp, ctl))
        b = mod.canonical_json_bytes(mod.build_payload(self.inp, mod.run_controls(self.inp)))
        self.assertEqual(a, b)


MUTATIONS = [
    ("porosity open interval", "require(0 < q < 1,", "require(0 <= q <= 1,"),
    ("float guard", "require(type(val) is not float,", "require(True,"),
    ("voigt bound", "E <= (1 - p) * Es", "E <= (1 + p) * Es"),
    ("inputs hash check", "require(sha256_hex(raw) == INPUTS_SHA256,", "require(True,"),
    ("law swap", 'LAWS = {"stretch_F3plus": s_stretch, "bending_foam": s_bending}',
     'LAWS = {"stretch_F3plus": s_bending, "bending_foam": s_stretch}'),
    ("regime threshold", "reg_s = reg * reg\n", "reg_s = reg * reg * 4\n"),
    ("c above one", "require(q <= 1,", "require(q <= 2,"),
    ("json float hook", "parse_float=_reject_float", "parse_float=None"),
    ("h2 verdict", '"verdict": "NOT_SHOWN"', '"verdict": "RULED_OUT"'),
    ("certificate compare", 'require(canonical_json_bytes(cert["payload"]) == canonical_json_bytes(expected_payload),',
     "require(True,"),
    ("outward rounding", "ce = fl if exact else fl + 1", "ce = fl"),
    ("outside-regime label", "elif s_lo > reg_s:", "elif s_lo > reg_s * 100:"),
    ("empty-window test", "if s_lo >= 1:", "if s_lo >= 10**9:"),
]


@unittest.skipIf(INNER, "inner run of mutation scratch copy")
class TestMutationIsolation(unittest.TestCase):
    def _run_inner(self, d: Path) -> int:
        env = dict(os.environ, SW_R5_INNER="1")
        r = subprocess.run([sys.executable, "-I", "-B", str(d / "test_scaffold_window_r5.py")],
                           cwd=str(d), env=env, capture_output=True, text=True, timeout=600)
        return r.returncode

    def _scratch(self, td: str) -> Path:
        d = Path(td) / "copy"
        d.mkdir()
        for n in ("scaffold_window.py", "inputs.json", "scaffold_window_certificate.json", "test_scaffold_window_r5.py"):
            shutil.copy(HERE / n, d / n)
        return d

    def test_unmutated_copy_passes(self) -> None:
        with tempfile.TemporaryDirectory() as td:
            self.assertEqual(self._run_inner(self._scratch(td)), 0)

    def test_every_mutation_is_caught(self) -> None:
        src = (HERE / "scaffold_window.py").read_text()
        for name, old, new in MUTATIONS:
            self.assertEqual(src.count(old), 1, f"mutation anchor not unique: {name}")
            with tempfile.TemporaryDirectory() as td:
                d = self._scratch(td)
                (d / "scaffold_window.py").write_text(src.replace(old, new))
                self.assertNotEqual(self._run_inner(d), 0, f"mutation survived: {name}")


if __name__ == "__main__":
    unittest.main()
