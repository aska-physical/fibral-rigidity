#!/usr/bin/env python3
"""
Bone-scaffold stiffness window for the tie-braced F3+ lattice (exact rational arithmetic).

Evidence class: MODEL / CHECKER. No floats on any trust path. No bare `assert`: every check
raises ScaffoldWindowError through `require` (kept under `python3 -O`).

Question: at what porosity does (a) the isotropic tie-braced F3+ lattice, E = c * rho * E_s,
and (b) a bending-dominated open-cell foam, E = C * rho^2 * E_s, reach the modulus of
trabecular or cortical bone, for ABS-M30i, MED610 and Ti-6Al-4V? Every result with
rho > 1/10 is labelled outside the thin-strut regime. Nothing is hidden.

Usage:
    python3 -I -B scaffold_window.py            # recompute and compare with the stored certificate
    python3 -I -B scaffold_window.py --write    # rewrite the certificate
"""
from __future__ import annotations

import copy
import hashlib
import json
import re
import sys
import tempfile
from fractions import Fraction
from math import isqrt
from pathlib import Path
from typing import Any

HERE = Path(__file__).resolve().parent
INPUTS_PATH = HERE / "inputs.json"
CERT_PATH = HERE / "scaffold_window_certificate.json"
INPUTS_SHA256 = "628ae05e8c2f3f7db769a116791212eec38abbd3a84ec066e924618dbac81f68"
CERT_SCHEMA = "fibral-rigidity.bone-scaffold-window.v1"
DECIMAL_PLACES = 6
MAX_JSON_BYTES = 1_000_000
_DEC_RE = re.compile(r"^-?[0-9]+(\.[0-9]+)?$")
_HEX = frozenset("0123456789abcdef")

SOLID_ORDER = ("ABS_M30i", "MED610_low", "MED610_high", "Ti_6Al_4V")
BAND_ORDER = ("trabecular_human_apparent", "cortical_human_femoral_longitudinal")
LAW_ORDER = ("stretch_F3plus", "bending_foam")


class ScaffoldWindowError(ValueError):
    """Fail-closed typed error, never stripped under python3 -O."""

    def __init__(self, code: str, message: str) -> None:
        self.code = code
        self.message = message
        super().__init__(f"{code}: {message}")


def require(cond: bool, code: str, message: str) -> None:
    if not cond:
        raise ScaffoldWindowError(code, message)


# ---------------------------------------------------------------------------
# Strict typing and parsing
# ---------------------------------------------------------------------------

def require_rat(val: Any, label: str) -> Fraction:
    require(type(val) is not float, "FLOAT_REJECTED", f"{label} is a float")
    require(type(val) is Fraction or type(val) is int, "INVALID_RATIONAL_TYPE", f"{label} must be int or Fraction")
    return Fraction(val)


def require_pos(val: Any, label: str) -> Fraction:
    q = require_rat(val, label)
    require(q > 0, "NON_POSITIVE", f"{label} must be > 0")
    return q


def require_porosity(val: Any, label: str = "porosity") -> Fraction:
    q = require_rat(val, label)
    require(0 < q < 1, "POROSITY_RANGE", f"{label} must lie strictly between 0 and 1")
    return q


def parse_decimal(val: Any, label: str) -> Fraction:
    require(type(val) is str, "NOT_A_STRING", f"{label} must be a decimal string")
    require(_DEC_RE.match(val) is not None, "BAD_DECIMAL", f"{label} is not a plain decimal: {val!r}")
    return Fraction(val)


def fmt_q(q: Fraction) -> str:
    return str(q.numerator) if q.denominator == 1 else f"{q.numerator}/{q.denominator}"


def fmt_dec(q: Fraction, places: int = DECIMAL_PLACES) -> str:
    scale = 10**places
    require((q * scale).denominator == 1, "DECIMAL_NOT_EXACT", "value is not a multiple of 10^-places")
    n = (q * scale).numerator
    sign = "-" if n < 0 else ""
    n = abs(n)
    return f"{sign}{n // scale}.{n % scale:0{places}d}"


def _reject_float(tok: str) -> Any:
    raise ScaffoldWindowError("FLOAT_REJECTED", f"JSON number with fraction or exponent: {tok}")


def _reject_const(tok: str) -> Any:
    raise ScaffoldWindowError("FLOAT_REJECTED", f"JSON constant {tok}")


def loads_strict(raw: bytes) -> Any:
    require(len(raw) <= MAX_JSON_BYTES, "JSON_TOO_LARGE", "json input too large")
    require(b"\r" not in raw, "CRLF_REJECTED", "LF-only line endings required")
    return json.loads(raw.decode("utf-8"), parse_float=_reject_float, parse_constant=_reject_const)


def validate_json_value(obj: Any, depth: int = 0) -> None:
    require(depth < 16, "JSON_DEPTH", "json nesting too deep")
    t = type(obj)
    if t in (str, bool) or obj is None:
        return
    if t is int:
        return
    if t is list:
        for x in obj:
            validate_json_value(x, depth + 1)
        return
    if t is dict:
        for k, v in obj.items():
            require(type(k) is str, "JSON_KEY", "json keys must be strings")
            validate_json_value(v, depth + 1)
        return
    raise ScaffoldWindowError("JSON_TYPE", f"type {t.__name__} not allowed in certificate (no floats)")


def canonical_json_bytes(obj: Any) -> bytes:
    validate_json_value(obj)
    return json.dumps(obj, sort_keys=True, separators=(",", ":"), ensure_ascii=True, allow_nan=False).encode("utf-8")


def sha256_hex(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------

def load_inputs_bytes(raw: bytes, *, check_hash: bool = True) -> dict[str, Any]:
    if check_hash:
        require(sha256_hex(raw) == INPUTS_SHA256, "INPUTS_SHA_MISMATCH", "inputs.json does not match the recorded sha256")
    data = loads_strict(raw)
    require(type(data) is dict, "INPUTS_SHAPE", "inputs must be an object")
    out: dict[str, Any] = {"raw": data}
    out["Es"] = {k: parse_decimal(data["solids"][k]["E_MPa"], f"Es[{k}]") for k in SOLID_ORDER}
    out["bands"] = {
        k: (parse_decimal(data["bands"][k]["lo_MPa"], f"{k}.lo"), parse_decimal(data["bands"][k]["hi_MPa"], f"{k}.hi"))
        for k in BAND_ORDER
    }
    out["c"] = parse_decimal(data["lattice"]["c_iso_F3plus"], "c_iso_F3plus")
    out["c9"] = parse_decimal(data["lattice"]["c_iso_F3plus_cert_9dp"], "c_iso_F3plus_cert_9dp")
    out["C_foam"] = parse_decimal(data["foam"]["C"], "foam.C")
    out["rho_max"] = parse_decimal(data["regime"]["rho_max_thin_strut"], "rho_max")
    h2 = data["h2"]
    out["h2"] = {
        "E_unseeded": parse_decimal(h2["E_C_unseeded_MPa"], "E_unseeded"),
        "E_treated": parse_decimal(h2["E_C_cells_G6P_AA_CRFP_MPa"], "E_treated"),
        "bioeng_porosity": parse_decimal(h2["bioeng2021_design_porosity"], "bioeng2021_design_porosity"),
    }
    for k in SOLID_ORDER:
        require_pos(out["Es"][k], k)
    for k, (lo, hi) in out["bands"].items():
        require(0 < lo < hi, "BAND_ORDER", f"band {k} must satisfy 0 < lo < hi")
    return out


def load_inputs(path: Path = INPUTS_PATH) -> dict[str, Any]:
    return load_inputs_bytes(path.read_bytes())


# ---------------------------------------------------------------------------
# Laws. All windows are computed in s = rho^2 so that every comparison is exact.
# ---------------------------------------------------------------------------

def check_c(c: Any) -> Fraction:
    q = require_pos(c, "c")
    require(q <= 1, "C_ABOVE_VOIGT", "stretch coefficient c above 1 would break the Voigt bound")
    return q


def s_stretch(E: Fraction, Es: Fraction, c: Fraction, C_foam: Fraction) -> Fraction:
    """E = c rho Es  =>  rho = E/(c Es), s = rho^2."""
    rho = E / (check_c(c) * Es)
    return rho * rho


def s_bending(E: Fraction, Es: Fraction, c: Fraction, C_foam: Fraction) -> Fraction:
    """E = C rho^2 Es  =>  s = rho^2 = E/(C Es)."""
    return E / (require_pos(C_foam, "C_foam") * Es)


LAWS = {"stretch_F3plus": s_stretch, "bending_foam": s_bending}


def sqrt_bounds(s: Fraction, places: int = DECIMAL_PLACES) -> tuple[Fraction, Fraction]:
    """Decimal floor and ceiling of sqrt(s), exact integer arithmetic."""
    require(s >= 0, "NEGATIVE_RADICAND", "radicand must be >= 0")
    scale2 = 10 ** (2 * places)
    num = s.numerator * scale2
    fl = isqrt(num // s.denominator)
    exact = fl * fl * s.denominator == num
    ce = fl if exact else fl + 1
    return Fraction(fl, 10**places), Fraction(ce, 10**places)


def _try_exact_sqrt(s: Fraction) -> Fraction | None:
    n, d = isqrt(s.numerator), isqrt(s.denominator)
    return Fraction(n, d) if n * n == s.numerator and d * d == s.denominator else None


def rho_edge(s: Fraction, law: str) -> dict[str, str]:
    fl, ce = sqrt_bounds(s)
    r = _try_exact_sqrt(s)
    return {"rho_floor": fmt_dec(fl), "rho_ceil": fmt_dec(ce),
            "rho_exact": fmt_q(r) if r is not None else "sqrt(" + fmt_q(s) + ")"}


def piece(s_a: Fraction, s_b: Fraction, law: str, *, open_top: bool = False) -> dict[str, Any]:
    """A rho interval [sqrt(s_a), sqrt(s_b)] with porosity bounds = 1 - rho (outward rounded)."""
    a_fl, a_ce = sqrt_bounds(s_a)
    b_fl, b_ce = sqrt_bounds(s_b)
    return {
        "rho_lo": rho_edge(s_a, law),
        "rho_hi": rho_edge(s_b, law),
        "top_open_at_rho_1": open_top,
        "porosity_lo_floor": fmt_dec(1 - b_ce),
        "porosity_hi_ceil": fmt_dec(1 - a_fl),
    }


def window(law: str, solid: str, band: str, inp: dict[str, Any], *, laws: dict[str, Any] | None = None) -> dict[str, Any]:
    fn = (laws or LAWS)[law]
    Es = require_pos(inp["Es"][solid], "Es")
    lo, hi = inp["bands"][band]
    c, Cf, reg = inp["c"], inp["C_foam"], require_pos(inp["rho_max"], "rho_max")
    reg_s = reg * reg
    s_lo, s_hi = fn(lo, Es, c, Cf), fn(hi, Es, c, Cf)
    rec: dict[str, Any] = {
        "solid": solid, "band": band, "law": law,
        "Es_MPa": fmt_q(Es), "band_lo_MPa": fmt_q(lo), "band_hi_MPa": fmt_q(hi),
        "voigt_band_lo_reachable": lo < Es,
        "voigt_band_hi_reachable": hi < Es,
        "voigt_verdict": "BAND_UNREACHABLE" if lo >= Es else ("BAND_PARTLY_REACHABLE" if hi >= Es else "BAND_REACHABLE"),
    }
    if s_lo >= 1:
        rec.update(window_status="EMPTY", regime_label="EMPTY", full=None, in_regime=None, outside_regime=None,
                   note="model needs rho >= 1, so no porosity in (0,1) reaches the band")
        return rec
    top_open = s_hi >= 1
    s_top = Fraction(1) if top_open else s_hi
    rec["window_status"] = "NONEMPTY_TOP_CAPPED_AT_SOLID" if top_open else "NONEMPTY"
    rec["full"] = piece(s_lo, s_top, law, open_top=top_open)
    if s_top <= reg_s:
        label = "IN_REGIME"
    elif s_lo > reg_s:
        label = "OUTSIDE_REGIME"
    else:
        label = "SPLIT"
    rec["regime_label"] = label
    rec["in_regime"] = piece(s_lo, min(s_top, reg_s), law) if s_lo <= reg_s else None
    rec["outside_regime"] = piece(max(s_lo, reg_s), s_top, law, open_top=top_open) if s_top > reg_s else None
    return rec


def build_windows(inp: dict[str, Any], *, laws: dict[str, Any] | None = None) -> list[dict[str, Any]]:
    return [window(law, s, b, inp, laws=laws) for s in SOLID_ORDER for b in BAND_ORDER for law in LAW_ORDER]


def build_comparison(inp: dict[str, Any]) -> list[dict[str, Any]]:
    """Per band edge: which law reaches the modulus at the lower solid fraction (higher porosity)?"""
    c, Cf = inp["c"], inp["C_foam"]
    out = []
    for solid in SOLID_ORDER:
        Es = inp["Es"][solid]
        row: dict[str, Any] = {"solid": solid, "crossover_E_MPa_exact": fmt_q(c * c * Es) if Cf == 1 else None, "edges": []}
        for band in BAND_ORDER:
            for tag, E in zip(("lo", "hi"), inp["bands"][band]):
                sl, sb = s_stretch(E, Es, c, Cf), s_bending(E, Es, c, Cf)
                row["edges"].append({
                    "band": band, "edge": tag, "E_MPa": fmt_q(E),
                    "lattice_needs_lower_rho_than_foam": sl < sb,
                    "lattice_rho_below_1": sl < 1, "foam_rho_below_1": sb < 1,
                })
        out.append(row)
    return out


def c_sensitivity(inp: dict[str, Any]) -> dict[str, str]:
    rel = abs(inp["c9"] / inp["c"] - 1)
    require(rel < Fraction(1, 10000), "C_SENSITIVITY", "stated c and certificate c differ by more than 0.01 percent")
    return {"relative_difference_c9_over_c_minus_1_exact": fmt_q(inp["c9"] / inp["c"] - 1),
            "all_rho_edges_of_stretch_law_scale_by": "c/c9"}


# ---------------------------------------------------------------------------
# Voigt bound and the H2 check
# ---------------------------------------------------------------------------

def require_within_voigt(E: Any, porosity: Any, Es: Any) -> None:
    E, p, Es = require_pos(E, "E"), require_porosity(porosity), require_pos(Es, "Es")
    require(E <= (1 - p) * Es, "VOIGT_EXCEEDED", "modulus above the Voigt bound (1 - porosity) * Es")


def h2_require_consistent(inp: dict[str, Any], porosity: Any) -> None:
    require_within_voigt(inp["h2"]["E_treated"], porosity, inp["Es"]["ABS_M30i"])


def h2_check(inp: dict[str, Any]) -> dict[str, Any]:
    Es = inp["Es"]["ABS_M30i"]
    e0, e1 = inp["h2"]["E_unseeded"], inp["h2"]["E_treated"]
    p_ctx = inp["h2"]["bioeng_porosity"]
    rho_need = e1 / Es
    p_max = 1 - rho_need
    require(0 < p_max < 1, "H2_BOUNDS", "unexpected Voigt threshold")
    fl, ce = sqrt_bounds(e0 / Es)
    fl1, ce1 = sqrt_bounds(e1 / Es)
    cap_ctx = (1 - p_ctx) * Es
    return {
        "solid": "ABS_M30i", "Es_MPa": fmt_q(Es),
        "E_unseeded_MPa": fmt_q(e0), "E_treated_MPa": fmt_q(e1),
        "ratio_treated_over_unseeded_exact": fmt_q(e1 / e0),
        "voigt_rule": "E <= (1 - porosity) * Es",
        "treated_value_possible_only_if_porosity_at_most_exact": fmt_q(p_max),
        "treated_value_possible_only_if_porosity_at_most_decimal_floor": fmt_dec(Fraction((p_max * 10**DECIMAL_PLACES).__floor__(), 10**DECIMAL_PLACES)),
        "porosity_stated_in_JOSR2017": None,
        "context_porosity_from_bioeng2021_design": fmt_q(p_ctx),
        "voigt_cap_at_context_porosity_MPa": fmt_q(cap_ctx),
        "cap_at_context_porosity_exceeds_treated_value": cap_ctx > e1,
        "unseeded_value_within_cap_at_context_porosity": e0 <= cap_ctx,
        "foam_equivalent_rho_unseeded_floor_ceil_illustration_only": [fmt_dec(fl), fmt_dec(ce)],
        "foam_equivalent_rho_treated_floor_ceil_illustration_only": [fmt_dec(fl1), fmt_dec(ce1)],
        "verdict": "NOT_SHOWN",
        "reason": ("Bounds alone cannot rule out the reported rise. The scaffold solid's own Voigt cap, "
                   "(1 - porosity) * Es, exceeds 860.02 MPa for any porosity at or below the exact value above, "
                   "and the paper does not state the porosity. A layer that joins struts can also change how the "
                   "network carries load, which a Voigt bound does not model. This is a limit of bounds, not a finding about the measurement."),
        "later_studies_on_modulus": "Bioengineering 2021 (n=10) and JCTR 2023 (n=7), same group: no significant modulus change reported",
    }


# ---------------------------------------------------------------------------
# Certificate
# ---------------------------------------------------------------------------

def build_payload(inp: dict[str, Any], controls: list[dict[str, Any]] | None = None) -> dict[str, Any]:
    pay: dict[str, Any] = {
        "evidence_label": "model_checker_exact_Q_not_bench_measurement",
        "decimal_places": DECIMAL_PLACES,
        "rounding": "rho and porosity bounds rounded outward at 6 decimals; exact forms given as p/q or sqrt(p/q)",
        "inputs_sha256": INPUTS_SHA256,
        "c_iso_F3plus_used": fmt_q(inp["c"]),
        "foam_C_used": fmt_q(inp["C_foam"]),
        "rho_regime_limit": fmt_q(inp["rho_max"]),
        "c_sensitivity": c_sensitivity(inp),
        "windows": build_windows(inp),
        "law_comparison": build_comparison(inp),
        "h2_josr2017_table4": h2_check(inp),
    }
    if controls is not None:
        pay["must_fail_controls"] = controls
        pay["all_controls_rejected"] = all(c["rejected"] for c in controls)
    return pay


def make_cert(payload: dict[str, Any]) -> dict[str, Any]:
    psha = sha256_hex(canonical_json_bytes(payload))
    env = {"schema": CERT_SCHEMA, "payload_sha256": psha, "payload": payload}
    return {**env, "certificate_sha256": sha256_hex(canonical_json_bytes(env))}


def verify_cert(cert: Any, expected_payload: dict[str, Any]) -> tuple[str, str]:
    require(type(cert) is dict and set(cert) == {"schema", "payload_sha256", "certificate_sha256", "payload"},
            "CERT_SHAPE", "certificate keys wrong")
    require(cert["schema"] == CERT_SCHEMA, "CERT_SCHEMA", "schema mismatch")
    for k in ("payload_sha256", "certificate_sha256"):
        v = cert[k]
        require(type(v) is str and len(v) == 64 and set(v) <= _HEX, "CERT_HASH_FORMAT", f"{k} malformed")
    psha = sha256_hex(canonical_json_bytes(cert["payload"]))
    require(psha == cert["payload_sha256"], "PAYLOAD_SHA_MISMATCH", "payload_sha256 mismatch")
    env = {"schema": cert["schema"], "payload_sha256": psha, "payload": cert["payload"]}
    csha = sha256_hex(canonical_json_bytes(env))
    require(csha == cert["certificate_sha256"], "CERTIFICATE_SHA_MISMATCH", "certificate_sha256 mismatch")
    require(canonical_json_bytes(cert["payload"]) == canonical_json_bytes(expected_payload),
            "CERT_MISMATCH", "stored payload differs from recomputed payload")
    return psha, csha


# ---------------------------------------------------------------------------
# Must-fail controls. Each must raise ScaffoldWindowError with the stated code.
# ---------------------------------------------------------------------------

def _expect(name: str, code: str, fn: Any) -> dict[str, Any]:
    try:
        fn()
    except ScaffoldWindowError as e:
        require(e.code == code, "CONTROL_WRONG_CODE", f"control {name}: expected {code}, got {e.code}")
        return {"name": name, "expected_code": code, "rejected": True}
    raise ScaffoldWindowError("CONTROL_NOT_REJECTED", f"control {name} was accepted")


def run_controls(inp: dict[str, Any]) -> list[dict[str, Any]]:
    Es = inp["Es"]["ABS_M30i"]
    good = build_payload(inp)
    out: list[dict[str, Any]] = []

    out.append(_expect("planted_modulus_above_voigt", "VOIGT_EXCEEDED",
                       lambda: require_within_voigt(Fraction(1300), Fraction(1, 2), Es)))

    def _porosity() -> None:
        for bad in (Fraction(0), Fraction(1), Fraction(-1, 10), Fraction(11, 10)):
            try:
                require_porosity(bad)
            except ScaffoldWindowError as e:
                require(e.code == "POROSITY_RANGE", "CONTROL_WRONG_CODE", "porosity code")
            else:
                raise ScaffoldWindowError("CONTROL_NOT_REJECTED", f"porosity {bad} accepted")
        raise ScaffoldWindowError("POROSITY_RANGE", "all four out-of-range porosities rejected")
    out.append(_expect("porosity_outside_open_unit_interval", "POROSITY_RANGE", _porosity))

    def _float() -> None:
        bad = dict(inp)
        bad["c"] = 0.12805
        window("stretch_F3plus", "ABS_M30i", "trabecular_human_apparent", bad)
    out.append(_expect("float_in_fraction_path", "FLOAT_REJECTED", _float))

    def _bool() -> None:
        require_rat(True, "flag")
    out.append(_expect("bool_as_rational", "INVALID_RATIONAL_TYPE", _bool))

    def _swap() -> None:
        swapped = {"stretch_F3plus": s_bending, "bending_foam": s_stretch}
        bad = build_payload(inp)
        bad["windows"] = build_windows(inp, laws=swapped)
        require(canonical_json_bytes(bad) != canonical_json_bytes(good), "SWAP_NOT_VISIBLE", "swap left the payload unchanged")
        verify_cert(make_cert(bad), good)
    out.append(_expect("stretch_and_bending_laws_swapped", "CERT_MISMATCH", _swap))

    def _tamper_inputs() -> None:
        raw = bytearray(INPUTS_PATH.read_bytes())
        i = raw.index(b'"E_MPa": "2400"')
        raw[i + 12] = ord("3")
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "inputs.json"
            p.write_bytes(bytes(raw))
            load_inputs(p)
    out.append(_expect("tampered_inputs_hash", "INPUTS_SHA_MISMATCH", _tamper_inputs))

    def _json_float() -> None:
        raw = INPUTS_PATH.read_bytes().replace(b'"E_MPa": "2400"', b'"E_MPa": 2400.0', 1)
        load_inputs_bytes(raw, check_hash=False)
    out.append(_expect("json_float_literal", "FLOAT_REJECTED", _json_float))

    out.append(_expect("lattice_coefficient_above_one", "C_ABOVE_VOIGT", lambda: check_c(Fraction(11, 10))))

    def _regime_hidden() -> None:
        bad = copy.deepcopy(good)
        row = next(w for w in bad["windows"] if w["regime_label"] == "OUTSIDE_REGIME")
        row["regime_label"] = "IN_REGIME"
        verify_cert(make_cert(bad), good)
    out.append(_expect("regime_flag_relabelled", "CERT_MISMATCH", _regime_hidden))

    def _h2() -> None:
        h2_require_consistent(inp, Fraction(7, 10))
    out.append(_expect("h2_porosity_that_voigt_contradicts", "VOIGT_EXCEEDED", _h2))

    def _h2_verdict() -> None:
        bad = copy.deepcopy(good)
        bad["h2_josr2017_table4"]["verdict"] = "RULED_OUT"
        verify_cert(make_cert(bad), good)
    out.append(_expect("h2_verdict_upgraded", "CERT_MISMATCH", _h2_verdict))
    return out


# ---------------------------------------------------------------------------
# Output
# ---------------------------------------------------------------------------

def table_lines(payload: dict[str, Any]) -> list[str]:
    lines = ["solid | band | law | voigt | regime | full rho (floor..ceil) | in-regime porosity"]
    for w in payload["windows"]:
        if w["full"] is None:
            lines.append(f"{w['solid']} | {w['band'][:4]} | {w['law']} | {w['voigt_verdict']} | EMPTY | - | -")
            continue
        f = w["full"]
        ir = w["in_regime"]
        irs = f"{ir['porosity_lo_floor']}..{ir['porosity_hi_ceil']}" if ir else "none"
        lines.append(f"{w['solid']} | {w['band'][:4]} | {w['law']} | {w['voigt_verdict']} | {w['regime_label']} | "
                     f"{f['rho_lo']['rho_floor']}..{f['rho_hi']['rho_ceil']} | {irs}")
    return lines


def main(argv: list[str] | None = None) -> int:
    argv = list(sys.argv[1:] if argv is None else argv)
    require(argv in ([], ["--write"]), "USAGE", "usage: scaffold_window.py [--write]")
    inp = load_inputs()
    controls = run_controls(inp)
    payload = build_payload(inp, controls)
    require(payload["all_controls_rejected"] is True, "CONTROLS", "a must-fail control was accepted")
    for line in table_lines(payload):
        print(line)
    print("H2 verdict:", payload["h2_josr2017_table4"]["verdict"])
    print("controls rejected:", len(controls))
    if argv == ["--write"]:
        cert = make_cert(payload)
        CERT_PATH.write_bytes(canonical_json_bytes(cert) + b"\n")
        print(f"WROTE {CERT_SCHEMA} payload_sha256={cert['payload_sha256']} certificate_sha256={cert['certificate_sha256']}")
        return 0
    cert = loads_strict(CERT_PATH.read_bytes())
    psha, csha = verify_cert(cert, payload)
    print(f"OK {CERT_SCHEMA} payload_sha256={psha} certificate_sha256={csha}")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except ScaffoldWindowError as exc:
        print(f"FAIL {exc}", file=sys.stderr)
        sys.exit(1)
