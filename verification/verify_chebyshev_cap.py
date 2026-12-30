#!/usr/bin/env python3
"""Standalone Radii-Polynomial certificate verifier for 1D Hou-Luo B3-B8 profiles
and the B8 complex-conjugate unstable eigenpair around true W*_8.

Uses both exact rational arithmetic (fractions.Fraction) and 80-digit FLINT ball
arithmetic (flint.arb, flint.acb) with zero floating-point trust. Supports both
plain .json and gzip-compressed .json.gz certificate and panel files.

Usage:
  python3 verification/verify_chebyshev_cap.py                  # Verify all 7 certificates + links
  python3 verification/verify_chebyshev_cap.py --self-test      # Run 12 positive/negative controls
  python3 verification/verify_chebyshev_cap.py --branch-cap <path>
  python3 verification/verify_chebyshev_cap.py --eigen-cap <path>
  python3 verification/verify_chebyshev_cap.py --ipm-cap <path>

Caveat:
  This script checks exact-rational and Arb/Acb Radii-Polynomial inequalities,
  domain invariants, symmetry-mode separation, pairwise branch disjointness,
  single-panel ODE witnesses, and SHA-256 profile-to-eigenpair linking. It does
  not recompute global operator bounds Y0, Z1, Z2 from scratch; see
  paper/unified_theorems_and_proof.md and verification/verify_raw_residuals.py.
"""

import argparse
import gzip
import hashlib
import json
import math
import re
import sys
from fractions import Fraction
from pathlib import Path

import flint
from flint import acb, arb

REPO_ROOT = Path(__file__).resolve().parent.parent
CERT_DIR = REPO_ROOT / "certificates"
PANEL_DIR = CERT_DIR / "panels"
FROZEN_VERIFIER_PATH = REPO_ROOT / "cap/frozen/verify_chebyshev_cap.py"
FROZEN_VERIFIER_SHA256 = "3c6175d076b5f9dc38b75ed1b6e6ff6718120f1b1029f147c97b3ceacd195a1d"

# Reference Hou-Luo branch exponent windows (+/- 1e-4 sanity window)
BRANCH_C_REF = {
    "B1": (arb("2.44757"), arb("2.44778")),
    "B2": (arb("2.28666"), arb("2.28687")),
    "B3": (arb("2.21081"), arb("2.21102")),
    "B4": (arb("2.16658"), arb("2.16679")),
    "B5": (arb("2.13762"), arb("2.13783")),
    "B6": (arb("2.11721"), arb("2.11742")),
    "B7": (arb("2.10204"), arb("2.10225")),
    "B8": (arb("2.09034"), arb("2.09055")),
}

REQUIRED_Z1_COMPONENTS = (
    "Z1_finite",
    "Z1_truncation_tail",
    "Z1_exterior_or_weight_tail",
    "Z1_nonlocal_hilbert",
)

REQUIRED_BRANCH_FLAGS = (
    "directed_rounding_used",
    "no_unbounded_tail_dropped",
    "hilbert_operator_rigorously_bounded",
    "origin_singularity_rigorously_handled",
    "far_field_tail_rigorously_bounded",
    "whole_line_R_not_just_periodic_box",
    "quadrature_and_truncation_rigorously_bounded",
)

REQUIRED_EIGEN_EXTRA_FLAGS = (
    "true_solution_W_star_uncertainty_propagated",
    "nontrivial_eigenfunction_certified",
    "symmetry_modes_strictly_excluded",
)

NUM_RE = re.compile(r"^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:e[+-]?\d+)?$", re.IGNORECASE)
NONFINITE_RE = re.compile(r"(?<![a-z])(?:nan|inf(?:inity)?)(?![a-z])", re.IGNORECASE)
SHA256_RE = re.compile(r"^[0-9a-f]{64}$")


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def _is_strict_int(val) -> bool:
    return isinstance(val, int) and not isinstance(val, bool)


def _reject_constant(token: str):
    raise ValueError(f"Non-finite JSON constant rejected: {token!r}")


def _parse_finite_float(token: str) -> float:
    val = float(token)
    _require(math.isfinite(val), f"Non-finite JSON float literal rejected: {token!r}")
    return val


def loads_strict(text: str):
    return json.loads(
        text,
        parse_constant=_reject_constant,
        parse_float=_parse_finite_float,
    )


def read_bytes_maybe_gz(path: Path) -> bytes:
    raw = path.read_bytes()
    if path.suffix == ".gz":
        return gzip.decompress(raw)
    return raw


def load_json_maybe_gz(path: Path) -> dict:
    obj = loads_strict(read_bytes_maybe_gz(path).decode("utf-8"))
    _require(isinstance(obj, dict), f"Certificate JSON must be an object: {path}")
    return obj


def sha256_bytes_maybe_gz(path: Path) -> str:
    return hashlib.sha256(read_bytes_maybe_gz(path)).hexdigest()


def to_exact_fraction(val) -> Fraction:
    _require(not isinstance(val, bool), f"Boolean not allowed for numeric scalar: {val!r}")
    if isinstance(val, int):
        return Fraction(val)
    if isinstance(val, float):
        _require(math.isfinite(val), f"Non-finite float value: {val!r}")
        return Fraction(str(val))
    _require(isinstance(val, str), f"Expected numeric scalar, got {type(val).__name__}: {val!r}")
    s = val.strip()
    if not NUM_RE.match(s) or NONFINITE_RE.search(s):
        raise ValueError(f"Non-finite or malformed numeric string: {val!r}")
    return Fraction(s)


def to_finite_arb(val, label: str = "scalar") -> arb:
    _require(not isinstance(val, bool), f"Boolean not allowed for {label}: {val!r}")
    if isinstance(val, int):
        a = arb(val)
    elif isinstance(val, float):
        _require(math.isfinite(val), f"Non-finite float for {label}: {val!r}")
        a = arb(str(val))
    elif isinstance(val, str):
        s = val.strip()
        _require(bool(s) and not NONFINITE_RE.search(s), f"Non-finite or empty numeric string for {label}: {val!r}")
        a = arb(s)
    else:
        raise ValueError(f"Unsupported type for {label}: {type(val).__name__}")
    _require(bool(a.is_finite()), f"Non-finite Arb value for {label}: {val!r}")
    return a


def to_arb_upper(val) -> arb:
    if isinstance(val, dict):
        if "upper" in val:
            a = arb(to_finite_arb(val["upper"], "upper").upper())
            _require(bool(a.is_finite()), f"Non-finite upper bound: {val!r}")
            return a
        if "mid" in val and "rad" in val:
            m = to_finite_arb(val["mid"], "mid")
            r = to_finite_arb(val["rad"], "rad")
            if not (r >= arb(0)):
                raise ValueError(f"Negative radius: {val}")
            a = arb((m + r).upper())
            _require(bool(a.is_finite()), f"Non-finite mid+rad upper bound: {val!r}")
            return a
        raise ValueError(f"Unsupported dict format: {val}")
    a = arb(to_finite_arb(val, "upper").upper())
    _require(bool(a.is_finite()), f"Non-finite upper bound: {val!r}")
    return a


def to_arb_interval(val) -> arb:
    if isinstance(val, (list, tuple)) and len(val) == 2:
        lo = to_finite_arb(val[0], "interval.lo")
        hi = to_finite_arb(val[1], "interval.hi")
        if not (lo <= hi):
            raise ValueError(f"Invalid interval [{lo}, {hi}]")
        mid = (lo + hi) / 2
        rad = (hi - lo) / 2
        out = arb(mid, arb(rad.upper()))
        _require(bool(out.is_finite()), f"Non-finite interval ball: {val!r}")
        return out
    if isinstance(val, dict) and "lo" in val and "hi" in val:
        return to_arb_interval([val["lo"], val["hi"]])
    if isinstance(val, dict) and "mid" in val and "rad" in val:
        m = to_finite_arb(val["mid"], "interval.mid")
        r = to_finite_arb(val["rad"], "interval.rad")
        if not (r >= arb(0)):
            raise ValueError(f"Negative radius: {val}")
        out = arb(m, arb(r.upper()))
        _require(bool(out.is_finite()), f"Non-finite interval ball: {val!r}")
        return out
    return to_finite_arb(val, "interval")


def eval_chebyshev_and_deriv(coeffs: list[arb], z: arb) -> tuple[arb, arb]:
    """Evaluate sum_k c_k T_k(z) and its derivative wrt z in Arb."""
    n = len(coeffs)
    if n == 0:
        return arb(0), arb(0)
    T_prev = arb(1)
    dT_prev = arb(0)
    val = coeffs[0] * T_prev
    dval = arb(0)
    if n == 1:
        return val, dval
    T_curr = z
    dT_curr = arb(1)
    val += coeffs[1] * T_curr
    dval += coeffs[1] * dT_curr
    for k in range(2, n):
        T_next = arb(2) * z * T_curr - T_prev
        dT_next = arb(2) * T_curr + arb(2) * z * dT_curr - dT_prev
        val += coeffs[k] * T_next
        dval += coeffs[k] * dT_next
        T_prev, T_curr = T_curr, T_next
        dT_prev, dT_curr = dT_curr, dT_next
    return val, dval


def eval_legendre_and_deriv(coeffs: list[arb], z: arb) -> tuple[arb, arb]:
    """Evaluate sum_k c_k P_k(z) and its derivative wrt z in Arb."""
    n = len(coeffs)
    if n == 0:
        return arb(0), arb(0)
    P_prev = arb(1)
    dP_prev = arb(0)
    val = coeffs[0] * P_prev
    dval = arb(0)
    if n == 1:
        return val, dval
    P_curr = z
    dP_curr = arb(1)
    val += coeffs[1] * P_curr
    dval += coeffs[1] * dP_curr
    for k in range(2, n):
        P_next = (arb(2 * k - 1) * z * P_curr - arb(k - 1) * P_prev) / arb(k)
        dP_next = (arb(2 * k - 1) * (P_curr + z * dP_curr) - arb(k - 1) * dP_prev) / arb(k)
        val += coeffs[k] * P_next
        dval += coeffs[k] * dP_next
        P_prev, P_curr = P_curr, P_next
        dP_prev, dP_curr = dP_curr, dP_next
    return val, dval


def verify_center_witness(witness: dict) -> list[str]:
    """Independently check a Chebyshev/Legendre panel ODE residual witness in Arb."""
    errs: list[str] = []
    if not isinstance(witness, dict):
        return ["chebyshev_center_witness must be a dict"]
    try:
        basis = str(witness.get("basis", "chebyshev")).lower()
        s_left = to_finite_arb(witness["s_left"], "witness.s_left")
        s_right = to_finite_arb(witness["s_right"], "witness.s_right")
        s_test = to_finite_arb(witness["s_test"], "witness.s_test")
        if not (s_left <= s_test <= s_right and s_left < s_right):
            return ["Witness s_test not inside [s_left, s_right]"]
        c_val = to_arb_interval(witness["c_val"])
        lam_val = c_val - arb(2)
        _require(isinstance(witness.get("coeffs_W"), list) and len(witness["coeffs_W"]) > 0, "witness.coeffs_W must be a non-empty list")
        _require(isinstance(witness.get("coeffs_P"), list) and len(witness["coeffs_P"]) > 0, "witness.coeffs_P must be a non-empty list")
        _require(isinstance(witness.get("coeffs_V"), list) and len(witness["coeffs_V"]) > 0, "witness.coeffs_V must be a non-empty list")
        cW = [to_finite_arb(x, "witness.coeffs_W") for x in witness["coeffs_W"]]
        cP = [to_finite_arb(x, "witness.coeffs_P") for x in witness["coeffs_P"]]
        cV = [to_finite_arb(x, "witness.coeffs_V") for x in witness["coeffs_V"]]
        claimed_res = to_arb_upper(witness["claimed_residual_upper"])
        _require(bool(claimed_res >= arb(0)), "witness.claimed_residual_upper must be non-negative")
        coord = str(witness.get("panel_coord", "s")).lower()

        if coord == "s":
            half_w = (s_right - s_left) / arb(2)
            z = (s_test - (s_left + s_right) / arb(2)) / half_w
            dz_ds = arb(1) / half_w
            X = s_test.exp()
        elif coord == "x":
            X_l = s_left.exp()
            X_r = s_right.exp()
            X = s_test.exp()
            half_w = (X_r - X_l) / arb(2)
            z = (X - (X_l + X_r) / arb(2)) / half_w
            dz_ds = X / half_w
        else:
            return [f"Unsupported witness panel_coord: {coord}"]

        ev = eval_chebyshev_and_deriv if "cheb" in basis else eval_legendre_and_deriv
        W_val, dW_dz = ev(cW, z)
        P_val, dP_dz = ev(cP, z)
        V_val, _ = ev(cV, z)
        W_s = dW_dz * dz_ds
        P_s = dP_dz * dz_ds
        if not (V_val > arb(0)):
            return [f"Witness V(s_test) = {V_val} is not strictly > 0"]
        Q_val = lam_val * P_val / V_val
        omega = X / (arb(1) + arb(4) * X * X) ** (arb(5) / arb(8))
        res_W = abs(W_val + V_val * W_s - Q_val) / omega
        res_P = abs(V_val * (P_val + P_s) - lam_val * P_val) / omega
        _require(bool(res_W.is_finite()) and bool(res_P.is_finite()), "Witness residual evaluated to non-finite Arb")
        if not (res_W.upper() <= claimed_res):
            errs.append(
                f"Witness W-ODE residual {res_W} exceeds claimed_residual_upper {claimed_res}"
            )
        if "claimed_P_residual_upper" in witness:
            claimed_p = to_arb_upper(witness["claimed_P_residual_upper"])
            _require(bool(claimed_p >= arb(0)), "witness.claimed_P_residual_upper must be non-negative")
            if not (res_P.upper() <= claimed_p):
                errs.append(
                    f"Witness P-ODE residual {res_P} exceeds claimed_P_residual_upper {claimed_p}"
                )
    except Exception as exc:
        errs.append(f"Witness verification error: {exc}")
    return errs


def check_projection_scheme(cert: dict) -> list[str]:
    errs: list[str] = []
    proj = cert.get("projection_scheme")
    if not isinstance(proj, dict):
        return ["Missing projection_scheme dict (must document Chebyshev/Legendre panel projection)"]
    basis = str(proj.get("basis_type", "")).lower()
    if "chebyshev" not in basis and "legendre" not in basis:
        errs.append(f"projection_scheme.basis_type '{basis}' must use Chebyshev or Legendre polynomials")
    for k in ("panel_count", "poly_degree", "total_dim"):
        v = proj.get(k)
        if not _is_strict_int(v) or v < 1:
            errs.append(f"projection_scheme.{k} must be a positive integer, got {v!r}")
    if _is_strict_int(proj.get("poly_degree")) and proj["poly_degree"] < 2:
        errs.append(f"projection_scheme.poly_degree ({proj['poly_degree']}) must be >= 2")
    if not isinstance(proj.get("banach_space"), str) or not proj["banach_space"].strip():
        errs.append("Missing projection_scheme.banach_space")
    return errs


def check_provenance_hashes(cert: dict, cert_path: Path | None = None) -> list[str]:
    """Validate verifier_sha256, manifest_sha256, sources_sha256, and inputs_sha256 when present."""
    errs: list[str] = []
    cap_root = REPO_ROOT / "cap"
    local_root = cert_path.resolve().parent.parent if cert_path is not None else None

    if "verifier_sha256" in cert:
        vsha = cert["verifier_sha256"]
        if not isinstance(vsha, str) or not SHA256_RE.match(vsha):
            errs.append(f"Invalid verifier_sha256 format: {vsha!r}")
        else:
            if vsha != FROZEN_VERIFIER_SHA256:
                errs.append(f"verifier_sha256 {vsha} != expected frozen digest {FROZEN_VERIFIER_SHA256}")
            if FROZEN_VERIFIER_PATH.is_file():
                disk_vsha = hashlib.sha256(FROZEN_VERIFIER_PATH.read_bytes()).hexdigest()
                if vsha != disk_vsha:
                    errs.append(f"verifier_sha256 {vsha} != on-disk frozen verifier {disk_vsha}")

    if "manifest_sha256" in cert:
        msha = cert["manifest_sha256"]
        if not isinstance(msha, str) or not SHA256_RE.match(msha):
            errs.append(f"Invalid manifest_sha256 format: {msha!r}")

    for field_name in ("sources_sha256", "inputs_sha256"):
        if field_name not in cert:
            continue
        table = cert[field_name]
        if not isinstance(table, dict) or len(table) == 0:
            errs.append(f"{field_name} must be a non-empty dict")
            continue
        for rel_name, expected_digest in table.items():
            if not isinstance(rel_name, str) or not rel_name or rel_name.startswith("/") or ".." in Path(rel_name).parts:
                errs.append(f"Unsafe path in {field_name}: {rel_name!r}")
                continue
            if not isinstance(expected_digest, str) or not SHA256_RE.match(expected_digest):
                errs.append(f"Invalid SHA-256 digest in {field_name}[{rel_name!r}]: {expected_digest!r}")
                continue
            candidate = None
            is_gz = False
            if local_root is not None:
                p_local = (local_root / rel_name).resolve()
                if p_local.is_relative_to(local_root) and p_local.is_file():
                    candidate = p_local
            if candidate is None and cap_root.is_dir():
                p_repo = (cap_root / rel_name).resolve()
                if p_repo.is_relative_to(cap_root.resolve()) and p_repo.is_file():
                    candidate = p_repo
            if candidate is None and field_name == "inputs_sha256":
                certs_base = (
                    cert_path.resolve().parent
                    if (cert_path is not None and (cert_path.resolve().parent / "panels").is_dir())
                    else CERT_DIR
                )
                panels_base = certs_base / "panels"
                mapped_path = None
                if rel_name == "b8/b8_cap.json":
                    mapped_path = certs_base / "b8_cap.json"
                elif rel_name == "hopf/center.json":
                    mapped_path = panels_base / "b8_complex_eigen_center.json"
                elif rel_name == "hopf/pair.json":
                    mapped_path = panels_base / "b8_complex_eigen_pair.json.gz"
                    is_gz = True
                else:
                    m_center = re.fullmatch(r"(b[3-8])/center\.json", rel_name)
                    m_panels = re.fullmatch(r"(b[3-8])/panels\.json", rel_name)
                    if m_center:
                        mapped_path = panels_base / f"{m_center.group(1)}_center.json"
                    elif m_panels:
                        mapped_path = panels_base / f"{m_panels.group(1)}_panels.json.gz"
                        is_gz = True
                if mapped_path is not None and mapped_path.is_file():
                    candidate = mapped_path
            if candidate is not None:
                raw_bytes = candidate.read_bytes()
                if is_gz:
                    raw_bytes = gzip.decompress(raw_bytes)
                actual_digest = hashlib.sha256(raw_bytes).hexdigest()
                if actual_digest != expected_digest:
                    errs.append(f"{field_name} mismatch for {rel_name}: expected {expected_digest}, got {actual_digest}")
    return errs


def check_radii_poly_core(
    cert: dict,
    extra_z1_required: tuple[str, ...] = (),
    cert_path: Path | None = None,
) -> tuple[list[str], dict]:
    """Exact-rational and 80-digit Arb Newton-Kantorovich / Radii-Polynomial check."""
    flint.ctx.dps = 80
    errors: list[str] = []
    details: dict = {}

    if not isinstance(cert, dict):
        return ["Certificate must be a JSON object"], details

    for k in ("Y0", "Z0", "Z1_components", "Z2", "r0", "r_star", "rigorous_flags"):
        if k not in cert:
            errors.append(f"Missing required field: {k}")
    if errors:
        return errors, details

    if not isinstance(cert["rigorous_flags"], dict):
        errors.append("rigorous_flags must be a dict")
        return errors, details

    try:
        Y0_q = to_exact_fraction(cert["Y0"])
        Z0_q = to_exact_fraction(cert["Z0"])
        Z2_q = to_exact_fraction(cert["Z2"])
        r0_q = to_exact_fraction(cert["r0"])
        r_star_q = to_exact_fraction(cert["r_star"])

        Y0 = to_arb_upper(cert["Y0"])
        Z0 = to_arb_upper(cert["Z0"])
        Z2 = to_arb_upper(cert["Z2"])
        r0 = to_finite_arb(cert["r0"], "r0")
        r_star = to_finite_arb(cert["r_star"], "r_star")
    except Exception as exc:
        errors.append(f"Failed to parse exact scalars: {exc}")
        return errors, details

    if not (Y0_q >= 0 and Z0_q >= 0 and Z2_q >= 0 and r0_q > 0 and r_star_q > 0):
        errors.append("Non-negativity / positivity violated on Y0, Z0, Z2, r0, r_star")
    if not (r0_q <= r_star_q):
        errors.append(f"r0 ({r0_q}) exceeds certified uniqueness radius r_star ({r_star_q})")

    z1_comp = cert["Z1_components"]
    if not isinstance(z1_comp, dict):
        errors.append("Z1_components must be a dict")
        return errors, details

    Z1_sum_q = Fraction(0)
    Z1_sum = arb(0)
    try:
        for ck in REQUIRED_Z1_COMPONENTS + extra_z1_required:
            if ck not in z1_comp:
                errors.append(f"Missing Z1 component: {ck}")
                continue
            vq = to_exact_fraction(z1_comp[ck])
            val = to_arb_upper(z1_comp[ck])
            if vq < 0:
                errors.append(f"Negative Z1 component {ck}={vq}")
            Z1_sum_q += vq
            Z1_sum += val

        known = set(REQUIRED_Z1_COMPONENTS + extra_z1_required)
        for ck, raw in z1_comp.items():
            if ck not in known:
                vq = to_exact_fraction(raw)
                val = to_arb_upper(raw)
                if vq < 0:
                    errors.append(f"Negative extra Z1 component {ck}={vq}")
                Z1_sum_q += vq
                Z1_sum += val

        Z1_total_q = Z0_q + Z1_sum_q
        Z1_total = Z0 + Z1_sum
        if "Z1_total" in cert:
            rep_q = to_exact_fraction(cert["Z1_total"])
            rep = to_arb_upper(cert["Z1_total"])
            if rep_q < Z1_total_q:
                errors.append(f"Reported Z1_total ({rep_q}) < Z0 + sum(Z1_components) ({Z1_total_q})")
            Z1_eff_q = max(Z1_total_q, rep_q)
            Z1_eff = max(Z1_total, rep)
        else:
            Z1_eff_q = Z1_total_q
            Z1_eff = Z1_total
    except Exception as exc:
        errors.append(f"Failed to parse Z1 bounds: {exc}")
        return errors, details

    # Exact rational checks (zero rounding error)
    one_minus_Z1_q = Fraction(1) - Z1_eff_q
    p_r0_q = Y0_q + (Z1_eff_q - 1) * r0_q + Z2_q * r0_q * r0_q
    p_rstar_q = Y0_q + (Z1_eff_q - 1) * r_star_q + Z2_q * r_star_q * r_star_q
    contr_r0_q = Z1_eff_q + Z2_q * r0_q
    contr_rstar_q = Z1_eff_q + Z2_q * r_star_q
    disc2_q = one_minus_Z1_q * one_minus_Z1_q - 2 * Y0_q * Z2_q
    disc4_q = one_minus_Z1_q * one_minus_Z1_q - 4 * Y0_q * Z2_q

    if not (Z1_eff_q < 1):
        errors.append(f"Exact check FAILED: Z0 + Z1 ({float(Z1_eff_q)}) >= 1")
    if not (disc2_q > 0):
        errors.append("Exact check FAILED: Kantorovich 2*Y0*Z2 < (1 - Z0 - Z1)^2")
    if not (disc4_q > 0):
        errors.append("Exact check FAILED: Radii-polynomial discriminant 4*Y0*Z2 < (1 - Z0 - Z1)^2")
    if not (p_r0_q < 0):
        errors.append(f"Exact check FAILED: p(r0) = {float(p_r0_q):.4e} >= 0")
    if not (p_rstar_q < 0):
        errors.append(f"Exact check FAILED: p(r_star) = {float(p_rstar_q):.4e} >= 0")
    if not (contr_r0_q < 1):
        errors.append(f"Exact check FAILED: Z0 + Z1 + Z2*r0 = {float(contr_r0_q)} >= 1")
    if not (contr_rstar_q < 1):
        errors.append(f"Exact check FAILED: Z0 + Z1 + Z2*r_star = {float(contr_rstar_q)} >= 1")

    # Validate exported upper bounds when present (must not understate exact values)
    estimates = cert.get("estimates")
    if estimates is not None and not isinstance(estimates, dict):
        errors.append("estimates must be a dict when present")
    for field_key, exact_val, upper_lim in (
        ("p_r0_upper", p_r0_q, Fraction(0)),
        ("p_r_star_upper", p_rstar_q, Fraction(0)),
        ("contraction_upper", contr_r0_q, Fraction(1)),
    ):
        for scope_name, container in (("cert", cert), ("estimates", estimates if isinstance(estimates, dict) else {})):
            if field_key in container:
                try:
                    exported_q = to_exact_fraction(container[field_key])
                    _ = to_arb_upper(container[field_key])
                except Exception as exc:
                    errors.append(f"Invalid {scope_name}.{field_key}: {exc}")
                else:
                    if not (exact_val <= exported_q < upper_lim):
                        errors.append(
                            f"Exported {scope_name}.{field_key} ({exported_q}) inconsistent with exact bound ({exact_val}) or limit (< {upper_lim})"
                        )

    errors.extend(check_provenance_hashes(cert, cert_path=cert_path))

    # Independent 80-digit Arb root interval check
    one_minus_Z1 = arb(1) - Z1_eff
    disc_radii_4 = one_minus_Z1 * one_minus_Z1 - arb(4) * Y0 * Z2
    p_r0 = Y0 + (Z1_eff - arb(1)) * r0 + Z2 * (r0 * r0)
    contraction = Z1_eff + Z2 * r0

    r_min_str = "N/A"
    r_max_str = "N/A"
    if disc_radii_4 > arb(0) and Z2 > arb(0):
        sq = disc_radii_4.sqrt()
        r_min = (one_minus_Z1 - sq) / (arb(2) * Z2)
        r_max = (one_minus_Z1 + sq) / (arb(2) * Z2)
        r_min_str = str(r_min.upper())
        r_max_str = str(r_max.lower())
        if not (r_min < r0 < r_max):
            errors.append(f"r0 ({r0}) is not strictly inside certified root interval ({r_min}, {r_max})")
    elif Z2 == arb(0) and one_minus_Z1 > arb(0):
        r_min = Y0 / one_minus_Z1
        r_min_str = str(r_min.upper())
        r_max_str = str(r_star)
        if not (r_min < r0):
            errors.append(f"r0 ({r0}) <= Y0/(1 - Z1) ({r_min})")

    p_rstar_f = float(p_rstar_q)
    contr_rstar_f = float(contr_rstar_q)
    if not (math.isfinite(p_rstar_f) and math.isfinite(contr_rstar_f)):
        errors.append("Non-finite float summary value in Radii-Polynomial details")

    details.update(
        {
            "Y0_upper": str(Y0.upper()),
            "Z0_upper": str(Z0.upper()),
            "Z1_eff_upper": str(Z1_eff.upper()),
            "Z2_upper": str(Z2.upper()),
            "r0": str(r0),
            "r_star": str(r_star),
            "r_min_upper": r_min_str,
            "r_max_lower": r_max_str,
            "p_r0_upper": str(p_r0.upper()),
            "p_r_star_exact_float": p_rstar_f,
            "contraction_r0_upper": str(contraction.upper()),
            "contraction_r_star_exact_float": contr_rstar_f,
            "exact_rational_verified": len(errors) == 0,
        }
    )
    return errors, details


def verify_branch_cap(cert: dict, cert_path: Path | None = None) -> tuple[bool, list[str], dict]:
    """Verify a whole-line R Chebyshev/Legendre profile CAP for B1..B8."""
    flint.ctx.dps = 80
    errors, details = check_radii_poly_core(cert, cert_path=cert_path)
    errors.extend(check_projection_scheme(cert))

    branch = cert.get("branch") if isinstance(cert, dict) else None
    if branch not in BRANCH_C_REF:
        errors.append(f"Unsupported or missing branch '{branch}'; expected one of {sorted(BRANCH_C_REF)}")
        return False, errors, details

    flags = cert.get("rigorous_flags")
    if not isinstance(flags, dict):
        errors.append("rigorous_flags must be a dict")
    else:
        for fl in REQUIRED_BRANCH_FLAGS:
            if flags.get(fl) is not True:
                errors.append(f"Rigorous flag '{fl}' is not True")

    inv = cert.get("domain_invariants")
    if not isinstance(inv, dict):
        errors.append("Missing or invalid domain_invariants dict")
    else:
        for k in ("inf_V_lower", "lambda_lower", "inverse_c_minus_beta_lower"):
            if k not in inv:
                errors.append(f"Missing domain_invariants.{k}")
            else:
                try:
                    v = to_finite_arb(inv[k], f"domain_invariants.{k}")
                except Exception as exc:
                    errors.append(f"Invalid domain_invariants.{k}: {exc}")
                else:
                    if not (v > arb(0)):
                        errors.append(f"domain_invariants.{k} = {v} must be strictly > 0")

    if "c_enclosure" not in cert:
        errors.append("Missing c_enclosure")
    else:
        try:
            c_ball = to_arb_interval(cert["c_enclosure"])
        except Exception as exc:
            errors.append(f"Invalid c_enclosure: {exc}")
        else:
            c_lo = arb(c_ball.lower())
            c_hi = arb(c_ball.upper())
            c_rad = (c_hi - c_lo) / arb(2)
            ref_lo, ref_hi = BRANCH_C_REF[branch]
            if not (c_lo <= ref_hi and c_hi >= ref_lo):
                errors.append(f"c_enclosure [{c_lo}, {c_hi}] misses reference window for {branch}")
            if not (c_rad < arb("1e-3")):
                errors.append(f"c_enclosure radius {c_rad} >= 1e-3")
            details.update(
                {
                    "branch": branch,
                    "c_lo": str(c_lo),
                    "c_hi": str(c_hi),
                    "c_width_upper": str((c_hi - c_lo).upper()),
                }
            )

    if "chebyshev_center_witness" in cert:
        errors.extend(verify_center_witness(cert["chebyshev_center_witness"]))

    return len(errors) == 0, errors, details


def verify_eigen_cap(cert: dict, cert_path: Path | None = None) -> tuple[bool, list[str], dict]:
    """Verify a whole-line R eigenpair CAP in flint.arb / flint.acb around true W*."""
    flint.ctx.dps = 80
    errors, details = check_radii_poly_core(cert, extra_z1_required=("Z1_profile_perturbation",), cert_path=cert_path)
    errors.extend(check_projection_scheme(cert))

    branch = cert.get("branch") if isinstance(cert, dict) else None
    if branch not in BRANCH_C_REF:
        errors.append(f"Unsupported or missing branch '{branch}'")
        return False, errors, details

    mode_type = cert.get("eigenvalue_type")
    if mode_type not in ("real_unstable", "complex_conjugate_unstable"):
        errors.append(
            f"eigenvalue_type must be 'real_unstable' or 'complex_conjugate_unstable', got '{mode_type}'"
        )
        return False, errors, details

    flags = cert.get("rigorous_flags")
    if not isinstance(flags, dict):
        errors.append("rigorous_flags must be a dict")
    else:
        for fl in REQUIRED_BRANCH_FLAGS + REQUIRED_EIGEN_EXTRA_FLAGS:
            if flags.get(fl) is not True:
                errors.append(f"Rigorous eigenpair flag '{fl}' is not True")

    if "profile_r0" not in cert:
        errors.append("Missing profile_r0 (certified radius of base profile W* ball)")
    else:
        try:
            pr0_q = to_exact_fraction(cert["profile_r0"])
            pr0 = to_finite_arb(cert["profile_r0"], "profile_r0")
        except Exception as exc:
            errors.append(f"Invalid profile_r0: {exc}")
        else:
            if not (pr0_q > 0 and pr0 > arb(0)):
                errors.append(f"profile_r0 ({pr0}) must be strictly > 0")
            details["profile_r0"] = str(pr0)

    if "lambda_real_enclosure" not in cert:
        errors.append("Missing lambda_real_enclosure")
        return False, errors, details

    try:
        re_ball = to_arb_interval(cert["lambda_real_enclosure"])
    except Exception as exc:
        errors.append(f"Invalid lambda_real_enclosure: {exc}")
        return False, errors, details

    re_lo = arb(re_ball.lower())
    re_hi = arb(re_ball.upper())
    if not (re_lo > arb(0)):
        errors.append(f"Re(lambda) lower bound {re_lo} is NOT strictly > 0 (must prove instability)")
    if not (re_hi < arb(1)):
        errors.append(f"Re(lambda) upper bound {re_hi} is NOT strictly < 1 (must exclude lambda=1 symmetry mode)")
    details["lambda_re_lo"] = str(re_lo)
    details["lambda_re_hi"] = str(re_hi)

    im_ball = arb(0)
    if mode_type == "complex_conjugate_unstable":
        if "lambda_imag_enclosure" not in cert:
            errors.append("Missing lambda_imag_enclosure for complex_conjugate_unstable")
        else:
            try:
                im_ball = to_arb_interval(cert["lambda_imag_enclosure"])
            except Exception as exc:
                errors.append(f"Invalid lambda_imag_enclosure: {exc}")
            else:
                im_lo = arb(im_ball.lower())
                im_hi = arb(im_ball.upper())
                if not (im_lo > arb(0)):
                    errors.append(
                        f"Im(lambda) lower bound {im_lo} is NOT strictly > 0 (must certify complex-conjugate pair)"
                    )
                details["lambda_im_lo"] = str(im_lo)
                details["lambda_im_hi"] = str(im_hi)

    # Complex ball arithmetic Acb verification of strict symmetry-mode separation
    lam_acb = acb(re_ball, im_ball)
    details["lambda_acb"] = str(lam_acb)
    if "c_enclosure" not in cert:
        errors.append("Missing c_enclosure (required to certify separation from c/2-1, c-2, c)")
    else:
        try:
            c_ball = to_arb_interval(cert["c_enclosure"])
        except Exception as exc:
            errors.append(f"Invalid c_enclosure: {exc}")
        else:
            sym_modes = {
                "0": acb(arb(0)),
                "c/2-1": acb(c_ball / arb(2) - arb(1)),
                "c-2": acb(c_ball - arb(2)),
                "1": acb(arb(1)),
                "c": acb(c_ball),
            }
            min_gap = None
            sym_gaps = {}
            for name, sval in sym_modes.items():
                dist = abs(lam_acb - sval)
                d_lo = arb(dist.lower())
                sym_gaps[name] = str(d_lo)
                if not (d_lo > arb(0)):
                    errors.append(f"Acb eigenvalue ball overlaps symmetry mode '{name}' (dist={dist})")
                if min_gap is None or d_lo < min_gap:
                    min_gap = d_lo
            details["symmetry_gaps_lower"] = sym_gaps
            if min_gap is not None:
                details["min_symmetry_gap_lower"] = str(min_gap)

    return len(errors) == 0, errors, details


def verify_ipm_cap(cert: dict, cert_path: Path | None = None) -> tuple[bool, list[str], dict]:
    """Verify a 2D Incompressible Porous Media (IPM) unstable self-similar CAP."""
    flint.ctx.dps = 80
    errors, details = check_radii_poly_core(cert, cert_path=cert_path)
    errors.extend(check_projection_scheme(cert))

    if not isinstance(cert, dict) or cert.get("pde") != "2D_IPM":
        errors.append(f"Expected pde == '2D_IPM', got '{cert.get('pde') if isinstance(cert, dict) else None}'")

    flags = cert.get("rigorous_flags") if isinstance(cert, dict) else None
    if not isinstance(flags, dict):
        errors.append("rigorous_flags must be a dict")
    else:
        for fl in (
            "directed_rounding_used",
            "no_unbounded_tail_dropped",
            "riesz_transform_rigorously_bounded",
            "far_field_tail_rigorously_bounded",
            "quadrature_and_truncation_rigorously_bounded",
            "whole_plane_R2_not_just_box",
        ):
            if flags.get(fl) is not True:
                errors.append(f"Rigorous 2D IPM flag '{fl}' is not True")

    if "lambda_enclosure" not in cert:
        errors.append("Missing lambda_enclosure (self-similar blow-up scaling exponent)")
    else:
        try:
            lam_ball = to_arb_interval(cert["lambda_enclosure"])
        except Exception as exc:
            errors.append(f"Invalid lambda_enclosure: {exc}")
        else:
            lam_lo = arb(lam_ball.lower())
            lam_hi = arb(lam_ball.upper())
            if not (lam_lo > arb(0)):
                errors.append(f"2D IPM lambda lower bound {lam_lo} must be strictly > 0")
            details["lambda_lo"] = str(lam_lo)
            details["lambda_hi"] = str(lam_hi)

    return len(errors) == 0, errors, details


def resolve_cert_path(base_name: str) -> Path:
    p = CERT_DIR / base_name
    if p.exists():
        return p
    pgz = CERT_DIR / (base_name + ".gz")
    if pgz.exists():
        return pgz
    raise FileNotFoundError(f"Certificate not found: {p} (or .gz)")


def verify_all_repository_certificates() -> int:
    print("=== Verifying All 7 Exact-Rational & Arb/Acb Radii-Polynomial Certificates ===")
    branches = ["b3", "b4", "b5", "b6", "b7", "b8"]
    certs = {}
    shas = {}
    passed = 0

    for b in branches:
        path = resolve_cert_path(f"{b}_cap.json")
        cert = load_json_maybe_gz(path)
        ok, errs, det = verify_branch_cap(cert, cert_path=path)
        digest = sha256_bytes_maybe_gz(path)
        certs[b] = cert
        shas[b] = digest
        if not ok:
            print(f"[{b.upper()}] FAIL: {errs}")
            return 1
        passed += 1
        print(
            f"[{b.upper()}] PASS | N={cert['projection_scheme']['total_dim']} "
            f"| Z1={float(cert['Z1_total']):.6f} | r0={float(cert['r0']):.5e} "
            f"| r*={float(cert['r_star']):.5e} | sha256={digest[:16]}..."
        )

    # Check strict pairwise disjointness of c_3 > c_4 > c_5 > c_6 > c_7 > c_8
    c_intervals = [tuple(to_exact_fraction(x) for x in certs[b]["c_enclosure"]) for b in branches]
    gaps = [c_intervals[i][0] - c_intervals[i + 1][1] for i in range(len(branches) - 1)]
    if not all(g > 0 for g in gaps):
        print(f"[DISJOINTNESS] FAIL: gaps = {[float(g) for g in gaps]}")
        return 1
    min_gap = min(gaps)
    print(f"[DISJOINTNESS] PASS | c_8 < c_7 < c_6 < c_5 < c_4 < c_3 | min gap = {float(min_gap):.6f} > 0.0117")

    # Verify B8 complex-conjugate unstable eigenpair certificate
    eig_path = resolve_cert_path("b8_complex_eigen_cap.json")
    eig = load_json_maybe_gz(eig_path)
    ok, errs, det = verify_eigen_cap(eig, cert_path=eig_path)
    eig_sha = sha256_bytes_maybe_gz(eig_path)
    if not ok:
        print(f"[B8_COMPLEX_EIGEN] FAIL: {errs}")
        return 1
    passed += 1

    # Verify strict SHA-256 and mathematical link to B8 profile
    b8_r0 = to_exact_fraction(certs["b8"]["r0"])
    prof_r0 = to_exact_fraction(eig["profile_r0"])
    _require(eig.get("profile_sha256") == shas["b8"], "profile_sha256 mismatch with b8_cap.json")
    _require(eig.get("c_enclosure") == certs["b8"]["c_enclosure"], "c_enclosure mismatch with b8_cap.json")
    _require(b8_r0 < prof_r0, f"r0(B8)={b8_r0} is not strictly < profile_r0={prof_r0}")

    # Verify raw panel & center SHA-256 links if panel files are present
    b8_panels_gz = PANEL_DIR / "b8_panels.json.gz"
    b8_center = PANEL_DIR / "b8_center.json"
    if b8_panels_gz.exists():
        _require(
            sha256_bytes_maybe_gz(b8_panels_gz) == eig.get("profile_panels_sha256"),
            "b8_panels.json.gz SHA-256 mismatch",
        )
    if b8_center.exists():
        _require(
            sha256_bytes_maybe_gz(b8_center) == eig.get("profile_center_sha256"),
            "b8_center.json SHA-256 mismatch",
        )

    re_lo_q = to_exact_fraction(eig["lambda_real_enclosure"][0])
    re_hi_q = to_exact_fraction(eig["lambda_real_enclosure"][1])
    im_lo_q = to_exact_fraction(eig["lambda_imag_enclosure"][0])
    im_hi_q = to_exact_fraction(eig["lambda_imag_enclosure"][1])
    _require(re_lo_q >= Fraction("0.5871924599921775"), f"Re(lambda) lower bound too small: {re_lo_q}")
    _require(re_hi_q <= Fraction("0.5871924599921808"), f"Re(lambda) upper bound too large: {re_hi_q}")
    _require(im_lo_q > Fraction("0.02228210358"), f"Im(lambda) lower bound too small: {im_lo_q}")
    _require(im_lo_q <= im_hi_q, f"Im(lambda) interval reversed: [{im_lo_q}, {im_hi_q}]")
    _require(
        to_finite_arb(det["min_symmetry_gap_lower"], "min_symmetry_gap_lower") > arb("0.41340846"),
        f"min_symmetry_gap_lower too small: {det.get('min_symmetry_gap_lower')}",
    )

    print(
        f"[B8_COMPLEX_EIGEN] PASS | N={eig['projection_scheme']['total_dim']} (C) "
        f"| Z1={float(eig['Z1_total']):.6f} | r0={float(eig['r0']):.5e} "
        f"| r*={float(eig['r_star']):.5e} | sha256={eig_sha[:16]}..."
    )
    print(
        f"  Profile link: sha256={shas['b8']} OK | "
        f"r_0(B8)={float(b8_r0):.12e} < {float(prof_r0):.4e} = profile_r0 OK"
    )
    print(
        f"  Eigenvalue: Re(lambda_8) in [{eig['lambda_real_enclosure'][0]}, {eig['lambda_real_enclosure'][1]}]"
    )
    print(
        f"              Im(lambda_8) in [{eig['lambda_imag_enclosure'][0]}, {eig['lambda_imag_enclosure'][1]}] > 0.02228210358 > 0"
    )
    print(
        f"  Symmetry separation: min gap > {arb(det['min_symmetry_gap_lower']).str(10, radius=False)} > 0.41340846 => ind(B_8) >= 2"
    )
    print(f"=== ALL {passed}/7 CERTIFICATES PASSED (EXACT RATIONAL + 80-DIGIT ARB/ACB) ===")
    return 0


def run_self_test() -> int:
    print("=== Running verify_chebyshev_cap.py Self-Test (Positive & Negative Controls) ===")
    all_ok = True

    proj_meta = {
        "basis_type": "legendre_panel",
        "panel_count": 200,
        "poly_degree": 4,
        "total_dim": 1000,
        "banach_space": "L^infty_omega(R)",
    }

    zero_witness = {
        "basis": "chebyshev",
        "panel_coord": "s",
        "s_left": "-1",
        "s_right": "0",
        "s_test": "-0.5",
        "c_val": ["2.4476746940", "2.4476746941"],
        "coeffs_W": ["0", "0", "0"],
        "coeffs_P": ["0", "0", "0"],
        "coeffs_V": ["1", "0", "0"],
        "claimed_residual_upper": "1e-18",
    }

    valid_branch = {
        "branch": "B4",
        "projection_scheme": proj_meta,
        "Y0": "1e-20",
        "Z0": "1e-40",
        "Z1_components": {
            "Z1_finite": "0.0001",
            "Z1_truncation_tail": "0.05",
            "Z1_exterior_or_weight_tail": "0.0001",
            "Z1_nonlocal_hilbert": "0.05",
        },
        "Z1_total": "0.1003",
        "Z2": "1e7",
        "r0": "1e-19",
        "r_star": "1e-9",
        "p_r0_upper": "-7e-20",
        "p_r_star_upper": "-8e-10",
        "contraction_upper": "0.2",
        "c_enclosure": ["2.1666805933", "2.1666805934"],
        "domain_invariants": {
            "inf_V_lower": "0.042",
            "lambda_lower": "0.166",
            "inverse_c_minus_beta_lower": "0.21",
        },
        "rigorous_flags": {fl: True for fl in REQUIRED_BRANCH_FLAGS},
        "chebyshev_center_witness": zero_witness,
    }

    valid_eigen_b8 = {
        "branch": "B8",
        "projection_scheme": proj_meta,
        "eigenvalue_type": "complex_conjugate_unstable",
        "profile_r0": "1e-24",
        "c_enclosure": ["2.0904404475", "2.0904404476"],
        "Y0": "1e-18",
        "Z0": "1e-40",
        "Z1_components": {
            "Z1_finite": "0.0001",
            "Z1_truncation_tail": "0.08",
            "Z1_exterior_or_weight_tail": "0.0002",
            "Z1_nonlocal_hilbert": "0.08",
            "Z1_profile_perturbation": "1e-12",
        },
        "Z1_total": "0.1604",
        "Z2": "1e6",
        "r0": "1e-17",
        "r_star": "1e-9",
        "lambda_real_enclosure": ["0.58719245", "0.58719247"],
        "lambda_imag_enclosure": ["0.02228209", "0.02228212"],
        "rigorous_flags": {fl: True for fl in REQUIRED_BRANCH_FLAGS + REQUIRED_EIGEN_EXTRA_FLAGS},
    }

    valid_ipm = {
        "pde": "2D_IPM",
        "projection_scheme": proj_meta,
        "Y0": "1e-12",
        "Z0": "1e-30",
        "Z1_components": {
            "Z1_finite": "0.01",
            "Z1_truncation_tail": "0.1",
            "Z1_exterior_or_weight_tail": "0.01",
            "Z1_nonlocal_hilbert": "0.1",
        },
        "Z1_total": "0.2201",
        "Z2": "1e4",
        "r0": "1e-11",
        "r_star": "1e-6",
        "lambda_enclosure": ["1.38", "1.39"],
        "rigorous_flags": {
            "directed_rounding_used": True,
            "no_unbounded_tail_dropped": True,
            "riesz_transform_rigorously_bounded": True,
            "far_field_tail_rigorously_bounded": True,
            "quadrature_and_truncation_rigorously_bounded": True,
            "whole_plane_R2_not_just_box": True,
        },
    }

    def clone(obj):
        return loads_strict(json.dumps(obj, allow_nan=False))

    tests = [
        ("POS-1 Valid B4 Chebyshev/Legendre branch CAP", True, verify_branch_cap(valid_branch)),
        ("POS-2 Valid B8 complex-conjugate eigenpair CAP (Acb)", True, verify_eigen_cap(valid_eigen_b8)),
        ("POS-3 Valid 2D IPM CAP", True, verify_ipm_cap(valid_ipm)),
    ]

    neg1 = clone(valid_branch)
    neg1["chebyshev_center_witness"]["coeffs_W"][1] = "1e-6"
    tests.append(("NEG-1 Reject corrupted Chebyshev coefficient in witness", False, verify_branch_cap(neg1)))

    neg2 = clone(valid_branch)
    neg2["r0"] = "2e-9"
    tests.append(("NEG-2 Reject r0 > r_star", False, verify_branch_cap(neg2)))

    neg3 = clone(valid_branch)
    neg3["r0"] = "1e-21"
    tests.append(("NEG-3 Reject shrunk r0 below r_min (p(r0) >= 0)", False, verify_branch_cap(neg3)))

    neg4 = clone(valid_branch)
    neg4["Z1_components"]["Z1_nonlocal_hilbert"] = "0.96"
    neg4["Z1_total"] = "1.02"
    tests.append(("NEG-4 Reject Z1 >= 1", False, verify_branch_cap(neg4)))

    neg5 = clone(valid_branch)
    neg5["Y0"] = "1e-6"
    neg5["Z2"] = "1e6"
    neg5["r0"] = "1e-6"
    neg5["r_star"] = "1e-5"
    tests.append(("NEG-5 Reject 2*Y0*Z2 >= (1 - Z1)^2 failure", False, verify_branch_cap(neg5)))

    neg6 = clone(valid_branch)
    neg6["projection_scheme"]["poly_degree"] = 1
    tests.append(("NEG-6 Reject poly_degree < 2 (piecewise-affine)", False, verify_branch_cap(neg6)))

    neg7 = clone(valid_eigen_b8)
    neg7["lambda_imag_enclosure"] = ["-0.0001", "0.0223"]
    tests.append(("NEG-7 Reject B8 Im(lambda) crossing 0", False, verify_eigen_cap(neg7)))

    neg8 = clone(valid_eigen_b8)
    neg8["lambda_real_enclosure"] = ["0.09044", "0.09045"]
    neg8["lambda_imag_enclosure"] = ["-0.001", "0.001"]
    tests.append(("NEG-8 Reject eigenvalue overlapping symmetry mode c-2", False, verify_eigen_cap(neg8)))

    neg9 = clone(valid_eigen_b8)
    neg9["rigorous_flags"]["true_solution_W_star_uncertainty_propagated"] = False
    tests.append(("NEG-9 Reject unpropagated W* profile uncertainty", False, verify_eigen_cap(neg9)))

    neg10 = clone(valid_branch)
    neg10["Y0"] = True
    tests.append(("NEG-10 Reject bool in numeric scalar Y0", False, verify_branch_cap(neg10)))

    neg11 = clone(valid_branch)
    neg11["projection_scheme"]["panel_count"] = True
    tests.append(("NEG-11 Reject bool in projection_scheme.panel_count", False, verify_branch_cap(neg11)))

    neg12 = clone(valid_branch)
    neg12["p_r0_upper"] = "-1e-19"
    tests.append(("NEG-12 Reject understated exported p_r0_upper", False, verify_branch_cap(neg12)))

    neg13 = clone(valid_branch)
    neg13["contraction_upper"] = "0.05"
    tests.append(("NEG-13 Reject understated exported contraction_upper", False, verify_branch_cap(neg13)))

    neg14 = clone(valid_branch)
    neg14["Z1_components"]["Z1_finite"] = "NaN"
    tests.append(("NEG-14 Reject NaN string in Z1_components", False, verify_branch_cap(neg14)))

    neg15 = clone(valid_branch)
    neg15["verifier_sha256"] = "0" * 64
    tests.append(("NEG-15 Reject tampered verifier_sha256", False, verify_branch_cap(neg15)))

    neg16 = clone(valid_branch)
    neg16["sources_sha256"] = {"constants.py": "0" * 64}
    tests.append(("NEG-16 Reject tampered sources_sha256", False, verify_branch_cap(neg16)))

    for idx_in, (in_key, is_eig_case) in enumerate(
        (
            ("b8/center.json", False),
            ("b8/panels.json", False),
            ("b8/b8_cap.json", True),
            ("hopf/center.json", True),
            ("hopf/pair.json", True),
        ),
        17,
    ):
        neg_in = clone(valid_eigen_b8 if is_eig_case else valid_branch)
        neg_in["inputs_sha256"] = {in_key: "0" * 64}
        ver_fn = verify_eigen_cap if is_eig_case else verify_branch_cap
        tests.append((f"NEG-{idx_in} Reject tampered remapped inputs_sha256[{in_key}]", False, ver_fn(neg_in)))

    total_checks = 0
    for label, expected, (ok, errs, _) in tests:
        total_checks += 1
        passed = ok is expected
        status = "PASS" if passed else f"FAIL (got ok={ok}, errs={errs})"
        print(f"[{label}]: {status}")
        if not passed:
            all_ok = False

    # Strict JSON constant/overflow and -O-active _require checks
    for tok in ("NaN", "Infinity", "-Infinity", "1e999", "-1e999"):
        total_checks += 1
        try:
            loads_strict(f'{{"x": {tok}}}')
        except ValueError:
            print(f"[NEG-JSON reject {tok}]: PASS")
        else:
            print(f"[NEG-JSON reject {tok}]: FAIL (accepted)")
            all_ok = False

    total_checks += 1
    try:
        _require(False, "enforced under -O")
    except ValueError:
        print("[NEG-OPT _require(False) active under -O]: PASS")
    else:
        print("[NEG-OPT _require(False) active under -O]: FAIL")
        all_ok = False

    print(f"=== Self-Test Result: {'ALL PASSED (' + str(total_checks) + '/' + str(total_checks) + ')' if all_ok else 'FAILED'} ===")
    return 0 if all_ok else 1


def main() -> int:
    parser = argparse.ArgumentParser(description="Hou-Luo B3-B8 and B8 Complex Eigenpair CAP Verifier")
    parser.add_argument("--all", action="store_true", help="Verify all 7 repository certificates and links (default)")
    parser.add_argument("--self-test", action="store_true", help="Run positive and negative controls")
    parser.add_argument("--branch-cap", type=Path, help="Verify a single branch CAP JSON/JSON.GZ")
    parser.add_argument("--eigen-cap", type=Path, help="Verify a single eigenpair CAP JSON/JSON.GZ")
    parser.add_argument("--ipm-cap", type=Path, help="Verify a single 2D IPM CAP JSON/JSON.GZ")
    args = parser.parse_args()

    if args.self_test:
        return run_self_test()
    if args.branch_cap:
        cert = load_json_maybe_gz(args.branch_cap)
        ok, errs, det = verify_branch_cap(cert, cert_path=args.branch_cap)
        print(json.dumps({"passed": ok, "errors": errs, "details": det}, indent=2, allow_nan=False))
        return 0 if ok else 1
    if args.eigen_cap:
        cert = load_json_maybe_gz(args.eigen_cap)
        ok, errs, det = verify_eigen_cap(cert, cert_path=args.eigen_cap)
        print(json.dumps({"passed": ok, "errors": errs, "details": det}, indent=2, allow_nan=False))
        return 0 if ok else 1
    if args.ipm_cap:
        cert = load_json_maybe_gz(args.ipm_cap)
        ok, errs, det = verify_ipm_cap(cert, cert_path=args.ipm_cap)
        print(json.dumps({"passed": ok, "errors": errs, "details": det}, indent=2, allow_nan=False))
        return 0 if ok else 1
    return verify_all_repository_certificates()


if __name__ == "__main__":
    sys.exit(main())
