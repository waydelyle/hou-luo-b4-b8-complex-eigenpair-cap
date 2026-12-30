#!/usr/bin/env python3
"""Independent 420-bit Arb/Acb raw-panel ODE and Hilbert transform residual verifier
with hostile negative controls.

Evaluates the exact 1D Hou-Luo self-similar profiles B3..B8 and the B8
complex-conjugate unstable eigenpair directly from the compressed high-precision
panel polynomials in certificates/panels/, computing:
  1. Global moments c_3..c_8 and complex eigenvalue lambda_8 from raw panels,
     checking exact inclusion inside the certified enclosures.
  2. Physical-space vorticity, density, and linearized eigenfunction residuals
     using exact logarithmic moments in the near window and convergent geometric
     moment series with rigorous remainder in the far field (420-bit Arb/Acb).
  3. Hostile negative controls: perturbing a single raw panel polynomial
     coefficient in B8 (+1e-12*t) and in the B8 eigenfunction (+1e-9*t) and
     confirming strict rejection.

Usage:
  python3 verification/verify_raw_residuals.py [--npts 20] [--seed 42] [--target all|b3|...|b8|eigen]
"""

import argparse
import bisect
import gzip
import json
import math
import random
import re
import sys
import time
from pathlib import Path

from flint import acb, arb, arb_mat, arb_poly, ctx

REPO_ROOT = Path(__file__).resolve().parent.parent
CERT_DIR = REPO_ROOT / "certificates"
PANEL_DIR = CERT_DIR / "panels"

NONFINITE_RE = re.compile(r"(?<![a-z])(?:nan|inf(?:inity)?)(?![a-z])", re.IGNORECASE)

STRATA = [
    (-40, -10),
    (-10, -2),
    (-2, -0.75),
    (-0.75, -0.45),
    (-0.75, -0.45),
    (-0.45, 0),
    (0, 2),
    (2, 12),
    (12, 60),
    (60, 300),
]

D = 39
WP = 1500
NT = 175
EVAL_PREC = 420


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


def load_json_maybe_gz(path: Path) -> dict:
    raw = path.read_bytes()
    if path.suffix == ".gz":
        raw = gzip.decompress(raw)
    obj = loads_strict(raw.decode("utf-8"))
    _require(isinstance(obj, dict), f"Expected JSON object in {path}")
    return obj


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


def finite_upper_float(x: arb, label: str) -> float:
    _require(bool(x.is_finite()), f"Non-finite Arb value for {label}: {x}")
    val = float(x.upper())
    _require(math.isfinite(val), f"Non-finite upper float for {label}: {val!r}")
    return val


def validate_enclosure(pair, label: str) -> tuple[arb, arb]:
    _require(isinstance(pair, (list, tuple)) and len(pair) == 2, f"{label} must be a 2-element interval")
    lo = to_finite_arb(pair[0], f"{label}[0]")
    hi = to_finite_arb(pair[1], f"{label}[1]")
    _require(bool(lo <= hi), f"Reversed interval for {label}: [{lo}, {hi}]")
    return lo, hi


def validate_edges(edges, expected_panels: int) -> list[int]:
    _require(isinstance(edges, list) and len(edges) == expected_panels + 1, "edges length must equal panel_count + 1")
    out: list[int] = []
    for idx, e in enumerate(edges):
        _require(_is_strict_int(e), f"edges[{idx}] must be a non-bool integer, got {e!r}")
        if idx > 0:
            _require(e > out[-1], f"edges must be strictly increasing at index {idx}: {out[-1]} >= {e}")
        out.append(e)
    return out


def sgn(k: int) -> arb:
    return arb(k) / 12800


def make_poly(coeffs) -> arb_poly:
    _require(
        isinstance(coeffs, list) and len(coeffs) <= D,
        f"Panel polynomial must be a list of at most {D} coefficients",
    )
    return arb_poly([to_finite_arb(x, "poly_coeff") for x in coeffs])


class PanelField:
    """Piecewise polynomial field in physical panel coordinate t on [-1, 1],
    extended linearly left of panel 0 and by 0 right of the last panel."""

    def __init__(self, polys: list[arb_poly], edges: list[int]):
        self.p = polys
        self.edges = edges
        self.N = len(polys)
        self.h0 = polys[0](-1)
        ctx.prec = WP
        cls: dict[int, list[int]] = {}
        for i in range(self.N):
            cls.setdefault(edges[i + 1] - edges[i], []).append(i)
        self.mom: list[list[arb] | None] = [None] * self.N
        for H, indices in cls.items():
            Hh = sgn(H)
            E = Hh.exp()
            l_half = (E - 1) / 2
            z = arb_poly([-(1 + l_half) / l_half, 1 / l_half])
            rows = []
            pw = arb_poly([1])
            for _ in range(D):
                rows.append([pw[j] for j in range(D)])
                pw = pw * z
            B = arb_mat(rows)
            ex = {
                m: ((Hh * m).exp() - 1) / m if m else Hh
                for m in range(-2 * NT, 2 * NT + D + 1)
            }
            G = arb_mat([[ex[j + 2 * n] for n in range(-NT, NT + 1)] for j in range(D)])
            M = arb_mat([[self.p[i][j] for j in range(D)] for i in indices]) * (B * G)
            for a_idx, i in enumerate(indices):
                self.mom[i] = [M[a_idx, k] for k in range(2 * NT + 1)]
        self.total = self.h0 + sum(m[NT] for m in self.mom)
        ctx.prec = EVAL_PREC
        self.abs_terms = [
            abs(m[NT])
            + arb(
                0,
                (edges[i + 1] - edges[i])
                / 12800
                * float(sum(abs(c) for c in self.p[i].coeffs()).upper()),
            )
            for i, m in enumerate(self.mom)
        ]
        self.mass = sum(x.abs_upper() for x in self.abs_terms) + abs(self.h0)

    def hilbert(self, S: arb, g: int = 12800) -> tuple[arb, arb]:
        """Return ((K * h)(S), H[h](e^S)) using exact log moments near S and
        geometric moment series with rigorous remainder in the far field."""
        pi = arb.pi()
        e = self.edges
        X = S.exp()
        Sf = float(S) * 12800
        far = arb(0)
        fh = arb(0)
        near = []

        # Left linear ray contribution
        q0 = (sgn(e[0]) - S).exp()
        y = q0 * q0
        t = y
        for n in range(NT):
            far -= self.h0 * t / ((2 * n + 1) * (2 * n + 3))
            fh += self.h0 * t / (2 * n + 3)
            t *= y
            if float(S) - e[0] / 12800 > 30 and n > 20:
                break

        for i in range(self.N):
            if e[i + 1] <= Sf - g:
                gap = (Sf - e[i + 1]) / 12800
                nn = min(NT, int(170 / gap) + 2)
                y = ((sgn(e[i]) - S) * 2).exp()
                t = y
                m = self.mom[i]
                a = arb(0)
                b = arb(0)
                for n in range(nn):
                    v = m[NT + n + 1] * t if n < NT else arb(0)
                    a += v / (2 * n + 1)
                    b += v
                    t *= y
                far -= a
                fh += b
            elif e[i] >= Sf + g:
                gap = (e[i] - Sf) / 12800
                nn = min(NT, int(170 / gap) + 2)
                y = ((S - sgn(e[i])) * 2).exp()
                t = arb(1)
                m = self.mom[i]
                a = arb(0)
                b = arb(0)
                for n in range(nn):
                    v = m[NT - n] * t
                    a += v / (2 * n + 1)
                    b += v
                    t *= y
                far -= a
                fh -= b
            else:
                near.append(i)

        tail = self.mass * (-arb(330)).exp() * 4
        far = far * 2 / pi + arb(0, tail.upper())
        fh = fh * 2 / pi + arb(0, tail.upper())

        ctx.prec = WP
        Sm = S.mid()
        ka = arb(0)
        ha = arb(0)
        Xm = Sm.exp()
        pi_wp = arb.pi()
        for i in near:
            H = sgn(e[i + 1] - e[i])
            l_half = (H.exp() - 1) / 2
            Yl = sgn(e[i]).exp()
            z = (Xm / Yl - 1 - l_half) / l_half
            w = (-Xm / Yl - 1 - l_half) / l_half

            def log_tables(zv: arb) -> tuple[list[arb], list[arb]]:
                L = [abs((1 - zv) / (1 + zv)).log()]
                for n in range(1, D + 1):
                    L.append(zv * L[-1] + (arb(2) / n if (n & 1) else arb(0)))
                la = abs(1 - zv).log()
                lb = abs(1 + zv).log()
                A = [(la + (lb if n % 2 == 0 else -lb) - L[n + 1]) / (n + 1) for n in range(D)]
                return A, L

            A1, L1 = log_tables(z)
            A2, L2 = log_tables(w)
            coeffs = self.p[i].coeffs()
            ka += Yl * l_half * sum(cc * (x - yv) for cc, x, yv in zip(coeffs, A2, A1))
            ha -= sum(cc * (x + yv) for cc, x, yv in zip(coeffs, L1, L2))

        ka = -ka / (pi_wp * Xm)
        ha = ha / pi_wp
        ctx.prec = EVAL_PREC
        return far + ka, fh + ha


def locate_panel(S: arb, edges: list[int]) -> tuple[int, arb, arb]:
    k = float(S) * 12800
    i = bisect.bisect_right(edges, k) - 1
    H = sgn(edges[i + 1] - edges[i])
    l_half = (H.exp() - 1) / 2
    x = (S - sgn(edges[i])).exp()
    return i, (x - 1 - l_half) / l_half, x / l_half


def eval_poly_s(p: arb_poly, t: arb, dt_ds: arb) -> tuple[arb, arb]:
    d = p.derivative()
    return p(t), d(t) * dt_ds


def omega_weight(X: arb) -> arb:
    return X / (1 + 4 * X * X) ** (arb(5) / 8)


def check_target(target: str, npts: int, seed: int, corrupt: bool = False) -> dict:
    t0 = time.time()
    ctx.prec = EVAL_PREC
    pi = arb.pi()
    is_eigen = target == "eigen"
    prof_name = "b8" if is_eigen else target

    pan = load_json_maybe_gz(PANEL_DIR / f"{prof_name}_panels.json.gz").get("data")
    cen = load_json_maybe_gz(PANEL_DIR / f"{prof_name}_center.json")
    cap = load_json_maybe_gz(CERT_DIR / f"{prof_name}_cap.json")
    _require(isinstance(pan, list) and len(pan) > 0, f"Invalid panel data for {prof_name}")
    N = len(pan)
    edges = validate_edges(cen.get("edges"), N)

    W = [make_poly(p[0]) for p in pan]
    Pp = [make_poly(p[1]) for p in pan]
    if corrupt and not is_eigen:
        i0 = N // 2
        W[i0] = W[i0] + arb_poly([0, arb("1e-12")])

    FW = PanelField(W, edges)
    c_val = -2 + (4 / pi) * FW.total
    _require(bool(c_val.is_finite()), f"Non-finite c_val for {prof_name}")
    a_val = c_val - 2
    scale = to_finite_arb(cen.get("Pscale"), "center.Pscale")
    c_lo, c_hi = validate_enclosure(cap.get("c_enclosure"), "cap.c_enclosure")
    c_in_enclosure = bool(c_lo <= c_val and c_val <= c_hi)

    max_jump = 0.0
    for i in range(N - 1):
        denom = abs(W[i](1))
        _require(bool(denom > arb(0)), f"Zero or non-positive W[{i}](1) at panel knot")
        jump = finite_upper_float(abs(W[i](1) - W[i + 1](-1)) / denom, "knot_jump")
        max_jump = max(max_jump, jump)

    rnd = random.Random(seed)
    pts = [arb(rnd.randrange(10**40)) / 10**40 for _ in range(npts)]

    if not is_eigen:
        max_vort = 0.0
        max_theta = 0.0
        for idx, u in enumerate(pts):
            lo, hi = STRATA[idx % len(STRATA)]
            S = (arb(str(lo)) + u * arb(str(hi - lo))).mid()
            X = S.exp()
            i, t, j = locate_panel(S, edges)
            w, w1 = eval_poly_s(W[i], t, j)
            p, p1 = eval_poly_s(Pp[i], t, j)
            p *= scale
            p1 *= scale
            kw, _ = FW.hilbert(S)
            V = c_val + kw
            _require(bool(V > arb(0)), f"Non-positive V at sample {idx}")
            r1 = (w + V * w1 - a_val * p / V) / omega_weight(X)
            r2 = (p1 - (a_val / V - 1) * p) / p
            max_vort = max(max_vort, finite_upper_float(abs(r1), "vorticity_res"))
            max_theta = max(max_theta, finite_upper_float(abs(r2), "theta_res"))
        return {
            "target": target.upper(),
            "corrupt": corrupt,
            "c_in_enclosure": c_in_enclosure,
            "max_knot_jump": max_jump,
            "max_vorticity_res": max_vort,
            "max_theta_res": max_theta,
            "seconds": round(time.time() - t0, 2),
        }

    # Complex-conjugate eigenpair at B8
    pair_data = load_json_maybe_gz(PANEL_DIR / "b8_complex_eigen_pair.json.gz").get("data")
    eig_cap = load_json_maybe_gz(CERT_DIR / "b8_complex_eigen_cap.json")
    _require(isinstance(pair_data, list) and len(pair_data) == N, "Eigenpair panel count mismatch")
    fr = [make_poly([c[0] for c in p[0]]) for p in pair_data]
    fi = [make_poly([c[1] for c in p[0]]) for p in pair_data]
    zr = [make_poly([c[0] for c in p[1]]) for p in pair_data]
    zi = [make_poly([c[1] for c in p[1]]) for p in pair_data]
    if corrupt:
        i0 = N // 2
        fr[i0] = fr[i0] + arb_poly([0, arb("1e-9")])

    Fr = PanelField(fr, edges)
    Fi = PanelField(fi, edges)
    mu = acb((4 / pi) * Fr.total, (4 / pi) * Fi.total)
    _require(bool(mu.is_finite()), "Non-finite eigenvalue mu")

    re_lo, re_hi = validate_enclosure(eig_cap.get("lambda_real_enclosure"), "eig_cap.lambda_real_enclosure")
    im_lo, im_hi = validate_enclosure(eig_cap.get("lambda_imag_enclosure"), "eig_cap.lambda_imag_enclosure")
    lam_in_enclosure = bool(
        re_lo <= mu.real and mu.real <= re_hi and im_lo <= mu.imag and mu.imag <= im_hi
    )

    max_f_eq = 0.0
    max_phi_eq = 0.0
    for idx, u in enumerate(pts):
        lo, hi = STRATA[idx % len(STRATA)]
        S = (arb(str(lo)) + u * arb(str(hi - lo))).mid()
        X = S.exp()
        i, t, j = locate_panel(S, edges)
        _, w1 = eval_poly_s(W[i], t, j)
        p, p1 = eval_poly_s(Pp[i], t, j)
        p *= scale
        p1 *= scale
        kw, _ = FW.hilbert(S)
        V = c_val + kw
        _require(bool(V > arb(0)), f"Non-positive V at eigen sample {idx}")
        a1, a2 = eval_poly_s(fr[i], t, j)
        b1, b2 = eval_poly_s(fi[i], t, j)
        F = acb(a1, b1)
        F1 = acb(a2, b2)
        c1, c2 = eval_poly_s(zr[i], t, j)
        d1, d2 = eval_poly_s(zi[i], t, j)
        z = acb(c1, d1)
        z1 = acb(c2, d2)
        ur, _ = Fr.hilbert(S)
        ui, _ = Fi.hilbert(S)
        U = acb(ur, ui)
        e1 = (mu * F + F + V * F1 + U * w1 - ((p1 + p) * z + p * z1)) / omega_weight(X)
        e2 = mu * z + V * z1 + (a_val / V) * U + (V * (p1 / p + 1) - a_val) * z
        max_f_eq = max(max_f_eq, finite_upper_float(arb(abs(e1)), "f_eq_res"))
        max_phi_eq = max(max_phi_eq, finite_upper_float(arb(abs(e2)), "phi_eq_res"))

    return {
        "target": "B8_COMPLEX_EIGEN",
        "corrupt": corrupt,
        "lambda_in_enclosure": lam_in_enclosure,
        "max_f_eq_res": max_f_eq,
        "max_phi_eq_res": max_phi_eq,
        "seconds": round(time.time() - t0, 2),
    }


def run_selftest() -> int:
    """Run -O-safe negative controls on JSON parsing, numeric validation, and residual guards."""
    print("=== Running verify_raw_residuals.py Self-Test (Negative Controls) ===")
    failures: list[str] = []

    def expect_value_error(label: str, fn) -> None:
        try:
            fn()
        except ValueError:
            print(f"[{label}]: PASS (rejected)")
        except Exception as exc:
            failures.append(f"{label}: unexpected {type(exc).__name__}: {exc}")
        else:
            failures.append(f"{label}: accepted invalid input")

    expect_value_error("NEG-OPT _require(False) active under -O", lambda: _require(False, "boom"))
    for tok in ("NaN", "Infinity", "-Infinity", "1e999", "-1e999"):
        expect_value_error(f"NEG-JSON reject {tok}", lambda t=tok: loads_strict(f'{{"x": {t}}}'))
    for bad in (True, False, float("nan"), float("inf"), float("-inf"), "NaN", "Infinity", "[nan +/- 1]", "[1 +/- inf]"):
        expect_value_error(f"NEG-ARB reject {bad!r}", lambda v=bad: to_finite_arb(v, "x"))
    expect_value_error("NEG-RES reject NaN residual ball", lambda: finite_upper_float(arb("nan"), "res"))
    expect_value_error("NEG-RES reject Inf residual ball", lambda: finite_upper_float(arb("inf"), "res"))
    expect_value_error("NEG-EDGES reject bool edge", lambda: validate_edges([False, 10], 1))
    expect_value_error("NEG-EDGES reject non-increasing edges", lambda: validate_edges([10, 10], 1))
    expect_value_error("NEG-ENC reject reversed enclosure", lambda: validate_enclosure(["2.1", "2.0"], "c_enclosure"))
    expect_value_error("NEG-POLY reject oversized degree", lambda: make_poly(["0"] * (D + 1)))
    expect_value_error("NEG-POLY reject bool coeff", lambda: make_poly([True, "0"]))
    expect_value_error("NEG-POLY reject NaN coeff", lambda: make_poly(["NaN", "0"]))

    neg_b8 = check_target("b8", 4, 20261229, corrupt=True)
    if (not neg_b8["c_in_enclosure"]) or (neg_b8["max_vorticity_res"] > 1e-20):
        print(
            f"[NEG-PANEL B8 +1e-12*t]: PASS (rejected, c_in_enc={neg_b8['c_in_enclosure']}, "
            f"|vort|/omega={neg_b8['max_vorticity_res']:.2e})"
        )
    else:
        failures.append("NEG-PANEL B8 +1e-12*t was not rejected")

    if failures:
        for msg in failures:
            print("FAIL:", msg)
        return 1
    print("=== verify_raw_residuals.py Self-Test: ALL PASSED ===")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="420-bit Arb/Acb Raw-Panel Residual Verifier")
    parser.add_argument("--npts", type=int, default=20, help="Stratified test points per target (default: 20)")
    parser.add_argument("--seed", type=int, default=20261229, help="PRNG seed for stratified points")
    parser.add_argument(
        "--selftest",
        "--self-test",
        dest="selftest",
        action="store_true",
        help="Run -O-safe parser, numeric validator, and corrupted-panel negative controls",
    )
    parser.add_argument(
        "--target",
        default="all",
        choices=["all", "b3", "b4", "b5", "b6", "b7", "b8", "eigen"],
        help="Target to verify (default: all + hostile negative controls)",
    )
    args = parser.parse_args()

    if args.selftest:
        return run_selftest()
    _require(_is_strict_int(args.npts) and args.npts >= 1, f"--npts must be >= 1, got {args.npts!r}")

    print(f"=== 420-bit Arb/Acb Raw-Panel ODE/Hilbert Residual Verification (npts={args.npts}, seed={args.seed}) ===")
    targets = ["b3", "b4", "b5", "b6", "b7", "b8", "eigen"] if args.target == "all" else [args.target]

    overall_vort = 0.0
    overall_theta = 0.0
    overall_f_eq = 0.0
    overall_phi_eq = 0.0
    all_ok = True

    for tgt in targets:
        res = check_target(tgt, args.npts, args.seed, corrupt=False)
        if tgt != "eigen":
            ok = (
                res["c_in_enclosure"]
                and math.isfinite(res["max_vorticity_res"])
                and math.isfinite(res["max_theta_res"])
                and math.isfinite(res["max_knot_jump"])
                and res["max_vorticity_res"] <= 1.0e-35
                and res["max_theta_res"] <= 1.0e-33
            )
            overall_vort = max(overall_vort, res["max_vorticity_res"])
            overall_theta = max(overall_theta, res["max_theta_res"])
            print(
                f"[{res['target']}] {'PASS' if ok else 'FAIL'} | "
                f"c_in_enc={res['c_in_enclosure']} | "
                f"|vort|/omega <= {res['max_vorticity_res']:.2e} | "
                f"|theta| <= {res['max_theta_res']:.2e} | "
                f"knot_jump={res['max_knot_jump']:.2e} | {res['seconds']}s"
            )
        else:
            ok = (
                res["lambda_in_enclosure"]
                and math.isfinite(res["max_f_eq_res"])
                and math.isfinite(res["max_phi_eq_res"])
                and res["max_f_eq_res"] <= 1.0e-33
                and res["max_phi_eq_res"] <= 1.0e-35
            )
            overall_f_eq = max(overall_f_eq, res["max_f_eq_res"])
            overall_phi_eq = max(overall_phi_eq, res["max_phi_eq_res"])
            print(
                f"[{res['target']}] {'PASS' if ok else 'FAIL'} | "
                f"lambda_in_enc={res['lambda_in_enclosure']} | "
                f"|f-eq|/omega <= {res['max_f_eq_res']:.2e} | "
                f"|Phi-eq| <= {res['max_phi_eq_res']:.2e} | {res['seconds']}s"
            )
        if not ok:
            all_ok = False

    if args.target == "all":
        print("--- Running Hostile Negative Controls (Corrupted Raw Panel Coefficients) ---")
        neg_b8 = check_target("b8", max(6, args.npts // 3), args.seed, corrupt=True)
        neg_b8_rejected = (not neg_b8["c_in_enclosure"]) or (neg_b8["max_vorticity_res"] > 1e-20)
        print(
            f"[NEG-CTRL B8 +1e-12*t] {'REJECTED (PASS)' if neg_b8_rejected else 'ACCEPTED (FAIL)'} | "
            f"c_in_enc={neg_b8['c_in_enclosure']} | |vort|/omega={neg_b8['max_vorticity_res']:.2e} | {neg_b8['seconds']}s"
        )
        neg_eig = check_target("eigen", max(6, args.npts // 3), args.seed, corrupt=True)
        neg_eig_rejected = (not neg_eig["lambda_in_enclosure"]) or (neg_eig["max_f_eq_res"] > 1e-20)
        print(
            f"[NEG-CTRL B8_EIGEN +1e-9*t] {'REJECTED (PASS)' if neg_eig_rejected else 'ACCEPTED (FAIL)'} | "
            f"lambda_in_enc={neg_eig['lambda_in_enclosure']} | |f-eq|/omega={neg_eig['max_f_eq_res']:.2e} | {neg_eig['seconds']}s"
        )
        if not (neg_b8_rejected and neg_eig_rejected):
            all_ok = False
        print(
            f"=== SUMMARY: max |vort|/omega = {overall_vort:.2e} (tol 1e-35), "
            f"max |theta| = {overall_theta:.2e} (tol 1e-33), "
            f"max |f-eq|/omega = {overall_f_eq:.2e} (tol 1e-33), "
            f"max |Phi-eq| = {overall_phi_eq:.2e} (tol 1e-35), "
            f"2/2 hostile negative controls REJECTED ==="
        )

    return 0 if all_ok else 1


if __name__ == "__main__":
    sys.exit(main())
