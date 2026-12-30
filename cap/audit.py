"""Verify proof provenance, exact decimal inequalities, and frozen verifier output."""
import argparse
from fractions import Fraction as F
import gzip
import hashlib
import json
import math
from pathlib import Path
import re
import subprocess
import sys

from flint import acb, arb as R

ROOT = Path(__file__).resolve().parent
_ROUND0_VER = ROOT.parents[1] / "ROUND_0/verify_chebyshev_cap.py"
VER = _ROUND0_VER if _ROUND0_VER.exists() else (ROOT / "frozen/verify_chebyshev_cap.py")
VER_DIGEST = "3c6175d076b5f9dc38b75ed1b6e6ff6718120f1b1029f147c97b3ceacd195a1d"
BRANCHES = ["b" + str(i) for i in range(3, 9)]
JOBS = BRANCHES + ["hopf"]

BAD = re.compile(r"(?<![a-z])(?:nan|inf(?:inity)?)(?![a-z])", re.I)
NUM_RE = re.compile(r"^[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?$")
SHA256_RE = re.compile(r"^[0-9a-f]{64}$")


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise ValueError(msg)


def _reject_constant(token: str):
    raise ValueError(f"Non-finite JSON constant rejected: {token!r}")


def _parse_finite_float(token: str) -> float:
    val = float(token)
    _require(math.isfinite(val), f"Non-finite JSON float rejected: {token!r}")
    return val


def _loads_strict(text, *, object_hook=None):
    if isinstance(text, (bytes, bytearray)):
        text = text.decode("utf-8")
    return json.loads(
        text,
        parse_constant=_reject_constant,
        parse_float=_parse_finite_float,
        object_hook=object_hook,
    )


def _exact_fraction(val, label: str) -> F:
    _require(not isinstance(val, bool), f"Boolean not allowed for {label}: {val!r}")
    if isinstance(val, int):
        return F(val)
    if isinstance(val, float):
        _require(math.isfinite(val), f"Non-finite float for {label}: {val!r}")
        return F(str(val))
    _require(isinstance(val, str), f"Numeric scalar expected for {label}, got {type(val).__name__}")
    s = val.strip()
    _require(bool(NUM_RE.match(s)) and not BAD.search(s), f"Invalid numeric string for {label}: {val!r}")
    return F(s)


def _require_sha256(val, label: str) -> str:
    _require(isinstance(val, str) and bool(SHA256_RE.match(val)), f"Invalid SHA-256 digest for {label}: {val!r}")
    return val


def _python_cmd() -> list[str]:
    cmd = [sys.executable]
    if sys.flags.dont_write_bytecode:
        cmd.append("-B")
    if sys.flags.optimize:
        cmd.append("-" + "O" * sys.flags.optimize)
    return cmd


def check(x):
    if isinstance(x, (R, acb)):
        _require(bool(x.is_finite()), "nonfinite ball")
    elif isinstance(x, bool):
        return x
    elif isinstance(x, float):
        _require(math.isfinite(x), "nonfinite floating point")
    elif isinstance(x, str):
        _require(not BAD.search(x), "nonfinite numeric string")
        if x.startswith("[") and "+/-" in x:
            _require(bool(R(x).is_finite()), "nonfinite interval")
    elif isinstance(x, dict):
        for t in x.values():
            check(t)
    elif isinstance(x, (list, tuple)):
        for t in x:
            check(t)
    else:
        _require(x is None or isinstance(x, int), f"unsupported type: {type(x).__name__}")
    return x


def sha(p) -> str:
    with Path(p).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def sha_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def rel(p) -> str:
    return str(Path(p).resolve().relative_to(ROOT.resolve()))


def raw(p):
    return check(_loads_strict(Path(p).read_bytes()))


def encoded(d) -> str:
    return json.dumps(check(d), indent=1, allow_nan=False, sort_keys=True) + "\n"


def _target_for_path(p: Path) -> str:
    folder = p.resolve().parent.name
    _require(folder in ("b3", "b4", "b5", "b6", "b7", "b8", "hopf"), f"unexpected target folder: {folder}")
    return "B8_HOPF" if folder == "hopf" else folder.upper()


def _validate_hash_table(table, label: str, *, root_dir: Path = ROOT, skip_keys: set[str] | None = None) -> None:
    _require(isinstance(table, dict) and len(table) > 0, f"missing or empty {label}")
    resolved_root = root_dir.resolve()
    for name, digest in table.items():
        _require(isinstance(name, str) and bool(name), f"invalid path key in {label}: {name!r}")
        _require_sha256(digest, f"{label}[{name}]")
        target_path = (resolved_root / name).resolve()
        _require(target_path.is_relative_to(resolved_root), f"path escapes root in {label}: {name!r}")
        _require(str(target_path.relative_to(resolved_root)) == name, f"non-canonical path in {label}: {name!r}")
        if skip_keys and name in skip_keys:
            continue
        _require(target_path.is_file(), f"missing file in {label}: {name}")
        _require(sha(target_path) == digest, f"SHA-256 mismatch {name}")


def load(p):
    p = Path(p)
    data = p.read_bytes()
    d = check(_loads_strict(data))
    _require(isinstance(d, dict), f"expected JSON object in {p}")
    h = sha_bytes(data)
    if p.resolve().parent == (ROOT / "seeds").resolve():
        return d
    _require(d.get("target") == _target_for_path(p), "wrong target " + rel(p))
    receipt = p.with_suffix(".sha256")
    _require(receipt.read_text(encoding="utf-8") == h + "\n", "SHA-256 mismatch " + rel(p))
    _validate_hash_table(d.get("inputs_sha256"), "inputs_sha256")
    _validate_hash_table(d.get("sources_sha256"), "sources_sha256")
    if "manifest_sha256" in d:
        manifest = p.parent / "manifest.json"
        _require(sha(manifest) == _require_sha256(d["manifest_sha256"], "manifest_sha256"), "manifest SHA-256 mismatch")
    return d.get("data", d)


def paths(b):
    eigen = b == "hopf"
    key = "b8_hopf_eigen" if eigen else b
    file = ROOT / b / (key + "_cap.json")
    log = ROOT / b / ("verifier.log" if eigen else b + "_verifier.log")
    return file, log, "--eigen-cap" if eigen else "--branch-cap"


def checked_log_text(text: str):
    # The verifier prints a complex ball as two bracketed Arb strings and a j.
    def complex_fields(d):
        if "lambda_acb" in d:
            val = d["lambda_acb"]
            _require(isinstance(val, str) and val.endswith("j"), f"malformed lambda_acb: {val!r}")
            parts = val.removesuffix("j").split(" + ")
            _require(len(parts) == 2, f"malformed lambda_acb parts: {val!r}")
            real, imag = parts
            d["lambda_acb"] = check(acb(R(real), R(imag)))
        return d

    return check(_loads_strict(text, object_hook=complex_fields))


def checked_log(path):
    return checked_log_text(Path(path).read_text(encoding="utf-8"))


def check_cert_inequalities(cert: dict) -> None:
    _require(isinstance(cert, dict), "certificate must be a JSON object")
    y, z0, z, z2 = (_exact_fraction(cert.get(k), k) for k in ("Y0", "Z0", "Z1_total", "Z2"))
    _require(y >= 0 and z0 == 0 and z >= 0 and z2 >= 0, "invalid non-negativity on Y0, Z0, Z1_total, Z2")
    z1_comp = cert.get("Z1_components")
    _require(isinstance(z1_comp, dict) and len(z1_comp) > 0, "missing or empty Z1_components")
    z1_sum = F(0)
    for k, v in z1_comp.items():
        fv = _exact_fraction(v, f"Z1_components.{k}")
        _require(fv >= 0, f"negative Z1 component {k}")
        z1_sum += fv
    _require(z >= z1_sum and z < 1, "Z1_total bound violated")
    r0 = _exact_fraction(cert.get("r0"), "r0")
    r_star = _exact_fraction(cert.get("r_star"), "r_star")
    _require(r0 > 0 and r_star > 0 and r0 <= r_star, "invalid r0 / r_star ordering")
    p_vals = {}
    c_vals = {}
    for k0, r in (("r0", r0), ("r_star", r_star)):
        pv = y + (z - 1) * r + z2 * r * r
        cv = z + z2 * r
        _require(pv < 0 and cv < 1, f"Radii-Polynomial check failed at {k0}")
        p_vals[k0] = pv
        c_vals[k0] = cv

    estimates = cert.get("estimates")
    for bound_key, target_k0 in (("p_r0_upper", "r0"), ("p_r_star_upper", "r_star")):
        if bound_key in cert:
            bv = _exact_fraction(cert[bound_key], bound_key)
            _require(p_vals[target_k0] <= bv < 0, f"exported {bound_key} understated or non-negative")
        if isinstance(estimates, dict) and bound_key in estimates:
            bv = _exact_fraction(estimates[bound_key], f"estimates.{bound_key}")
            _require(p_vals[target_k0] <= bv < 0, f"exported estimates.{bound_key} understated or non-negative")
    if "contraction_upper" in cert:
        cv = _exact_fraction(cert["contraction_upper"], "contraction_upper")
        _require(c_vals["r0"] <= cv < 1, "exported contraction_upper understated or >= 1")


def verify(b):
    file, log, mode = paths(b)
    cert = load(file)
    _require(sha(VER) == VER_DIGEST == cert.get("verifier_sha256"), "verifier_sha256 mismatch")
    manifest = raw(file.parent / "manifest.json")
    _require(manifest == {k: cert[k] for k in ("target", "inputs_sha256", "sources_sha256")}, "manifest mismatch")
    hashes = manifest["inputs_sha256"]
    _require(cert.get("branch") == ("B8" if b == "hopf" else b.upper()), "branch mismatch")
    common = ["center", "finite"]
    needed = (
        ["pair", "smooth", "origin", "variations", "grouped"]
        if b == "hopf"
        else ["panels", "sharp", "margins", "dual", "bounds", "envelopes"]
    )
    for key in common + needed:
        path = file.parent / (key + ".json")
        _require(
            hashes.get(rel(path)) == sha(path)
            and hashes.get(rel(path.with_suffix(".sha256"))) == sha(path.with_suffix(".sha256")),
            f"input hash mismatch {key}",
        )
    inv = file.parent / "inv.npy"
    for key in ("finite", "grouped" if b == "hopf" else "dual"):
        _require(
            load(file.parent / (key + ".json"))["inputs_sha256"][rel(inv)] == hashes[rel(inv)] == sha(inv),
            f"inverse hash mismatch {key}",
        )
    if b == "hopf":
        for key, n in [("profile", "b8_cap"), ("profile_center", "center"), ("profile_panels", "panels")]:
            name = "b8/" + n + ".json"
            _require(cert.get(key + "_sha256") == hashes.get(name) == sha(ROOT / name), "B8 link mismatch " + name)
        profile = load(ROOT / "b8/b8_cap.json")
        _require(
            _exact_fraction(profile["r0"], "profile.r0") <= _exact_fraction(cert["profile_r0"], "cert.profile_r0")
            and profile["c_enclosure"] == cert["c_enclosure"],
            "B8 profile link mismatch",
        )
    check_cert_inequalities(cert)
    result = subprocess.run([*_python_cmd(), str(VER), mode, str(file)], text=True, capture_output=True, check=True)
    _require(result.stdout + result.stderr == log.read_text(encoding="utf-8"), "verifier output mismatch")
    parsed = checked_log(log)
    _require(parsed.get("passed") is True and parsed.get("errors") == [], "verifier log did not pass")
    print(b, "PASS", mode, sha(file), "manifest", sha(file.parent / "manifest.json"), flush=True)


def verify_repo(jobs=None):
    """Verify shipped repository certificates, manifests, sources, shipped inputs, and frozen verifier."""
    selected = list(jobs) if jobs else list(JOBS)
    certs_dir = ROOT.parent / "certificates"
    panels_dir = certs_dir / "panels"
    _require(VER.is_file(), f"missing frozen verifier: {VER}")
    _require(sha(VER) == VER_DIGEST, "frozen verifier SHA-256 mismatch")

    b8_cert = None
    b8_cert_sha = None
    for b in selected:
        _require(b in JOBS, f"unknown job: {b!r}")
        eigen = b == "hopf"
        cert_name = "b8_complex_eigen" if eigen else b
        stem = "b8_hopf_eigen" if eigen else b
        mode = "--eigen-cap" if eigen else "--branch-cap"
        cert_path = certs_dir / f"{cert_name}_cap.json"
        cert_bytes = cert_path.read_bytes()
        cert = check(_loads_strict(cert_bytes))
        _require(isinstance(cert, dict), f"certificate is not an object: {cert_path}")
        cert_sha = sha_bytes(cert_bytes)

        _require(cert.get("verifier_sha256") == VER_DIGEST, f"verifier_sha256 mismatch in {cert_path.name}")
        _require(cert.get("branch") == ("B8" if eigen else b.upper()), f"branch mismatch in {cert_path.name}")
        _require(cert.get("target") == ("B8_HOPF" if eigen else b.upper()), f"target mismatch in {cert_path.name}")

        receipt_path = ROOT / b / f"{stem}_cap.sha256"
        _require(receipt_path.read_text(encoding="utf-8") == cert_sha + "\n", f"cap receipt mismatch for {b}")

        manifest_path = ROOT / b / "manifest.json"
        manifest = raw(manifest_path)
        _require(sha(manifest_path) == _require_sha256(cert.get("manifest_sha256"), "manifest_sha256"), f"manifest_sha256 mismatch for {b}")
        _require(
            manifest == {k: cert[k] for k in ("target", "inputs_sha256", "sources_sha256")},
            f"manifest content mismatch for {b}",
        )

        _validate_hash_table(cert.get("sources_sha256"), f"{b}.sources_sha256")

        hashes = manifest["inputs_sha256"]
        _require(isinstance(hashes, dict) and len(hashes) > 0, f"empty inputs_sha256 for {b}")

        # Map repository-shipped files (compressed panels, certificates) vs cap/ files
        special_hashes: dict[str, str] = {}
        panel_kind = "pair" if eigen else "panels"
        center_file = panels_dir / f"{cert_name}_center.json"
        panel_gz = panels_dir / f"{cert_name}_{panel_kind}.json.gz"
        special_hashes[f"{b}/center.json"] = sha(center_file)
        special_hashes[f"{b}/{panel_kind}.json"] = sha_bytes(gzip.decompress(panel_gz.read_bytes()))
        if eigen:
            b8_path = certs_dir / "b8_cap.json"
            b8_bytes = b8_path.read_bytes()
            b8_cert = check(_loads_strict(b8_bytes))
            b8_cert_sha = sha_bytes(b8_bytes)
            special_hashes["b8/b8_cap.json"] = b8_cert_sha
            special_hashes["b8/center.json"] = sha(panels_dir / "b8_center.json")
            special_hashes["b8/panels.json"] = sha_bytes(gzip.decompress((panels_dir / "b8_panels.json.gz").read_bytes()))

        unshipped_inv: set[str] = set()
        for name, expected_h in hashes.items():
            _require(isinstance(name, str) and bool(name), f"invalid input key in {b}")
            _require_sha256(expected_h, f"{b}.inputs_sha256[{name}]")
            resolved = (ROOT / name).resolve()
            _require(resolved.is_relative_to(ROOT.resolve()) and str(resolved.relative_to(ROOT.resolve())) == name, f"unsafe input path {name}")
            if name in special_hashes:
                _require(special_hashes[name] == expected_h, f"SHA-256 mismatch {name}")
            elif name.endswith("/inv.npy") and not resolved.exists():
                unshipped_inv.add(name)
            else:
                _require(resolved.is_file(), f"missing shipped input {name}")
                _require(sha(resolved) == expected_h, f"SHA-256 mismatch {name}")

        # Verify recorded inverse digest consistency across manifest, finite.json, and dual/grouped.json
        inv_key = f"{b}/inv.npy"
        _require(inv_key in hashes, f"missing {inv_key} in manifest")
        inv_digest = hashes[inv_key]
        for dep in ("finite", "grouped" if eigen else "dual"):
            dep_doc = raw(ROOT / b / f"{dep}.json")
            dep_inputs = dep_doc.get("inputs_sha256", {})
            _require(dep_inputs.get(inv_key) == inv_digest, f"inverse digest mismatch in {b}/{dep}.json")

        if eigen:
            _require(cert.get("profile_sha256") == hashes.get("b8/b8_cap.json") == b8_cert_sha, "B8 link mismatch b8/b8_cap.json")
            _require(cert.get("profile_center_sha256") == hashes.get("b8/center.json") == special_hashes["b8/center.json"], "B8 link mismatch b8/center.json")
            _require(cert.get("profile_panels_sha256") == hashes.get("b8/panels.json") == special_hashes["b8/panels.json"], "B8 link mismatch b8/panels.json")
            _require(
                _exact_fraction(b8_cert["r0"], "profile.r0") <= _exact_fraction(cert["profile_r0"], "cert.profile_r0")
                and b8_cert["c_enclosure"] == cert["c_enclosure"],
                "B8 profile link mismatch",
            )

        check_cert_inequalities(cert)

        result = subprocess.run([*_python_cmd(), str(VER), mode, str(cert_path)], text=True, capture_output=True, check=True)
        parsed = checked_log_text(result.stdout)
        _require(parsed.get("passed") is True and parsed.get("errors") == [], f"frozen verifier failed for {b}")
        inv_note = "recorded-inv" if unshipped_inv else "verified-inv"
        print(b, "PASS", mode, cert_sha, "manifest", sha(manifest_path), inv_note, flush=True)


def run_self_test() -> int:
    """Run negative controls confirming strict validation even under python3 -O."""
    failures: list[str] = []

    def expect_value_error(label: str, fn) -> None:
        try:
            fn()
        except ValueError:
            print(f"[{label}]: PASS (rejected)")
        except Exception as exc:
            failures.append(f"{label}: unexpected exception {type(exc).__name__}: {exc}")
        else:
            failures.append(f"{label}: accepted invalid input")

    expect_value_error("NEG-OPT _require(False) active under -O", lambda: _require(False, "boom"))
    for tok in ("NaN", "Infinity", "-Infinity", "1e999", "-1e999"):
        expect_value_error(f"NEG-JSON reject {tok}", lambda t=tok: _loads_strict(f'{{"x": {t}}}'))
    for bad in (True, False, "NaN", "Infinity", "-Infinity", float("nan"), float("inf")):
        expect_value_error(f"NEG-NUM reject {bad!r}", lambda v=bad: _exact_fraction(v, "x"))
    for bad_ball in (R("nan"), R("inf"), acb(R(0), R("nan")), "NaN", "[nan +/- 1]"):
        expect_value_error(f"NEG-BALL reject {bad_ball!r}", lambda v=bad_ball: check(v))

    base_cert = {
        "Y0": "1e-20",
        "Z0": "0",
        "Z1_components": {"Z1_finite": "0.1", "Z1_nonlocal_hilbert": "0.2"},
        "Z1_total": "0.3",
        "Z2": "1e6",
        "r0": "1e-19",
        "r_star": "1e-9",
        "p_r0_upper": "-5e-20",
        "p_r_star_upper": "-6e-10",
    }
    check_cert_inequalities(base_cert)
    print("[POS-CERT valid inequalities]: PASS")

    understated = dict(base_cert, p_r0_upper="-1e-19")
    expect_value_error("NEG-BOUND understated p_r0_upper", lambda: check_cert_inequalities(understated))

    bool_y0 = dict(base_cert, Y0=True)
    expect_value_error("NEG-BOOL Y0=True", lambda: check_cert_inequalities(bool_y0))

    bad_z1 = dict(base_cert, Z1_total="0.25")
    expect_value_error("NEG-Z1 Z1_total < sum(Z1_components)", lambda: check_cert_inequalities(bad_z1))

    bad_r0 = dict(base_cert, r0="1e-21")
    expect_value_error("NEG-R0 p(r0) >= 0", lambda: check_cert_inequalities(bad_r0))

    if failures:
        for msg in failures:
            print("FAIL:", msg)
        return 1
    print("=== audit.py self-test: ALL PASSED ===")
    return 0


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="Run -O-safe negative controls")
    parser.add_argument("--repo", action="store_true", help="Verify shipped repository certificates and manifests")
    parser.add_argument("--full", action="store_true", help="Verify full build outputs including inv.npy and logs")
    parser.add_argument("jobs", nargs="*", help="Subset of jobs to verify (b3..b8, hopf)")
    args = parser.parse_args(argv)

    if args.self_test:
        return run_self_test()
    selected = args.jobs or list(JOBS)
    if args.repo:
        verify_repo(selected)
        return 0
    if args.full:
        for b in selected:
            verify(b)
        return 0

    first_file = paths(selected[0])[0]
    if first_file.exists() or not (ROOT.parent / "certificates").is_dir():
        for b in selected:
            verify(b)
    else:
        verify_repo(selected)
    return 0


if __name__ == "__main__":
    sys.exit(main())
