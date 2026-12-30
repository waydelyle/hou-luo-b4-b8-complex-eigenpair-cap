"""Reassemble the certificates from checked row bounds without matrix inversion."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import runpy
import shutil
import subprocess
import sys
import tempfile

if not __debug__:
    raise RuntimeError("Proof requires assertions")

BASE = Path(__file__).resolve().parent
CERTS = BASE.parent / "certificates"
TARGETS = {f"b{i}": f"b{i}" for i in range(3, 9)}
TARGETS["hopf"] = "b8_complex_eigen"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def prepare(work):
    sources, inputs = {}, {}
    for branch, name in TARGETS.items():
        folder = work / branch
        folder.mkdir(parents=True)
        cert = json.loads((CERTS / (name + "_cap.json")).read_bytes())
        assert digest(BASE / "frozen/verify_chebyshev_cap.py") == cert["verifier_sha256"]
        for table, key in [(sources, "sources_sha256"), (inputs, "inputs_sha256")]:
            for path, value in cert[key].items():
                assert (work / path).resolve().is_relative_to(work), path
                assert table.setdefault(path, value) == value, path
        for pattern in ("*.sha256", "*.json"):
            for src in (BASE / branch).glob(pattern):
                shutil.copyfile(src, folder / src.name)
        manifest = folder / "manifest.json"
        assert digest(manifest) == cert["manifest_sha256"], branch
        assert json.loads(manifest.read_bytes()) == {
            k: cert[k] for k in ("inputs_sha256", "sources_sha256", "target")
        }
        panels = CERTS / "panels"
        shutil.copyfile(panels / (name + "_center.json"), folder / "center.json")
        kind = "pair" if branch == "hopf" else "panels"
        with gzip.open(panels / f"{name}_{kind}.json.gz") as src, (folder / f"{kind}.json").open("wb") as dst:
            shutil.copyfileobj(src, dst, length=1024 * 1024)
        stem = "b8_hopf_eigen" if branch == "hopf" else branch
        assert (folder / f"{stem}_cap.sha256").read_text() == digest(CERTS / f"{name}_cap.json") + "\n"

    assert len(sources) == 25
    for path, value in sources.items():
        dest = work / path
        dest.parent.mkdir(exist_ok=True)
        shutil.copyfile(BASE / path, dest)
        assert digest(dest) == value, path
    print("PASS 25/25 production sources across 7 certificates", flush=True)

    shutil.copytree(BASE / "seeds", work / "seeds")
    inverses = {f"{branch}/inv.npy": inputs[f"{branch}/inv.npy"] for branch in TARGETS}
    seeds = {s for s in inputs if s.startswith("seeds/")}
    assert len(seeds) == 7 and seeds == {f"seeds/{s.name}" for s in (work / "seeds").iterdir()}
    for path, value in inputs.items():
        if path in inverses:
            continue
        # The eigenpair consumes the B8 certificate produced later in this replay.
        file = CERTS / "b8_cap.json" if path == "b8/b8_cap.json" else work / path
        assert digest(file) == value, path
    print(f"PASS {len(inputs)-len(inverses)} input hashes including 7 seeds and 7 decompressed panels", flush=True)
    print("Scalar replay uses 7 recorded inverse digests. No inverse bytes are verified.", flush=True)
    return inverses


def stage(script, inverses):
    """Run one isolated reduction. Only absent inverse files use manifest digests."""
    work = Path.cwd().parent
    sys.path[:1] = [str(script.parent), str(work)]
    import integrity
    assert integrity.ROOT == work
    file_digest = integrity.sha

    def input_digest(path):
        file = Path(path).resolve()
        if file.name == "inv.npy" and not file.exists():
            return inverses[str(file.relative_to(work))]
        return file_digest(file)

    integrity.sha = input_digest
    sys.argv = [str(script)] + (["--replay"] if script.name == "second.py" else [])
    runpy.run_path(str(script), run_name="__main__")


def replay_one(work, inverses, branch, name):
    folder = work / branch
    scripts = ["hopf/export.py"] if branch == "hopf" else ["adaptive/second.py", "adaptive/export.py"]
    for script in scripts:
        subprocess.run([sys.executable, "-B", __file__, "--stage", str(work / script), json.dumps(inverses)],
                       cwd=folder, check=True, stdout=subprocess.DEVNULL)
    if branch != "hopf":
        assert (folder / "bounds.json").read_bytes() == (BASE / branch / "bounds.json").read_bytes()
    stem = "b8_hopf_eigen" if branch == "hopf" else branch
    result = folder / (stem + "_cap.json")
    assert result.read_bytes() == (CERTS / (name + "_cap.json")).read_bytes(), name
    print(f"PASS {name} byte-identical including Y0 Z0 Z1 Z2 r0 r_star and enclosures", flush=True)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--target", choices=TARGETS, help="replay a single certificate")
    args = parser.parse_args()
    targets = [args.target] if args.target else list(TARGETS)
    with tempfile.TemporaryDirectory(dir=BASE, prefix=".replay.") as tmp:
        (Path(tmp) / "ROUND_0").symlink_to(BASE / "frozen", target_is_directory=True)
        root = Path(tmp) / "stage/prod"
        receipts = prepare(root)
        if args.target == "hopf":
            shutil.copyfile(CERTS / "b8_cap.json", root / "b8/b8_cap.json")
        for branch in targets:
            replay_one(root, receipts, branch, TARGETS[branch])
        print(f"PASS {len(targets)}/{len(targets)} scalar replays")


if __name__ == "__main__":
    if sys.argv[1:2] == ["--stage"]:
        stage(Path(sys.argv[2]), json.loads(sys.argv[3]))
    else:
        main()
