#!/bin/bash
# Each build starts from the production code, the verifier and seven seeds only.
set -eu
source "$(dirname "$0")/env.sh"
case ${1:-build} in
  build|compare) ;;
  *) echo "Usage: $0 [build|compare]" >&2; exit 2 ;;
esac
export OMP_NUM_THREADS=4 OPENBLAS_NUM_THREADS=4 MKL_NUM_THREADS=4 VECLIB_MAXIMUM_THREADS=4
tmp=$(mktemp -d "$base/build.XXXXXX")
trap 'rm -rf "$tmp"' EXIT
mkdir -p "$tmp/ROUND_0"
cp frozen/verify_chebyshev_cap.py "$tmp/ROUND_0/"
work="$tmp/stage/prod"
mkdir -p "$work/hopf" "$work/adaptive"
cp -R seeds "$work/"
cp ./*.py env.sh centers.sh profile.sh eigen.sh diagnostics.sh "$work/"
cp adaptive/*.py "$work/adaptive/"
cp hopf/*.py "$work/hopf/"
cd "$work"
"$py" peano.py > peano.log
./centers.sh b8 b3 b4 b5 b6 b7 > centers.log
./profile.sh b8 b3 b4 b5 b6 b7 > profiles.log
./eigen.sh center origin variations smooth finite grouped export > eigen.log
./diagnostics.sh
verifier="$base/../verification/verify_chebyshev_cap.py"
for b in b{3..8}; do
  "$py" "$verifier" --branch-cap "$b/${b}_cap.json" > "$b/public_verifier.log"
  cmp "$b/${b}_cap.json" "$base/../certificates/${b}_cap.json"
done
"$py" "$verifier" --eigen-cap hopf/b8_hopf_eigen_cap.json > hopf/public_verifier.log
# The complex BLAS proposal can vary. Require identical certified enclosures.
"$py" - "$base/../certificates/b8_complex_eigen_cap.json" <<'PY'
import json
from pathlib import Path
import sys
expected = json.loads(Path(sys.argv[1]).read_bytes())
actual = json.loads(Path("hopf/b8_hopf_eigen_cap.json").read_bytes())
for key in ("c_enclosure", "lambda_real_enclosure", "lambda_imag_enclosure",
            "sources_sha256", "profile_sha256", "verifier_sha256"):
    assert actual[key] == expected[key], key
print("PASS 6 byte-identical profiles and matching B8 eigenvalue enclosures")
PY
if [[ ${1:-build} == build ]]; then
  trap - EXIT
  echo "Retained full proof in $work"
fi
