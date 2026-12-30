export PYTHONDONTWRITEBYTECODE=1
base=$(cd "$(dirname "$0")" && pwd)
py=$(command -v "${PYTHON:-python3}")
cd "$base"
