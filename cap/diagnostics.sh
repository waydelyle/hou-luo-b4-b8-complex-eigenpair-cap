#!/bin/bash
# Run in the completed build, where the inverse matrices are available.
set -eu
source "$(dirname "$0")/env.sh"
if [[ ! -f hopf/inv.npy ]]; then
  echo "Run diagnostics.sh in the stage/prod directory printed by prove_all.sh." >&2
  exit 1
fi
"$py" audit.py > audit.log
"$py" fault_tests.py > fault_tests.log
cat audit.log
tail -n 1 fault_tests.log
