#!/bin/bash
set -eu
source "$(dirname "$0")/env.sh"
cd "$base/hopf"
for stage in "$@"; do
  echo "hopf $stage start $(date)"
  date +%s > "$stage.start"
  "$py" -u "$stage.py" > "$stage.log" 2>&1
  date +%s > "$stage.end"
  echo "hopf $stage end $(date)"
done
