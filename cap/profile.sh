#!/bin/bash
set -eu
source "$(dirname "$0")/env.sh"
for b in "$@"; do
  cd "$base/$b"
  test -f center_end
  date +%s > matrix_start
  for stage in margins matrix dual second export; do
    echo "$b $stage start $(date)"
    "$py" -u "../adaptive/$stage.py" > "$stage.log" 2>&1
    echo "$b $stage end $(date)"
  done
  date +%s > finish
done
