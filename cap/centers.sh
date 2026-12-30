#!/bin/bash
set -eu
source "$(dirname "$0")/env.sh"
for b in "$@"; do
  mkdir -p "$b"
  date +%s > "$b/start"
  for f in tighten sharper; do
    echo "$b $f start $(date)"
    "$py" -u "$f.py" "${b#b}" > "$b/$f.log" 2>&1
    echo "$b $f end $(date)"
  done
  date +%s > "$b/center_end"
done
