#!/bin/bash
set -eu
source "$(dirname "$0")/env.sh"
case ${1:-scalar} in
  scalar) exec ./replay_bounds.sh ;;
  full) exec ./prove_all.sh compare ;;
  *) echo "Usage: $0 [scalar|full]" >&2; exit 2 ;;
esac
