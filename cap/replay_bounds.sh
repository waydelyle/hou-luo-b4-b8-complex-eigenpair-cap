#!/bin/bash
set -eu
source "$(dirname "$0")/env.sh"
exec "$py" -B replay_bounds.py "$@"
