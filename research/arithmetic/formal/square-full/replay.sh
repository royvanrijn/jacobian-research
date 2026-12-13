#!/usr/bin/env bash
# Build the locked Lake project, check its specifications and audit all endpoints.
set -euo pipefail
cd "$(dirname "$0")"
case "${1:-}" in
    ""|--kernel|--fresh) ;;
    *) echo "Usage: bash replay.sh [--kernel|--fresh]" >&2; exit 2 ;;
esac
if [[ -f SHA256SUMS ]]; then
    sha256sum --quiet -c SHA256SUMS
fi
export LEAN_NUM_THREADS="${LEAN_NUM_THREADS:-6}"
python3 -B pins.py
lake --version
if [[ ! -e .lake/packages/mathlib/.lake/build/lib/lean/Mathlib.olean ]]; then
    lake exe cache get
fi
lake build SquareFull
lake env python3 -B check.py
lake env lean Audit.lean
case "${1:-}" in
    --kernel) lake env lean --run Replay.lean ;;
    --fresh) lake env leanchecker -v --fresh SquareFull ;;
esac
