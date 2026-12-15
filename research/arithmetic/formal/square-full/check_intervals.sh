#!/usr/bin/env bash
# Run in the pinned Lean project used by the Erdős 943 supplement.
set -euo pipefail
cd "$(dirname "$0")"
lake build SquareFull.Canonical SquareFull.Product
report=$(lake env lean SmallRadicalIntervals.lean) || { printf '%s\n' "$report"; exit 1; }
printf '%s\n' "$report"
grep -Fxq "'SmallRadicalIntervals.squareInterval' depends on axioms: [propext, Classical.choice, Quot.sound]" <<< "$report"
