#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS
if [[ ${1:-} != --cached ]]; then lake exe cache get; fi
lake build
lake env lean Audit.lean
python3 check.py
