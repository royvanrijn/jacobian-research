#!/usr/bin/env bash
set -euo pipefail
export LC_ALL=C
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-6}"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -O3 -Wall -fopenmp check.cpp -o "$tmp/check"
"$tmp/check" | sort > "$tmp/main.txt"
diff -u expected.txt "$tmp/main.txt"
python3 certify.py "$tmp/main.txt"
g++ -std=c++17 -O3 -Wall -fopenmp cross.cpp -o "$tmp/cross"
"$tmp/cross" | sort > "$tmp/cross.txt"
diff -u cross-expected.txt "$tmp/cross.txt"
diff <(grep '^SURVIVOR' "$tmp/main.txt") <(grep '^SURVIVOR' "$tmp/cross.txt")
echo 'Both searches completed and their witness lists match.'
