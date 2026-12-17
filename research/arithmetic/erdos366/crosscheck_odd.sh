#!/usr/bin/env bash
# Compare the odd-center lattice search with two direct enumerations.
# Prints a deterministic report; compare it with odd-crosscheck.txt:
#   bash crosscheck_odd.sh | diff odd-crosscheck.txt -
set -euo pipefail
export LC_ALL=C
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++17 -O3 -Wall odd_centers.cpp -o "$tmp/lattice"
g++ -std=c++17 -O1 -g -fsanitize=address,undefined -fno-sanitize-recover=all \
    odd_centers.cpp -o "$tmp/sanitized"
g++ -std=c++17 -O3 -Wall odd_window.cpp -o "$tmp/window"

hits() { { grep '^hit' "$1" || true; } | sed 's/.*N=//' | sort -n -u; }
rows() { { grep -v "^$2" "$1" || true; } | awk '{print $2}' | sort -n -u; }
compare() {
    if cmp -s "$2" "$3"; then
        echo "$1: $(wc -l < "$2") centers agree: $(tr '\n' ' ' < "$2")"
    else
        echo "$1: DISAGREE"; diff "$2" "$3" || true; exit 1
    fi
}

# Small heights, all kernels s >= 1: Python direct, lattice, sanitized lattice in three strides.
for X in 2000000 1000000000 1099511627776 17592186044416; do
    python3 odd_direct.py "$X" > "$tmp/d.txt"
    rows "$tmp/d.txt" count > "$tmp/d"
    "$tmp/lattice" 1 4000 1 4000000 0 1 "$X" > "$tmp/l.txt"
    hits "$tmp/l.txt" > "$tmp/l"
    for k in 0 1 2; do "$tmp/sanitized" 1 4000 1 4000000 "$k" 3 "$X"; done > "$tmp/s.txt"
    hits "$tmp/s.txt" > "$tmp/s"
    compare "X=$X s>=1 python/lattice" "$tmp/d" "$tmp/l"
    compare "X=$X s>=1 python/sanitized" "$tmp/d" "$tmp/s"
done

# Window check against the lattice search: kernels, height.
check() {
    "$tmp/window" "$1" "$2" ${3:+"$3"} > "$tmp/w.txt"
    rows "$tmp/w.txt" done > "$tmp/w"
    "$tmp/lattice" 1 4000 "$1" "$2" 0 1 ${3:+"$3"} > "$tmp/l.txt"
    hits "$tmp/l.txt" > "$tmp/l"
    compare "s in [$1,$2] X=${3:-5*2^129} window/lattice ($(tail -1 "$tmp/w.txt"))" "$tmp/w" "$tmp/l"
}
check 3 4000000 1152921504606846976
check 3 4000000 18446744073709551616
check 201 1000 1000000000000000000000000
check 2001 4000 1000000000000000000000000000
check 600001 603000
check 2000001 2003000
check 3870001 3878286
echo "all comparisons agree"
