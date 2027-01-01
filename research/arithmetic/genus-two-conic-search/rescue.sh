#!/bin/bash
set -euo pipefail
m=$1
base=runs/$m
d=extra/$m
mkdir -p "$d"
cp "$base/form" "$d/form"
src/k3pts "$d/form" 1400 -t 1 -Q 113 -M 196 -skip "$base/lines" >"$d/surface" 2>"$d/surface.log"
src/k3inc "$d/surface" 400 1400 15 15 -t 1 2>"$d/incidence.log" | python3 stratify.py "$base" >"$d/scores"
test "$(wc -l <"$d/surface")" = "$(cut -d' ' -f2 "$base/result")"
rm -f "$d/surface"
bash count.sh "$m" "$d"
