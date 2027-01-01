#!/bin/bash
set -euo pipefail
m=$1
d=runs/$m
h=${2:-1400}
limit=${3:-160}
test -s "$d/conics"
src/k3pts "$d/form" "$h" -t 1 -skip "$d/lines" 2>"$d/surface.log" |
  ./incidence "$d/conics" "$d/nodes" "$d/crossings" "$limit" >"$d/scores" 2>"$d/incidence.log"
bash count.sh "$m" "$d"
