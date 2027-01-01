#!/bin/bash
# bash replay.sh UPSTREAM NEW_WORKDIR [WORKERS]
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
base=$here/../genus-two-conic-search
upstream=$(cd "$1" && pwd)
jobs=${3:-6}
mkdir "$2"
cd "$2"
mkdir src models
export OPENBLAS_NUM_THREADS=1
while read -r hash file; do
    case "$file" in
      Makefile|src/g2rp.c|src/cubic.c|src/k3inc.c|src/k3pts.c|src/simd.h|models/conicmodp.c|models/lift_conics.py) ;;
      *) continue ;;
    esac
    test "$(git hash-object "$upstream/$file")" = "$hash"
    cp "$upstream/$file" "$file"
done <"$base/upstream.blobs"
cp "$here"/{search,split,pack,pair}.py "$here/plane.json" .
make -j"$jobs" src/k3pts src/k3inc src/g2rp src/cubic
python3 "$base/patch_lift.py"
python3 - <<'PY'
import json
plane=json.load(open('plane.json'))
for file,key in [('form','form'),('nodes','node')]:
    with open(file,'w') as stream:print(*plane[key],file=stream)
PY
python3 split.py >special
python3 - <<'PY'
import json
assert [list(map(int,l.split())) for l in open('special')]==json.load(open('plane.json'))['lines']
PY
for p in 31 37 41 43 47 53 59 61; do
    sed "s/^#define P 41/#define P $p/" "$base/sieve.c" >sieve.c
    gcc -O3 -march=native -fopenmp sieve.c -o sieve
    ./sieve form >mod
    python3 lift.py form "$p" mod nodes -K 105 -o "fl$p" 2>"lift$p.log"
done
python3 pack.py conics
cmp conics.jsonl "$here/conics.jsonl"
sage -python pair.py qf pairf
src/k3pts form 8000 -skip special -t "$jobs" >points
src/k3inc points 400 8000 3 3 -t "$jobs" >offlines
test "$(wc -l <points)" = 35268
export PYTHONPATH="$base"
python3 search.py src "$jobs" 3000 >run.jsonl
python3 pack.py first
python3 search.py src "$jobs" 100000 high >deep
python3 pack.py second
python3 search.py src "$jobs" 500000 test6 >deeper
python3 pack.py finish
cmp sections.jsonl "$here/sections.jsonl"
echo 'PASS both regenerated certificate files match'
