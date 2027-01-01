#!/bin/bash
# bash replay.sh UPSTREAM NEW_WORKDIR [WORKERS]
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
base=$here/../genus-two-conic-search
shared=$here/../x1092
upstream=$(cd "$1" && pwd)
jobs=${3:-8}
mkdir "$2"
cd "$2"
work=$PWD
mkdir src models x948 x1020 flip
export OPENBLAS_NUM_THREADS=1
export PYTHONPATH="$shared:$base"
while read -r hash file; do
    case "$file" in
      Makefile|src/g2rp.c|src/cubic.c|src/k3inc.c|src/k3pts.c|src/simd.h|models/conicmodp.c|models/lift_conics.py) ;;
      *) continue ;;
    esac
    test "$(git hash-object "$upstream/$file")" = "$hash"
    cp "$upstream/$file" "$file"
done <"$base/upstream.blobs"
make -j"$jobs" src/k3inc src/g2rp src/cubic
python3 "$here/wide.py"
gcc -Isrc -O3 -march=native -fopenmp wide.c -o wide -lgmp -lm
python3 "$base/patch_lift.py"
# Avoid a conversion to double at the larger reconstruction precisions.
sed -i 's/int((m \/\/ 2) \*\* 0.5)/__import__("math").isqrt(m \/\/ 2)/' lift.py
grep -q 'isqrt(m // 2)' lift.py
python3 - "$here/planes.json" <<'PY'
import json,sys
for name,plane in json.load(open(sys.argv[1])).items():
    for file,rows in [('form',[plane['form']]),('nodes',plane['nodes']),('special',plane['lines'])]:
        with open(name+'/'+file,'w') as stream:
            for row in rows: print(*row,file=stream)
PY
for p in 31 37 41 43 47 53 59 61; do
    sed "s/^#define P 41/#define P $p/" "$base/sieve.c" >sieve.c
    gcc -O3 -march=native -fopenmp sieve.c -o sieve
    for d in x948 x1020 flip; do
        if [[ $d != x948 && $p == 43 ]]; then continue; fi
        case $d in x948) digits=160 ;; x1020) digits=260 ;; flip) digits=360 ;; esac
        python3 -c "print(*(int(v)%$p for v in open('$d/form').read().split()))" >reduced
        ./sieve reduced >mod
        python3 lift.py "$d/form" "$p" mod "$d/nodes" -K "$digits" -o "$d/l$p" 2>"$d/log$p"
        echo "$d $(tail -1 "$d/log$p")"
    done
done
for d in x948 x1020 flip; do
    cd "$work/$d"
    python3 "$here/pack.py" conics
    if [[ $d != flip ]]; then
        ../wide form 10000 -skip special -t "$jobs" >points
    fi
    if [[ $d == x948 ]]; then
        test "$(wc -l <points)" = 474
        ../src/k3inc points 400 10000 3 3 -t "$jobs" >offlines
        sage -python "$here/cross.py"
        python3 "$here/dual.py" "$jobs" >rich
        test "$(wc -l <rich)" = 28
    elif [[ $d == x1020 ]]; then
        test ! -s points
    fi
    python3 "$here/panel.py" ../src "$jobs" 3000 >run
    python3 "$here/pack.py" first
    python3 "$here/panel.py" ../src "$jobs" 100000 high >deep
    python3 "$here/pack.py" second
    python3 "$here/panel.py" ../src "$jobs" 500000 leaders >deeper
    python3 "$here/pack.py" finish
done
cd "$work"
python3 "$here/pack.py" collect
for file in summary.json conics.jsonl sections.jsonl; do
    cmp "$file" "$here/$file"
done
echo 'PASS all three panels and the retained certificates match'
