#!/bin/bash
# Usage: bash replay.sh UPSTREAM NEW_WORKDIR [WORKERS] [leaders|all]
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
upstream=$(cd "$1" && pwd)
mkdir "$2"
cd "$2"
jobs=${3:-4}
mode=${4:-all}
export TMPDIR="$PWD/tmp" FRAMES="$PWD/models/frames" OPENBLAS_NUM_THREADS=1
mkdir -p tmp models/{lat,logs,out} data src search runs
while read -r hash file; do
    test "$(git hash-object "$upstream/$file")" = "$hash" || { echo "Wrong input $file" >&2; exit 1; }
    cp "$upstream/$file" "$file"
done <"$here/upstream.blobs"
cp "$here"/*.{py,c,cpp,gp,sh} .
cp "$here/crossings.txt" .
chmod +x models/run.sh
make -j"$jobs" src/linesearch src/k3pts src/k3inc src/g2rp src/cubic models/frames models/canon
gcc -O3 -march=native -fopenmp sieve.c -o sieve
g++ -std=c++17 -O3 -march=native -Wall incidence.cpp -o incidence
python3 patch_lift.py
# Stop the upstream pipeline after the PARI frame reduction.
sed '/^if .*MINRED:-1/,$d' models/pipeline.sh >models/short.sh
grep -q 'reduce.gp FAILED' models/short.sh
if grep -q 'timeout .*magma' models/short.sh; then exit 1; fi
if [ "$mode" = leaders ]; then
    # Use just the two pairs in the saved data. Avoid rebuilding the lattice.
    bash one.sh 87 74 119
    bash rescue.sh m0087
    bash one.sh 1676 241 518
    printf 'm0087\nm1676\n' >ids
    python3 - "$here" <<'PY'
import sys
from pathlib import Path
from export import export
from verify import records
expected=Path(sys.argv[1])
export(Path('ids').read_text().splitlines())
for name,key in [('models.jsonl','name'),('sections.jsonl','model')]:
    assert records(name)==[m for m in records(expected/name) if m[key] in ('m0087','m1676')]
PY
elif [ "$mode" = all ]; then
    printf 'BNAME="E";\nOUTD="models/lat";\n' >models/lat/pre.gp
    gp -q models/lat/pre.gp models/base.gp </dev/null >models/lat/base.log 2>&1
    grep -q '^BASEDONE E' models/lat/base.log
    python3 models/pairs.py models/lat/lat_E.txt models/lat/all_E.txt 4
    awk '$2==4' models/lat/all_E.txt >models/lat/dp_E.txt
    bash models/classify.sh E "$jobs"
    sed 's/assert idx == 1, (ident, idx)/if idx!=1: continue/' models/choose_pairs.py >models/select4.py
    python3 models/select4.py models/lat/sel_E.txt E
    python3 spread.py >split.txt
    { awk 'NR<=256{print NR,$4,$5}' models/lat/sel_E.txt; cat split.txt; } >jobs
    xargs -P "$jobs" -L 1 bash one.sh <jobs >search.log
    seq -f 'm%04g' 1 256 | xargs -P "$jobs" -n1 bash rescue.sh >extra.log
    awk '{printf "m%04d\n",$1}' jobs | sort >ids
    python3 export.py
    python3 verify.py
    cmp models.jsonl "$here/models.jsonl"
    cmp sections.jsonl "$here/sections.jsonl"
else
    echo "Expected leaders or all" >&2
    exit 2
fi
(cd models && IDENTS=../ids gp -q ../identity.gp </dev/null >../identities)
cut -d' ' -f1 identities | cmp ids -
