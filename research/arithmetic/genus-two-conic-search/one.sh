#!/bin/bash
set -euo pipefail
export TMPDIR="$PWD/tmp" FRAMES="$PWD/models/frames" OPENBLAS_NUM_THREADS=1
m=$(printf "m%04d" "$1")
if [ ! -s "models/out/model_${m}_red.gp" ]; then bash models/short.sh "$m" "$2" "$3" 0; fi
if [ ! -s "runs/$m/conics" ]; then python3 prepare.py "$1" >"models/logs/prepare_$m.log"; fi
bash search.sh "$m"
