#!/usr/bin/env bash
# T/2T with named operators at an odd squarefree level, from PARI modular symbols.
#   run_named.sh LEVEL WORKDIR [SEED]
# WORKDIR receives the intermediate file and the log.  Results go to ../data/named.
# Needs gp (PARI/GP 2.15) and python3.  The 2-adic precision starts at 256 bits and is doubled while the
# lattice stage reports that it is too low.  Another SEED is needed if it reports "change the seed".
set -u
here="$(cd "$(dirname "$0")" && pwd)"
level="$1"; work="$2"; seed="${3:-1}"
mkdir -p "$work"
export HECKE_LEVEL="$level" HECKE_WORK="$work" HECKE_SEED="$seed"
start=$(date +%s)
for precision in 256 512 1024 2048; do
  rm -f "$work/named_$level.json"
  HECKE_PRECISION=$precision gp -q "$here/hecke_squarefree.gp" < /dev/null > "$work/named_$level.log" 2>&1
  grep -q "^done named," "$work/named_$level.log" && break
  grep -q "precision too low" "$work/named_$level.log" || break
  echo "level $level: precision $precision too low"
done
grep -q "^done named," "$work/named_$level.log" || { echo "level $level failed"; grep -a "error\|\*\*\*" "$work/named_$level.log" | tail -3; exit 1; }
echo "level $level seed $seed: regular representation after $(( $(date +%s) - start ))s"
python3 "$here/named_tables.py" build "$work/named_$level.json" || exit 1
