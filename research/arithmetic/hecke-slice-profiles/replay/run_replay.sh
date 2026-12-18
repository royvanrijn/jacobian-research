#!/usr/bin/env bash
# Replay T/2T at a prime level from PARI modular symbols.
#   run_replay.sh LEVEL PARTS WORKDIR [SEED]
# PARTS gp processes compute the Hecke vectors; WORKDIR receives intermediate files and logs.
# Results go to ../data/replay.  Needs gp (PARI/GP 2.15) and python3.
# The 2-adic precision starts at 256 bits and is doubled while the lattice stage reports that it is too low.
# SEED (default 1) seeds the random vector; another seed is needed if the stage reports "change the seed".
set -u
here="$(cd "$(dirname "$0")" && pwd)"
level="$1"; parts="$2"; work="$3"; seed="${4:-1}"
mkdir -p "$work"
rm -f "$work/base_$level.bin" "$work"/big_"$level"_*.bin
export HECKE_LEVEL="$level" HECKE_PARTS="$parts" HECKE_WORK="$work" HECKE_SEED="$seed"
start=$(date +%s)
pids=()
for r in $(seq 0 $((parts - 1))); do
  HECKE_PART=$r gp -q "$here/hecke_vectors.gp" < /dev/null > "$work/vectors_${level}_$r.log" 2>&1 &
  pids+=($!)
done
for p in "${pids[@]}"; do wait "$p"; done
for r in $(seq 0 $((parts - 1))); do
  grep -q "^done part $r," "$work/vectors_${level}_$r.log" || { echo "part $r failed"; tail -5 "$work/vectors_${level}_$r.log"; exit 1; }
done
echo "level $level seed $seed: Hecke vectors after $(( $(date +%s) - start ))s"
for precision in 256 512 1024 2048; do
  rm -f "$work/mats_$level.json"
  HECKE_PRECISION=$precision gp -q "$here/hecke_lattice.gp" < /dev/null > "$work/lattice_$level.log" 2>&1
  grep -q "^done lattice," "$work/lattice_$level.log" && break
  grep -q "precision too low" "$work/lattice_$level.log" || break
  echo "level $level: precision $precision too low"
done
grep -q "^done lattice," "$work/lattice_$level.log" || { echo "lattice stage failed"; grep -a "error" "$work/lattice_$level.log" | tail -2; exit 1; }
echo "level $level: regular representation after $(( $(date +%s) - start ))s"
python3 "$here/ms_tables.py" build "$work/mats_$level.json" || exit 1
echo "level $level: finished after $(( $(date +%s) - start ))s"
