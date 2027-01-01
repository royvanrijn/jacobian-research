#!/bin/bash
set -euo pipefail
m=$1; d=$2
cut -d' ' -f1-3 "$d/scores" | src/linesearch "$d/form" 1 -exactbatch >"$d/raw"
export RED_IN="$PWD/$d/raw" RED_OUT="$PWD/$d/reduced"
: >"$RED_OUT"
gp -q search/reduce.gp </dev/null >"$d/gp.log" 2>&1
tail -1 "$RED_OUT" | grep -q '^DONE '
sed '$d' "$RED_OUT" | src/g2rp -batch 2000 -t 1 -q -Pmax 130 -Mmax 800 -nvec 14 2>"$d/log1" |sort -nr >"$d/first"
test "$(wc -l <"$d/first")" = "$(tail -1 "$RED_OUT"|cut -d' ' -f2)"
count(){
  awk -v t="$2" '$1>=t' "$d/$1" |cut -d' ' -f2- >"$d/subset"
  src/g2rp -batch "$3" -t 1 -q <"$d/subset" 2>"$d/log$3"|sort -nr >"$d/$4"
  test "$(wc -l <"$d/$4")" = "$(wc -l <"$d/subset")"
}
count first 220 10000 second
count second 315 100000 third
: >"$d/closed"
while read -r n a b c f; do
    [ "$n" -ge 410 ] || break
    t=$d/${a}_${b}_${c}
    src/g2rp "$f" 100000 -t 1 >"$t.pts" 2>"$t.log"
    test "$(wc -l <"$t.pts")" = "$n"
    src/cubic "$f" "$t.pts" -t 1 >"$t.more" 2>>"$t.log"
    echo "$((n+2*$(wc -l <"$t.more"))) $n $a $b $c $f" >>"$d/closed"
done <"$d/third"
echo -n "$m" >"$d/result"
if [[ "$d" == runs/* ]]; then printf " %s" "$(cat "$d/incidence.log")" >>"$d/result"; fi
for part in first second third closed; do
    printf " %d %d" "$(wc -l <"$d/$part")" "$(awk 'BEGIN{n=0} $1>n{n=$1}END{print n}' "$d/$part")" >>"$d/result"
done
echo >>"$d/result"
cat "$d/result"
