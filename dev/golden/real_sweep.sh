#!/bin/bash
# real_sweep.sh REFDIR NEWDIR OUTDIR NAME TOOL INPUT [args...]
# Full-size check and benchmark of two builds (dirs holding mdax and irx) on one real input, in one LSF job:
#  1. equality: one run of each; mdax's corrected reads and report rows are compared as order-independent
#     digests (digest.py), irx's output byte for byte; stderr after dropping the per-worker lines.
#  2. timing: ref, new, new, ref with output to /dev/null (wall s, peak RSS KB) -> OUTDIR/NAME.times.tsv
# Prints OUTDIR/NAME.result.txt ("IDENTICAL" or the differences). Submit with bq, e.g.
#   bq -n 16 -m 16G -t 6h -J sweep_92 -- $PWD/real_sweep.sh REF NEW OUT nrCaeEleg92 mdax reads.fa.gz --mode balanced
set -uo pipefail
REF=$1 NEW=$2 OUT=$3 NAME=$4 TOOL=$5 IN=$6; shift 6; ARGS=("$@")
G=$(dirname "$(readlink -f "$0")"); T=${LSB_DJOB_NUMPROC:-16}
mkdir -p "$OUT"; w=$(mktemp -d -p "$OUT" "$NAME.XXXX"); trap 'rm -rf "$w"' EXIT
res=$OUT/$NAME.result.txt; : > "$res"
norm() { grep -v -E '^\[PASS[12]( WORKER DONE)?\] (jobs|reads)=' | sed -E 's#Threads used/available: ([0-9]+)/[0-9]+#Threads used/available: \1/N#'; }
for b in ref new; do
  bin=$([ $b = ref ] && echo "$REF" || echo "$NEW")/$TOOL
  if [ "$TOOL" = mdax ]; then
    "$bin" "$IN" "${ARGS[@]}" -t "$T" -o /dev/stdout -r "$w/$b.tsv" 2> "$w/$b.err" | python3 "$G/digest.py" fasta > "$w/$b.fa.dig"
    echo $? > "$w/$b.exit"
    if [ -f "$w/$b.tsv" ]; then python3 "$G/digest.py" lines < "$w/$b.tsv" > "$w/$b.tsv.dig"; rm -f "$w/$b.tsv"
    else echo "no report written" > "$w/$b.tsv.dig"; fi
  else
    "$bin" --threads "$T" "${ARGS[@]}" "$IN" > "$w/$b.out" 2> "$w/$b.err"; echo $? > "$w/$b.exit"
  fi
  norm < "$w/$b.err" > "$w/$b.errn"
done
ok=1
for f in exit errn $([ "$TOOL" = mdax ] && echo "fa.dig tsv.dig" || echo out); do
  if cmp -s "$w/ref.$f" "$w/new.$f"; then echo "same  $f  $(head -c 60 "$w/ref.$f" | tr '\n\t' '  ')" >> "$res"
  else ok=0; echo "DIFF  $f" >> "$res"; diff "$w/ref.$f" "$w/new.$f" | head -20 >> "$res"; fi
done
[ $ok = 1 ] && echo IDENTICAL >> "$res" || echo DIFFERENT >> "$res"
# timing, alternating order on the same node
k=0; tt=$OUT/$NAME.times.tsv; echo -e "build\trun\twall_s\tmaxrss_kb\thost" > "$tt"
for b in ref new new ref; do
  bin=$([ $b = ref ] && echo "$REF" || echo "$NEW")/$TOOL
  if [ "$TOOL" = mdax ]; then
    /usr/bin/time -f '%e %M' -o "$w/t" "$bin" "$IN" "${ARGS[@]}" -t "$T" -o /dev/null -r /dev/null 2>/dev/null
  else
    /usr/bin/time -f '%e %M' -o "$w/t" "$bin" --threads "$T" "${ARGS[@]}" "$IN" > /dev/null 2>/dev/null
  fi
  read -r e m < "$w/t"; echo -e "$b\t$((++k))\t$e\t$m\t$(hostname)" >> "$tt"
done
cat "$res" "$tt"
