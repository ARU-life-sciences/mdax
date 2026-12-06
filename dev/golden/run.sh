#!/bin/bash
# run.sh BINDIR OUT [q|s|all] [jobs] [case ...]
# Runs the cases in cases.txt with the mdax and irx binaries in BINDIR, each case in its own empty
# directory OUT/<case>/, capturing stdout, stderr, exit and every file written, plus OUT/<case>.time
# (seconds, peak RSS KB, user s, sys s).
#   cases.txt lines:  tier|name|TOOL args    (TOOL = mdax or irx; $C = the corpus dir)
#   tier: q = quick (every check), s = slow (checkpoints; run with jobs=1 for clean timings)
# Binaries are linked as OUT/.bin/{mdax,irx}, so argv[0] (usage lines, errors) matches between builds.
set -u
BINDIR=$(readlink -f "$1"); OUT=$2; SEL=${3:-q}; J=${4:-8}; shift 4 2>/dev/null; ONLY="$*"
G=$(dirname "$(readlink -f "$0")")
export C; C=$(readlink -f "${CORPUS:?set CORPUS to the dir made by make_corpus.sh}")
mkdir -p "$OUT/.bin"; OUT=$(readlink -f "$OUT")
for t in mdax irx; do ln -sf "$BINDIR/$t" "$OUT/.bin/$t"; done
export OUT
run_case() {   # name tool args...
  local n=$1 t=$2; shift 2
  rm -rf "${OUT:?}/$n"; mkdir -p "$OUT/$n"; cd "$OUT/$n" || exit 1
  eval "/usr/bin/time -f '%e %M %U %S' -o '$OUT/$n.time' \"$OUT/.bin/$t\" $*" > stdout 2> stderr
  echo $? > exit
}
export -f run_case
grep -v '^#' "$G/cases.txt" | grep -v '^[[:space:]]*$' | while IFS='|' read -r sel name args; do
  if [ -n "$ONLY" ]; then [[ " $ONLY " == *" $name "* ]] || continue
  elif [ "$SEL" != all ] && [ "$sel" != "$SEL" ]; then continue; fi
  printf '%s\0%s\0' "$name" "$args"
done | xargs -0 -n 2 -P "$J" bash -c 'run_case "$0" $1'
