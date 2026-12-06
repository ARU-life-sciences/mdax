#!/bin/bash
# check.sh NEWBINDIR [q|s|all] [case ...]: run the cases with the new binaries into $GOLDEN_WORK/new_<tier>
# and compare them with $GOLDEN_WORK/base_<tier> (made once with run.sh from the frozen reference).
# Exit status 1 if anything differs. Slow cases run one at a time for clean timings.
set -u
G=$(dirname "$(readlink -f "$0")"); new=$1; sel=${2:-q}; shift 2 2>/dev/null
W=${GOLDEN_WORK:?set GOLDEN_WORK to the dir holding base_q/base_s}
jobs=$([ "$sel" = s ] && echo 1 || echo "${JOBS:-8}")
"$G/run.sh" "$new" "$W/new_$sel" "$sel" "$jobs" "$@"
python3 "$G/compare.py" "$W/base_$sel" "$W/new_$sel" "$@" $([ "$sel" = s ] && echo --times)
