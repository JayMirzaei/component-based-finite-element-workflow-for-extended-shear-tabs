#!/usr/bin/env bash
# Generate, solve and post-process one model.
#
#   src/run.sh <generator> <run name> [generator arguments ...]
#   e.g. src/run.sh gen_springbolt c1_test --like c1_wm
#        src/run.sh gen_springbolt my_rig  --conn data/connections/p_w360x57_w460x68_3r_t9p5.json \
#               --set uC=-32.0 --set uT=-96.0 --set weld_spring=1
#   generator "-" solves the existing deck models/<run>/<run>.inp unchanged.
#
# Environment:
#   PYTHON   Python interpreter (default: .venv/bin/python if present, else python3)
#   CCX      CalculiX executable (default: ccx); a PARDISO build is much faster than the default SPOOLES
#   OMP_NUM_THREADS, CCX_NPROC_EQUATION_SOLVER   solver threads (default 4)
#   NOSOLVE=1   generate the deck only
set -uo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
GEN="$1"; NAME="$2"; shift 2
PY=${PYTHON:-$([ -x "$ROOT/.venv/bin/python" ] && echo "$ROOT/.venv/bin/python" || echo python3)}
DIR="$ROOT/models/$NAME"; mkdir -p "$DIR"
if [ "$GEN" != "-" ]; then
  "$PY" "$ROOT/src/$GEN.py" "$DIR/$NAME.inp" "$@" | tee "$DIR/gen.txt" || exit 1
fi
[ "${NOSOLVE:-0}" = 1 ] && exit 0
cd "$DIR" || exit 1
CCX=${CCX:-ccx}
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
export CCX_NPROC_EQUATION_SOLVER=${CCX_NPROC_EQUATION_SOLVER:-$OMP_NUM_THREADS}
"$CCX" -i "$NAME" > "$NAME.log" 2>&1; rc=$?
[ $rc -ne 0 ] && echo "ccx exit code $rc" | tee -a "$NAME.log"
echo "increments: $(grep -c '^ increment' "$NAME.log")  errors: $(grep -c 'ERROR' "$NAME.log")" | tee -a gen.txt
if [ -s "$NAME.frd" ]; then
  "$PY" "$ROOT/src/post_sheartab.py" "$DIR/$NAME" > post.txt 2>&1 && grep -E "^R_FE|girder web deflection" post.txt
fi
