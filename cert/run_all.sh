#!/bin/bash
# Replays the four certificates in place and compares each output with cert/expected/ byte for byte,
# lines starting with TIME excluded.
#
#   ./run_all.sh           all four certificates (about 18 minutes on the reference machine;
#                          gateC_2d.py takes about 17 of them)
#   ./run_all.sh --quick   fh_symbol_check.py, gateB_3d.py and gateC_ext2d.py (under a minute)
#
# Environment: PYTHON = interpreter to use (default: python3); it needs python-flint (0.9.0 for the
# reference outputs, see ENVIRONMENT.md).
# Each replay writes into a new folder cert/runs/<UTC stamp>/; nothing is deleted or overwritten.
# Scripts run one at a time, single-threaded, as  $PYTHON -I -O  (isolated mode; -O strips assert
# statements, which the scripts do not use: every check is an explicit PASS/FAIL line).
# The byte-for-byte comparison is meant for the reference platform; on other platforms use
# ../verify.sh, which compares semantically (see README.md).
# Exit status: 0 if every script exits 0, prints no FAIL line and matches its reference output;
# 1 otherwise; 2 on a setup error.
set -u
HERE="$(cd "$(dirname "$0")" && pwd)"
PY="${PYTHON:-python3}"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
       NUMEXPR_NUM_THREADS=1 FLINT_NUM_THREADS=1
STAMP="$(date -u +%Y%m%dT%H%M%SZ)"
OUT="$HERE/runs/$STAMP"
if [ -e "$OUT" ]; then echo "setup error: output folder $OUT already exists" >&2; exit 2; fi
mkdir -p "$OUT" || { echo "setup error: cannot create $OUT" >&2; exit 2; }

SCRIPTS="fh_symbol_check gateB_3d gateC_2d gateC_ext2d"
case "${1:-}" in
  "") ;;
  --quick) SCRIPTS="fh_symbol_check gateB_3d gateC_ext2d" ;;
  *) echo "usage: $0 [--quick]" >&2; exit 2 ;;
esac

VERS="$("$PY" -I -c 'import sys, flint; print(sys.version.split()[0], "python-flint", flint.__version__)' 2>&1)" \
  || { echo "setup error: $PY cannot import flint: $VERS" >&2; exit 2; }
echo "run_all.sh $STAMP  python $VERS  output folder $OUT"
status=0
for s in $SCRIPTS; do
  t0=$(date +%s)
  "$PY" -I -O "$HERE/$s.py" > "$OUT/$s.out" 2>&1
  rc=$?
  t1=$(date +%s)
  if [ $rc -ne 0 ]; then
    echo "FAIL $s exit code $rc"
    status=1
  fi
  if diff <(grep -v '^TIME' "$HERE/expected/$s.out") <(grep -v '^TIME' "$OUT/$s.out") > "$OUT/$s.diff"; then
    echo "PASS $s exit $rc, output matches expected/$s.out (TIME lines excluded), $((t1 - t0)) s"
  else
    echo "FAIL $s output differs from expected/$s.out, see $OUT/$s.diff"
    status=1
  fi
  if grep -q '^FAIL' "$OUT/$s.out"; then
    echo "FAIL $s printed FAIL lines"
    status=1
  fi
done
if [ $status -eq 0 ]; then echo "OVERALL run_all: PASS"; else echo "OVERALL run_all: FAIL"; fi
exit $status
