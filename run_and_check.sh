#!/bin/sh
# Runs all programs and checks the result lines. Exit code 1 if anything is wrong. Needs Python 3 only.
cd "$(dirname "$0")/programs" || exit 1
PY=${PYTHON:-python3}
OUT=$(for a in check_weights_and_ranges.py check_static.py check_equal_rotation.py field_equations_neutral.py; do echo "--- $a"; $PY $a; done)
echo "$OUT"
[ "$(echo "$OUT" | grep -c '^RESULT')" -eq 4 ] && [ "$(echo "$OUT" | grep -c '^RESULT ALL CHECKS PASSED$')" -eq 4 ] && { echo "ALL PASSED"; exit 0; }
echo "SOMETHING IS WRONG"; exit 1
