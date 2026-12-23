#!/bin/bash
# The default tests and then the slow ones, in processes side by side, on a Linux machine that runs shelxl itself (on the Mac
# a run of shelxl is a virtual machine, and two at once is the limit: use pytest there).
#   scripts/dev/full_tests.sh PREFIX [pytest arguments]    writes PREFIX-default.log and PREFIX-slow.log ("exit N" at the end)
# TAKANAWA_PYTEST=python of the env (default env/bin/python; a worktree has none), JOBS=6.
# Needs pytest-xdist: env/bin/python -m pip install pytest-xdist
prefix=${1:?PREFIX}; shift
cd "$(dirname "$0")/../.." || exit 1
python=${TAKANAWA_PYTEST:-env/bin/python}
jobs=${JOBS:-6}
export PYTHONPATH=src PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 TAKANAWA_SHELXL_SLOTS="$jobs"
for part in default slow; do
  select=(); [ $part = slow ] && select=(-m slow)
  "$python" -m pytest -q -p no:cacheprovider -n "$jobs" --dist worksteal "${select[@]}" "$@" > "$prefix-$part.log" 2>&1
  echo "exit $?" >> "$prefix-$part.log"
done
