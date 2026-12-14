#!/usr/bin/env bash
set -euo pipefail
: "${TMPDIR:?Set TMPDIR to a writable scratch directory with 2 GiB free}"
export TMPDIR="$(realpath "$TMPDIR")"
test -d "$TMPDIR" && test -w "$TMPDIR" || exit 1
export PYTHONOPTIMIZE=0
root=$(cd "$(dirname "$0")/.." && pwd)
python3 -B "$root/audit/check_trial.py"
python3 -B "$root/audit/check_encoding.py"
# Record native assumptions in the same job as the floating-point replay.
probe=$(mktemp -d "$TMPDIR/fp158.XXXXXXXX")
g++ -dumpmachine
g++ -march=native -Q --help=target | grep -E '^  -march='
g++ -std=c++17 -O3 -march=native -ffp-contract=off -fno-fast-math \
    "$root/audit/check_environment.cpp" -o "$probe/probe"
"$probe/probe"
printf '#include "check_worker.hpp"\n' >"$probe/controls.cpp"
g++ -std=c++17 -O3 -march=native -ffp-contract=off -fno-fast-math \
    -DCHECK_FAILURE_MODES -I"$root/audit" "$probe/controls.cpp" -o "$probe/controls"
(
    ulimit -c 0
    "$probe/controls"
    if "$probe/controls" rounding 2>"$probe/rounding.log"; then exit 1; fi
    grep -q 'fegetround' "$probe/rounding.log"
    if "$probe/controls" norm below 2>"$probe/norm.log"; then exit 1; fi
    grep -q 'square>=' "$probe/norm.log"
    echo "Guard rejected downward rounding and a deficient norm"
)
# Restore the release inputs in scratch and check the numerical manifest.
stage=$(mktemp -d "$TMPDIR/restore158.XXXXXXXX")
cp -r "$root/computations/team/H32/gap158-v1/." "$stage/"
cd "$stage"
# The archived runner deletes its intermediates. Keep its manifest and all
# inputs intact. Instrument disposable copies and audit the saved inputs.
export TMPDIR="$probe"
export AUDIT="$root/audit"
python3 -B "$AUDIT/check_profiles.py"
python3 -B "$AUDIT/check_local_rule.py"
python3 -B "$AUDIT/instrument_replay.py" "$probe"
bash "$probe/replay.sh"
copies=("$TMPDIR"/gap158.*/team/H32)
test "${#copies[@]}" = 1
cd "${copies[0]}"
lean=("$TMPDIR"/lean.*/team/J3/lower/lean/hat35freq.dat)
test "${#lean[@]}" = 1
cmp "${lean[0]}" hat35freq.dat
python3 -B "$AUDIT/check_fourier.py" hat35freq.dat
python3 -B "$AUDIT/check_intermediate.py"
bash "$root/audit/recheck_marked.sh"
