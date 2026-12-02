#!/usr/bin/env bash
# PRISM: the rotating magnetic field of four rectangular coils in a PEC cavity (issue #142, Part D), the paper's case.
#
# Why: the rotating-field figures of the ADAM paper were digitized from animation frames of a run with no input in the
# repository. This is that run rebuilt from the manuscript (input.ini says what is reconstructed): the field at the
# centre against the Biot-Savart field of the four coils, and the divergence of B, which the discrete identity
# div(curl) = 0 of the centred scheme holds at round-off.
#
# Usage: ./run.sh <out> [--np N] [--keep]
#   PRISM_EXE overrides the executable (default <repo>/exe/adam_prism_fnl); MPIRUN the launcher (default mpirun).
#   --keep keeps the checkpoints (the mid-plane slices of the four phases, the histories and results.json always stay).
# 14,000 steps of 256 x 256 x 320 cells: GPUs (4 A30).
set -euo pipefail
CASE_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$(cd "$CASE_DIR/../../../../.." && pwd)"
EXE="${PRISM_EXE:-$REPO_ROOT/exe/adam_prism_fnl}"
PY="${PYTHON:-$REPO_ROOT/exe/.regression-venv/bin/python}"
MPIRUN="${MPIRUN:-mpirun}"
OUT="${1:?usage: run.sh <out> [--np N] [--keep]}"; shift
NP=4 ; KEEP=0
while [[ $# -gt 0 ]]; do
   case "$1" in
      --np)   NP="$2" ; shift 2 ;;
      --keep) KEEP=1 ; shift ;;
      *) echo "run.sh: unknown argument '$1'" >&2 ; exit 2 ;;
   esac
done
[[ -x "$EXE" ]] || { echo "run.sh: executable '$EXE' not found (set PRISM_EXE)" >&2 ; exit 2 ; }
mkdir -p "$OUT" ; cp "$CASE_DIR/input.ini" "$OUT/"
t0=$(date +%s)
if ! (cd "$OUT" && $MPIRUN -np "$NP" "$EXE" input.ini > log.txt 2>&1); then
   echo "run.sh: the run failed, see $OUT/log.txt" >&2 ; tail -20 "$OUT/log.txt" >&2 ; exit 3
fi
echo "run: $(( $(date +%s) - t0 )) s, np $NP"
rc=0
"$PY" "$CASE_DIR/rmf_cavity.py" "$OUT" || rc=$?
if [[ $KEEP -eq 0 ]]; then find "$OUT" -name '*.h5' -delete ; find "$OUT" -name '*.xdmf' -delete ; fi
exit $rc
