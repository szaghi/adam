#!/usr/bin/env bash
# PRISM: the coils at the stage time keep the scheme's order (issue #134, step 2.6, D10).
#
# Why: #134 1.2 (L2) stamps the coil currents at each stage's time; a current taken at the step's start would make every
# scheme first order in time. This runs the coil-driven rmf case of input.ini with runge-kutta-2 and -3 (the stepper's
# two-register path) and runge-kutta-ssp-54 (the Butcher path), each at dt, dt/2, dt/4 and at the reference dt/16 (CFL
# 0.1 .. 0.00625 for the two-register schemes, 0.4 .. 0.025 for SSP(5,4): see coils_order.py), then coils_order.py measures the time error of each run against its reference (same grid, same
# space operator: the difference is the time error alone) and the observed order of each halving. Pass: the order of
# the finest halving within 0.15 of 2, 3 and 4.
#
# Usage: ./run.sh <out> [--np N] [--keep]
#   PRISM_EXE overrides the executable (default <repo>/exe/adam_prism_cpu); MPIRUN the launcher (default mpirun).
#   --keep keeps the checkpoints (results.json and the logs are always kept).
# 12 runs, about 25,000 steps of 32^3 cells in all (about 25 min on 4 cores).
set -euo pipefail

CASE_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$(cd "$CASE_DIR/../../../../.." && pwd)"
EXE="${PRISM_EXE:-$REPO_ROOT/exe/adam_prism_cpu}"
PY="${PYTHON:-$REPO_ROOT/exe/.regression-venv/bin/python}"
MPIRUN="${MPIRUN:-mpirun}"
OUT="${1:?usage: run.sh <out> [--np N] [--keep]}"; shift
NP=2 ; KEEP=0
while [[ $# -gt 0 ]]; do
   case "$1" in
      --np)   NP="$2" ; shift 2 ;;
      --keep) KEEP=1 ; shift ;;
      *) echo "run.sh: unknown argument '$1'" >&2 ; exit 2 ;;
   esac
done
[[ -x "$EXE" ]] || { echo "run.sh: executable '$EXE' not found (set PRISM_EXE)" >&2 ; exit 2 ; }
mkdir -p "$OUT"
OUT="$(cd "$OUT" && pwd)"

declare -A SCHEME=([rk2]=runge-kutta-2 [rk3]=runge-kutta-3 [ssp54]=runge-kutta-ssp-54)
declare -A LADDER=([rk2]="0.1 0.05 0.025 0.00625" [rk3]="0.1 0.05 0.025 0.00625" [ssp54]="0.4 0.2 0.1 0.025")
for name in rk2 rk3 ssp54; do
   for cfl in ${LADDER[$name]}; do
      dir="$OUT/$name-$cfl"
      rm -rf "$dir" && mkdir -p "$dir"
      sed -e "s/^scheme = runge-kutta-ssp-54/scheme = ${SCHEME[$name]}/" -e "s/^CFL      = 0.1/CFL      = $cfl/" \
         "$CASE_DIR/input.ini" > "$dir/input.ini"
      grep -q "^scheme = ${SCHEME[$name]}\$" "$dir/input.ini" && grep -q "^CFL      = $cfl\$" "$dir/input.ini" \
         || { echo "run.sh: the input of $name-$cfl was not rewritten" >&2 ; exit 2 ; }
      t0=$(date +%s)
      if ! (cd "$dir" && $MPIRUN -np "$NP" "$EXE" input.ini > log.txt 2>&1); then
         echo "run.sh: $name-$cfl failed (see $dir/log.txt)" >&2 ; tail -20 "$dir/log.txt" >&2 ; exit 3
      fi
      echo "run $name-$cfl: $(( $(date +%s) - t0 )) s"
   done
done
rc=0
"$PY" "$CASE_DIR/coils_order.py" "$OUT" || rc=$?
if [[ $KEEP -eq 0 ]]; then find "$OUT" -name '*.h5' -delete ; find "$OUT" -name '*.xdmf' -delete ; fi
exit $rc
