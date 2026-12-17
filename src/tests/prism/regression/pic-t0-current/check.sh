#!/usr/bin/env bash
# pic-t0-current: the t0 conserving current does not depend on the time step, a particle on a TSC face included.
#
# THE CLAIM UNDER TEST: the t0 current is the instantaneous one, the dt -> 0 limit of the Esirkepov chord q -+ dt/2 v
# (initialize_pic_conserving_current_time_zero, the kernels' `linear` mode: the first order of the decomposition, with
# the exact derivative of the shape). One electron at a cell face (x = 0, a point where the TSC's second derivative
# jumps) moving along x at 0.2 c in a uniform B_z, TSC + esirkepov_Q10, 24^3 cells, PEC walls. The finite chord put an
# O(dt) error in J0 there, and through the t0 magnetic solve in B0 (1.0e-3, 5.2e-4, 2.6e-4 of max|J| at CFL 0.5, 0.25,
# 0.125, 0.0625: the gyration converged at first order in dt); the limit is the same at every dt.
#
# ACCEPTANCE (np 1, CPU or FNL): the run completes at CFL 0.5 and 0.25, and the step-0 J of the two runs agree to 1e-12
# of its max (t0_elliptic.py same; measured 0 on the CPU; the finite chord gave 5.2e-4). B is compared too, but its output
# holds the external 0.43 T, so that leg only guards a gross change; the self field follows J through the t0 solve.
#
# Usage: ./check.sh [cpu|fnl] (default cpu)
# PRISM_EXE overrides exe/adam_prism_<backend>, PRISM_PY the python with h5py (default the regression venv
# exe/.regression-venv, which run.sh creates). mpirun must be on PATH (PIC_CHECK_LAUNCH overrides "mpirun -np").
set -euo pipefail

CASE_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$(cd "$CASE_DIR/../../../../.." && pwd)"
BACKEND="${1:-cpu}"
EXE="${PRISM_EXE:-$REPO_ROOT/exe/adam_prism_$BACKEND}"
PY="${PRISM_PY:-$REPO_ROOT/exe/.regression-venv/bin/python}"
LAUNCH="${PIC_CHECK_LAUNCH:-mpirun -np}"
CHECK="$CASE_DIR/../t0_elliptic.py"
BASE=pic_t0_current

[[ -x "$EXE" ]] || { echo "ERROR: $EXE not found" >&2; exit 2; }
[[ -x "$PY" ]] || { echo "ERROR: $PY not found (run run.sh once, or set PRISM_PY)" >&2; exit 2; }

fail=0
for cfl in 0.5 0.25; do
   wd="$CASE_DIR/work-check-$BACKEND-cfl$cfl"
   rm -rf "$wd" && mkdir -p "$wd"
   sed "s/^CFL *=.*/CFL      = $cfl/" "$CASE_DIR/input.ini" > "$wd/input.ini"
   if ! ( cd "$wd" && timeout 600 $LAUNCH 1 "$EXE" > run.log 2>&1 ); then
      echo "FAIL [pic-t0-current/$BACKEND/cfl$cfl] the run exited non-zero, see $wd/run.log"; fail=1
   fi
done
if [[ $fail -eq 0 ]]; then
   # J and B apart: same scales the difference by the largest value of its fields
   for f in "Jx Jy Jz" "Bx By Bz"; do
      "$PY" "$CHECK" same "$CASE_DIR/work-check-$BACKEND-cfl0.5" "$CASE_DIR/work-check-$BACKEND-cfl0.25" "$BASE" $f \
         || { echo "FAIL [pic-t0-current/$BACKEND] the t0 $f depend on the time step"; fail=1; }
   done
fi
[[ $fail -eq 0 ]] && echo "PASS [pic-t0-current/$BACKEND] t0 current and field independent of dt (particle on a TSC face)" \
                  || echo "FAIL [pic-t0-current/$BACKEND]"
exit $fail
