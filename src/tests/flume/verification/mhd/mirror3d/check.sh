#!/usr/bin/env bash
# FLUME MHD verification (issue #166, G3): the inversion symmetry of a 3-D MHD state, bit for bit.
#
# Why: the rotor (MV-13) is two-dimensional, w = bz = 0, where the three-term sums of the MHD library (mhd_sum3) carry two
# terms; a sum that rounds a face and its mirror image differently shows only with three non-zero terms of either sign. The
# state of make_mirror3d.py has every component of u and B non-zero and is symmetric under the inversion about the centre;
# after IT_MAX steps of each scheme the symmetry defect must be 0, on the CPU and, since #166 G1 (the NVF varsets build
# without FMA contraction), on the A30; an executable built with the fma overlay needs --tol T, the bound it is held to.
#
# Usage: ./check.sh [--np N] [--specs "SPEC ..."] [--controls "C ..."] [--it-max N] [--tol T] [--legs LIST]
#   SPEC    solver:recon:correction:sensor of mhd/numerics.sh (default: HLLD, HLL and LLF, each characteristic and primitive)
#   C       none, glm or eglm (default: glm eglm)
#   LIST    m3d or all
# FLUME_EXE overrides the executable under test; the caller owns the matching environment.
set -euo pipefail

CASE_DIR="$(cd "$(dirname "$0")" && pwd)"
VERIF_DIR="$(cd "$CASE_DIR/../.." && pwd)"
REPO_ROOT="$(cd "$CASE_DIR/../../../../../.." && pwd)"
EXE="${FLUME_EXE:-$REPO_ROOT/exe/adam_flume_cpu}"
NP=2 ; IT_MAX=10 ; TOL=0.0
SPECS="hlld:characteristic:6th:weno hlld:primitive:6th:weno hll:characteristic:6th:weno hll:primitive:6th:weno llf:characteristic:6th:weno"
CONTROLS="glm eglm"
source "$CASE_DIR/../numerics.sh"
source "$VERIF_DIR/legs.sh"
legs_declare "m3d"
while [[ $# -gt 0 ]]; do
   case "$1" in
      --np)       NP="$2" ; shift 2 ;;
      --specs)    SPECS="$2" ; shift 2 ;;
      --controls) CONTROLS="$2" ; shift 2 ;;
      --it-max)   IT_MAX="$2" ; shift 2 ;;
      --tol)      TOL="$2" ; shift 2 ;;
      --legs)     legs_select "$2" ; shift 2 ;;
      *) echo "check.sh: unknown argument '$1' (accepted: --np N, --specs LIST, --controls LIST, --it-max N, --tol T, --legs LIST)" >&2 ; exit 2 ;;
   esac
done
legs_resolve check.sh
[[ -x "$EXE" ]] || { echo "check.sh: executable '$EXE' not found (build it or set FLUME_EXE)" >&2 ; exit 2 ; }
VENV_PY="$REPO_ROOT/exe/.regression-venv/bin/python"
STATUS=0
for control in $CONTROLS; do
   for spec in $SPECS; do
      has_leg m3d || continue
      NUMERICS="$spec" ; numerics_check
      w="$CASE_DIR/work-$(basename "$EXE")-np$NP-$control$(numerics_tag)"
      rm -rf "$w" ; mkdir -p "$w"
      "$VENV_PY" "$CASE_DIR/make_mirror3d.py" "$VERIF_DIR/vortex/vortex-n064.ini" "$w/input.ini" --control "$control" --it-max "$IT_MAX"
      numerics_apply "$w/input.ini"
      if ! (cd "$w" && mpirun -np "$NP" "$EXE" input.ini > log.txt 2>&1); then
         echo "m3d $control $spec: RUN FAILED, see $w/log.txt" >&2 ; tail -5 "$w/log.txt" >&2 ; STATUS=1 ; continue
      fi
      echo ">> m3d $control $spec ($(basename "$EXE"), np $NP, $IT_MAX steps)"
      "$VENV_PY" "$CASE_DIR/mirror3d_oracle.py" "$w" --tol "$TOL" || STATUS=1
      find "$w" -name '*.h5' -delete
   done
done
if [[ $STATUS -eq 0 ]]; then echo "MIRROR3D PASSED (legs: $LEGS)" ; else echo "MIRROR3D FAILED (legs: $LEGS)" ; exit 1 ; fi
