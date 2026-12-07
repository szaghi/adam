#!/usr/bin/env bash
# FLUME verification (issue #170, step 4.1): the steady oblique shock on a FOSSIL wedge against the exact relations.
#
# Album fig. 228's conditions: Mach 1.96, 10 deg deflection (weak shock 40.145 deg, p2/p1 1.6963). The wedge is a FOSSIL
# curve written by src/tests/flume/geometry/make_bodies.py (apex (0.1, 0), half-angle 10 deg, chord 2: the base lies
# beyond the outflow; the wall y = 0 is the symmetry plane, decision D5). wedge-oblique.ini runs on uniform levels
# (iu_ref_levels = max_level = L, dx = 1 / (32 2^L)), to t = 1.5 from an impulsive start; wedge_oblique_oracle.py
# measures on the last checkpoint, at radii 0.15..0.45 from the apex:
#   - the shock angle (the least-squares line through the row-by-row crossings of the mid pressure);
#   - p2/p1, the mean pressure of the uniform region between the face and the shock, 5 deg away from both;
# and checks at the finest level |beta - 40.145| <= 0.3 deg and |p2/p1 - 1.6963| <= 1 %, both errors falling level by
# level, positivity and finiteness of the fluid. The observed orders are reported.
#
# Usage: ./check.sh [--levels "2 3 4"] [--np N] [--keep]
# FLUME_EXE overrides the executable (FNL: FLUME_EXE=$REPO/exe/adam_flume_fnl, with the caller's nvhpc environment).
set -euo pipefail

CASE_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$(cd "$CASE_DIR/../../../../.." && pwd)"
EXE="${FLUME_EXE:-$REPO_ROOT/exe/adam_flume_cpu}"
VENV_PY="${PYTHON:-$REPO_ROOT/exe/.regression-venv/bin/python}"
LEVELS="2 3 4"
NP=4
KEEP=0
while [[ $# -gt 0 ]]; do
   case "$1" in
      --levels) LEVELS="$2" ; shift 2 ;;
      --np)     NP="$2" ; shift 2 ;;
      --keep)   KEEP=1 ; shift ;;
      *)        echo "check.sh: unknown argument '$1' (accepted: --levels LIST, --np N, --keep)" >&2 ; exit 2 ;;
   esac
done
[[ -x "$EXE" ]] || { echo "check.sh: executable '$EXE' not found (build it or set FLUME_EXE)" >&2 ; exit 2 ; }
"$VENV_PY" -c 'import h5py, numpy' 2>/dev/null || { echo "check.sh: the oracle venv $VENV_PY lacks h5py/numpy" >&2 ; exit 2 ; }

TAG="$(basename "$EXE")"
runs=()
for L in $LEVELS; do
   work="$CASE_DIR/work-$TAG-L$L"
   rm -rf "$work" && mkdir -p "$work"
   sed -e "s/^max_level      = .*/max_level      = $L/" -e "s/^iu_ref_levels  = .*/iu_ref_levels  = $L/" \
       "$CASE_DIR/wedge-oblique.ini" > "$work/wedge-oblique.ini"
   "$VENV_PY" "$REPO_ROOT/src/tests/flume/geometry/make_bodies.py" wedge --x0 0.1 --y0 0.0 --half-angle 10 --chord 2.0 \
      --out "$work/wedge.loop" > /dev/null
   echo ">> wedge-oblique L$L: mpirun -np $NP $TAG"
   t0=$SECONDS
   (cd "$work" && mpirun -np "$NP" "$EXE" wedge-oblique.ini > log.txt 2>&1) || { echo "check.sh: run L$L failed, see $work/log.txt" >&2 ; exit 1 ; }
   echo "   $(( SECONDS - t0 )) s, steps $(tail -1 "$work"/wedge-residuals.dat | awk '{print $1+0}')"
   runs+=("$work")
done
status=0
"$VENV_PY" "$CASE_DIR/wedge_oblique_oracle.py" "${runs[@]}" --decrease || status=1
[[ $KEEP -eq 1 ]] || rm -rf "${runs[@]}"
if [[ $status -ne 0 ]]; then echo "wedge-oblique FAILED ($TAG)" ; exit 1 ; fi
echo "wedge-oblique PASSED ($TAG, levels $LEVELS)"
