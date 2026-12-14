#!/usr/bin/env bash
# FLUME verification V3: conservation across AMR coarse-fine faces with reflux (issue #35, section 11).
#
# Why: at a 2:1 coarse-fine face the coarse and fine sides compute different fluxes, so the grid leaks mass, momentum
# and energy unless the Berger-Colella reflux corrects it. The case is a triply periodic box (nothing crosses the
# boundary) with one refined octant: 6 coarse-fine faces, periodic ones included, carrying a uniform flow with a 1%
# seeded perturbation. Two legs:
#   1. reflux on : the five volume integrals must be constant within MAX_DRIFT (round-off);
#   2. reflux off: the negative control must drift by at least MIN_DRIFT, which proves the seams are exercised;
#   3. (issue #39) the case with ni = 7, an odd block cell count along a refined axis, must be refused at
#      initialization by the library check (it used to give NaN silently);
#   4. the case with ni = 4, even but below 2*ngc along a refined axis, must be refused too (the outer coarse ghost
#      layers would read the fine block's stale ghosts, silently);
#   5. (issue #172) the cell-by-cell reflux check ([numerics] reflux_check): the global sums of leg 1 cannot see an
#      error that moves a correction from one coarse cell to another (a step scaled on two cells of opposite sign, two
#      destinations swapped). The case with the check on, and amr-periodic-cells.ini (seven octants refined: the coarse
#      octant's corner cells take a correction from 3 faces, its edge cells from 2), must pass the check at every step
#      (the run stops on a mismatch) and report 0 unexpected cells; the second case's integrals must be conserved too.
#
# FLUME accumulates the seam fluxes of every Runge-Kutta stage weighted by its SSP coefficient, so the register holds
# the flux the committed step actually used; measured (P5): drift <= 6e-15 CPU, 2.2e-16 FNL, with reflux; 2.2e-5
# without, on np 1 and np 2.
#
# Usage: ./check.sh [--build] [--np N] [--legs v3-reflux,v3-odd,v3-thin,v3-cells|all]   (default: all four)
#   v3-reflux: legs 1 and 2 (one oracle judges both runs); v3-odd: leg 3; v3-thin: leg 4; v3-cells: leg 5.
#
# FLUME_EXE overrides the executable under test, e.g. FLUME_EXE=$REPO/exe/adam_flume_fnl ./check.sh
# The caller owns the matching environment (FNL: nvhpc mpirun on PATH and, on WSL, the UCX knobs of issue #12);
# --build always builds the CPU default, never the override.
set -euo pipefail

CASE_DIR="$(cd "$(dirname "$0")" && pwd)"
VERIF_DIR="$(cd "$CASE_DIR/.." && pwd)"
REPO_ROOT="$(cd "$CASE_DIR/../../../../.." && pwd)"
source "$VERIF_DIR/legs.sh"
legs_declare "v3-reflux v3-odd v3-thin v3-cells" "v3-reflux v3-odd v3-thin v3-cells"
EXE="${FLUME_EXE:-$REPO_ROOT/exe/adam_flume_cpu}"
MAX_DRIFT="1.0e-13"
MIN_DRIFT="1.0e-10"
NP=2
BUILD=0

while [[ $# -gt 0 ]]; do
   case "$1" in
      --build) BUILD=1 ; shift ;;
      --np)    NP="$2" ; shift 2 ;;
      --legs)  legs_select "$2" ; shift 2 ;;
      *)       echo "check.sh: unknown argument '$1' (accepted: --build, --np N, --legs L)" >&2 ; exit 2 ;;
   esac
done
legs_resolve check.sh

if [[ $BUILD -eq 1 ]]; then
   (cd "$REPO_ROOT" && fobis build --mode flume-cpu-gnu)
fi
if [[ ! -x "$EXE" ]]; then
   echo "check.sh: executable '$EXE' not found (build it or set FLUME_EXE)" >&2
   exit 2
fi

VENV_PY="$REPO_ROOT/exe/.regression-venv/bin/python"
if ! "$VENV_PY" -c 'import h5py, numpy' 2>/dev/null; then
   echo ">> creating the oracle venv at $REPO_ROOT/exe/.regression-venv"
   python3 -m venv "$REPO_ROOT/exe/.regression-venv"
   "$VENV_PY" -m pip install --quiet --upgrade pip
   "$VENV_PY" -m pip install --quiet h5py numpy
fi

TAG="$(basename "$EXE")-np$NP"
if has_leg v3-reflux; then
   for reflux in true false; do
      work="$CASE_DIR/work-$TAG-reflux-$reflux"
      rm -rf "$work"
      mkdir -p "$work"
      sed "s/^reflux                   = .true./reflux                   = .$reflux./" \
          "$CASE_DIR/amr-periodic.ini" > "$work/amr-periodic.ini"
      echo ">> amr-periodic, reflux .$reflux.: mpirun -np $NP $(basename "$EXE")"
      if ! (cd "$work" && mpirun -np "$NP" "$EXE" amr-periodic.ini > log.txt 2>&1); then
         echo "check.sh: amr-periodic (reflux .$reflux.) run failed, see $work/log.txt" >&2
         exit 1
      fi
      if ! grep -q "registered intra-realm AMR seam faces: +6" "$work/log.txt"; then
         echo "check.sh: the case must register 6 coarse-fine faces, see $work/log.txt" >&2
         exit 1
      fi
   done

   "$VENV_PY" "$CASE_DIR/conservation_oracle.py" \
      --conserved "$CASE_DIR/work-$TAG-reflux-true" --max-drift "$MAX_DRIFT" \
      --leaky "$CASE_DIR/work-$TAG-reflux-false" --min-drift "$MIN_DRIFT"
fi

# Refused input (issue #39): the same case with an odd block cell count along a refined axis (ni = 7) must stop at
# initialization; before the library check, a 2:1 child boundary in the middle of a parent cell gave NaN silently.
if has_leg v3-odd; then
   work="$CASE_DIR/work-$TAG-odd-cells"
   rm -rf "$work" ; mkdir -p "$work"
   sed 's/^ni     = 8/ni     = 7/' "$CASE_DIR/amr-periodic.ini" > "$work/amr-periodic.ini"
   echo ">> amr-periodic with ni = 7: must be refused"
   if (cd "$work" && mpirun -np "$NP" "$EXE" amr-periodic.ini > log.txt 2>&1); then
      echo "check.sh: the odd block cell count was not refused, see $work/log.txt" >&2
      exit 1
   fi
   if ! grep -aq '\[grid\].(ni)=+7 is odd: 2:1 refinement' "$work/log.txt"; then
      echo "check.sh: the odd-cell run failed without the expected message, see $work/log.txt" >&2
      exit 1
   fi
   echo "   refused as expected"
fi

# Refused input: an even block cell count below 2*ngc along a refined axis (ni = 4, ngc = 3) must stop at
# initialization; the outer coarse ghost layers would be restricted from the fine block's own, stale ghosts (wrong
# results that depend on the exchange order, measured 0.2 in density between 1 and 2 ranks on the step forest).
if has_leg v3-thin; then
   work="$CASE_DIR/work-$TAG-thin-blocks"
   rm -rf "$work" ; mkdir -p "$work"
   sed 's/^ni     = 8/ni     = 4/' "$CASE_DIR/amr-periodic.ini" > "$work/amr-periodic.ini"
   echo ">> amr-periodic with ni = 4 < 2*ngc: must be refused"
   if (cd "$work" && mpirun -np "$NP" "$EXE" amr-periodic.ini > log.txt 2>&1); then
      echo "check.sh: the thin block was not refused, see $work/log.txt" >&2
      exit 1
   fi
   if ! grep -aq '\[grid\].(ni)=+4 is less than 2\*ngc' "$work/log.txt"; then
      echo "check.sh: the thin-block run failed without the expected message, see $work/log.txt" >&2
      exit 1
   fi
   echo "   refused as expected"
fi
# The cell-by-cell reflux check (issue #172): the octant case with the check on, then the seven-octant case.
if has_leg v3-cells; then
   for c in amr-periodic amr-periodic-cells; do
      work="$CASE_DIR/work-$TAG-cells-$c"
      rm -rf "$work" ; mkdir -p "$work"
      if [[ $c == amr-periodic ]]; then
         sed 's/^reflux                   = .true./reflux                   = .true.\nreflux_check             = .true./' \
             "$CASE_DIR/amr-periodic.ini" > "$work/$c.ini"
      else
         cp "$CASE_DIR/$c.ini" "$work/$c.ini"
      fi
      echo ">> $c with reflux_check: mpirun -np $NP $(basename "$EXE")"
      if ! (cd "$work" && mpirun -np "$NP" "$EXE" "$c.ini" > log.txt 2>&1); then
         echo "check.sh: $c with reflux_check failed (a mismatch stops the run), see $work/log.txt" >&2
         grep -a 'reflux cell check FAILED\|owed by register face' "$work/log.txt" | head -8 >&2
         exit 1
      fi
      nsteps=$(grep -ac 'reflux cell check: step' "$work/log.txt")
      last=$(grep -a 'reflux cell check: step' "$work/log.txt" | tail -1)
      echo "   $nsteps checked steps; last: ${last#*reflux cell check: }"
      if [[ $nsteps -ne 20 ]] || ! grep -q 'registered intra-realm AMR seam faces: +6' "$work/log.txt" || \
         [[ "$last" != *", 0 unexpected cells" ]]; then
         echo "check.sh: $c: expected 20 checked steps, 6 seam faces and 0 unexpected cells, see $work/log.txt" >&2
         exit 1
      fi
      if [[ $c == amr-periodic-cells && "$last" != *"(72 with 2 faces, 8 with 3)"* ]]; then
         echo "check.sh: amr-periodic-cells must correct 72 edge cells from 2 faces and 8 corner cells from 3" >&2
         exit 1
      fi
   done
   "$VENV_PY" "$CASE_DIR/conservation_oracle.py" --conserved "$CASE_DIR/work-$TAG-cells-amr-periodic-cells" \
      --max-drift "$MAX_DRIFT"
fi
echo "V3 PASSED ($TAG, legs: $LEGS)"
