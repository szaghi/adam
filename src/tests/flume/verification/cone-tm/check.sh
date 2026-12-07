#!/usr/bin/env bash
# FLUME verification (issue #170, step 4.2): the conical flow over a FOSSIL cone against Taylor-Maccoll.
#
# cone-tm.ini, quarter domain (D5), uniform levels; the cone is a FOSSIL STL written by make_bodies.py at a sagitta,
# its generator split every 0.02 (the same surface; the wall loads get one sample per facet along it, #170 4.3).
# Legs:
#   fig257  Album fig. 257: semi-vertex angle 22.5 deg at Mach 1.96 (TM shock 40.655 deg, Cp 0.4000), every level of
#           --levels with every sagitta of --sagittas (the h x facets table: the pressure error stops falling with h at
#           the facet floor of each sagitta); the finest level with the smallest sagitta is checked.
#   fig259  the 12.5 deg nose of fig. 259 at Mach 1.84 (TM shock 35.082 deg, Cp 0.1568), every level, smallest sagitta.
# cone_tm_oracle.py (on the last checkpoint): shock angle from the row-by-row crossings of the mid pressure at 0.15..0.45
# from the tip, within 0.5 deg of TM; surface pressure on the near-wall cells of the middle 60 % of the generator, mean
# relative error within 2 % of TM; the field L1 pressure error and the table per run (table-<leg>.csv) are reported.
# The facet noise (#170 G4, fig257): std(p / p_TM) along the mid conical ray, and the facets' share of it (the same
# ray against the run of the same level with the smallest sagitta), reported per run; --noise-tol T checks the finest
# run's std against T (e.g. 0.002).
#
# Usage: ./check.sh [--legs "fig257 fig259"] [--levels "1 2 3"] [--sagittas "4e-3 1e-3 2.5e-4"] [--np N] [--keep]
#                   [--noise-tol T] [--out DIR]   (the tables and the run directories go to DIR, default this directory)
# FLUME_EXE overrides the executable; MPIRUN_ARGS adds mpirun arguments.
set -euo pipefail

CASE_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$(cd "$CASE_DIR/../../../../.." && pwd)"
EXE="${FLUME_EXE:-$REPO_ROOT/exe/adam_flume_cpu}"
VENV_PY="${PYTHON:-$REPO_ROOT/exe/.regression-venv/bin/python}"
LEGS="fig257 fig259"
LEVELS="1 2 3"
SAGITTAS="4e-3 1e-3 2.5e-4"
NP=4
KEEP=0
NOISE=()
OUT="$CASE_DIR"
while [[ $# -gt 0 ]]; do
   case "$1" in
      --legs)     LEGS="$2" ; shift 2 ;;
      --levels)   LEVELS="$2" ; shift 2 ;;
      --sagittas) SAGITTAS="$2" ; shift 2 ;;
      --np)       NP="$2" ; shift 2 ;;
      --keep)     KEEP=1 ; shift ;;
      --noise-tol) NOISE=(--noise-tol "$2") ; shift 2 ;;
      --out)      OUT="$2" ; shift 2 ;;
      *) echo "check.sh: unknown argument '$1' (accepted: --legs, --levels, --sagittas, --np, --keep, --noise-tol, --out)" >&2 ; exit 2 ;;
   esac
done
[[ -x "$EXE" ]] || { echo "check.sh: executable '$EXE' not found (build it or set FLUME_EXE)" >&2 ; exit 2 ; }
"$VENV_PY" -c 'import h5py, numpy' 2>/dev/null || { echo "check.sh: the oracle venv $VENV_PY lacks h5py/numpy" >&2 ; exit 2 ; }
mkdir -p "$OUT"
TAG="$(basename "$EXE")"
smallest=$(printf '%s\n' $SAGITTAS | sort -g | head -1)

run_one() { # run_one <leg> <mach> <cone deg> <level> <sagitta>: one run, its directory appended to RUNS
   local leg=$1 mach=$2 cone=$3 L=$4 s=$5 work t0
   work="$OUT/work-$TAG-$leg-L$L-s$s"
   rm -rf "$work" && mkdir -p "$work"
   sed -e "s/^max_level      = .*/max_level      = $L/" -e "s/^iu_ref_levels  = .*/iu_ref_levels  = $L/" \
       -e "/^\[bc_x_min\]/,/^\[/ s/^u    = .*/u    = $mach/" \
       -e "/^\[initial_conditions_region_1\]/,/^\[/ s/^u = .*/u = $mach/" "$CASE_DIR/cone-tm.ini" > "$work/cone-tm.ini"
   "$VENV_PY" "$REPO_ROOT/src/tests/flume/geometry/make_bodies.py" cone --x0 0.1 --y0 0 --z0 0 --semi-angle "$cone" \
      --length 2.0 --sagitta "$s" --max-segment 0.02 --binary --out "$work/cone.stl" > /dev/null
   echo ">> cone-tm $leg L$L sagitta $s: mpirun -np $NP $TAG"
   t0=$SECONDS
   (cd "$work" && mpirun -np "$NP" ${MPIRUN_ARGS:-} "$EXE" cone-tm.ini > log.txt 2>&1) || { echo "check.sh: run $work failed" >&2 ; exit 1 ; }
   echo "   $(( SECONDS - t0 )) s, steps $(tail -1 "$work"/cone-residuals.dat | awk '{print $1+0}')"
   RUNS+=("$work")
}

status=0
for leg in $LEGS; do
   RUNS=()
   case $leg in
      fig257)
         for s in $(printf '%s\n' $SAGITTAS | sort -gr); do for L in $LEVELS; do run_one fig257 1.96 22.5 "$L" "$s"; done; done
         REFS=() ; for L in $LEVELS; do REFS+=("$OUT/work-$TAG-fig257-L$L-s$smallest"); done
         "$VENV_PY" "$CASE_DIR/cone_tm_oracle.py" "${RUNS[@]}" --mach 1.96 --cone 22.5 --table "$OUT/table-fig257-$TAG.csv" \
            --facet-ref "${REFS[@]}" "${NOISE[@]}" || status=1 ;;
      fig259)
         for L in $LEVELS; do run_one fig259 1.84 12.5 "$L" "$smallest"; done
         "$VENV_PY" "$CASE_DIR/cone_tm_oracle.py" "${RUNS[@]}" --mach 1.84 --cone 12.5 --table "$OUT/table-fig259-$TAG.csv" || status=1 ;;
      *) echo "check.sh: unknown leg '$leg'" >&2 ; exit 2 ;;
   esac
   [[ $KEEP -eq 1 ]] || rm -rf "${RUNS[@]}"
done
if [[ $status -ne 0 ]]; then echo "cone-tm FAILED ($TAG)" ; exit 1 ; fi
echo "cone-tm PASSED ($TAG, legs $LEGS, levels $LEVELS, sagittas $SAGITTAS)"
