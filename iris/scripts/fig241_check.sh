#!/usr/bin/env bash
# Album fig. 241 (issue #170, step 5.2): the diffraction of a plane shock by a finite FOSSIL wedge.
#
# make_fig241.py writes the case per incident Mach number (decision D6: Ms = 1.3, 1.5, 2.0 in air; wedge of total angle
# 54.4 deg, chord 1, a FOSSIL curve; runtime AMR on the density and the FOSSIL marker up to --level); fig241_oracle.py
# checks every checkpoint for mirror symmetry about the axis (1e-10, or --mirror-tol) and positivity, the Mach
# reflection on the face that the detachment criterion predicts, and the base vortex pair at the end; shadowgraph.py
# renders every checkpoint (frames for the docs' animation) into --frames-dir when given.
#
# Usage: iris/scripts/fig241_check.sh [--mach "1.3 1.5 2.0"] [--level 6] [--np N] [--keep] [--out DIR] [--frames-dir DIR]
#                   [--mirror-tol T]
# FLUME_EXE overrides the executable (FNL: FLUME_EXE=$REPO/exe/adam_flume_fnl, a build without FMA for --mirror-tol 0);
# MPIRUN_ARGS adds mpirun arguments.
set -euo pipefail

CASE_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$(cd "$CASE_DIR/../.." && pwd)"
EXE="${FLUME_EXE:-$REPO_ROOT/exe/adam_flume_cpu}"
VENV_PY="${PYTHON:-$REPO_ROOT/exe/.regression-venv/bin/python}"
MACHS="1.3 1.5 2.0"
LEVEL=6
NP=4
KEEP=0
OUT="$PWD"
FRAMES=""
MTOL="1e-10"
while [[ $# -gt 0 ]]; do
   case "$1" in
      --mach)       MACHS="$2" ; shift 2 ;;
      --level)      LEVEL="$2" ; shift 2 ;;
      --np)         NP="$2" ; shift 2 ;;
      --keep)       KEEP=1 ; shift ;;
      --out)        OUT="$2" ; shift 2 ;;
      --frames-dir) FRAMES="$2" ; shift 2 ;;
      --mirror-tol) MTOL="$2" ; shift 2 ;;
      *) echo "fig241_check.sh: unknown argument '$1'" >&2 ; exit 2 ;;
   esac
done
[[ -x "$EXE" ]] || { echo "fig241_check.sh: executable '$EXE' not found (build it or set FLUME_EXE)" >&2 ; exit 2 ; }
"$VENV_PY" -c 'import h5py, numpy' 2>/dev/null || { echo "fig241_check.sh: the oracle venv $VENV_PY lacks h5py/numpy" >&2 ; exit 2 ; }
TAG="$(basename "$EXE")"
status=0
for ms in $MACHS; do
   work="$OUT/work-$TAG-ms$ms-L$LEVEL"
   rm -rf "$work"
   "$VENV_PY" "$CASE_DIR/make_fig241.py" "$work" --mach "$ms" --level "$LEVEL"
   echo ">> fig241 Ms $ms level $LEVEL: mpirun -np $NP $TAG"
   t0=$SECONDS
   (cd "$work" && mpirun -np "$NP" ${MPIRUN_ARGS:-} "$EXE" fig241.ini > log.txt 2>&1) || { echo "fig241_check.sh: run $work failed" >&2 ; exit 1 ; }
   echo "   $(( SECONDS - t0 )) s, steps $(tail -1 "$work"/fig241-residuals.dat | awk '{print $1+0}')"
   "$VENV_PY" "$CASE_DIR/fig241_oracle.py" "$work" --mach "$ms" --mirror-tol "$MTOL" || status=1
   if [[ -n $FRAMES ]] && ! "$VENV_PY" -c 'import matplotlib' 2>/dev/null; then
      echo "   frames skipped: no matplotlib in $VENV_PY (render them from the kept run: shadowgraph.py RUN --all)"
   elif [[ -n $FRAMES ]]; then
      mkdir -p "$FRAMES/ms$ms"
      "$VENV_PY" "$CASE_DIR/shadowgraph.py" "$work" --all --body "$work/wedge.loop" --movie "$FRAMES/fig241-ms$ms.gif" > /dev/null
      mv "$work"/shadowgraph-*.png "$FRAMES/ms$ms/"
   fi
   [[ $KEEP -eq 1 ]] || rm -rf "$work"
done
if [[ $status -ne 0 ]]; then echo "fig241 FAILED ($TAG)" ; exit 1 ; fi
echo "fig241 PASSED ($TAG, Ms $MACHS, level $LEVEL)"
