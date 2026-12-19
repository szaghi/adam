#!/usr/bin/env bash
# FLUME verification (issue #170, part 2): a flat base's convex 90 deg corner on an immersed FOSSIL body.
#
# The Album fig. 259 cone-cylinder with its flat base (iris/scripts/make_album3d.py --base: cone 12.5 deg, cylinder 2.44,
# base at x = 4.695), Mach 1.84, level 3, n_eikonal 4, to t = 1.5. Behind the base edge the inviscid flow of the
# impulsive start expands towards vacuum: without the positivity limiter the first cell behind the base reaches
# p ~ 8e-3 p_inf and the state is non-finite at t ~ 0.64 (step 250); with `[numerics] positivity_limiter = cell` the run
# reaches t = 1.5 with the base region's pressure ~ 0.18 p_inf.
#   default    with the limiter: pass when the run ends at t >= 1.49 with no non-finite value
#   --without  without the limiter: pass when the run stops with non-finite values (the defect stays reproducible)
#   --closure C  the immersed-boundary closure, legacy (default) or silw (#178 3.2: the limiter with the solid cells
#                masked out of its factors and of the time step)
#
# Usage: ./check.sh [--without] [--closure C] [--np N] [--keep] [--out DIR]
# FLUME_EXE overrides the executable; MPIRUN_ARGS adds mpirun arguments; ADAM_MEMORY_FRACTION sizes the block pool.
set -uo pipefail

CASE_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$(cd "$CASE_DIR/../../../../.." && pwd)"
EXE="${FLUME_EXE:-$REPO_ROOT/exe/adam_flume_cpu}"
VENV_PY="${PYTHON:-$REPO_ROOT/exe/.regression-venv/bin/python}"
WITHOUT=0
CLOSURE=legacy
NP=4
KEEP=0
OUT="$PWD"
while [[ $# -gt 0 ]]; do
   case "$1" in
      --without) WITHOUT=1 ; shift ;;
      --closure) CLOSURE="$2" ; shift 2 ;;
      --np)      NP="$2" ; shift 2 ;;
      --keep)    KEEP=1 ; shift ;;
      --out)     OUT="$2" ; shift 2 ;;
      *) echo "check.sh: unknown argument '$1' (accepted: --without, --closure, --np, --keep, --out)" >&2 ; exit 2 ;;
   esac
done
[[ -x "$EXE" ]] || { echo "check.sh: executable '$EXE' not found (build it or set FLUME_EXE)" >&2 ; exit 2 ; }
export ADAM_MEMORY_FRACTION="${ADAM_MEMORY_FRACTION:-0.5}"
work="$OUT/work-convex-corner-$( [[ $WITHOUT -eq 1 ]] && echo without || echo limiter )-$CLOSURE"
rm -rf "$work"
lim="--limiter" ; [[ $WITHOUT -eq 1 ]] && lim=""
"$VENV_PY" "$REPO_ROOT/iris/scripts/make_album3d.py" "$work" fig259 --base --level 3 --n-eikonal 4 --tmax 1.5 \
   --it-save 50 $lim > /dev/null || exit 2
sed -i "/^\[solids\]/a closure = $CLOSURE" "$work/fig259.ini" # explicit: the default is silw where it runs (#178 3.4)
echo ">> convex corner: fig259 with its base, level 3, n_eikonal 4, limiter $( [[ $WITHOUT -eq 1 ]] && echo off || echo on ), closure $CLOSURE: mpirun -np $NP $(basename "$EXE")"
(cd "$work" && mpirun -np "$NP" ${MPIRUN_ARGS:-} "$EXE" fig259.ini > log.txt 2>&1)
rc=$?
last=$(tail -1 "$work/fig259-residuals.dat" | awk '{print $1+0, $2+0}')
nonfinite=$(grep -a -c "non-finite" "$work/log.txt")
limited=$(grep -a -c "faces limited" "$work/log.txt")
echo "   run rc $rc, last step/time $last, non-finite reports $nonfinite, limiter reports $limited"
t_end=$(echo "$last" | awk '{print $2}')
if [[ $WITHOUT -eq 1 ]]; then
   ok=$( [[ $rc -ne 0 && $nonfinite -gt 0 ]] && echo 1 || echo 0 )
   msg="the defect reproduced: non-finite values without the limiter"
else
   ok=$(awk -v t="$t_end" -v rc="$rc" -v n="$nonfinite" 'BEGIN{print (rc == 0 && n == 0 && t >= 1.49) ? 1 : 0}')
   msg="finite to t >= 1.49 with the limiter"
fi
[[ $KEEP -eq 1 ]] || rm -rf "$work"
if [[ $ok -eq 1 ]]; then echo "convex-corner PASSED ($msg)" ; exit 0 ; fi
echo "convex-corner FAILED (expected: $msg)" ; exit 1
