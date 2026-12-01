#!/usr/bin/env bash
# PRISM: the fWLayer as a relaxation flow converges in the time step to the continuum transmission (#134 2.5, D9).
#
# Why: the former fWLayer multiplied the returning characteristic (the wave that travels away from the layer's face) by
# f <= 1 once per step, so its damping per unit time grew as 1/dt; the relaxation flow multiplies it by f**(h/tau)
# ([fWLayer] tau), composed with the field step by SELAH's Lie splitting. A pulse that starts inside the layer and leaves
# it inward is damped by exp(int ln f dx / (c tau)) in the continuum, whatever dt. This runs input.ini at CFL 0.125,
# 0.0625, 0.03125 (dt, dt/2, dt/4):
#   relax   toward -x, tau fixed at the coarse dt (its coarse run is the former filter);
#   filter  toward -x, tau = each run's dt (the former filter);
#   control toward +x (CFL 0.125): the wave that travels toward the face, which the layer must leave unchanged.
# The criteria are in fwl_relaxation.py.
#
# Usage: ./run.sh <out> [--np N] [--keep]
#   PRISM_EXE overrides the executable (default <repo>/exe/adam_prism_cpu); MPIRUN the launcher (default mpirun).
# dt = CFL (dx/2) / c with PRISM's constants (dx = 1 mm; compute_dxyz_min takes half the smallest spacing).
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
mkdir -p "$OUT" ; OUT="$(cd "$OUT" && pwd)"

dt() { python3 -c "import math; c=1.0/math.sqrt(1.256637e-6*8.854187e-12); print(repr($1*0.5e-3/c))" ; }
run() { # name cfl tau direction r0 tmax
   local dir="$OUT/$1" t0
   rm -rf "$dir" && mkdir -p "$dir"
   sed -e "s/^tau = TAU/tau = $3/" -e "s/^CFL      = CFL_VALUE/CFL      = $2/" -e "s/= DIRECTION/= $4/" \
       -e "s/= R0/= $5/" -e "s/= TMAX/= $6/" "$CASE_DIR/input.ini" > "$dir/input.ini"
   if grep -v '^;' "$dir/input.ini" | grep -qE 'TAU|CFL_VALUE|DIRECTION|= R0|TMAX'; then
      echo "run.sh: the input of $1 was not rewritten" >&2 ; exit 2
   fi
   echo "{\"tau\": $3}" > "$dir/tau.json"
   t0=$(date +%s)
   if ! (cd "$dir" && $MPIRUN -np "$NP" "$EXE" input.ini > log.txt 2>&1); then
      echo "run.sh: $1 failed (see $dir/log.txt)" >&2 ; tail -20 "$dir/log.txt" >&2 ; exit 3
   fi
   echo "run $1 (tau $3): $(( $(date +%s) - t0 )) s"
}
for cfl in 0.125 0.0625 0.03125; do
   run "relax-$cfl"  "$cfl" "$(dt 0.125)" -x 0.01 1.6E-10
   run "filter-$cfl" "$cfl" "$(dt $cfl)"  -x 0.01 1.6E-10
done
run control-0.125 0.125 "$(dt 0.125)" +x 0.03 1.2E-10
rc=0
"$PY" "$CASE_DIR/fwl_relaxation.py" "$OUT" || rc=$?
if [[ $KEEP -eq 0 ]]; then find "$OUT" -name '*.h5' -delete ; find "$OUT" -name '*.xdmf' -delete ; fi
exit $rc
