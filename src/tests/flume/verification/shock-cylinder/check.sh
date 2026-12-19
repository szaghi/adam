#!/usr/bin/env bash
# FLUME verification: Mach 2 shock over a cylinder, immersed boundary with init-time AMR on the solid (issue #35, P6).
#
# Why: exercises every immersed-boundary piece together: the distance function, the eikonal extrapolation into the
# solid (Jacobi sweeps) and the Euler-wall inversion, the cut spacing of the fluid cells next to the surface, the
# solid masks of the Runge-Kutta stages, and the solid AMR marker (with the coarse-fine reflux of the refined ring).
# The flow has no closed form; shock_cylinder_oracle.py asserts what the setup guarantees:
#   1. the blocks crossed by the cylinder surface are refined;
#   2. the solution is mirror-symmetric about y = 0.5 within MIRROR_TOL (catches every non-symmetric defect:
#      indexing, ordering, stencils reading the wrong ghost, races; a symmetric wrong wall law is not caught);
#   3. density and pressure are positive and finite in the fluid.
#
# Measured (P6, np 2): CPU asymmetry 1.2e-11, FNL 4.8e-12; CPU vs FNL fields 1.1e-11 (relative); 176 blocks, 96 of
# them crossed by the surface, 32 coarse-fine faces, 270 steps. The radius 0.13 makes the surface cross block faces at
# a shallow angle, so the case depends on the all-solids phi summary in the ghost cells (with the former interior-only
# summary the solution moves by 3.9e-2). The FNL run is ~4x slower than the CPU on the WSL box (per-face, per-stage
# seam copies).
#
# Legs: v6 (the default) as above; budget (#178 5.2): the conservation defect of the sharp closure, the input with
# `closure = silw` and `[solids] conservation_history` on uniform grids (no solid marker, iu_ref_levels = max_level =
# each of --levels, default 2 3 4: h = 1/64, 1/128, 1/256; 16-cell blocks, as more cells per block stop the uniform
# refinement early), to t = 0.25: |D_h(T)| / M_h(0) per level and its
# orders (the mass through the inflow and outflow faces counted); with --budget-order-min P the finest-pair order must
# reach P. Uniform, because on this case's 2:1 seams the fluid cells' mass change is not the sum of their face fluxes
# (the staircase identity of the monitors reaches 1e-2; the total over every cell matches the domain faces: #178 5.1).
#
# Usage: ./check.sh [--build] [--np N] [--legs LIST] [--levels "2 3 4"] [--budget-order-min P]
#
# FLUME_EXE overrides the executable under test, e.g. FLUME_EXE=$REPO/exe/adam_flume_fnl ./check.sh
# The caller owns the matching environment (FNL: nvhpc mpirun on PATH and, on WSL, the UCX knobs of issue #12);
# --build always builds the CPU default, never the override.
set -euo pipefail

CASE_DIR="$(cd "$(dirname "$0")" && pwd)"
VERIF_DIR="$(cd "$CASE_DIR/.." && pwd)"
REPO_ROOT="$(cd "$CASE_DIR/../../../../.." && pwd)"
EXE="${FLUME_EXE:-$REPO_ROOT/exe/adam_flume_cpu}"
MIRROR_TOL="1.0e-10"
NP=2
BUILD=0
source "$VERIF_DIR/legs.sh"
legs_declare "v6 budget" "v6"
LEVELS="2 3 4"
BUDGET_MIN=""

while [[ $# -gt 0 ]]; do
   case "$1" in
      --build) BUILD=1 ; shift ;;
      --np)    NP="$2" ; shift 2 ;;
      --legs|--leg) legs_select "$2" ; shift 2 ;;
      --levels) LEVELS="$2" ; shift 2 ;;
      --budget-order-min) BUDGET_MIN="$2" ; shift 2 ;;
      *)       echo "check.sh: unknown argument '$1' (accepted: --build, --np N, --legs LIST, --levels L, --budget-order-min P)" >&2 ; exit 2 ;;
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

status=0
if has_leg v6; then
work="$CASE_DIR/work-$(basename "$EXE")-np$NP"
rm -rf "$work"
mkdir -p "$work"
cp "$CASE_DIR/shock-cylinder.ini" "$work/"
echo ">> shock-cylinder: mpirun -np $NP $(basename "$EXE")"
if ! (cd "$work" && mpirun -np "$NP" "$EXE" shock-cylinder.ini > log.txt 2>&1); then
   echo "check.sh: shock-cylinder run failed, see $work/log.txt" >&2
   exit 1
fi
"$VENV_PY" "$CASE_DIR/shock_cylinder_oracle.py" "$work" --mirror-tol "$MIRROR_TOL"
echo "shock-cylinder PASSED ($(basename "$work"))"
fi

if has_leg budget; then
   rows=()
   for lev in $LEVELS; do
      work="$CASE_DIR/work-$(basename "$EXE")-np$NP-budget-L$lev"
      rm -rf "$work" ; mkdir -p "$work"
      sed -e "s/^max_level .*/max_level      = $lev/" -e "s/^iu_ref_levels .*/iu_ref_levels  = $lev/" \
          -e "s/^markers_number .*/markers_number = 0/" -e "/^\[amr_marker_1\]/,/^\$/d" \
          -e "s/^closure .*/closure         = silw/" -e "/^\[solids\]/a conservation_history = .true." \
          "$CASE_DIR/shock-cylinder.ini" > "$work/shock-cylinder.ini"
      echo ">> shock-cylinder budget, uniform level $lev: mpirun -np $NP $(basename "$EXE")"
      if ! (cd "$work" && mpirun -np "$NP" "$EXE" shock-cylinder.ini > log.txt 2>&1); then
         echo "check.sh: shock-cylinder budget L$lev failed, see $work/log.txt" >&2 ; exit 1
      fi
      echo "   level $lev: $(grep -a 'nodes number' "$work/log.txt" | tail -1 | sed 's/.*nodes number: *//') blocks (z split too)"
      rows+=("$lev $(tail -1 "$work"/*-ib_conservation.dat | awk '{v = $4; if (v < 0) v = -v; print v, $2}')")
   done
   printf '%s\n' "${rows[@]}" | awk -v min="$BUDGET_MIN" '{ l[NR] = $1; d[NR] = $2;
      printf "   level %d (h = 1/%d): |D_h(T)| / M_h(0) = %.6e at t = %s", $1, 16 * 2^$1, $2, $3;
      if (NR > 1) { o = log(d[NR-1] / d[NR]) / log(2); printf "  order %+.2f", o }; printf "\n" }
      END { if (min != "" && NR > 1) { ok = (o >= min); printf "   finest-pair order %+.2f >= %s: %s\n", o, min, (ok ? "PASS" : "FAIL"); exit (ok ? 0 : 1) } }' || status=1
fi
exit $status
