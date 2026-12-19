#!/usr/bin/env bash
# FLUME verification of the sharp slip wall (issue #178 3.3).
#
# Legs:
#   iv5   uniform flow in a channel at atan(1/2) to the grid between two FOSSIL polygon walls (slip_cases.py), N = 64 and
#         128 cells per side, the sharp closure: the largest relative deviation from the free stream over the fluid
#         cells at t = 0.5 must stay <= 1e-10 (free-stream preservation; every step of the closure is exact on it)
#   iv7a  Mach 3 flow past the unit cylinder (Lu, Shu, Tan, Zhang 2021, Example 3.11), h = 1/40 (--h-inv), t = 20
#         (--tmax), the positivity limiter on: the run ends with no non-finite value and positive density and pressure in
#         the fluid, and the bow shock's stand-off on the stagnation line is within 1 % of the body-fitted inviscid
#         reference (slip_cases.STANDOFF_REF = 0.6993, polar_reference.py; Billig's correlation printed as context); the sharp
#         closure with `silw_extrapolation = hybrid` (--extrapolation, #178 3.5) at CFL 0.3 (--cfl). Before the ghost wave-speed
#         bound (#178 R-4) the rear wall's near-vacuum ghosts made the limiter's backbone inadmissible and the run went
#         non-finite (h 1/40: t 14.99 at CFL 0.3, t 0.71 at CFL 0.5); `linear` is not stable at the bow shock (it blows up)
#   iv7b  the double Mach reflection of a Mach 10 shock on a 30-degree wedge (#178 3.7), h = 1/80, 1/160, 1/320
#         (--dmr-levels), t = 0.2: the wedge an immersed FOSSIL polygon in the laboratory frame (the run under test);
#         the reference the wedge in its own frame (kind ramp: the ramp the exact floor, the upstream wall an immersed
#         edge, the `double-mach` top, CPU only); Woodward & Colella's grid-aligned problem as context (its post-shock
#         floor ahead of the corner moves the reflected shock). In the wedge frame (#178 3.8, option A, 2026-12-18): no
#         non-finite value, positive density and pressure; the Mach stem foot's lag behind the reference, as a length,
#         shrinking from h to h/2; the wedge's change from h to h/2 decreasing. The foot and the triple point in cells
#         are printed against the 2-cell target as context: the immersed inclined ramp holds the foot back (R-5, open)
#   iv8   the IV-0 supersonic vortex on a 3-D grid (an octree, 3 cells per block along z, 24 in all, cubic cells: the box
#         is 24 cells deep at every N), N = 64, 128, 256 (--iv8-levels): the 3-D ghost points, clouds and gathers on the
#         exact flow; the L1 order of the density on the finest pair must be >= 3 (the plan's floor; the 2-D annulus
#         reaches 5). The refinement is isotropic, as FLUME's AMR: the closure's spacings (h the largest cell spacing,
#         delta the diagonal) do not shrink on a grid refined along some axes only
#
# Usage: ./check.sh [--legs iv5,iv7a,iv7b,iv8] [--iv8-levels "64 128 256"] [--dmr-levels "80 160 320"] [--np N] [--closure C] [--h-inv K] [--tmax T] [--keep] [--out DIR]
# FLUME_EXE overrides the executable; MPIRUN_ARGS adds mpirun arguments.
set -uo pipefail
CASE_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$(cd "$CASE_DIR/../../../../.." && pwd)"
EXE="${FLUME_EXE:-$REPO_ROOT/exe/adam_flume_cpu}"
VENV_PY="${PYTHON:-$REPO_ROOT/exe/.regression-venv/bin/python}"
LEGS="iv5"
NP=4
CLOSURE=silw
HINV=40
IV8_LEVELS="64 128 256"
DMR_LEVELS="80 160 320"
TMAX=20
EXTRAP=hybrid
CFL=0.3
KEEP=0
OUT="$PWD"
while [[ $# -gt 0 ]]; do
   case "$1" in
      --legs)    LEGS="$2" ; shift 2 ;;
      --np)      NP="$2" ; shift 2 ;;
      --closure) CLOSURE="$2" ; shift 2 ;;
      --h-inv)   HINV="$2" ; shift 2 ;;
      --tmax)    TMAX="$2" ; shift 2 ;;
      --extrapolation) EXTRAP="$2" ; shift 2 ;;
      --cfl)     CFL="$2" ; shift 2 ;;
      --iv8-levels) IV8_LEVELS="$2" ; shift 2 ;;
      --dmr-levels) DMR_LEVELS="$2" ; shift 2 ;;
      --keep)    KEEP=1 ; shift ;;
      --out)     OUT="$2" ; shift 2 ;;
      *) echo "check.sh: unknown argument '$1' (accepted: --legs, --np, --closure, --h-inv, --tmax, --extrapolation, --cfl, --iv8-levels, --dmr-levels, --keep, --out)" >&2 ; exit 2 ;;
   esac
done
[[ -x "$EXE" ]] || { echo "check.sh: executable '$EXE' not found (build it or set FLUME_EXE)" >&2 ; exit 2 ; }
status=0
for leg in ${LEGS//,/ }; do
   case "$leg" in
      iv5)
         works=()
         for n in 64 128; do
            w="$OUT/work-ib-slip-iv5-$CLOSURE-n$n" ; rm -rf "$w" ; works+=("$w")
            "$VENV_PY" "$CASE_DIR/slip_cases.py" channel-setup "$w" --n $n --closure "$CLOSURE" || exit 2
            echo ">> iv5 N $n, closure $CLOSURE: mpirun -np $NP $(basename "$EXE")"
            (cd "$w" && mpirun -np "$NP" ${MPIRUN_ARGS:-} "$EXE" channel-n$(printf %03d $n).ini > log.txt 2>&1) \
               || { echo "   run failed (rc $?): $w/log.txt" ; status=1 ; continue ; }
         done
         if "$VENV_PY" "$CASE_DIR/slip_cases.py" channel-check "${works[@]}" ; then
            echo "ib-slip leg iv5 PASSED"
         else
            echo "ib-slip leg iv5 FAILED" ; status=1
         fi
         [[ $KEEP -eq 1 ]] || rm -rf "${works[@]}"
         ;;
      iv7a)
         w="$OUT/work-ib-slip-iv7a-$CLOSURE-$EXTRAP-h$HINV" ; rm -rf "$w"
         "$VENV_PY" "$CASE_DIR/slip_cases.py" cylinder-setup "$w" --h-inv "$HINV" --closure "$CLOSURE" --tmax "$TMAX" \
            --extrapolation "$EXTRAP" --cfl "$CFL" || exit 2
         echo ">> iv7a h 1/$HINV, t $TMAX, CFL $CFL, closure $CLOSURE ($EXTRAP): mpirun -np $NP $(basename "$EXE")"
         (cd "$w" && mpirun -np "$NP" ${MPIRUN_ARGS:-} "$EXE" cylinder-h$(printf %03d "$HINV").ini > log.txt 2>&1)
         rc=$?
         echo "   run rc $rc, limiter reports $(grep -a -c 'faces limited' "$w/log.txt"), $(grep -a -o 'sharp closure: [0-9]* ghost-point fallbacks' "$w/log.txt" | head -1)"
         if [[ $rc -eq 0 ]] && "$VENV_PY" "$CASE_DIR/slip_cases.py" cylinder-check "$w" ; then
            echo "ib-slip leg iv7a PASSED"
         else
            echo "ib-slip leg iv7a FAILED" ; status=1
         fi
         [[ $KEEP -eq 1 ]] || rm -rf "$w"
         ;;
      iv8)
         works=()
         for n in $IV8_LEVELS; do
            nn=$(printf %03d "$n") ; w="$OUT/work-ib-slip-iv8-$CLOSURE-n$nn" ; rm -rf "$w" ; mkdir -p "$w" ; works+=("$w")
            hz=$(awk -v n="$n" 'BEGIN{printf "%.17g", 36.0 / n}') # half depth: 12 cells of 3 / n
            sed -e "s/@NI@/$((n / 8))/g" -e "s/@N@/$nn/g" -e "s/@OUTER_BC@/2/g" \
                -e "s/^nk     = 1/nk     = 3/" -e "s/^null_z = .true./null_z = .false./" -e "s/^ratio          = 4/ratio          = 8/" \
                -e "s/^emin_z = -0.5/emin_z = -$hz/" -e "s/^emax_z = 0.5/emax_z = $hz/" \
                "$CASE_DIR/../ib-annulus/annulus.ini.in" > "$w/annulus-n$nn.ini"
            [[ $CLOSURE == legacy ]] || sed -i "/^\[solids\]/a closure = $CLOSURE" "$w/annulus-n$nn.ini"
            echo ">> iv8 N $n (3-D), closure $CLOSURE: mpirun -np $NP $(basename "$EXE")"
            (cd "$w" && mpirun -np "$NP" ${MPIRUN_ARGS:-} "$EXE" "annulus-n$nn.ini" > log.txt 2>&1) \
               || { echo "   run failed (rc $?): $w/log.txt" ; status=1 ; continue ; }
         done
         if "$VENV_PY" "$CASE_DIR/../ib-annulus/annulus_oracle.py" "${works[@]}" --order-min 3 ; then
            echo "ib-slip leg iv8 PASSED"
         else
            echo "ib-slip leg iv8 FAILED" ; status=1
         fi
         [[ $KEEP -eq 1 ]] || rm -rf "${works[@]}"
         ;;
      iv7b)
         aligned=() ; wedge=() ; ramp=()
         for n in $DMR_LEVELS; do
            for kind in aligned wedge ramp; do
               w="$OUT/work-ib-slip-iv7b-$kind-$CLOSURE-h$(printf %03d "$n")" ; rm -rf "$w"
               "$VENV_PY" "$CASE_DIR/slip_cases.py" dmr-setup "$w" --h-inv "$n" --kind $kind --closure "$CLOSURE" \
                  --extrapolation "$EXTRAP" --cfl "$CFL" || exit 2
               echo ">> iv7b h 1/$n, $kind: mpirun -np $NP $(basename "$EXE")"
               (cd "$w" && mpirun -np "$NP" ${MPIRUN_ARGS:-} "$EXE" "dmr-$kind-h$(printf %03d "$n").ini" > log.txt 2>&1) \
                  || { echo "   run failed (rc $?): $w/log.txt" ; status=1 ; continue ; }
               case $kind in aligned) aligned+=("$w") ;; wedge) wedge+=("$w") ;; ramp) ramp+=("$w") ;; esac
            done
         done
         if "$VENV_PY" "$CASE_DIR/slip_cases.py" dmr-check --wedge "${wedge[@]}" --ramp "${ramp[@]}" \
               --aligned "${aligned[@]}" ; then
            echo "ib-slip leg iv7b PASSED"
         else
            echo "ib-slip leg iv7b FAILED" ; status=1
         fi
         [[ $KEEP -eq 1 ]] || rm -rf "${aligned[@]}" "${wedge[@]}" "${ramp[@]}"
         ;;
      *) echo "check.sh: unknown leg '$leg' (accepted: iv5, iv7a, iv7b, iv8)" >&2 ; exit 2 ;;
   esac
done
exit $status
