#!/usr/bin/env bash
# FLUME verification of the sharp closure's no-slip immersed walls (issue #178 phase 6).
#
# Legs:
#   conduction (IV-11a, #178 6.1, the default): conduction between two isothermal no-slip immersed walls, the IV-0
#     annulus (inner circle r = 1 at T_i = 1.2, outer `inside = fluid` circle r = 1.384 at T_o = 1.0) from uniform rest
#     at T = 1.1 (p = 1, R = 1) to t = 40 (several diffusion times: viscosity 0.00328, conductivity 0.0164), every level
#     of --levels (cells per side, default 064 128 256). conduction_oracle.py measures T against the exact steady state
#     T_i + (T_o - T_i) ln r / ln 1.384 (u = 0, p uniform) over the fluid cells: the L1 and largest relative errors, the
#     largest |u| / c, the orders; the finest-pair L1 order must reach --order-min (default 3, the wall-order floor D7
#     of #178) and the finest largest |u| / c stay below --speed-max (default 1e-4).
#
# Usage: ./check.sh [--np N] [--legs LIST] [--levels "064 128 256"] [--order-min P] [--speed-max S]
#
# FLUME_EXE overrides the executable under test (the CPU backend: the isothermal wall runs there only, #178 6.5).
set -euo pipefail

CASE_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$(cd "$CASE_DIR/../../../../.." && pwd)"
EXE="${FLUME_EXE:-$REPO_ROOT/exe/adam_flume_cpu}"
VENV_PY="${PYTHON:-$REPO_ROOT/exe/.regression-venv/bin/python}"
NP=4
LEGS="conduction"
LEVELS="064 128 256"
ORDER_MIN="3"
SPEED_MAX="1e-4"
while [[ $# -gt 0 ]]; do
   case "$1" in
      --np)        NP="$2" ; shift 2 ;;
      --legs|--leg) LEGS="$2" ; shift 2 ;;
      --levels)    LEVELS="$2" ; shift 2 ;;
      --order-min) ORDER_MIN="$2" ; shift 2 ;;
      --speed-max) SPEED_MAX="$2" ; shift 2 ;;
      *) echo "check.sh: unknown argument '$1' (accepted: --np N, --legs LIST, --levels L, --order-min P, --speed-max S)" >&2 ; exit 2 ;;
   esac
done
[[ -x "$EXE" ]] || { echo "check.sh: executable '$EXE' not found (build it or set FLUME_EXE)" >&2 ; exit 2 ; }

status=0
for leg in ${LEGS//,/ }; do
   case "$leg" in
      conduction)
         works=()
         for n in $LEVELS; do
            w="$CASE_DIR/work-$(basename "$EXE")-np$NP-conduction-n$n" ; rm -rf "$w" ; mkdir -p "$w" ; works+=("$w")
            sed -e "s/@N@/$n/g" -e "s/@NI@/$(( 10#$n / 8 ))/g" -e "s/@TI@/1.2/" -e "s/@TO@/1.0/" -e "s/@MU@/0.00328/" \
                -e "s/@KAPPA@/0.0164/" -e "s/@RHO@/0.9090909090909091/" -e "s/@TMAX@/40.0/" \
                "$CASE_DIR/conduction.ini.in" > "$w/conduction-n$n.ini"
            echo ">> conduction N $n: mpirun -np $NP $(basename "$EXE")"
            if ! (cd "$w" && mpirun -np "$NP" ${MPIRUN_ARGS:-} "$EXE" "conduction-n$n.ini" > log.txt 2>&1); then
               echo "check.sh: conduction N $n failed, see $w/log.txt" >&2 ; exit 1
            fi
            echo "   $(grep -a -o 'sharp closure: [0-9]* ghost-point fallbacks' "$w/log.txt" | head -1)"
         done
         if "$VENV_PY" "$CASE_DIR/conduction_oracle.py" "${works[@]}" --order-min "$ORDER_MIN" --speed-max "$SPEED_MAX"; then
            echo "ib-viscous leg conduction PASSED"
         else
            echo "ib-viscous leg conduction FAILED" ; status=1
         fi
         ;;
      *) echo "check.sh: unknown leg '$leg' (accepted: conduction)" >&2 ; exit 2 ;;
   esac
done
exit $status
