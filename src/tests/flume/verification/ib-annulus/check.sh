#!/usr/bin/env bash
# FLUME verification IV-0 (issue #178 0.1): the supersonic vortex between two immersed walls, an exact case that
# measures the order of the immersed-boundary wall closure.
#
# Why: no committed case measured the wall order (shock-cylinder checks symmetry and positivity only). The supersonic
# vortex (Aftosmis, Gaitonde, Tavares 1994) is an exact steady solution between two concentric circles; with both
# circles immersed walls (the outer one an `inside = fluid` solid) every error of a run comes from the walls and the
# interior scheme. annulus_oracle.py measures the error over the fluid cells against it at each resolution and prints
# the observed orders.
#
# Legs:
#   a1      the ladder (default 64/128/256/512 cells per side, 8 x 8 blocks), both walls Euler (bc_type 2): the orders
#           are printed; with --order-min P the finest-pair L1 order of the density must reach P (the legacy closure is
#           expected near 1, #64 section 0; the sharp closure must reach 4.5, #178 3.3)
#   defect  the negative control: the outer wall planted as a viscous wall (bc_type 1, the whole momentum negated, a
#           no-slip mirror in an inviscid flow) on the two finest levels; the density L1 error must grow by at least
#           RATIO_MIN against a1, or the oracle would not see a wrong wall law (runs a1 first when its runs are missing)
#
# Usage: ./check.sh [--np N] [--levels "064 128 ..."] [--order-min P] [--legs LIST]   LIST: a1 defect, or all
#        (default a1 defect)
#
# FLUME_EXE overrides the executable under test (default exe/adam_flume_cpu); the caller owns the matching environment.
set -euo pipefail

CASE_DIR="$(cd "$(dirname "$0")" && pwd)"
VERIF_DIR="$(cd "$CASE_DIR/.." && pwd)"
REPO_ROOT="$(cd "$CASE_DIR/../../../../.." && pwd)"
EXE="${FLUME_EXE:-$REPO_ROOT/exe/adam_flume_cpu}"
NP=4
LEVELS="064 128 256 512"
ORDER_MIN=""
RATIO_MIN="10"
source "$VERIF_DIR/legs.sh"
legs_declare "a1 defect"

while [[ $# -gt 0 ]]; do
   case "$1" in
      --np)          NP="$2" ; shift 2 ;;
      --levels)      LEVELS="$2" ; shift 2 ;;
      --order-min)   ORDER_MIN="$2" ; shift 2 ;;
      --legs)        legs_select "$2" ; shift 2 ;;
      *)             echo "check.sh: unknown argument '$1' (accepted: --np N, --levels LIST, --order-min P, --legs LIST)" >&2
                     exit 2 ;;
   esac
done
legs_resolve check.sh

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

run_level() { # run_level <N> <outer bc_type> <work dir>: write the input from the template and run it
   local n=$1 outer_bc=$2 work=$3 ni
   ni=$(( 10#$n / 8 ))
   rm -rf "$work"
   mkdir -p "$work"
   sed -e "s/@NI@/$ni/g" -e "s/@N@/$n/g" -e "s/@OUTER_BC@/$outer_bc/g" "$CASE_DIR/annulus.ini.in" > "$work/annulus-n$n.ini"
   echo ">> annulus-n$n (outer bc_type $outer_bc): mpirun -np $NP $(basename "$EXE")"
   local start
   start=$(date +%s)
   if ! (cd "$work" && mpirun -np "$NP" "$EXE" "annulus-n$n.ini" > log.txt 2>&1); then
      echo "check.sh: annulus-n$n run failed, see $work/log.txt" >&2
      exit 1
   fi
   echo "   done in $(( $(date +%s) - start )) s"
}

status=0
A1_WORK=()
for n in $LEVELS; do A1_WORK+=("$CASE_DIR/work-$TAG-a1-n$n"); done

if has_leg a1; then
   for n in $LEVELS; do run_level "$n" 2 "$CASE_DIR/work-$TAG-a1-n$n"; done
   for var in rho p speed; do
      echo ">> a1: $var"
      if [[ $var == rho && -n $ORDER_MIN ]]; then
         "$VENV_PY" "$CASE_DIR/annulus_oracle.py" "${A1_WORK[@]}" --var "$var" --order-min "$ORDER_MIN" || status=1
      else
         "$VENV_PY" "$CASE_DIR/annulus_oracle.py" "${A1_WORK[@]}" --var "$var"
      fi
   done
fi

if has_leg defect; then
   read -r -a levels <<< "$LEVELS"
   finest=("${levels[@]: -2}")
   base=() ; work=()
   for n in "${finest[@]}"; do
      if [[ ! -d "$CASE_DIR/work-$TAG-a1-n$n" ]]; then run_level "$n" 2 "$CASE_DIR/work-$TAG-a1-n$n"; fi
      base+=("$CASE_DIR/work-$TAG-a1-n$n")
      run_level "$n" 1 "$CASE_DIR/work-$TAG-defect-n$n"
      work+=("$CASE_DIR/work-$TAG-defect-n$n")
   done
   echo ">> defect: rho, against a1 (ratio >= $RATIO_MIN)"
   "$VENV_PY" "$CASE_DIR/annulus_oracle.py" "${work[@]}" --var rho --compare "${base[@]}" --ratio-min "$RATIO_MIN" || status=1
fi

if [[ $status -eq 0 ]]; then
   echo "IV-0 PASSED ($TAG, N = $LEVELS, legs: $LEGS)"
else
   echo "IV-0 FAILED ($TAG, legs: $LEGS)" >&2
fi
exit $status
