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
#   a1      the ladder (default 64/128/256/512 cells per side, 8 x 8 blocks), both walls Euler (inner `wall = slip`, outer bc_type 2): the orders
#           are printed; with --order-min P the finest-pair L1 order of the density must reach P (the legacy closure is
#           expected near 1, #64 section 0; the sharp closure must reach 4.5, #178 3.3)
#   defect  the negative control: the outer wall planted as a viscous wall (bc_type 1, the whole momentum negated, a
#           no-slip mirror in an inviscid flow) on the two finest levels; the density L1 error must grow by at least
#           RATIO_MIN against a1, or the oracle would not see a wrong wall law (runs a1 first when its runs are missing)
#   r1      the input contract of the walls (#178 0.2, 0.3, 3.1), on the coarsest level: an unknown `bc_type` (3), an
#           unknown `inside`, `n_eikonal` below `ngc`, `wall` and `bc_type` both given, neither given, and an unknown
#           `wall` must each stop the run with its message
#   fractions the conservation monitors (#178 5.1; not in the default selection): every level with
#           `[solids] conservation_history` for 10 steps; the fluid measure (the sum of the exact fluid fractions times
#           the cell areas) must equal pi (r_o^2 - r_i^2) within 1e-12 relative, and the staircase identity (the
#           fluid cells' mass change plus the wall faces' leak L_h, over the staircase mass) must stay below 1e-13
#   budget  the conservation defect (#178 5.2; not in the default selection): every level to t = 1 with the monitors;
#           |D_h(T)| / M_h(0) per level and its orders are printed; with --budget-order-min P the finest-pair order must
#           reach P
#
# Usage: ./check.sh [--np N] [--levels "064 128 ..."] [--order-min P] [--n-eikonal N] [--closure C] [--backend B]
#                  [--legs LIST]
#        LIST: a1 defect r1, or all (default a1 defect r1). --n-eikonal sets [solids] n_eikonal (default: the code's,
#        ngc + 1) in the a1 and defect inputs, and tags their work directories with it. --closure legacy|silw sets
#        [solids] closure (default: the code's) in the a1 inputs and tags their work directories (#178 3.1).
#        --backend cpu|fnl selects exe/adam_flume_cpu (default) or exe/adam_flume_fnl (#178 4.2); FLUME_EXE wins.
#
# FLUME_EXE overrides the executable under test (default exe/adam_flume_cpu); the caller owns the matching environment.
set -euo pipefail

CASE_DIR="$(cd "$(dirname "$0")" && pwd)"
VERIF_DIR="$(cd "$CASE_DIR/.." && pwd)"
REPO_ROOT="$(cd "$CASE_DIR/../../../../.." && pwd)"
BACKEND=cpu
NP=4
LEVELS="064 128 256 512"
ORDER_MIN=""
NEIK=""
CLOSURE=""
RATIO_MIN="10"
source "$VERIF_DIR/legs.sh"
legs_declare "a1 defect r1 fractions budget" "a1 defect r1"
BUDGET_MIN=""

while [[ $# -gt 0 ]]; do
   case "$1" in
      --np)          NP="$2" ; shift 2 ;;
      --levels)      LEVELS="$2" ; shift 2 ;;
      --order-min)   ORDER_MIN="$2" ; shift 2 ;;
      --n-eikonal)   NEIK="$2" ; shift 2 ;;
      --closure)     CLOSURE="$2" ; shift 2 ;;
      --backend)     BACKEND="$2" ; shift 2 ;;
      --legs|--leg)  legs_select "$2" ; shift 2 ;;
      --budget-order-min) BUDGET_MIN="$2" ; shift 2 ;;
      *)             echo "check.sh: unknown argument '$1' (accepted: --np N, --levels LIST, --order-min P, --n-eikonal N, --closure C, --backend B, --legs LIST, --budget-order-min P)" >&2
                     exit 2 ;;
   esac
done
legs_resolve check.sh
case "$BACKEND" in
   cpu|fnl) ;;
   *) echo "check.sh: --backend must be cpu or fnl, not '$BACKEND'" >&2 ; exit 2 ;;
esac
EXE="${FLUME_EXE:-$REPO_ROOT/exe/adam_flume_$BACKEND}"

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

TAG="$(basename "$EXE")-np$NP${NEIK:+-ne$NEIK}${CLOSURE:+-$CLOSURE}"

run_level() { # run_level <N> <outer bc_type> <work dir>: write the input from the template and run it
   local n=$1 outer_bc=$2 work=$3 ni
   ni=$(( 10#$n / 8 ))
   rm -rf "$work"
   mkdir -p "$work"
   sed -e "s/@NI@/$ni/g" -e "s/@N@/$n/g" -e "s/@OUTER_BC@/$outer_bc/g" "$CASE_DIR/annulus.ini.in" > "$work/annulus-n$n.ini"
   if [[ -n $NEIK ]]; then sed -i "/^number = 2/a n_eikonal = $NEIK" "$work/annulus-n$n.ini"; fi
   if [[ -n $CLOSURE ]]; then sed -i "/^number = 2/a closure = $CLOSURE" "$work/annulus-n$n.ini"; fi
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

refuse() { # refuse <label> <expected message> <outer bc_type> <sed expression>: the edited coarsest input must stop
   local label=$1 message=$2 outer_bc=$3 edit=$4 n work
   read -r n _ <<< "$LEVELS"
   work="$CASE_DIR/work-$TAG-r1-$label"
   rm -rf "$work"
   mkdir -p "$work"
   sed -e "s/@NI@/$(( 10#$n / 8 ))/g" -e "s/@N@/$n/g" -e "s/@OUTER_BC@/$outer_bc/g" "$CASE_DIR/annulus.ini.in" | sed -e "$edit" \
      > "$work/annulus-n$n.ini"
   if (cd "$work" && mpirun -np 1 "$EXE" "annulus-n$n.ini" > log.txt 2>&1); then
      echo "   r1 $label: the run did not stop: FAIL" ; status=1
   elif grep -qF -- "$message" "$work/log.txt"; then
      echo "   r1 $label: stopped with \"$message\": PASS"
   else
      echo "   r1 $label: stopped without \"$message\" (see $work/log.txt): FAIL" ; status=1
   fi
}

if has_leg r1; then
   echo ">> r1: the input contract of the walls"
   refuse bc-type "unknown [solid_2].(bc_type) 3" 3 "s/^//"
   refuse inside "unknown [solid_2].(inside) \"outside\"" 2 "s/^inside          = fluid/inside          = outside/"
   refuse n-eikonal "[solids].(n_eikonal) = 2 is below [grid].(ngc) = 3" 2 "/^number = 2/a n_eikonal = 2"
   refuse wall-both "[solid_1] gives both wall and bc_type" 2 "/^wall            = slip/a bc_type = 2"
   refuse wall-none "[solid_1] names no wall" 2 "/^wall            = slip/d"
   refuse wall-unknown "unknown [solid_1].(wall) \"slippery\"" 2 "s/^wall            = slip/wall = slippery/"
fi

monitored() { # monitored <N> <work> <sed expression>: the a1 input with the conservation monitors, edited, run
   local n=$1 work=$2 edit=$3
   rm -rf "$work" ; mkdir -p "$work"
   sed -e "s/@NI@/$(( 10#$n / 8 ))/g" -e "s/@N@/$n/g" -e "s/@OUTER_BC@/2/g" "$CASE_DIR/annulus.ini.in" | \
      sed -e "/^number = 2/a conservation_history = .true." -e "$edit" > "$work/annulus-n$n.ini"
   if [[ -n $CLOSURE ]]; then sed -i "/^number = 2/a closure = $CLOSURE" "$work/annulus-n$n.ini"; fi
   echo ">> annulus-n$n with the monitors: mpirun -np $NP $(basename "$EXE")"
   if ! (cd "$work" && mpirun -np "$NP" "$EXE" "annulus-n$n.ini" > log.txt 2>&1); then
      echo "check.sh: annulus-n$n run failed, see $work/log.txt" >&2 ; exit 1
   fi
}

if has_leg fractions; then
   for n in $LEVELS; do
      work="$CASE_DIR/work-$TAG-fractions-n$n"
      monitored "$n" "$work" "s/^it_max .*/it_max   = 10/"
      measure=$(grep -a -o 'fluid measure (sum of fractions x volumes): *[-+0-9.E]*' "$work/log.txt" | head -1 | awk '{print $NF}')
      awk -v m="$measure" -v n="$n" 'BEGIN { a = atan2(0, -1) * (1.384^2 - 1); e = (m - a) / a; if (e < 0) e = -e;
         printf "   N %4d: fluid measure %.16e, exact %.16e, relative %.2e %s\n", n, m, a, e, (e <= 1e-12 ? "PASS" : "FAIL");
         exit (e <= 1e-12 ? 0 : 1) }' || status=1
      awk -v n="$n" '!/^#/ { v = $5; if (v < 0) v = -v; if (v > m) m = v } END {
         printf "   N %4d: staircase identity max %.2e over %d rows %s\n", n, m, NR - 1, (m <= 1e-13 ? "PASS" : "FAIL");
         exit (m <= 1e-13 ? 0 : 1) }' "$work"/*-ib_conservation.dat || status=1
   done
fi

if has_leg budget; then
   rows=()
   for n in $LEVELS; do
      work="$CASE_DIR/work-$TAG-budget-n$n"
      monitored "$n" "$work" "s/^ZZZ//"
      rows+=("$n $(tail -1 "$work"/*-ib_conservation.dat | awk '{v = $4; if (v < 0) v = -v; print v, $2}')")
   done
   printf '%s\n' "${rows[@]}" | awk -v min="$BUDGET_MIN" '{ n[NR] = $1; d[NR] = $2;
      printf "   N %4d: |D_h(T)| / M_h(0) = %.6e at t = %s", $1, $2, $3;
      if (NR > 1) { o = log(d[NR-1] / d[NR]) / log(n[NR] / n[NR-1]); printf "  order %+.2f", o }; printf "\n" }
      END { if (min != "" && NR > 1) { ok = (o >= min); printf "   finest-pair order %+.2f >= %s: %s\n", o, min, (ok ? "PASS" : "FAIL"); exit (ok ? 0 : 1) } }' || status=1
fi

if [[ $status -eq 0 ]]; then
   echo "IV-0 PASSED ($TAG, N = $LEVELS, legs: $LEGS)"
else
   echo "IV-0 FAILED ($TAG, legs: $LEGS)" >&2
fi
exit $status
