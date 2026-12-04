#!/usr/bin/env bash
# The Riemann A/B matrix (#167, step 1.2): every ideal-gas Euler model of FLUME with every Riemann solver, run by two
# builds and compared bit for bit (regression-ab.sh). The committed cases run the Riemann solvers at width 5 only
# (sod-hllc, sod-hllc-weno7: HLLC; sinks-shu: the LLF of the positivity backbone), so a wrong solver instance at width
# 6, 9 or 10, or HLL at any width, would pass the regression; this matrix runs them all, without committing an input
# (the --set overlays of regression-ab.sh).
#
#   * 12 variants of sod-hllc (weno-riemann, characteristic interpolation): the models euler (width 5), euler-de (6),
#     euler with 2 passive scalars (9: four scalar slots) and euler-de with 2 passive scalars (10), each with the
#     solvers llf, hll and hllc; the scalars are 1 left of the diaphragm and 0 right of it (sod-ps's state);
#   * 4 variants of sinks-shu (weno, positivity_limiter = cell: the LLF backbone of the limiter), one per model.
#
# Usage (from the repository root):
#   regression-ab-riemann.sh --backend cpu|fnl --exe-a DIR --exe-b DIR [--out DIR] [--jobs N] [--only REGEX]
# DIR holds the executables adam_flume_<backend> and adam_flume_<backend>_fft (a case with self_gravity runs the
# second). --jobs runs N variants at once (each `mpirun -np 2`; on fnl give each its GPUs, e.g. one variant per two
# GPUs). --only keeps the variants whose name matches. Exit status: 0 every variant bitwise, 1 any other outcome.
# A summary line per variant: `RIEMANN-AB <variant> rc <rc>` (0 bitwise, 1 different, 2 usage, 3 a run failed).

set -uo pipefail
BK="" ; EA="" ; EB="" ; OUT="" ; JOBS=1 ; ONLY="."
while [[ $# -gt 0 ]]; do
   case "$1" in
      --backend) BK="$2" ; shift ;;
      --exe-a)   EA="$2" ; shift ;;
      --exe-b)   EB="$2" ; shift ;;
      --out)     OUT="$2" ; shift ;;
      --jobs)    JOBS="$2" ; shift ;;
      --only)    ONLY="$2" ; shift ;;
      *) echo "ERROR: unknown argument '$1'" >&2 ; exit 2 ;;
   esac
   shift
done
[[ "$BK" == cpu || "$BK" == fnl ]] && [[ -d "$EA" && -d "$EB" ]] || { sed -n 2,22p "$0" >&2 ; exit 2 ; }
ROOT="$(cd "$(dirname "$0")/../.." && pwd)"
REG="$ROOT/src/tests/flume/regression"
OUT="${OUT:-$ROOT/work-ab-riemann-$BK}"
mkdir -p "$OUT"

# model name -> its --set overlays (the scalar states only where scalars exist)
declare -A MODEL=(
   [euler]=""
   [euler-de]="physics.physical_model=euler-de"
   [euler-ps]="physics.passive_scalars=2 initial_conditions_region_1.s1=1.0 initial_conditions_region_1.s2=1.0"
   [euler-de-ps]="physics.physical_model=euler-de physics.passive_scalars=2 initial_conditions_region_1.s1=1.0 initial_conditions_region_1.s2=1.0"
)
variants() {
   local m s
   for m in euler euler-de euler-ps euler-de-ps; do
      for s in llf hll hllc; do echo "sod-hllc:$m:$s"; done
   done
   for m in euler euler-de euler-ps euler-de-ps; do echo "sinks-shu:$m:backbone"; done
}

one() { # $1 = case:model:solver
   local case="${1%%:*}" rest="${1#*:}" m s sfx="" args=() o w rc
   m="${rest%%:*}" ; s="${rest#*:}"
   for o in ${MODEL[$m]}; do args+=(--set "$o"); done
   [[ "$s" != backbone ]] && args+=(--set "numerics.riemann_solver=$s")
   grep -qiE '^[[:space:]]*self_gravity[[:space:]]*=[[:space:]]*\.true\.' "$REG/$case"/*.ini && sfx=_fft
   w="$OUT/$case-$m-$s"
   "$ROOT/src/tests/regression-ab.sh" --case "$REG/$case" --exe-a "$EA/adam_flume_${BK}$sfx" \
      --exe-b "$EB/adam_flume_${BK}$sfx" --np 2 --work "$w" "${args[@]}" > "$w.log" 2>&1
   rc=$?
   # the variant's own record: the model and solver the runs reported
   echo "RIEMANN-AB $case-$m-$s rc $rc ($(grep -m1 -E 'nv, nv_aux:' "$w/a/run.log" 2>/dev/null | tr -s ' ' | sed 's/^ *//'); \
$(grep -m1 -E 'riemann_solver:' "$w/a/run.log" 2>/dev/null | tr -s ' ' | sed 's/^ *//'))"
   rm -rf "$w"
}
export -f one
export ROOT REG OUT EA EB BK
variants | grep -E -- "$ONLY" | xargs -P "$JOBS" -I{} bash -c "$(declare -p MODEL); one {}" | tee "$OUT/results.txt"
n0=$(grep -c ' rc 0 ' "$OUT/results.txt") ; n=$(wc -l < "$OUT/results.txt")
echo "RIEMANN-AB: $n0 of $n variants bitwise"
[[ $n -gt 0 && $n0 -eq $n ]]
