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
# --family baro: the barotropic and isothermal Euler solvers (iso-collide-hllc, baro-collide-hllc, each with llf, hll,
#   hllc): 6 variants. --family mhd: ideal MHD on rj2a-hlld with divergence_control none, glm, eglm, each with llf,
#   hll, hlld (9); isothermal MHD on iso-mhd-tube2 moved to weno-riemann, without and with GLM, each solver (6), and
#   its positivity backbone on iso-mhd-tube2-limiter (1); barotropic MHD on baro-mhd-glm-hlld, with GLM and without,
#   each solver (6); the ideal MHD positivity backbone without cleaning, ruth_mhd_backbone_flux, on blast-limiter-none
#   (1): 23. The case without GLM keeps the case's glm_* keys, so its runs read the unused-key check as a warning
#   (ADAM_UNUSED_KEYS=warn, that variant only). A backbone variant covers its backbone only on the faces the limiter
#   limits: its summary line reports their number over the run (`faces limited N`, from run A's log). The two backbone
#   variants run the cases #176 (1.1, 1.3) made for that: iso-mhd-tube2 with the limiter, and blast-limiter without
#   cleaning, limit no face.
#   --family ideal (the default) is the matrix above; all runs every family.
#
# Usage (from the repository root):
#   regression-ab-riemann.sh --backend cpu|fnl --exe-a DIR --exe-b DIR [--family ideal|baro|mhd|all] [--out DIR]
#                            [--jobs N] [--only REGEX]
# DIR holds the executables adam_flume_<backend> and adam_flume_<backend>_fft (a case with self_gravity runs the
# second). --jobs runs N variants at once (each `mpirun -np 2`; on fnl give each its GPUs, e.g. one variant per two
# GPUs). --only keeps the variants whose name matches. Exit status: 0 every variant bitwise, 1 any other outcome.
# A summary line per variant: `RIEMANN-AB <variant> rc <rc>` (0 bitwise, 1 different, 2 usage, 3 a run failed).

set -uo pipefail
BK="" ; EA="" ; EB="" ; OUT="" ; JOBS=1 ; ONLY="." ; FAMILY=ideal
while [[ $# -gt 0 ]]; do
   case "$1" in
      --backend) BK="$2" ; shift ;;
      --exe-a)   EA="$2" ; shift ;;
      --exe-b)   EB="$2" ; shift ;;
      --out)     OUT="$2" ; shift ;;
      --jobs)    JOBS="$2" ; shift ;;
      --only)    ONLY="$2" ; shift ;;
      --family)  FAMILY="$2" ; shift ;;
      *) echo "ERROR: unknown argument '$1'" >&2 ; exit 2 ;;
   esac
   shift
done
[[ "$BK" == cpu || "$BK" == fnl ]] && [[ -d "$EA" && -d "$EB" ]] || { sed -n 2,30p "$0" >&2 ; exit 2 ; }
[[ "$FAMILY" =~ ^(ideal|baro|mhd|all)$ ]] || { echo "ERROR: --family must be ideal, baro, mhd or all" >&2 ; exit 2 ; }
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
   [as-committed]=""
   [none]="mhd.divergence_control=none"
   [noglm]="env:ADAM_UNUSED_KEYS=warn mhd.divergence_control=none"
   [glm]="mhd.divergence_control=glm mhd.glm_ch=4.0 mhd.glm_alpha=0.18 mhd.glm_damping_length=1.0 mhd.glm_ch_check=warning"
   [eglm]="mhd.divergence_control=eglm mhd.glm_ch=4.0 mhd.glm_alpha=0.18 mhd.glm_damping_length=1.0 mhd.glm_ch_check=warning"
   [riemann]="numerics.scheme_space=weno-riemann numerics.flux_correction=6th numerics.flux_correction_sensor=weno"
   [riemann-glm]="numerics.scheme_space=weno-riemann numerics.flux_correction=6th numerics.flux_correction_sensor=weno mhd.divergence_control=glm mhd.glm_ch=4.0 mhd.glm_alpha=0.18 mhd.glm_damping_length=1.0 mhd.glm_ch_check=warning"
   [limiter]="numerics.positivity_limiter=cell"
)
variants() {
   local m s c
   if [[ $FAMILY == ideal || $FAMILY == all ]]; then
      for m in euler euler-de euler-ps euler-de-ps; do
         for s in llf hll hllc; do echo "sod-hllc:$m:$s"; done
      done
      for m in euler euler-de euler-ps euler-de-ps; do echo "sinks-shu:$m:backbone"; done
   fi
   if [[ $FAMILY == baro || $FAMILY == all ]]; then
      for c in iso-collide-hllc baro-collide-hllc; do
         for s in llf hll hllc; do echo "$c:as-committed:$s"; done
      done
   fi
   if [[ $FAMILY == mhd || $FAMILY == all ]]; then
      for m in none glm eglm; do
         for s in llf hll hlld; do echo "rj2a-hlld:$m:$s"; done
      done
      for m in riemann riemann-glm; do
         for s in llf hll hlld; do echo "iso-mhd-tube2:$m:$s"; done
      done
      echo "iso-mhd-tube2-limiter:as-committed:backbone"
      echo "blast-limiter-none:as-committed:backbone"
      for m in as-committed noglm; do
         for s in llf hll hlld; do echo "baro-mhd-glm-hlld:$m:$s"; done
      done
   fi
}

one() { # $1 = case:model:solver
   local case="${1%%:*}" rest="${1#*:}" m s sfx="" args=() o w rc
   m="${rest%%:*}" ; s="${rest#*:}"
   for o in ${MODEL[$m]}; do
      if [[ $o == env:* ]]; then export "${o#env:}"; else args+=(--set "$o"); fi
   done
   [[ "$s" != backbone ]] && args+=(--set "numerics.riemann_solver=$s")
   grep -qiE '^[[:space:]]*self_gravity[[:space:]]*=[[:space:]]*\.true\.' "$REG/$case"/*.ini && sfx=_fft
   w="$OUT/$case-$m-$s"
   "$ROOT/src/tests/regression-ab.sh" --case "$REG/$case" --exe-a "$EA/adam_flume_${BK}$sfx" \
      --exe-b "$EB/adam_flume_${BK}$sfx" --np 2 --work "$w" "${args[@]}" > "$w.log" 2>&1
   rc=$?
   # the variant's own record: the model and solver the runs reported (and, for a backbone, the faces it limited)
   local lim=""
   [[ "$s" == backbone ]] && lim="; faces limited $(grep -ho '[0-9]* faces limited' "$w/a/run.log" 2>/dev/null | \
awk '{n+=$1} END {print n+0}')"
   echo "RIEMANN-AB $case-$m-$s rc $rc ($(grep -m1 -E 'nv, nv_aux:' "$w/a/run.log" 2>/dev/null | tr -s ' ' | sed 's/^ *//'); \
$(grep -m1 -E 'riemann_solver:' "$w/a/run.log" 2>/dev/null | tr -s ' ' | sed 's/^ *//')$lim)"
   rm -rf "$w"
}
export -f one
export ROOT REG OUT EA EB BK
variants | grep -E -- "$ONLY" | xargs -P "$JOBS" -I{} bash -c "$(declare -p MODEL); one {}" | tee "$OUT/results.txt"
n0=$(grep -c ' rc 0 ' "$OUT/results.txt") ; n=$(wc -l < "$OUT/results.txt")
echo "RIEMANN-AB: $n0 of $n variants bitwise"
[[ $n -gt 0 && $n0 -eq $n ]]
