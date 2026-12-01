#!/usr/bin/env bash
# pml-amr-pulse: the PML on the staged path, field in the layer (issue #134, step 2.4b, D8; L1).
# Before #134 1.2 the CPU staged path never advanced the PML auxiliary fields (psi = 0); the FNL one always did. This
# case runs on the staged path (coarse-fine faces across the x+ layer) with the pulse inside the layer at the end, so
# a CPU run that does not advance psi differs from the FNL run at O(1) in the layer.
#   ./check.sh run <cpu|fnl>   the case on np 2 into work-check-<backend>/ (kept)
#   ./check.sh compare         ../pml_legs.py compare work-check-cpu work-check-fnl: every cell field at the last
#                              checkpoint, max |cpu - fnl| over the field's scale (the largest |component| of its
#                              vector for D, B, J) <= PML_AMR_RTOL (default 1e-12)
# PRISM_EXE overrides exe/adam_prism_<backend>; MPIRUN, PYTHON as in run.sh. The two runs need their own toolchain:
# run each in its environment, then compare.
set -euo pipefail
CASE="$(cd "$(dirname "$0")" && pwd)"; ROOT="$(cd "$CASE/../../../../.." && pwd)"
PY="${PYTHON:-$ROOT/exe/.regression-venv/bin/python}"; MPIRUN="${MPIRUN:-mpirun}"
case "${1:-}" in
   run)
      BE="${2:?usage: check.sh run <cpu|fnl>}"; EXE="${PRISM_EXE:-$ROOT/exe/adam_prism_$BE}"; W="$CASE/work-check-$BE"
      rm -rf "$W" && mkdir -p "$W" && cp "$CASE/input.ini" "$W/"
      (cd "$W" && $MPIRUN -np 2 "$EXE" input.ini > log.txt 2>&1) || { echo "FAIL [pml-amr-pulse/$BE] run"; tail -20 "$W/log.txt"; exit 1; }
      grep -q -i 'staged' "$W/log.txt" && echo "note: the log names the staged path" || true
      echo "RUN [pml-amr-pulse/$BE] done: $W" ;;
   compare)
      "$PY" "$CASE/../pml_legs.py" compare "$CASE/work-check-cpu" "$CASE/work-check-fnl" --rtol "${PML_AMR_RTOL:-1e-12}" \
         && echo "PASS [pml-amr-pulse] CPU = FNL" || { echo "FAIL [pml-amr-pulse] CPU != FNL"; exit 1; } ;;
   *) echo "usage: check.sh run <cpu|fnl> | compare" >&2; exit 2 ;;
esac
