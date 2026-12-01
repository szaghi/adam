#!/usr/bin/env bash
# pml-exact-decay: the PML with exact decay, field in the layer (issue #134, step 2.4a, D8).
# The case's input ([PML] exact_decay = .true.) and the same input with exact_decay = .false. (the explicit decay)
# run on np 2; ../pml_legs.py measures the energy the layer sent back into the interior (x < 0.06 m) when the pulse
# reflected by the PEC wall is back there, over the initial energy. Pass: the exact-decay energy within 10 % of the
# explicit one, and both reflected amplitudes (E_r/E_0)^(1/2) below 1.1 times the design reflection of the sampled
# 20-cell layer, R_s = 2.84e-2 (docs/applications/prism/verification/pml-reflection.md): 3.124e-2.
# Usage: ./check.sh <cpu|fnl>     (PRISM_EXE overrides exe/adam_prism_<backend>; MPIRUN, PYTHON as in run.sh)
set -euo pipefail
BE="${1:?usage: check.sh <cpu|fnl>}"
CASE="$(cd "$(dirname "$0")" && pwd)"; ROOT="$(cd "$CASE/../../../../.." && pwd)"
EXE="${PRISM_EXE:-$ROOT/exe/adam_prism_$BE}"; PY="${PYTHON:-$ROOT/exe/.regression-venv/bin/python}"
MPIRUN="${MPIRUN:-mpirun}"; W="$CASE/work-check-$BE"
BOUND=3.124e-2
rm -rf "$W" && mkdir -p "$W/exact" "$W/explicit"
cp "$CASE/input.ini" "$W/exact/input.ini"
sed 's/^exact_decay    = .true./exact_decay    = .false./' "$CASE/input.ini" > "$W/explicit/input.ini"
grep -q '^exact_decay    = .false.' "$W/explicit/input.ini" || { echo "FAIL [pml-exact-decay/$BE] explicit input not written"; exit 1; }
for leg in exact explicit; do
   (cd "$W/$leg" && $MPIRUN -np 2 "$EXE" input.ini > log.txt 2>&1) || { echo "FAIL [pml-exact-decay/$BE] $leg run"; tail -20 "$W/$leg/log.txt"; exit 1; }
   "$PY" "$CASE/../pml_legs.py" reflection "$W/$leg" --json "$W/$leg/reflection.json"
done
"$PY" - "$W" "$BOUND" "$BE" <<'PYEOF'
import json, sys
w, bound, be = sys.argv[1], float(sys.argv[2]), sys.argv[3]
ex, ix = (json.load(open(f"{w}/{leg}/reflection.json")) for leg in ("exact", "explicit"))
ratio = ex["Er_over_E0"] / ix["Er_over_E0"]
ok = abs(ratio - 1.0) <= 0.10 and ex["amplitude"] <= bound and ix["amplitude"] <= bound
print(f"exact {ex['amplitude']:.6e}, explicit {ix['amplitude']:.6e} (bound {bound:.4g}); energy ratio exact/explicit "
      f"{ratio:.6f}")
print(f"{'PASS' if ok else 'FAIL'} [pml-exact-decay/{be}] reflection")
sys.exit(0 if ok else 1)
PYEOF
