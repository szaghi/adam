#!/usr/bin/env bash
# pic-ext-gather: the gather with external fields leaves the field state untouched.
#
# THE CLAIM UNDER TEST: the particles feel the external fields (here a uniform B_z of 0.43 T), which are added to a copy
# of the field for the gather (CPU: q_view/q_gather; FNL: gather_with_external_fields), never to the evolved state.
# Adding them in place and subtracting them after the gather leaves a roundoff of eps |B_ext| (~1e-16 T) in the state at
# every call, accumulated over the steps: the FNL single-particle output did so every step, and a particle gyrating with
# a self field of 1e-13 T then diverged with the step count. One electron gyrating in the uniform B_z (0.2 c, Larmor
# radius 2 cells, generic start), TSC + esirkepov_Q10, 24^3 cells, PEC, 20 steps, three probes; the probe D and B are
# compared with reference-probes.dat (the CPU run, which works on a copy).
#
# ACCEPTANCE (np 1, CPU or FNL): the run completes, and the probe D and B agree with the reference to 1e-10 of their max
# (FNL with the copy: ~1e-14; FNL with the in-place sum: ~1e-4).
#
# Usage: ./check.sh [cpu|fnl] (default cpu)
# PRISM_EXE overrides exe/adam_prism_<backend>, PRISM_PY the python with numpy (default the regression venv
# exe/.regression-venv); PIC_CHECK_LAUNCH overrides "mpirun -np".
set -euo pipefail

CASE_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$(cd "$CASE_DIR/../../../../.." && pwd)"
BACKEND="${1:-cpu}"
EXE="${PRISM_EXE:-$REPO_ROOT/exe/adam_prism_$BACKEND}"
PY="${PRISM_PY:-$REPO_ROOT/exe/.regression-venv/bin/python}"
LAUNCH="${PIC_CHECK_LAUNCH:-mpirun -np}"
[[ -x "$EXE" ]] || { echo "ERROR: $EXE not found" >&2; exit 2; }
[[ -x "$PY" ]] || { echo "ERROR: $PY not found (run run.sh once, or set PRISM_PY)" >&2; exit 2; }

wd="$CASE_DIR/work-check-$BACKEND"
rm -rf "$wd" && mkdir -p "$wd"
cp "$CASE_DIR/input.ini" "$wd/"
if ! ( cd "$wd" && timeout 600 $LAUNCH 1 "$EXE" > run.log 2>&1 ); then
   echo "FAIL [pic-ext-gather/$BACKEND] the run exited non-zero, see $wd/run.log"; echo "FAIL [pic-ext-gather/$BACKEND]"; exit 1
fi
"$PY" - "$wd" "$CASE_DIR/reference-probes.dat" "pic-ext-gather/$BACKEND" <<'PY'
import sys
import numpy as np
wd, ref_file, tag = sys.argv[1:4]
ref = np.loadtxt(ref_file)
run = np.concatenate([np.loadtxt(f'{wd}/pic_ext_gather-probe_0{k}.dat', comments='%')[:, [0, 2, 3, 4, 5, 6, 7]]
                      for k in (1, 2, 3)])
if run.shape[0] != ref.shape[0] or np.any(run[:, 0] != ref[:, 1]):
    print(f'FAIL [{tag}] the probe samples differ from the reference ({run.shape[0]} against {ref.shape[0]})'); sys.exit(1)
dd = np.abs(run[:, 1:4] - ref[:, 2:5]).max() / np.abs(ref[:, 2:5]).max()
db = np.abs(run[:, 4:7] - ref[:, 5:8]).max() / np.abs(ref[:, 5:8]).max()
print(f'>> probe fields against the reference ({ref.shape[0]} samples): D {dd:.3e}, B {db:.3e} of their max (bound 1e-10)')
if max(dd, db) > 1e-10:
    print(f'FAIL [{tag}] the gather with external fields changed the field state'); sys.exit(1)
print(f'PASS [{tag}] the field state untouched by the external-field gather')
PY
