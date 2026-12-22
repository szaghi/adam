#!/usr/bin/env bash
# PRISM regression harness — runs every regression case under one backend
# (cpu or fnl) and compares the produced outputs against committed golden
# references.
#
# Two references per case (raw HDF5 checkpoints are ~100 MB/rank and are NOT
# committed — see README "Reference data"):
#   golden/<backend>/digest.txt        — per-variable field digest (digest.py)
#   golden/<backend>/*-residuals.dat   — per-iteration residuals log (byte-exact)
#
# Backends (first positional arg) — each pins ONE fobis mode, hence ONE compiler:
#   cpu       gfortran, no offload        -> prism-cpu-gnu      vs golden/cpu
#   fnl       nvfortran, OpenACC (NVIDIA) -> prism-fnl-nvf      vs golden/fnl
#   amd       amdflang, no offload        -> prism-cpu-amd      vs golden/cpu
#   amd-omp   amdflang, OpenMP offload    -> prism-fnl-omp-amd  vs golden/fnl
#
# Usage:
#   ./run.sh cpu                                 # build prism-cpu-gnu (default varset), run, diff
#   ./run.sh fnl --varset local_nvf              # NVIDIA OpenACC GPU build
#   ./run.sh amd-omp --varset "thera_amd gfx942" # AMD OpenMP-offload GPU build
#   ./run.sh cpu --no-build                      # skip the build step (use existing exe/)
#   REGRESSION_CASES="rmf rmf-amr" ./run.sh cpu --no-build   # only the named cases (a name that is no case: exit 2)
#   REGRESSION_SHARED_FILE=1 ./run.sh cpu --no-build         # one checkpoint file for all the ranks (#185)
#
# Exits 0 on full pass, non-zero on any case failure. A case fails when its outputs differ from the goldens or when its
# run exits non-zero (a crash or the hard timeout; REGRESSION_ALLOW_MPIRUN_FAILURE=1 downgrades that to a warning).
#
# HDF5 paths, NVF_CC and GPU_ARCH are fobos *variables* resolved from the active
# varset (see the repo `fobos` [varset:*] sections) — they are NOT shell
# environment variables and this harness does not set them. The varset selects
# values, never the compiler: the backend does that. The CPU backend uses
# fobos's default varset; the FNL backend needs `--varset local_nvf` (supplied
# by run-fnl-local.sh) and the AMD backends an AMD varset plus a GPU arch, e.g.
# `--varset "thera_amd gfx942"` (supplied by run-amd-local.sh).
#
# A private Python venv (exe/.regression-venv/, gitignored) is created on
# first run to provide h5py for digest.py.

set -euo pipefail
# The committed regression inputs carry no key that no parser reads (issue #80 P5): enforce it, a stale key stops the case
# (the user default of [IO] unused_keys is error too; the export keeps the harness strict if a default changes, and a
# caller may set it to warn).
export ADAM_UNUSED_KEYS="${ADAM_UNUSED_KEYS:-error}"
# A regression case is tiny: without a cap every case allocates and initializes a block pool that fills 85 % of the node
# (or of the GPU), most of a case's time (#80 P5: PRISM FNL rmf, ~74 s of ~2 min before step 0). The override caps
# [amr] memory_fraction for every case; a caller may set another value. The fraction is of the node memory, so on a
# small machine 5 % leaves the AMR cases fewer blocks than they need (a 16 GB CI runner: 108 blocks per rank, PRISM rmf
# aborts "a rank needs more blocks than it can store"): the cap is 5 %, but at least 2.5 GB of the node (on the WSL box
# and medooza that is 5 %).
if [[ -z "${ADAM_MEMORY_FRACTION:-}" ]]; then
   ADAM_MEMORY_FRACTION=$(awk '/^MemTotal:/ {f = 2.5e6 / $2; if (f < 0.05) f = 0.05; if (f > 0.85) f = 0.85;
                                            printf "%.4f", f; found = 1} END {if (!found) printf "0.05"}' /proc/meminfo 2>/dev/null)
   [[ -n "$ADAM_MEMORY_FRACTION" ]] || ADAM_MEMORY_FRACTION=0.05
fi
export ADAM_MEMORY_FRACTION

# ---------------------------------------------------------------------------
# Argument parsing
# ---------------------------------------------------------------------------
BACKEND="${1:-}"
NO_BUILD=0
VARSET=""
shift || true
while [[ $# -gt 0 ]]; do
   case "$1" in
      --no-build) NO_BUILD=1 ;;
      --varset)
         shift || { echo "ERROR: --varset needs a value" >&2; exit 2; }
         VARSET="$1"
         ;;
      *) echo "ERROR: unknown argument '$1'" >&2; exit 2 ;;
   esac
   shift
done

# GOLDEN_BACKEND selects which golden/<dir> a run is diffed against. It is
# usually the same as BACKEND, but the AMD backends reuse an existing golden:
# they exercise the *same* Fortran code path as an already-anchored backend and
# only swap the compiler/offload runtime, so the committed golden is the correct
# cross-compiler / cross-runtime reference (digest.py tolerances are calibrated
# for exactly this).
case "$BACKEND" in
   cpu)
      MODE="prism-cpu-gnu"
      EXE="exe/adam_prism_cpu"
      GOLDEN_BACKEND="cpu"
      ;;
   fnl)
      MODE="prism-fnl-nvf"
      EXE="exe/adam_prism_fnl"
      GOLDEN_BACKEND="fnl"
      ;;
   amd)
      # AMD CPU backend (amdflang). Same source as prism-cpu-gnu (no _FNL, no
      # offload), so it validates against the committed CPU golden.
      MODE="prism-cpu-amd"
      EXE="exe/adam_prism_cpu"
      GOLDEN_BACKEND="cpu"
      ;;
   amd-omp)
      # AMD GPU backend: OpenMP target offload through the FNL/FUNDAL DEV_OMP
      # path — the same _FNL source as the NVIDIA OpenACC build, so it validates
      # against the committed FNL golden.
      MODE="prism-fnl-omp-amd"
      EXE="exe/adam_prism_fnl"
      GOLDEN_BACKEND="fnl"
      ;;
   *)
      echo "Usage: $0 {cpu|fnl|amd|amd-omp} [--no-build] [--varset <name>]" >&2
      echo "  cpu      gfortran, no offload        (prism-cpu-gnu)" >&2
      echo "  fnl      nvfortran, OpenACC offload  (prism-fnl-nvf,     --varset local_nvf)" >&2
      echo "  amd      amdflang, no offload        (prism-cpu-amd,     --varset thera_amd)" >&2
      echo "  amd-omp  amdflang, OpenMP offload    (prism-fnl-omp-amd, --varset \"thera_amd gfx942\")" >&2
      exit 2
      ;;
esac

# ---------------------------------------------------------------------------
# Backend / varset toolchain guard
# ---------------------------------------------------------------------------
# A varset only binds fobos *variables* ($HDF5_PREFIX, $NVF_CC, $GPU_ARCH) — it
# does NOT switch compiler. The compiler comes from the mode the BACKEND pins.
# So `run.sh fnl --varset thera_amd` still builds prism-fnl-nvf and feeds
# nvfortran flags (-acc, -gpu=$NVF_CC) to an amdflang toolchain, dying in the
# first compile with a wall of driver errors that name neither cause. Catch the
# mismatch here and name the backend the caller actually wanted.
if [[ -n "$VARSET" ]]; then
   varset_family=""
   case " ${VARSET//,/ } " in
      *amd*|*gfx*)                 varset_family="amd" ;;
      *nvf*|*leonardo*|*spacehpc*) varset_family="nvidia" ;;
   esac
   case "$BACKEND" in
      fnl)          backend_family="nvidia" ;;
      amd|amd-omp)  backend_family="amd" ;;
      *)            backend_family="$varset_family" ;;   # cpu: any varset is fine
   esac
   if [[ -n "$varset_family" && "$varset_family" != "$backend_family" ]]; then
      echo "ERROR: backend '$BACKEND' builds $MODE ($backend_family toolchain), but" >&2
      echo "       --varset '$VARSET' is an $varset_family varset. A varset selects values" >&2
      echo "       (\$HDF5_PREFIX/\$NVF_CC/\$GPU_ARCH), never the compiler — the backend does." >&2
      if [[ "$varset_family" == "amd" ]]; then
         echo "       For AMD GPUs (OpenMP target offload) use:  $0 amd-omp --varset '$VARSET'" >&2
         echo "       For AMD CPU-only (amdflang, no offload):   $0 amd --varset '$VARSET'" >&2
      else
         echo "       For NVIDIA GPUs (OpenACC) use:  $0 fnl --varset '$VARSET'" >&2
      fi
      exit 2
   fi
fi

# ---------------------------------------------------------------------------
# Paths and environment checks
# ---------------------------------------------------------------------------
REGRESSION_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$(cd "$REGRESSION_DIR/../../../.." && pwd)" || {
   echo "ERROR: cannot resolve repo root from $REGRESSION_DIR" >&2
   exit 2
}

# REGRESSION_CASES="a b ..." restricts the run to the named cases (e.g. a golden capture of new cases only). A name that
# is not a case directory stops here, before the build: a misspelt filter would otherwise run nothing and pass.
for name in ${REGRESSION_CASES:-}; do
   if [[ ! -f "$REGRESSION_DIR/$name/input.ini" ]]; then
      echo "ERROR: REGRESSION_CASES names '$name', which is not a case in $REGRESSION_DIR" >&2
      exit 2
   fi
done

# GPU race-shape lint gate (issue #26 G1.d): fail the sweep BEFORE any run if a
# forbidden device-code pattern reappears — the gate fires at the first firewall
# run, where FNL development actually happens (no CI GPU runners).
if [[ -z "${REGRESSION_CHILD:-}" ]]; then  # once, in the parent of a REGRESSION_JOBS run
"$REGRESSION_DIR/../../lint/check-gpu-race-shapes.sh"
# Device array-constructor lint gate (issue #157): no variable array constructor in device code (flang heap).
"$REGRESSION_DIR/../../lint/check-device-array-constructors.sh"
# Removed-input-key lint gate (issues #58, #84 E4): no committed PRISM, FLUME or AMR input may carry a removed key.
"$REGRESSION_DIR/../../lint/check-removed-input-keys.sh"
fi

if ! command -v mpirun >/dev/null 2>&1; then
   echo "ERROR: mpirun not on PATH" >&2
   exit 2
fi

# ---------------------------------------------------------------------------
# Digest tooling
# ---------------------------------------------------------------------------
# Regression goldens are field *digests* (digest.py), not raw HDF5 — a full
# checkpoint is ~100 MB/rank and cannot be committed. digest.py needs h5py;
# WSL2 / CI system Python is externally managed, so use a private venv that
# is created on first run and reused thereafter.
DIGEST_PY="$REGRESSION_DIR/digest.py"
if [[ ! -f "$DIGEST_PY" ]]; then
   echo "ERROR: digest.py not found at $DIGEST_PY" >&2
   exit 2
fi

# The venv lives under exe/ — NOT under src/ — on purpose: every tool that
# scans src/ (fobis for the build, formal for the API docs) would otherwise
# pick up the Fortran test fixtures shipped inside numpy/h5py and either
# break the link step or generate junk doc pages. exe/ is already gitignored
# and ignored by those tools, so one location keeps the venv invisible to
# all of them.
VENV_DIR="$REPO_ROOT/exe/.regression-venv"
VENV_PY="$VENV_DIR/bin/python"
if [[ ! -x "$VENV_PY" ]]; then
   echo ">> creating digest venv at $VENV_DIR"
   python3 -m venv "$VENV_DIR"
   "$VENV_DIR/bin/pip" install --quiet --upgrade pip
   "$VENV_DIR/bin/pip" install --quiet h5py numpy
fi
if ! "$VENV_PY" -c 'import h5py, numpy' 2>/dev/null; then
   echo ">> repairing digest venv (h5py/numpy import failed)"
   "$VENV_DIR/bin/pip" install --quiet h5py numpy
fi

# ---------------------------------------------------------------------------
# Build (skippable)
# ---------------------------------------------------------------------------
cd "$REPO_ROOT"

if [[ $NO_BUILD -eq 0 ]]; then
   build_args=(build --mode "$MODE")
   if [[ -n "$VARSET" ]]; then
      build_args+=(--varset "$VARSET")
   fi
   echo ">> building: fobis ${build_args[*]}"
   fobis "${build_args[@]}"
fi

if [[ ! -x "$EXE" ]]; then
   echo "ERROR: executable $EXE not found after build" >&2
   exit 2
fi
EXE_ABS="$REPO_ROOT/$EXE"

# Stale-executable guard: the build step can exit 0 without relinking (e.g. an nvfortran internal compiler error in a
# parallel forced build, measured on the WSL box: the suite then ran the previous binary and reported green). Refuse to
# run when any source the executable is built from is newer than it: the common library (plus the backend library,
# src/lib/fnl for the FNL executable), the third-party code, and this application's common/ plus the backend
# directory named by the executable (adam_prism_cpu -> cpu/, adam_prism_fnl -> fnl/; other applications' and other
# backends' sources do not enter it). Also guards --no-build runs.
backend_dir="${EXE##*_}"
source_dirs=("$REPO_ROOT/src/lib/common" "$REPO_ROOT/src/third_party" "$REPO_ROOT/src/app/prism/common" \
             "$REPO_ROOT/src/app/prism/$backend_dir")
[[ -d "$REPO_ROOT/src/lib/$backend_dir" ]] && source_dirs+=("$REPO_ROOT/src/lib/$backend_dir")
stale_sources="$(find "${source_dirs[@]}" \( -name '*.F90' -o -name '*.f90' -o -name '*.inc' \) \
                      -newer "$EXE_ABS" -print 2>/dev/null || true)"
if [[ -n "$stale_sources" ]]; then
   echo "ERROR: $EXE is older than $(wc -l <<< "$stale_sources") of its sources; rebuild it (check the build log) first:" >&2
   head -n 5 <<< "$stale_sources" | sed "s|^$REPO_ROOT/|   |" >&2
   exit 2
fi

# Device heap-call gate (issue #184): the nvfortran FNL executable calls no malloc/free in its device code (nvfortran's
# heap temporaries of `alpha = alpha(1)` and of array expression actuals). Once, in the parent; not the AMD builds.
if [[ "$BACKEND" == "fnl" && -z "${REGRESSION_CHILD:-}" ]]; then
   "$REPO_ROOT/src/tests/lint/check-device-heap-calls.sh" "$EXE_ABS"
fi

# REGRESSION_JOBS > 1 (issue #80 P5): the selected cases run concurrently, each a child of this script restricted to it
# (src/tests/regression-dispatch.sh: one GPU group per worker on fnl).
if [[ "${REGRESSION_JOBS:-1}" -gt 1 && -z "${REGRESSION_CHILD:-}" ]]; then
   selected=()
   for case_dir in "$REGRESSION_DIR"/*/; do
      case_name="$(basename "$case_dir")"
      [[ "$case_name" == "golden" || ! -f "$case_dir/input.ini" ]] && continue
      if [[ -n "${REGRESSION_CASES:-}" && " $REGRESSION_CASES " != *" $case_name "* ]]; then continue; fi
      selected+=("$case_name")
   done
   source "$REPO_ROOT/src/tests/regression-dispatch.sh"
   set +e
   regression_dispatch "$REGRESSION_DIR/run.sh" "$BACKEND" "${selected[@]}"
   exit $?
fi

# ---------------------------------------------------------------------------
# Run every regression case
# ---------------------------------------------------------------------------
fail_count=0
pass_count=0
skip_count=0
declare -a failed_cases=()

for case_dir in "$REGRESSION_DIR"/*/; do
   case_name="$(basename "$case_dir")"
   # Skip non-case directories (golden refs aren't cases)
   [[ "$case_name" == "golden" ]] && continue
   [[ -f "$case_dir/input.ini" ]] || { skip_count=$((skip_count + 1)); continue; }
   if [[ -n "${REGRESSION_CASES:-}" && " $REGRESSION_CASES " != *" $case_name "* ]]; then continue; fi

   # A case with no golden/<backend>/ is not a regression anchor yet: it has
   # nothing to diff against, and running it can hang/OOM the whole sweep (e.g.
   # an in-progress N>1 case), taking down committed cases that sort after it.
   # So SKIP goldenless cases by default. To run one anyway — the initial
   # golden-capture workflow — set REGRESSION_RUN_GOLDENLESS=1, which runs the
   # case and produces work-<backend>/digest.txt for promotion into golden/.
   golden_dir="${case_dir%/}/golden/$GOLDEN_BACKEND"
   if [[ ! -d "$golden_dir" ]]; then
      if [[ "${REGRESSION_RUN_GOLDENLESS:-0}" == "1" ]]; then
         echo "!! [$case_name/$BACKEND] no golden at $golden_dir — running anyway"
         echo "   (REGRESSION_RUN_GOLDENLESS=1; initial golden-capture mode)"
      else
         echo ">> [$case_name/$BACKEND] no golden at $golden_dir — skipping case"
         echo "   (set REGRESSION_RUN_GOLDENLESS=1 to run it for initial golden capture)"
         skip_count=$((skip_count + 1))
         continue
      fi
   fi

   # The checkpoint file prefix(es). PRISM also writes a restart dump
   # (restart_basename) which is NOT a regression checkpoint and must be
   # excluded from the digest — filter strictly on output_basename.
   #
   # Multi-realm (Phase D) regression cases use a forest manifest at
   # input.ini that points at per-realm INIs (e.g. realm_1.ini, realm_2.ini),
   # each with its own output_basename. Collect every output_basename from
   # the case directory's .ini files so the produced-h5 glob covers all
   # realms.
   output_basenames=()
   while IFS= read -r ob; do
      [[ -n "$ob" ]] && output_basenames+=("$ob")
   done < <(sed -n -E 's/^[[:space:]]*output_basename[[:space:]]*=[[:space:]]*([^[:space:];]+).*/\1/p' \
                      "$case_dir"/*.ini)
   if [[ ${#output_basenames[@]} -eq 0 ]]; then
      echo "FAIL [$case_name/$BACKEND] could not parse output_basename from any .ini in $case_dir"
      fail_count=$((fail_count + 1))
      failed_cases+=("$case_name")
      continue
   fi

   workdir="$case_dir/work-$BACKEND"
   rm -rf "$workdir"
   mkdir -p "$workdir"
   # Copy every .ini from the case directory (input.ini plus any per-realm
   # INIs the manifest references). The PRISM driver auto-detects whether
   # input.ini is a manifest or a single-realm config.
   cp "$case_dir"/*.ini "$workdir/"
   # REGRESSION_SHARED_FILE=1: every checkpoint is one HDF5 file for all the ranks ([IO] shared_file, issue #185), set in
   # the run directory's copies of the inputs; the goldens are those of the per-rank files (digest.py reads both alike)
   if [[ "${REGRESSION_SHARED_FILE:-0}" == "1" ]]; then
      sed -i -E 's/^[[:space:]]*\[IO\][[:space:]]*$/[IO]\nshared_file = .true./' "$workdir"/*.ini
   fi

   echo
   echo "============================================================"
   echo "== [$case_name/$BACKEND] running"
   echo "============================================================"
   # Run the case, tolerant of a hung MPI/GPU finalize. On the GPU-aware-MPI
   # backends (fnl, amd-omp) the ROCm/UCX teardown can deadlock in MPI_Finalize
   # *after* the run is otherwise complete (all checkpoints and residuals
   # flushed). A hung/non-zero mpirun must NOT abort the sweep — the
   # digest/residual comparison below is the real pass/fail gate (a genuinely
   # failed run leaves no/partial checkpoints and fails there). Output goes to
   # work-<backend>/run.log, mirrored live.
   #
   # Two bounds on a hung finalize:
   #   * end-of-run marker detector (REGRESSION_TEARDOWN_DETECT, default 1; 0
   #     disables). The forest driver prints "ADAM run complete ..." to stdout
   #     right before the process-global MPI_Finalize, once every realm has
   #     flushed its IO. When that line appears the simulation is provably done,
   #     so we give it REGRESSION_TEARDOWN_GRACE seconds (default 15) to exit
   #     cleanly and then terminate a still-alive process (the finalize
   #     deadlock). This keys on an explicit completion signal, so it never
   #     fires during the long silent GPU-JIT phase at init.
   #   * REGRESSION_MPIRUN_TIMEOUT (seconds, default 300; 0 disables) — the hard
   #     backstop for a hang that never reaches the marker (e.g. a crash/stall
   #     before end-of-run).
   mpirun_timeout="${REGRESSION_MPIRUN_TIMEOUT:-300}"
   teardown_detect="${REGRESSION_TEARDOWN_DETECT:-1}"
   teardown_grace="${REGRESSION_TEARDOWN_GRACE:-15}"
   mpirun_cmd=(mpirun -np 2 "$EXE_ABS")
   if [[ "$mpirun_timeout" != "0" ]]; then
      mpirun_cmd=(timeout --signal=TERM --kill-after=30s "$mpirun_timeout" "${mpirun_cmd[@]}")
   fi
   pushd "$workdir" >/dev/null
   t0=$(date +%s)
   : >run.log
   set +e
   "${mpirun_cmd[@]}" >run.log 2>&1 &
   run_pid=$!
   tail -n +1 -f --pid="$run_pid" run.log 2>/dev/null &   # live console mirror
   tail_pid=$!
   detector_pid=""
   if [[ "$teardown_detect" != "0" ]]; then
      (
         while kill -0 "$run_pid" 2>/dev/null; do
            sleep 3
            if grep -q 'ADAM run complete' run.log 2>/dev/null; then
               sleep "$teardown_grace"   # let a clean run finalize on its own first
               if kill -0 "$run_pid" 2>/dev/null; then
                  echo "[detector] end-of-run marker seen; still alive after ${teardown_grace}s — terminating hung MPI_Finalize" >>run.log
                  # timeout forwards TERM to the launcher (same path as its own
                  # expiry); follow with a delayed KILL since --kill-after only
                  # applies to timeout's clock, not a forwarded signal.
                  kill -TERM "$run_pid" 2>/dev/null
                  ( sleep 30 ; kill -KILL "$run_pid" 2>/dev/null ) &
               fi
               exit 0
            fi
         done
      ) &
      detector_pid=$!
   fi
   wait "$run_pid"
   mpirun_rc=$?
   [[ -n "$detector_pid" ]] && { kill "$detector_pid" 2>/dev/null ; wait "$detector_pid" 2>/dev/null ; }
   kill "$tail_pid" 2>/dev/null ; wait "$tail_pid" 2>/dev/null
   set -e
   t1=$(date +%s)
   detector_fired=0
   grep -q '^\[detector\]' run.log 2>/dev/null && detector_fired=1
   popd >/dev/null
   # A run that exits non-zero fails the case even when its outputs match: a crash after the last checkpoint (e.g. hcoll
   # segfaulting in MPI_Finalize on medooza's compute nodes, exit 139) passed unseen before. The outputs are still
   # compared, for the report. Exempt: the detector's own termination of a hung finalize (above). Downgrade to a warning
   # with REGRESSION_ALLOW_MPIRUN_FAILURE=1 on an environment whose crash is known.
   mpirun_failure=""
   if [[ "$detector_fired" -eq 1 ]]; then
      echo ">> [$case_name/$BACKEND] run complete; hung MPI_Finalize terminated after ${teardown_grace}s — continuing to digest"
   elif [[ "$mpirun_rc" -eq 124 ]]; then
      mpirun_failure="mpirun hit the ${mpirun_timeout}s hard timeout"
   elif [[ "$mpirun_rc" -ne 0 ]]; then
      mpirun_failure="mpirun exited non-zero ($mpirun_rc)"
   fi
   if [[ -n "$mpirun_failure" ]]; then
      echo ">> [$case_name/$BACKEND] $mpirun_failure — continuing to digest the produced output"
   fi
   echo ">> [$case_name/$BACKEND] runtime: $((t1 - t0))s"

   # ----- Compare outputs against golden -----
   # Two committed references per case (see README "Reference data"):
   #   golden/<backend>/digest.txt          — field digest of every HDF5 checkpoint
   #   golden/<backend>/*-residuals.dat     — per-iteration residuals log (byte-exact)
   case_failed=0

   # Always (re)compute the produced digest, even with no golden — during
   # initial setup this is what gets copied into golden/. Only the
   # output_basename checkpoints are digested; the restart dump is excluded.
   # For multi-realm cases we glob across every realm's output_basename.
   # Match ONLY `<output_basename>-<step>-proc<rank>.h5`, or `<output_basename>-<step>.h5` with [IO] shared_file (#185,
   # src/tests/common/checkpoints.py). A bare prefix glob
   # also catches the restart dump whenever restart_basename extends
   # output_basename (as rmf-fwl's once did), and that file carries no step
   # index for digest.py to key on. Filter on the full checkpoint shape so the
   # exclusion is structural rather than a naming convention.
   shopt -s nullglob
   produced_h5=()
   for ob in "${output_basenames[@]}"; do
      for h5 in "$workdir/$ob"-*.h5; do
         [[ "$(basename "$h5")" =~ -[0-9]+(-proc[0-9]+)?\.h5$ ]] || continue
         produced_h5+=("$h5")
      done
   done
   shopt -u nullglob
   if [[ ${#produced_h5[@]} -eq 0 ]]; then
      echo "FAIL [$case_name/$BACKEND] no '*-*.h5' checkpoints produced for any of: ${output_basenames[*]}"
      case_failed=1
   else
      if ! "$VENV_PY" "$DIGEST_PY" write "$workdir/digest.txt" "${produced_h5[@]}" --case-dir "$case_dir"; then
         echo "FAIL [$case_name/$BACKEND] digest computation failed"
         case_failed=1
      fi
   fi

   if [[ -d "$golden_dir" ]]; then
      # Field digest comparison (tolerance-aware; see digest.py).
      golden_digest="$golden_dir/digest.txt"
      if [[ ! -f "$golden_digest" ]]; then
         echo "FAIL [$case_name/$BACKEND] golden digest missing: $golden_digest"
         case_failed=1
      elif [[ -f "$workdir/digest.txt" ]]; then
         if ! "$VENV_PY" "$DIGEST_PY" compare "$workdir/digest.txt" "$golden_digest"; then
            echo "FAIL [$case_name/$BACKEND] field digest mismatch"
            case_failed=1
         fi
      fi
      # Residuals log (line-by-line text diff).
      shopt -s nullglob
      for residuals_golden in "$golden_dir"/*-residuals.dat; do
         fname="$(basename "$residuals_golden")"
         produced="$workdir/$fname"
         if [[ ! -f "$produced" ]]; then
            echo "FAIL [$case_name/$BACKEND] missing residuals: $fname"
            case_failed=1
            continue
         fi
         # Tolerance-based residuals comparison: bit-exact diff is too strict
         # for cross-runner CI (different x86 microarchitectures, MPI rank
         # allocations, libm versions produce last-digit roundoff). Uses the
         # same (rtol, atol) as digest.py compare — calibrated for cross-
         # compiler runs. See digest.py header for tolerance rationale.
         if ! "$VENV_PY" "$DIGEST_PY" compare-residuals "$produced" "$residuals_golden"; then
            echo "FAIL [$case_name/$BACKEND] residuals differ: $fname"
            case_failed=1
         fi
      done
      shopt -u nullglob
   fi

   # --- β cross-config invariant (issue #18) ---
   # The rmf-2realm-stagesync case exercises β (stage-coincident seam fill)
   # on a geometry whose union is bit-aligned with the single-realm rmf
   # case. β's design oracle is: under same-K + same-physics + same-ODE +
   # different/identical spatial operators, the multi-realm digest must
   # match the monolithic single-realm digest within the usual tolerance
   # (per-block metadata `dxdydz`, `origin`, `time_iteration` differ by
   # block-count scaling and are auto-downgraded to SKIP_METADATA by
   # digest.py). Enforced here as a continuously-checked invariant
   # (hardcoded for this single case; if a second case ever needs cross-
   # config equivalence, generalise to a per-case `equiv_to` annotation).
   if [[ "$case_name" == "rmf-2realm-stagesync" && -f "$workdir/digest.txt" ]]; then
      rmf_golden="${REGRESSION_DIR}/rmf/golden/${GOLDEN_BACKEND}/digest.txt"
      if [[ ! -f "$rmf_golden" ]]; then
         echo "FAIL [$case_name/$BACKEND] β cross-config oracle: missing single-realm reference $rmf_golden"
         case_failed=1
      elif ! "$VENV_PY" "$DIGEST_PY" compare "$workdir/digest.txt" "$rmf_golden"; then
         echo "FAIL [$case_name/$BACKEND] β cross-config oracle: digest does not match single-realm rmf golden (issue #18)"
         case_failed=1
      else
         echo ">> [$case_name/$BACKEND] β cross-config oracle: matches single-realm rmf golden"
      fi
   fi

   if [[ -n "$mpirun_failure" ]]; then
      if [[ "${REGRESSION_ALLOW_MPIRUN_FAILURE:-0}" == "1" ]]; then
         echo "WARN [$case_name/$BACKEND] $mpirun_failure (allowed by REGRESSION_ALLOW_MPIRUN_FAILURE=1)"
      else
         echo "FAIL [$case_name/$BACKEND] $mpirun_failure, see $workdir/run.log"
         case_failed=1
      fi
   fi

   if [[ $case_failed -eq 0 ]]; then
      echo "PASS [$case_name/$BACKEND]"
      pass_count=$((pass_count + 1))
   else
      fail_count=$((fail_count + 1))
      failed_cases+=("$case_name")
   fi
done

# ---------------------------------------------------------------------------
# Summary
# ---------------------------------------------------------------------------
echo
echo "============================================================"
echo "== Summary [$BACKEND]"
echo "============================================================"
echo "PASS: $pass_count"
echo "FAIL: $fail_count"
echo "SKIP: $skip_count"
if [[ $fail_count -gt 0 ]]; then
   echo "Failed cases: ${failed_cases[*]}"
   exit 1
fi
exit 0
