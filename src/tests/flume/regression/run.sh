#!/usr/bin/env bash
# FLUME regression harness (issue #35, P8): runs every regression case under one backend (cpu or fnl) and compares the
# produced outputs against committed golden references. A copy of the PRISM harness (src/tests/prism/regression/run.sh)
# that reuses its digest.py unchanged.
#
# Three references per case (raw HDF5 checkpoints are NOT committed):
#   golden/<backend>/digest.txt                     per-variable field digest of every checkpoint (digest.py)
#   golden/<backend>/*-residuals.dat                per-iteration residuals log
#   golden/<backend>/*-conservation_history.dat     per-iteration volume integrals of the conservative variables
#   golden/<backend>/*-turbulence_history.dat       the same for the turbulence integrals, when a case writes them (#119)
#   golden/<backend>/*-divb_history.dat             the div(B) and D_flux norms, when a golden holds them (#132): compared
#                                                   with an absolute floor of 1e-12 instead of 1e-3 (the norms are
#                                                   1e-6..1e-4, every value would pass the default floor)
# The two logs are compared with digest.py compare-residuals (header verbatim, integer columns exact, float columns
# within the digest tolerances).
#
# Usage:
#   ./run.sh cpu                       # build flume-cpu-gnu and flume-cpu-gnu-fft (default varset), run, diff
#   ./run.sh fnl --varset local_nvf    # build flume-fnl-nvf and flume-fnl-nvf-fft, run, diff (see run-fnl-local.sh)
#   ./run.sh cpu --no-build            # skip the build step (use existing exe/)
#   REGRESSION_CASES="rj2a-x brio-wu" ./run.sh cpu --no-build   # only the named cases
#   REGRESSION_SHARED_FILE=1 ./run.sh cpu --no-build             # one checkpoint file for all the ranks (#185)
#
# Exits 0 on full pass, non-zero on any case failure. A case fails when its outputs differ from the goldens or when its
# run exits non-zero (a crash or the hard timeout; REGRESSION_ALLOW_MPIRUN_FAILURE=1 downgrades that to a warning).
#
# Two executables per backend: the plain one, and the FFT one (`-fft` mode: FFTW on cpu, cuFFT on fnl) that every case
# with `self_gravity = .true.` runs on, since every self-gravity solve (the multigrid's coarsest level included) needs it
# (issue #81, P6). The cpu FFT build links -lfftw3 (libfftw3-dev).
#
# Cases (the input.ini of each is a frozen copy of a verification input; the verification oracles live in
# src/tests/flume/verification and assert the physics, this suite only detects changes):
#   sod-x, sod-y, sod-z      V1 Sod shock tube along each direction, WENO-5 characteristic, SSP-33, fast path
#   vortex-periodic          V2 isentropic vortex, periodic quadtree, SSP-54, 100 steps
#   vortex-rk3               vortex-periodic on the low-storage runge-kutta-3 at CFL 0.8, the only low-storage case
#                            (#95, P4); the digest rejects the same run on SSP-54
#   amr-periodic-reflux      V3 init-time AMR, 2:1 faces on every side of the refined octant, reflux, staged path
#   amr-periodic-reflux-stage  amr-periodic-reflux with reflux_cadence = stage, the per-stage reflux (issue #81, P5c)
#   shock-cylinder-ib        V6 Mach 2 shock over a cylinder, immersed boundary, solid AMR marker, 120 steps
#   sod-2realm               sod-x split in two realms at the diaphragm, mirror seam, beta cadence (issue #37); a forest
#                            manifest (input.ini) plus one INI per realm; equivalent_to sod-x
#   sod-amr                  sod-x (ni 48) with x > 0.75 refined: a 2:1 face crossed by the shock, reflux
#   sod-amr-2realm           sod-amr split in two realms, realm 2 refined: intra-realm AMR and inter-realm seam faces
#                            in one flux register (issue #37); equivalent_to sod-amr
#   sod-amr-refined          sod-amr split at its 2:1 face into a coarse and a fine realm, `coupling = refined`: the 2:1
#                            inter-realm seam ghosts and reflux (issue #52); equivalent_to sod-amr
#   sod-2realm-blocks        sod-2realm with realm 2 on blocks twice as large (same cells): seam blocks that do not line
#                            up, each realm-2 skin scattered into 4 register faces (issue #51); equivalent_to sod-x
#   orszag-tang              MV-12 Orszag-Tang, MHD + GLM, periodic 64^2, SSP-54, 100 steps (issue #41, M2-P6a)
#   rotor                    MV-13 rotor, MHD + GLM, outflow 64^2, SSP-54, 100 steps (issue #41, M2-P6b)
#   field-loop               MV-9 field loop, MHD + GLM, periodic 64x32, w = 1, SSP-54, 100 steps (issue #41, M2-P6c)
#   rotated-shock-tube       MV-8 Ryu-Jones 1a at tan^-1 2, MHD + GLM, periodic 64^2, SSP-54, 100 steps (M2-P6d)
#   rj2a-x, rj2a-y, rj2a-z   MV-4 Ryu-Jones 2a along each direction, MHD, no cleaning, N = 128, t = 0.2 (M2-P8)
#   rj2a-2realm              rj2a-x split in two realms at the diaphragm (mhd/multirealm/make_split.py, MV-14);
#                            equivalent_to rj2a-x
#   rj2a-2realm-alpha        rj2a-2realm with the lagged (alpha, end_of_step) seam cadence (#113): the time integrator's
#                            copy of the end-of-step seam ghosts into its stages (SELAH M7, #132)
#   orszag-tang-dflux        orszag-tang with [diagnostics] divb_flux, final state digested: the D_flux diagnostic on the
#                            time integrator's registers between steps, its div(B) history compared (#132 rule 3)
#   strat2d-amr-balanced     the well-balanced mode on 2:1 seams with a pressure pulse, 20 steps (GV-8 of
#                            verification/gravity): the equilibrium residual on the time integrator's register (#132)
#   brio-wu                  Brio-Wu shock tube, MHD + GLM, N = 128, t = 0.1 (verification/mhd/riemann)
#   glm-pulse                MV-3 GLM pulse, periodic x, N = 128, t = 0.3: the psi / B_n telegraph system
#   uniform-amr-mhd          MV-2 uniform MHD state (rho, u, p, B) across the V3 2:1 patch, GLM, 10 steps
#   sod-hllc                 sod-x on weno-riemann, HLLC, characteristic, 6th-order correction (issue #47, M3-P6)
#   rj2a-hlld                rj2a-x on weno-riemann, HLLD, characteristic, 6th-order correction (M3-P6)
#   orszag-tang-eglm         orszag-tang with EGLM cleaning, splitting scheme, 100 steps (M3-P6)
#   blast-limiter            Balsara-Spicer blast 64^2, EGLM, splitting scheme with the positivity limiter, 100 steps;
#                            the limited runs are not bitwise across backends, each backend has its own golden (M3-P6)
#   blast3d-limiter          the same blast as a sphere on 32^3 (octree, 64 blocks), 40 steps: the 3-D paths of EGLM and of
#                            the limiter; same host memory as the 2-D cases (18 GB CPU, 10 GB host + 10 GB GPU on FNL, M3-P6)
#   blast-amr-limiter        blast-limiter with the block [0.5, 0.75]^2 refined 2:1 (two seams across the blast centre),
#                            100 steps: the limiter's per-stage seam flux synchronisation and the ghost positivity blend
#                            (issue #50); per-backend goldens
#   shear-viscous            VV-1 diagonal shear wave, 48^2, mu = 0.01, order 4, t = 0.05 (issue #65, M4-P6): the viscous
#                            face kernels with their cross terms and the diffusive time-step limit
#   couette                  VV-3 compressible Couette flow, isothermal and moving no-slip walls, t = 0.05 (M4-P6)
#   becker-shock             VV-4 Becker's viscous shock, Mach 2, 64 cells, t = 0.01: nonlinear viscous and heat fluxes
#   alfven-resistive         VV-5 visco-resistive Alfven wave at 45 degrees, MHD-GLM, mu and eta, 32^2, t = 0.05 (M4-P6)
#   seam-viscous-amr         VV-7 Alfven wave A = 0.01, MHD-GLM with mu and eta, 48^2 with the centre refined 2:1, t = 0.02:
#                            the dissipative fluxes through the reflux (M4-P6); per-backend goldens, as every M4 case
#   vortex-regrid            runtime AMR (issue #74, M5-P5): the vortex on a periodic quadtree, levels 1-3, a Loehner
#                            marker, a regrid every 5 steps, 100 steps, 6 regrids: marking, conservative prolongation,
#                            restriction, redistribution and the flux register rebuilt at each regrid; per-backend goldens
#   field-loop-regrid        runtime AMR on MHD: the GLM field loop tracked from 64x32 to 128x64 (gradient OR Loehner
#                            with floor), 150 steps, 10 regrids; per-backend goldens
#   kolmogorov-channel       runtime AMR by the local Kolmogorov resolution r = h/eta (mode 7, #133): a 2-D laminar
#                            channel, anisotropic cells, a regrid every 5 steps, 10 steps, 2 regrids; per-backend goldens
#   selfgravity-jeans        self-gravity, FFT solver: the unstable Jeans mode at amplitude 1e-2, 32^2, 20 steps (#81)
#   selfgravity-amr-stage    selfgravity-jeans with the central box refined 2:1: the multigrid solver, the seam gravity
#                            work in the reflux, reflux_cadence = stage (#81)
#   selfgravity-star         self-gravity, isolated boundaries: the n = 1 polytrope in a closed box, 16^3, 20 steps (#81)
#   selfgravity-star-amr     isolated self-gravity on AMR (the multigrid's James step): the collapsing polytrope of radius
#                            0.3, the box [-1/2,1/2]^3 refined over 32^3, per-stage reflux, 20 steps (#87)
#   sod-ps                   passive scalars: sod-x with passive_scalars = 2, s1 = s2 = 1 left and 0 right (#92, P3);
#                            per-backend goldens
#   radiative-shock          radiative cooling: two streams at the cooling floor collide, 100 cells to t = 1, Lambda =
#                            0.18 (T / 0.1)^1.5 (#93, P3); per-backend goldens
#   noh-de                   dual energy: the cold planar Noh shock (Mach 845) with physical_model = euler-de, 50 cells,
#                            t = 0.6: the advected entropy and its floor, which acts every step (#91, P4); per-backend
#                            goldens
#   sinks-shu                sink particles: the overdense singular isothermal sphere with a seed sink, 16^3, 30 steps:
#                            the deposit, the gather, threshold accretion, the kick-drift-kick (#94, P4); per-backend
#                            goldens
#   tgv-small                the compressible Taylor-Green vortex with the turbulence history, 16^3, M 0.4, 20 steps
#                            (#119, T0.2); per-backend goldens
#   sod-weno1, sod-weno3, sod-weno7, sod-weno9  sod-x at weno-u-1/3/7/9 (ngc 4 and 5 for the last two): the face kernels of
#                            every stencil width (#139, S0); per-backend goldens
#   sod-hllc-weno7           sod-hllc at weno-u-7, ngc 4: the interpolation kernels with the weights ratio at S = 4 (#139)
#   tgv-hybrid               tgv-small on scheme_space = hybrid-kep-weno: the KEEP-PE flux and the Ducros sensor (#139)
#   sod-amr-weno6            sod-amr with seam_ghost_fill = seam_restriction = weno6, nj = nk = 6: the nonlinear 2:1 seam
#                            transfer (#139)
#   sod-amr-troubled         sod-amr with reflux_policy = troubled: the seam WENO-5 sensor (#139)
#   sod-hll                  sod-hllc with riemann_solver = hll: HLL, which no other case runs (#167, D3 B)
#   sod-hllc-de-ps           sod-hllc with euler-de and passive_scalars = 2: HLLC at width 10 (#167, D3 B)
#   iso-collide-hll, baro-collide-hll  iso/baro-collide-hllc with riemann_solver = hll: RUTH's barotropic HLL under the
#                            isothermal and the tabulated gas (#176, 1.2)
#   baro-collide-llf         baro-collide-hllc with riemann_solver = llf: the barotropic LLF with a table (#176, 1.2)
#   rj2a-glm-hll, rj2a-eglm-llf  rj2a-hlld with GLM and HLL, with EGLM and LLF: RUTH's frame_hll, hll_select, frame_llf
#                            and the GLM and EGLM wrappers of ruth_mhd_solvers (#176, 1.3)
#   blast-limiter-none       blast-limiter without cleaning: the ideal-MHD positivity backbone ruth_mhd_backbone_flux
#                            (#176, 1.3); per-backend goldens
#   iso-mhd-tube2-llf, iso-mhd-tube2-glm-hll  iso-mhd-tube2 on weno-riemann, LLF without cleaning and HLL with GLM: the
#                            private cores of ruth_mhd_baro (#176, 1.3)
#   iso-mhd-tube2-limiter    iso-mhd-tube2 with positivity_limiter = cell: ruth_mhd_baro_backbone_flux (#176, 1.3);
#                            per-backend goldens
#
# A private Python venv (exe/.regression-venv/, gitignored) is created on first run to provide h5py for digest.py.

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
      *) echo "ERROR: unknown argument '$1' (accepted: --no-build, --varset <name>)" >&2; exit 2 ;;
   esac
   shift
done

case "$BACKEND" in
   cpu)
      MODE="flume-cpu-gnu"
      EXE="exe/adam_flume_cpu"
      EXE_FFT="exe/adam_flume_cpu_fft"
      ;;
   fnl)
      MODE="flume-fnl-nvf"
      EXE="exe/adam_flume_fnl"
      EXE_FFT="exe/adam_flume_fnl_fft"
      ;;
   *)
      echo "Usage: $0 {cpu|fnl} [--no-build] [--varset <name>]" >&2
      exit 2
      ;;
esac

# ---------------------------------------------------------------------------
# Paths and environment checks
# ---------------------------------------------------------------------------
REGRESSION_DIR="$(cd "$(dirname "$0")" && pwd)"
REPO_ROOT="$(cd "$REGRESSION_DIR/../../../.." && pwd)" || {
   echo "ERROR: cannot resolve repo root from $REGRESSION_DIR" >&2
   exit 2
}

# The lints run once, in the parent of a REGRESSION_JOBS run (its children skip them).
if [[ -z "${REGRESSION_CHILD:-}" ]]; then
# GPU race-shape lint gate (issue #26 G1.d): the check scans all of src/, FLUME device code included.
"$REPO_ROOT/src/tests/lint/check-gpu-race-shapes.sh"
# Device array-constructor lint gate (issue #157): no variable array constructor in device code (flang heap).
"$REPO_ROOT/src/tests/lint/check-device-array-constructors.sh"
# Removed-input-key lint gate (issues #58, #84 E4): no committed input may carry a section or key no parser reads.
"$REPO_ROOT/src/tests/lint/check-removed-input-keys.sh"
fi

if ! command -v mpirun >/dev/null 2>&1; then
   echo "ERROR: mpirun not on PATH" >&2
   exit 2
fi

# ---------------------------------------------------------------------------
# Digest tooling: the PRISM digest.py, reused unchanged (FLUME checkpoints share the block_*-proc*-<var> dataset layout
# and the <basename>-<step>-proc<rank>.h5 file names). The venv lives under exe/, not src/, so that fobis and formal
# never scan the Fortran fixtures shipped inside numpy/h5py (see the PRISM harness).
# ---------------------------------------------------------------------------
DIGEST_PY="$REPO_ROOT/src/tests/prism/regression/digest.py"
if [[ ! -f "$DIGEST_PY" ]]; then
   echo "ERROR: digest.py not found at $DIGEST_PY" >&2
   exit 2
fi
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
   for mode in "$MODE" "$MODE-fft"; do
      build_args=(build --mode "$mode")
      if [[ -n "$VARSET" ]]; then
         build_args+=(--varset "$VARSET")
      fi
      echo ">> building: fobis ${build_args[*]}"
      fobis "${build_args[@]}"
   done
fi

for exe in "$EXE" "$EXE_FFT"; do
   if [[ ! -x "$exe" ]]; then
      echo "ERROR: executable $exe not found after build" >&2
      exit 2
   fi
done
EXE_ABS="$REPO_ROOT/$EXE"
EXE_FFT_ABS="$REPO_ROOT/$EXE_FFT"

# Stale-executable guard: the build step can exit 0 without relinking (e.g. an nvfortran internal compiler error in a
# parallel forced build, measured on the WSL box: the suite then ran the previous binary and reported green). Refuse to
# run when any source the executable is built from is newer than it: the common library (plus the backend library,
# src/lib/fnl for the FNL executable), the third-party code, and this application's common/ plus the backend
# directory named by the executable (adam_flume_cpu -> cpu/, adam_flume_fnl -> fnl/; other applications' and other
# backends' sources do not enter it). Also guards --no-build runs.
# The FFT executable shares the sources (adam_flume_cpu_fft -> cpu/).
backend_dir="${EXE##*_}"
source_dirs=("$REPO_ROOT/src/lib/common" "$REPO_ROOT/src/third_party" "$REPO_ROOT/src/app/flume/common" \
             "$REPO_ROOT/src/app/flume/$backend_dir")
[[ -d "$REPO_ROOT/src/lib/$backend_dir" ]] && source_dirs+=("$REPO_ROOT/src/lib/$backend_dir")
for exe in "$EXE" "$EXE_FFT"; do
   stale_sources="$(find "${source_dirs[@]}" \( -name '*.F90' -o -name '*.f90' -o -name '*.inc' \) \
                         -newer "$REPO_ROOT/$exe" -print 2>/dev/null || true)"
   if [[ -n "$stale_sources" ]]; then
      echo "ERROR: $exe is older than $(wc -l <<< "$stale_sources") of its sources; rebuild it (check the build log) first:" >&2
      head -n 5 <<< "$stale_sources" | sed "s|^$REPO_ROOT/|   |" >&2
      exit 2
   fi
done

# Device heap-call gate (issue #184): the FNL executables this sweep runs call no malloc/free in their device code
# (nvfortran's heap temporaries of `alpha = alpha(1)` and of array expression actuals). Once, in the parent.
if [[ "$BACKEND" == "fnl" && -z "${REGRESSION_CHILD:-}" ]]; then
   "$REPO_ROOT/src/tests/lint/check-device-heap-calls.sh" "$EXE_ABS" "$EXE_FFT_ABS"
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
   [[ -f "$case_dir/input.ini" ]] || { skip_count=$((skip_count + 1)); continue; }
   # REGRESSION_CASES="a b ..." restricts the run to the named cases (e.g. golden capture of new cases only).
   if [[ -n "${REGRESSION_CASES:-}" && " $REGRESSION_CASES " != *" $case_name "* ]]; then continue; fi

   # A case with no golden/<backend>/ is not a regression anchor yet: skip it, unless REGRESSION_RUN_GOLDENLESS=1 (the
   # initial golden-capture workflow, which produces work-<backend>/ for promotion into golden/).
   golden_dir="${case_dir%/}/golden/$BACKEND"
   if [[ ! -d "$golden_dir" ]]; then
      if [[ "${REGRESSION_RUN_GOLDENLESS:-0}" == "1" ]]; then
         echo "!! [$case_name/$BACKEND] no golden at $golden_dir — running anyway (REGRESSION_RUN_GOLDENLESS=1)"
      else
         echo ">> [$case_name/$BACKEND] no golden at $golden_dir — skipping case"
         echo "   (set REGRESSION_RUN_GOLDENLESS=1 to run it for initial golden capture)"
         skip_count=$((skip_count + 1))
         continue
      fi
   fi

   # A multi-realm case is a forest manifest (input.ini) plus one INI per realm, each with its own output_basename:
   # collect them all, copy every INI (issue #37).
   output_basenames=()
   while IFS= read -r ob; do
      [[ -n "$ob" ]] && output_basenames+=("$ob")
   done < <(sed -n -E 's/^[[:space:]]*output_basename[[:space:]]*=[[:space:]]*([^[:space:];]+).*/\1/p' "$case_dir"/*.ini)
   if [[ ${#output_basenames[@]} -eq 0 ]]; then
      echo "FAIL [$case_name/$BACKEND] could not parse output_basename from any .ini in $case_dir"
      fail_count=$((fail_count + 1))
      failed_cases+=("$case_name")
      continue
   fi

   workdir="$case_dir/work-$BACKEND"
   rm -rf "$workdir"
   mkdir -p "$workdir"
   cp "$case_dir"/*.ini "$workdir/"
   # REGRESSION_SHARED_FILE=1: every checkpoint is one HDF5 file for all the ranks ([IO] shared_file, issue #185), set in
   # the run directory's copies of the inputs; the goldens are those of the per-rank files (digest.py reads both alike)
   if [[ "${REGRESSION_SHARED_FILE:-0}" == "1" ]]; then
      sed -i -E 's/^[[:space:]]*\[IO\][[:space:]]*$/[IO]\nshared_file = .true./' "$workdir"/*.ini
   fi
   # a FOSSIL solid's geometry (issue #170): an STL surface or a FOSSIL curve (.loop) next to the input
   for g in "$case_dir"/*.stl "$case_dir"/*.loop; do if [[ -f "$g" ]]; then cp "$g" "$workdir/"; fi; done

   echo
   echo "============================================================"
   echo "== [$case_name/$BACKEND] running"
   echo "============================================================"
   # Run the case, tolerant of a hung MPI/GPU finalize (the same two bounds as the PRISM harness): the end-of-run marker
   # detector (REGRESSION_TEARDOWN_DETECT, default 1; grace REGRESSION_TEARDOWN_GRACE, default 15 s) terminates a
   # process still alive after the driver printed "ADAM run complete", and REGRESSION_MPIRUN_TIMEOUT (default 300 s on
   # cpu, 900 s on fnl, whose shock-cylinder-ib runs ~300 s on the WSL box; 0 disables) is the hard backstop. The
   # digest/residual comparison below is the pass/fail gate.
   default_timeout=300
   [[ "$BACKEND" == "fnl" ]] && default_timeout=900
   mpirun_timeout="${REGRESSION_MPIRUN_TIMEOUT:-$default_timeout}"
   teardown_detect="${REGRESSION_TEARDOWN_DETECT:-1}"
   teardown_grace="${REGRESSION_TEARDOWN_GRACE:-15}"
   case_exe="$EXE_ABS"
   grep -qiE '^[[:space:]]*self_gravity[[:space:]]*=[[:space:]]*\.true\.' "$case_dir"/*.ini && case_exe="$EXE_FFT_ABS"
   mpirun_cmd=(mpirun -np 2 "$case_exe" input.ini)
   if [[ "$mpirun_timeout" != "0" ]]; then
      mpirun_cmd=(timeout --signal=TERM --kill-after=30s "$mpirun_timeout" "${mpirun_cmd[@]}")
   fi
   pushd "$workdir" >/dev/null
   t0=$(date +%s)
   : >run.log
   set +e
   "${mpirun_cmd[@]}" >run.log 2>&1 &
   run_pid=$!
   tail -n +1 -f --pid="$run_pid" run.log 2>/dev/null &
   tail_pid=$!
   detector_pid=""
   if [[ "$teardown_detect" != "0" ]]; then
      (
         while kill -0 "$run_pid" 2>/dev/null; do
            sleep 3
            if grep -q 'ADAM run complete' run.log 2>/dev/null; then
               sleep "$teardown_grace"
               if kill -0 "$run_pid" 2>/dev/null; then
                  echo "[detector] end-of-run marker seen; still alive after ${teardown_grace}s — terminating hung MPI_Finalize" >>run.log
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
   case_failed=0

   # Digest only <output_basename>-<step>-proc<rank>.h5, or <output_basename>-<step>.h5 with [IO] shared_file (#185,
   # src/tests/common/checkpoints.py): the filter is structural, so a restart dump never enters. The checkpoints of every
   # realm at the same step aggregate into one digest row (digest.py keys rows on the step).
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
      echo "FAIL [$case_name/$BACKEND] no '<output_basename>-<step>[-proc<rank>].h5' checkpoints for: ${output_basenames[*]}"
      case_failed=1
   elif ! "$VENV_PY" "$DIGEST_PY" write "$workdir/digest.txt" "${produced_h5[@]}" --case-dir "$case_dir"; then
      echo "FAIL [$case_name/$BACKEND] digest computation failed"
      case_failed=1
   fi

   if [[ -d "$golden_dir" ]]; then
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
      shopt -s nullglob
      for log_golden in "$golden_dir"/*-residuals.dat "$golden_dir"/*-conservation_history.dat \
                        "$golden_dir"/*-turbulence_history.dat; do
         fname="$(basename "$log_golden")"
         produced="$workdir/$fname"
         if [[ ! -f "$produced" ]]; then
            echo "FAIL [$case_name/$BACKEND] missing log: $fname"
            case_failed=1
            continue
         fi
         if ! "$VENV_PY" "$DIGEST_PY" compare-residuals "$produced" "$log_golden"; then
            echo "FAIL [$case_name/$BACKEND] log differs: $fname"
            case_failed=1
         fi
      done
      for log_golden in "$golden_dir"/*-divb_history.dat; do
         fname="$(basename "$log_golden")"
         produced="$workdir/$fname"
         if [[ ! -f "$produced" ]]; then
            echo "FAIL [$case_name/$BACKEND] missing log: $fname"
            case_failed=1
            continue
         fi
         if ! "$VENV_PY" "$DIGEST_PY" compare-residuals "$produced" "$log_golden" --atol 1e-12; then
            echo "FAIL [$case_name/$BACKEND] log differs: $fname"
            case_failed=1
         fi
      done
      shopt -u nullglob
   fi

   # Cross-configuration oracle (issue #37): a case whose cells are the union of another case's cells (e.g. a
   # multi-realm split of a single-realm case) names that case in `equivalent_to`; its digest must match the other
   # case's golden too (the per-block metadata rows, which count blocks, are skipped by digest.py).
   if [[ -f "$case_dir/equivalent_to" && -f "$workdir/digest.txt" ]]; then
      equivalent="$(tr -d '[:space:]' < "$case_dir/equivalent_to")"
      equivalent_golden="$REGRESSION_DIR/$equivalent/golden/$BACKEND/digest.txt"
      if [[ ! -f "$equivalent_golden" ]]; then
         echo "FAIL [$case_name/$BACKEND] cross-configuration oracle: missing reference $equivalent_golden"
         case_failed=1
      elif ! "$VENV_PY" "$DIGEST_PY" compare "$workdir/digest.txt" "$equivalent_golden"; then
         echo "FAIL [$case_name/$BACKEND] cross-configuration oracle: digest differs from the $equivalent golden"
         case_failed=1
      else
         echo ">> [$case_name/$BACKEND] cross-configuration oracle: matches the $equivalent golden"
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
