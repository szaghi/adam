# PRISM regression suite

CI-tuned regression tests for the PRISM (Maxwell-equation) solver. Each case
runs in roughly one minute and validates one backend against a committed golden
output.

> ## Current status
>
> Local sweep 2026-09-24 (gfortran, OpenMPI 5.0.10; nvfortran 26.1 for FNL): **CPU 7 PASS**, **FNL 8 PASS** after the
> `rmf-amr` golden bump below. The two items the previous banner tracked are closed: the `rmf-amr` FV coil
> initialisation change was adjudicated and bumped in `bad09954`, and `rmf-fwl` was migrated to `[fWLayer] width`
> in `43981538`.
>
> ### `rmf-amr` golden bump (reflux fixes)
>
> `rmf-amr` is the only case with a live Berger-Colella reflux (FV path, 2:1 AMR seam), and two reflux fixes move
> it:
>
> 1. `e883ff93` (library): intra-realm AMR seams registered the tree fec instead of the `FACE_*` code, so every
>    reflux decoded the opposite face side, applied the correction with the wrong sign (doubling the coarse-fine
>    conservation defect) and on the coarse block's far cell layer;
> 2. the PRISM port of FLUME's stage-weighted accumulation: every RK stage's seam fluxes are accumulated with
>    weight `beta_s`, so the register holds the flux the committed step used (the final-stage-only accumulation
>    left a residual leak; on FLUME's V3 case it measured 1e-7 against 5e-15).
>
> Both backends move the same way, confined to the step-5 residual extrema (`res_Bx/By/Bz/Dx`, up to ~1e-4
> relative) and one residuals-history entry (~1.5e-6); field digests stay within tolerance and the `check.sh`
> structural oracle (registration, restriction, np1 = np2 register parity) passes.

This suite is the **structural-change regression baseline** referenced by
[issue #10][issue10] (forest-of-trees migration plan). Every step of that plan
must leave this suite green.

[issue10]: https://github.com/szaghi/adam/issues/10

## What is and isn't a regression case

The existing test trees under `src/tests/prism/{cpu,fnl}/` are **research /
development** cases — long integration times, full AMR, sized for physics
validation. They are **not** regression anchors and are not consumed by
`run.sh`.

Since the 2026-07 reorganization those trees are split by spatial scheme,
`src/tests/prism/<backend>/{fd,fv}/<family>/`, where `fd` is the finite-difference
(`fd_centered`) path and `fv` the finite-volume (`fv_centered`) one. Current
families:

| Family | Where | What it is |
|---|---|---|
| `RMF` / `rmf` | `cpu/{fd,fv}`, `fnl/{fd,fv}` | the 4-AC-coil rotating-magnetic-field workhorse the regression cases derive from |
| `BC_tests` | `cpu/fd`, `fnl/fd` | one directory per boundary kind — `Neumann`, `Silver-Muller`, `fW_Layer`, and the combined `fWLayer_Silver_Muller` |
| `PIC` | `cpu/fd`, `fnl/fd` | `physical_model = PIC` particle cases: single particle (RK and leapfrog), plasma column/cylinder, and the `elliptic_solver_tests/` sub-family (incl. the `PEC` validation case) |
| `divergence_correction` | all four | the only cases exercising `constrained_transport = DB` + `divergence_correction = hyperbolic` (the [issue #11](https://github.com/szaghi/adam/issues/11) `nv`/CT hazard the regression suite deliberately avoids) |
| `fWL` | all four | the isolated absorbing-layer case (`[fWLayer] width`, all six faces) |
| `plane_wave` | `cpu/fd` | plane wave, Gaussian pulse, and `gaussian_pulse_PEC` (1-D PEC reflection) |
| `Gaussian_pulse` | `cpu/fv`, `fnl/fv` | the FV twin of the pulse case (`[weno] scheme = weno-c-4`) |
| `Helicon_antenna`, `magnetic_nozzle` | `cpu/fd` | long-integration application cases (helicon coil, solenoid nozzle) |

None of these has a `check.sh`, none is goldened, and `run.sh` never descends
into them — it iterates only the immediate subdirectories of *this* directory.
The `fv` subtrees and the `divergence_correction`, `fWL`, PIC-on-FNL and
PEC/Silver-Müller families are all **new since 2026-07** and are not yet
represented by any regression anchor.

### Boundary-condition kinds

`[bc_*] type` accepts (`src/app/prism/common/adam_prism_bc_object.F90`):
`extrapolation`, `Neumann`, `Dirichlet`, `Silver_Muller`, `periodic`, `PEC`
(also lowercase `pec`). Note the **underscore** spelling `Silver_Muller` — the
hyphen appears only in a directory name. An unrecognised string stops at load
(`0259860f`), and so does `radiative`, which no backend implements (issue #57).

Cases under this directory (`src/tests/prism/regression/`) are derived from
research cases but **tuned for CI**:

- Wall-time budget: **soft target ~1 minute per case per backend**. Not a
  hard cap — CI runners are slower than dev workstations, and a per-step
  residuals log (`residuals_save = 1`) is a better regression signal than
  an aggressively short run. Tune `it_max` down only if a case starts
  dominating CI wall-time.
- Grid size kept small (e.g. `16³`).
- `it_max` reduced to roughly 10–20.
- `it_save` set so 2–3 checkpoints fall within `it_max` (e.g. 0, 5, 10).
- AMR runtime refinement **disabled** (`amr_iterations = 0`,
  `[amr] frequency = 999999`). Refinement decisions are
  float-comparison-sensitive across compilers and would break
  golden-output matching.
- **Initial uniform refinement is enabled** (`[amr] iu_ref_levels = 2`,
  `max_level = 2`). Setting `max_level = 0` would produce one root tree
  node total and leave each MPI rank with zero owned blocks, so the
  HDF5 writer emits an empty file. Uniform initial refinement gives
  64 leaf blocks (`ratio = 8`, level 2) — enough to distribute across
  the fixed two-rank run and exercise the kernels and exchange path.
  Because `frequency = 999999`, no refinement decisions occur during
  the run itself, so the case remains deterministic across compilers.
- Fixed `mpirun -np 2` — same across backends and across runs.

### Case inventory notes

Most cases are auto-discovered (any subdirectory with an `input.ini` and a
`golden/<backend>/`). Two are worth calling out because they exercise a
device-path a plain field case does not:

- **`rmf-fwl`** — the only case that turns on the **fWLayer** (six faces)
  together with four AC coils. It is the regression anchor for the
  fWLayer host→device transfer: on the FNL backend the fWLayer field is stored
  transposed (`(nb,i,j,k,3)`) and copied through FUNDAL's transposed HtoD path,
  which — unlike the plain q-field copy — is sensitive to how the device
  destination pointer is passed. A `C=30`/`ni=32` research variant crashed at
  `np>1` with `cuMemcpyHtoDAsync → CUDA_ERROR_INVALID_VALUE` (an nvfortran
  copy-in temporary on the lbound-remapped device dummy handed a host address to
  the async HtoD); this regression-sized case guards that fix.

  **Layer width.** The layer used to be configured as a cell count `C`, which
  had to stay `< ni` — the layer stamps cells `ni-C+1 .. ni`, so `C ≥ ni` drove
  the index negative. Since `8e05d363` the input key is a **physical** width
  (`[fWLayer] width`) and the per-block/face cell count is derived and clamped:
  `C_face = min(ni, ceiling(width/ds))`. The clamp makes the old negative-index
  footgun unreachable, but a `width` wider than a block still silently saturates
  the layer to the whole block — keep `width` well under the block extent so the
  case exercises a genuine partial layer.
- **`rmf-fwl-amr`**, **`rmf-pml-amr`** — `rmf-fwl` with an init-time box marker
  (`amr_iterations = 1`) that refines the x-minus slab of blocks to level 3, with
  the fWLayer on the six faces (`rmf-fwl-amr`) or a CFS PML instead
  (`rmf-pml-amr`). They anchor the rebuild of the per-block face data — layer
  ranges, PML support and its RK storage, PEC faces — on every change of the
  block set (`prism_common_object%initialize_block_face_data`, issue #95 P5.1):
  before it, both objects stayed on the pre-AMR blocks, 48 of the 96 face blocks
  per rank, and the initial condition was built with the stale layer. 5 steps.
- **`coil-dc-split`** — DC coils outside Maxwell (`[coils_input] split`, the
  default): two DC coils (circular and rectangular) whose static field
  `b_external` comes from the t0 solve of A, around an AC rectangular coil that
  stays in Maxwell, PEC faces, 16³ cells as 32 blocks, 10 steps. It anchors the
  split bookkeeping: the device keeps the J of the Maxwell coil only (slot 1),
  `b_external` is added in the gather, the output and the diagnostics. The DC
  coils add no div D and no div J (both at round-off, from the AC coil only).
- **`periodic-pulse-blocks`** — the only case with `periodic` faces (all six).
  A Gaussian pulse along +x in a periodic box, 48^3 cells as 64 blocks of 12^3
  split 32/32 over the two ranks, 192 steps = exactly one period
  (`dt = dx/(4c)`), so the pulse crosses block faces owned by different ranks
  and returns. It anchors PRISM `periodic` = library `BC_PERIODIC` (tree
  periodic neighbours + ghost exchange). The previous same-block wrap fails it
  (all 192 residual rows), and the single-block 48^3 run agrees with it to
  ~2e-15. Longer than the other cases on purpose (one full period): ~20 s CPU,
  ~55 s FNL.
- **`rmf-hyperbolic`** — the only case with hyperbolic (GLM) divergence
  cleaning: `rmf` with `constrained_transport = DB`, `divergence_correction =
  hyperbolic`, `chi = 1` and the damping `alpha = 1e9` 1/s (alpha·t ≈ 0.1 over
  the 10 steps). It anchors the GLM state layout, `nv = 11` with φ and ψ in
  slots 7 and 8 and J in 9..11 (issue #61): before it no case ran the
  cleaning. The two inputs #61 refuses are legs of `refusals.sh`.
- **`rmf-weno`** — the only case on `scheme_space = weno` (`weno-u-5`): `rmf`
  through PRISM's WENO path (the Lax-Friedrichs split, the characteristic
  decomposition, the descaler), pinned before SETH replaces ADAM's WENO
  ([#139](https://github.com/szaghi/adam/issues/139) S0). CPU golden only: FNL
  refuses `weno` at initialization.
- **`pic-pec-t0`**, **`rmf-pec-t0`** — the first cases that enter PRISM's t0
  elliptic solves ([#84](https://github.com/szaghi/adam/issues/84) E3b; before
  them 0 of 18 did). `pic-pec-t0` is the `plasma_box` PIC input (FD order 6, PEC
  faces, 32³ cells in 8 blocks, the non-conserving TSC deposit: the conserving
  one is single-rank on the CPU), so both the electric (`D(G) phi = -rho/eps`)
  and the magnetic (`D(G) A = -mu J`) solves run; `rmf-pec-t0` is `rmf` with PEC
  faces and `time_delay = 0` (the coils carry their current at t0) and
  `ngc = 6`. Besides the goldens, each has a `check.sh` (np 1 and 2) on
  `t0_elliptic.py`: the Gauss law `div D - rho = -c chi` to 1e-12 (`chi =
  (-1)^(i+j+k)`, which PRISM's centred div∘grad annihilates: with PEC faces the
  component of rho along it is out of reach of any D, 3e-5 of max|rho| here),
  `div B` to 1e-12, and the t0 fields equal at np 1 and np 2. Measured against the
  legacy smoother: it left 3.4e-5 max|rho| of Gauss-law error beyond chi, and its
  `rmf-pec-t0` B, stopped after 11 iterations, differs from FLAIL's by 1.6 (relative
  max norm), 0.48 after 40 iterations, 0.034 after 160.
- **`pic-open-t0`**, **`rmf-open-t0`** — the same two solves with exact/open
  faces (PRISM's `Neumann`; [#84](https://github.com/szaghi/adam/issues/84)
  E3c): the ghosts hold the free-space potential of the source,
  `-sum f dV / (4 pi r)`, summed by ELISHA over the whole domain. 64 blocks of 8³
  (32³ cells) so that np 2 splits them 32/32 (with fewer blocks every block
  sits on rank 0 at t0 and np 2 tests nothing). `check.sh`: the t0 fields at
  np 1 and np 2 equal (the legacy smoother summed over each rank's blocks: its
  B differed by 3.5 relative on `rmf-open-t0`, its D and B by 2e-2 on
  `pic-open-t0`), `div D = rho` to 1e-11 (the CG tolerance) and `div B` to
  1e-12 beyond 3 cells of the faces (nearer, div reads the ghosts PRISM's
  Neumann field BC copies). `pic-pec-t0` has 8 blocks, all on rank 0 at np 2:
  its np 1 = np 2 leg checks the empty rank only.
- **`pic-t0-current`** — the t0 conserving current (TSC + esirkepov_Q10) of one
  electron at a cell face moving at 0.2 c in a uniform B_z (24³ cells, PEC):
  `check.sh <cpu|fnl>` runs it at CFL 0.5 and 0.25 (np 1, step 0 only) and
  requires the same J to 1e-12. The t0 current is the dt -> 0 limit of the
  Esirkepov chord (exact shape derivative); the finite chord, across the face
  where the TSC's second derivative jumps, gave J differing by 1.0e-3 between the
  two steps (first order in dt, carried into B0 by the t0 magnetic solve).
- **`pic-ext-gather`** — one electron gyrating in a uniform B_z of 0.43 T (the
  `pic-t0-current` grid, generic start, 20 steps, three probes): `check.sh
  <cpu|fnl>` compares the probe D and B with `reference-probes.dat` (the CPU
  run) to 1e-10. The external fields are added to a copy of the field for the
  gather, never to the state: the FNL single-particle output added and
  subtracted them in place every step, leaving eps |B_ext| of roundoff in the
  state (FNL then differed from the reference by ~1e-4).
- **`pic-pml-t0`** — `pic-pec-t0` with a classic PML (7.5 mm, 6 cells) on every
  PEC face: a face covered by a PML stands for open space in every t0 solve, so
  both solves take the exact/open closure there (free-space ghosts, CG), not the
  PEC one. `check.sh` as `pic-open-t0`, plus: no `elliptic t0 solve` line by the
  direct FFT (the PEC closure). With the rule for the split DC coils only, the
  `open` oracle measured 3.3e-5 max|rho| here; with it, 6.6e-13.

### Lint gates

`run.sh` runs two static gates before any case: `src/tests/lint/check-gpu-race-shapes.sh` (issue #26) and
`src/tests/lint/check-removed-input-keys.sh` (issue #58). The latter fails the sweep if a committed PRISM, FLUME or AMR
test input still carries a key the parser no longer reads: `[fWLayer] C`, replaced by `width` in `8e05d363`, `[PIC]
elliptic_correction`, removed by #84 E3d, and the `[linear-algebra]` section, removed by #84 E4 with the legacy
smoothers. The FLUME sweep runs the same gate.

### Init refusals (`refusals.sh`)

`refusals.sh` (manual; `PRISM_EXE=` selects the executable, and so the
backend) runs the `rmf` input rewritten into each configuration PRISM must
refuse at initialization, and requires a non-zero exit **and** the refusal's
own message in the log: a crash also exits non-zero. A leg whose `sed` script
changes nothing fails, so a drift of `rmf/input.ini` cannot make a leg pass
vacuously. Legs, `-np 1`, a few seconds each:

| Leg | Backends | Refused because |
|---|---|---|
| `hyperbolic-no-ct` | cpu, fnl | no φ/ψ slot without constrained transport; `var_J*` were left undefined (#61) |
| `poisson` | cpu, fnl | the Poisson projection is not implemented (68457200, #61) |
| `blanes-moan`, `cfm` | cpu, fnl | `realm_object` never initializes their objects; the FNL routines are empty (#55) |
| `leapfrog` | cpu, fnl | as above (refused since 596eb3cd / c27d6ad8) |
| `yoshida` | fnl | `integrate_rk_yoshida_dev` is empty (#55); the CPU integrator works |
| `t0-elliptic-amr` | cpu, fnl | a t0 elliptic solve on a refined grid: the wide D(G) across 2:1 faces is not defined yet (#84 E3b, E7) |
| `elliptic-correction` | cpu, fnl | `[PIC] elliptic_correction = .true.`, removed (#84 E3d); this leg rewrites `pic-pec-t0/input.ini` (a leg's optional fifth field names its base case) |

Add a leg here whenever an input becomes a refusal.

## Running the harness

The harness is `run.sh` in this directory — a backend-agnostic core. The CPU
backend runs in CI; the FNL backend is workstation-only (see "CPU vs FNL
backends" below) and has a convenience wrapper, `run-fnl-local.sh`, that
sets up the NVHPC environment for you.

```bash
# CPU backend — uses fobos's default varset (local_gnu)
./src/tests/prism/regression/run.sh cpu              # build, run, diff CPU golden
./src/tests/prism/regression/run.sh cpu --no-build   # skip the fobis build step

# FNL backend — GPU workstation only; the wrapper loads `nvhpc`, sets MPI
# tuning, and calls run.sh fnl --varset local_nvf.
./src/tests/prism/regression/run-fnl-local.sh
./src/tests/prism/regression/run-fnl-local.sh --no-build
```

Exit code 0 means every case passed; non-zero means at least one case failed.

### HDF5, NVF_CC and the fobos varset

HDF5 library paths and `NVF_CC` are **fobos variables**, defined per
`[varset:*]` in the repo `fobos` — not shell environment variables. The
harness does not set them and does not need them in the environment.

- **CPU** (`run.sh cpu`) builds with fobos's *default* varset, `local_gnu`,
  which resolves HDF5 to `lib/hdf5/develop/gnu/16.2.0`. CI passes
  `--varset ci_gnu` (the toolchain image's HDF5, `scripts/ci/regression-prism-cpu.sh`).
- **FNL** (`run.sh fnl`) needs `--varset local_nvf`, which resolves the
  nvf-built HDF5 and `NVF_CC`. `run-fnl-local.sh` supplies that flag.

`run.sh` also accepts a generic `--varset <name>` if a different fobos
varset is ever needed.

### Other prerequisites

| Tool / runtime | Required for | Notes                                                      |
|----------------|--------------|------------------------------------------------------------|
| `mpirun`       | both         | On `PATH`; for FNL the wrapper loads it via `nvhpc`        |
| `fobis` 3.8+   | both         | Long-form CLI; legacy `FoBiS.py -mode` not accepted        |
| `python3`     | both         | A venv with `h5py` is created on first run                 |
| FFTW 3         | `cpu` only   | Every PRISM mode links `-lfftw3` (#84 E3b); FNL links cuFFT |
| `nvhpc` module | `fnl` only   | Loaded by `run-fnl-local.sh`; provides nvfortran + mpirun  |

On first invocation `run.sh` creates a private Python venv at
`exe/.regression-venv/` and installs `h5py` + `numpy` into it — `digest.py`
needs them, and WSL2 / CI system Python is externally managed. The venv is
gitignored (it sits under the already-ignored `exe/`) and reused across runs.

It deliberately lives under `exe/`, **not** under `src/`: `fobis` (the build)
and `formal` (the API-doc generator) both scan `src/` and would otherwise
compile or document the Fortran test fixtures shipped inside `numpy` —
breaking the build link step and producing junk doc pages.

## Reference data

A full PRISM checkpoint is ~100 MB per rank — six checkpoints across three
saved iterations is ~640 MB, far too large to commit. So the suite does **not**
commit raw HDF5. Each case commits two compact references instead:

| File                            | What it is                                   | Compared with        |
|---------------------------------|----------------------------------------------|----------------------|
| `golden/<backend>/digest.txt`   | Per-variable field digest (see `digest.py`)  | tolerance-aware      |
| `golden/<backend>/*-residuals.dat` | Per-iteration residuals log               | tolerance-aware (`digest.py compare-residuals`) |

**The field digest** (`digest.py`) reduces every HDF5 checkpoint to a small set
of point-wise reductions — `count, min, max, sum, sum_sq` — aggregated per
field variable (all 32 blocks of `Bx` together, etc.). This is:

- **small** — tens of KB for the `rmf` case vs ~640 MB of raw HDF5;
- **point-wise sensitive** — any single changed cell shifts at least one
  reduction, which the aggregate residual norm could mask;
- **ownership-invariant** — aggregating across blocks/ranks means a pure
  block-redistribution (not a physics change) does not trip the digest. The
  residuals log is ownership-invariant for the same reason.

**Excluded variables.** The `div_*` divergence diagnostics (`div_D`, `div_B`,
`div_J`, and the numbered `div_05`..`div_12`) are *not* in the digest.
They are physical-constraint quantities that should be ~0 — their stored
values are pure round-off, so no reduction of them is reproducible across
compilers (the first CI run disagreed with the dev-box golden by ~24% on
`div_J` because both were noise). The exclusion is a name-prefix rule in
`digest.py`. If a divergence-cleaning regression is ever wanted it needs a
dedicated metric (e.g. ‖div‖ below a threshold), not a golden-value diff.

The raw HDF5 in `work-<backend>/` is the source the digest is computed from;
it is scratch and never committed. It is one file per rank,
`<basename>-<step>-procNNNNNN.h5`, or with `[IO] shared_file = .true.` one file
for all the ranks, `<basename>-<step>.h5` (issue #185); `digest.py` gives both
the same digest, bit for bit, and `REGRESSION_SHARED_FILE=1 ./run.sh <backend>`
runs every case in the shared layout against the same goldens.

## Adding a new case

```bash
mkdir -p src/tests/prism/regression/<case_name>
cp <a-research-case>/input.ini src/tests/prism/regression/<case_name>/input.ini
# tune per the rules above:
#   - reduce [grid] ni/nj/nk to 16
#   - [time] it_max = 10 (or 20 max)
#   - [IO] it_save = 5
#   - [IO] residuals_save = 1
#   - [IO] output_basename = <case_name>     # also the checkpoint file prefix
#   - [initial_conditions] amr_iterations = 0
#   - [amr] frequency = 999999, max_level = 2, iu_ref_levels = 2
```

`output_basename` doubles as the checkpoint file prefix the harness digests —
it must not collide with `restart_basename`, or the restart dump would be
swept into the digest.

The `work-<backend>/` directory (raw HDF5, the freshly computed digest, the
restart dump) is regenerated on every run and is gitignored — only
`golden/<backend>/digest.txt` and `golden/<backend>/*-residuals.dat` are
committed.

## Capturing and updating golden outputs

**CI is the golden authority for the CPU backend**, not a dev workstation.
The residuals log is compared byte-exact (see "Tolerance rationale"), so the
golden must be produced by the *same* toolchain that checks it — and the
checker is CI (Ubuntu, GCC 14). A golden captured on a dev box with a
different GCC will fail the residuals diff in CI even with no real change.
The FNL golden, by the same logic, is captured on the GPU workstation that
runs `run-fnl-local.sh` (see "Capturing the FNL golden").

To capture or refresh the CPU golden:

1. Push the branch (or open the PR). The `regression-prism-cpu` CI job runs
   `run.sh cpu` and — via an `always()` step — uploads the produced
   `work-cpu/digest.txt` and `work-cpu/*-residuals.dat` as the
   `prism-regression-cpu-work` artifact, even when the regression step fails.
2. Download that artifact from the run's summary page.
3. Copy its contents into the case's `golden/cpu/`:
   ```bash
   mkdir -p src/tests/prism/regression/<case_name>/golden/cpu
   cp <downloaded>/digest.txt <downloaded>/*-residuals.dat \
      src/tests/prism/regression/<case_name>/golden/cpu/
   ```
4. Commit. Re-run CI — the regression job now diffs against the committed
   golden and must pass.

**Goldens never change silently.** A refresh of an *existing* golden is by
definition a behaviour change and must be a deliberate, reviewer-approved act:

1. Identify the source change that *intentionally* alters numerical output —
   a bug fix, a numerical-scheme tightening, an FMA-flag change.
2. Open a PR titled `regression: bump goldens — <one-line reason>`, its
   description referencing the source-change PR.
3. Capture the new golden from that PR's CI run (steps 1–3 above).
4. Commit `golden/<backend>/digest.txt` and `golden/<backend>/*-residuals.dat`.
   The digest is plain text, so the PR diff makes every changed reduction
   explicit; a reviewer must agree the numerical change is correct.

Never bypass this with `--no-verify` or silent rewrites.

## Tolerance rationale

Two references, two comparison strategies. Both are calibrated for
**cross-compiler** runs — the golden is captured in CI, and the suite is
re-run in CI on the same image but also, manually, on dev workstations with
different GCC versions. Same-machine reruns are bit-identical; the tolerances
exist for the machine-to-machine case.

**Field digest** (`digest.py compare`): `count` must match exactly; every reduction is compared on its own field's
scale, with no absolute floor (since #120's follow-up): `min` and `max` within `rtol * max(|min|, |max|)`, `sum` within
`rtol * sqrt(count * sum_sq)`, `sum_sq` within `rtol * sum_sq`, `rtol = 1e-6`. A floor in field units cannot fit every
field: the former `atol = 1e-3`, calibrated on Jz (A/m²), made every row of PRISM's B (~1e-8 T), D, coil currents and
phi pass whatever its value (1259 of 2134 golden rows, 2026-12-02). The bullets below describe that former rule.

- `rtol = 1e-6` absorbs floating-point association noise from differing
  compiler codegen, libm implementations, FMA contraction and MPI reduction
  order. The first CI run (gcc-14) vs a gcc-16 dev golden disagreed by
  `~1e-9` on stable fields — well inside `1e-6`, but far outside the
  original, naively tight `1e-11`. `1e-6` is still ~9 significant digits:
  any real algorithmic change moves a reduction far more than that.
- `atol = 1e-3` is the floor for **cancellation-residue** reductions. An
  antisymmetric field like `Jz` (±3.7e3 per cell, summing to ~4e-5 over
  340 k cells) has a `sum` that is pure cancellation noise — `1e-3` treats
  it as indistinguishable from zero. A genuine non-cancelling aggregate
  like `Jx` `sum` (~4.6e8) is utterly unaffected by a `1e-3` floor.
- **`sum` is compared on the field's scale** (#120): the tolerance of the `sum` row is
  `atol + rtol * sqrt(count * sum_sq)`, not `atol + rtol * |sum|`. By Cauchy-Schwarz
  `|sum| <= sqrt(count * sum_sq)`, so no row that passed can fail; the bound only widens where the sum
  cancels, which `atol` alone cannot cover when the cells are large: `rmf-hyperbolic`'s `res_phi`
  (±1.3e7 per cell) sums to +70 in the CI image, +70.5 on WSL and -37 on medooza, each reproducible on its
  machine, 1e-10 of its scale (~4e11).
- **Round-off fields** (#120): a case names, in `digest-noise.txt` beside `golden/`, the fields that are
  round-off by construction in it (`rmf-hyperbolic`: `psi` and `res_psi`, since constrained transport keeps
  div(B) at round-off). Their rows are compared by magnitude: `count` exactly, and `max(|min|, |max|)` at
  most 10 times the golden's. Not global like the `div_*` exclusion: FLUME's GLM `psi` is a field.

**Residuals log** (`digest.py compare-residuals`): compared **tolerance-aware**,
with the *same* `(rtol = 1e-6, atol = 1e-3)` calibration as the field digest —
the header line must match verbatim, integer columns exact, float columns within
tolerance (`run.sh` calls `compare-residuals`, not `diff`). Residuals are written
from a single rank and are not subject to reduction reordering, so within one
toolchain they are in fact bit-stable; the tolerance exists so a dev-workstation
run on a **different** compiler (this box currently runs gfortran-16-experimental,
CI runs the Ubuntu default) is checked on its significant digits rather than
failing on last-digit drift. The golden is still captured in CI (the single
source of truth for the CPU backend); the tolerance simply means a same-case
cross-compiler rerun is a meaningful check rather than a guaranteed failure.

> **Historical note.** Earlier revisions of this suite compared residuals
> byte-exact with `diff -q` and required the golden to be captured on the exact
> checking toolchain. The comparison has since moved to the tolerance-aware
> `compare-residuals` path; this section and the reference table above reflect
> the current code.

If the digest tolerance proves too tight or too loose on a specific case,
`digest.py compare` accepts `--rtol` / `--atol` overrides; wire a per-case
override into `run.sh` when the second case demands it.

## CPU vs FNL backends

The two backends serve complementary purposes for the
[forest-of-trees migration plan][issue10]:

- **`prism-cpu-gnu`** — GNU/CPU baseline. Stable, fast, runs in CI on every
  PR. Catches host-side composition regressions.
- **`prism-fnl-nvf`** — OpenACC on nvfortran. Catches kernel
  chain-resolution regressions (the bug class the singleton refactor was
  built to avoid).

A case is fully covered only if its goldens exist for **both** backends.

### Why FNL is workstation-only

GitHub-hosted runners have **no GPU** — not just "no multi-GPU", zero GPU
on any plan — so `prism-fnl-nvf` cannot run as a CI job. The FNL backend is
therefore a **manually-invoked, workstation-local gate**: run it deliberately
before an "important" push, not on every PR. There is no automation deciding
what counts as "important" — that is the operator's judgement.

`run-fnl-local.sh` is the trigger. It does only what the FNL run needs beyond
the CPU run: loads the `nvhpc` module (nvfortran + bundled MPI), sets the
OpenMPI/UCX tuning (the `nvhpc` module's `mpirun` alias does not expand in a
non-interactive script, so the flags are passed as `OMPI_MCA_*` / `UCX_TLS`
env vars instead), then calls `run.sh fnl --varset local_nvf`. The nvf HDF5
prefix and `NVF_CC` come from the `local_nvf` fobos varset — the wrapper does
not export them. `run.sh` itself stays backend-agnostic.

`run.sh` runs every case under `mpirun -np 2`, the same rank count for both
backends — the golden is therefore a two-rank golden. On a multi-GPU box that
is one rank per GPU; the grid is small enough that two ranks can also share a
single GPU if needed (the FNL hardware floor is one GPU, not two). When
diagnosing FNL by hand it is common to run `mpirun -np 1` directly against the
exe — useful for isolating a crash, but note a one-rank run will **not** match
the committed two-rank golden.

> **FNL dependency note.** The FNL backend reaches the GPU through the
> vendored **FUNDAL** library (`src/third_party/FUNDAL`). FUNDAL is a
> `fobis fetch` dependency and its tree is gitignored — after any
> `fobis fetch --update`, re-verify the FNL run, because a dependency bump
> can re-introduce device-layer regressions that only the FNL backend
> exercises.

### Capturing / refreshing the FNL golden

The FNL golden is captured on a GPU workstation, never in CI. To capture a
new case's golden, or to refresh an existing one after a reviewer-approved
behaviour change:

```bash
./src/tests/prism/regression/run-fnl-local.sh   # runs, writes rmf/work-fnl/digest.txt
mkdir -p src/tests/prism/regression/<case>/golden/fnl
cp src/tests/prism/regression/<case>/work-fnl/digest.txt \
   src/tests/prism/regression/<case>/work-fnl/*-residuals.dat \
   src/tests/prism/regression/<case>/golden/fnl/
```

The digest is plain text and committable like the CPU golden. The "Capturing
and updating golden outputs" rules above apply equally to the FNL golden — a
refresh of an existing golden is a deliberate, reviewer-approved act, not a
silent rewrite.

Unlike the CPU golden (CI is the authority), the FNL golden's authority **is**
the workstation that runs `run-fnl-local.sh` — there is no GPU CI to capture
from. Whoever refreshes it must run on a known-good tree and review the digest
diff before committing.

## AMR seam cases (digest-goldened **and** `check.sh`-driven)

`rmf-amr`, `rmf-amr-fd` and `rmf-amr-fd-pulse` carry a deterministic
intra-realm 2:1 AMR jump (the `AMR_GEO` primitive-box marker). They are doubly
covered: digest + residuals goldens exist for **both** backends (captured in
issue #24, `d15fed4c`) and are checked by `run.sh` like any other case, **plus**
a bespoke `check.sh` that asserts a physics oracle `run.sh` does not — run those
by hand. `rmf-amr`'s oracle asserts the seam *structure* (registration,
restriction, reflux plumbing, fv path); `rmf-amr-fd` and `rmf-amr-fd-pulse`
assert the seam *divergence* behaviour of the fd_centered path.

(Earlier revisions of this file described these three as "goldenless". That has
been false since `d15fed4c`; `rmf-amr`'s goldens were last bumped for the reflux
fixes — see the status banner at the top.)

**The historical acceptance "seam max|div(B)| ≤ 1e-13" is RETIRED** (issue
#21 §1, premise correction): no surveyed cell-centered method achieves
machine-zero seam div(B) without staggered storage, and the E0/E0′ gate
established that the residual seam div(B) under the tricubic ghost fill
(`[amr] seam_ghost_fill`, default) is an ordinary truncation quantity —
convergent under refinement at p_obs ≈ +1.2…+1.6 and bounded in time
(#21 N3.5). The pointwise round-off criterion applies only to the
**controls** (no seam) and to the pulse case's **div(D)**, which is a
structural zero (partition-of-unity fill of a z-invariant field).

Acceptance now in force (implemented in the two `check.sh`):

| assertion | case | meaning |
|---|---|---|
| control max\|div(D,B)\| ≤ 1e-13 | both | interior matched-stencil identity intact |
| seam max\|div(D)\| ≤ 1e-13 | pulse | structural invariant of the fill |
| seam max\|div(B)\| = pinned baseline ± 5% | both | golden-style: catches regressions AND silent improvements |
| `--convergence`: p_obs ≥ 0.8 on the 16→32 matched-time ladder | pulse only | the seam leak stays truncation-order |

Convergence is asserted only on the **pulse** case: the rmf coil filament has
div(J) ~ h⁻², which contaminates matched-time seam metrics on `rmf-amr-fd`
(#21 N3 — the case remains a valuable regression anchor, but not an order
measurement). Baselines are pinned in each `check.sh` header with provenance;
moving them is a deliberate, reviewer-approved rebaseline, exactly like a
golden refresh.

## Debug builds for diagnosis

`run.sh` builds the **release** modes (`prism-cpu-gnu`, `prism-fnl-nvf`) — that
is what the suite validates, because release is what ships. The debug modes
(`prism-cpu-gnu-debug`, `prism-fnl-nvf-debug`) are **not** driven by the
harness; they are a manual diagnosis tool.

When a regression run crashes and the release backtrace is unhelpful, rebuild
the debug mode and run the case by hand:

```bash
# FNL example — debug mode adds -Mbounds, -Mchkptr, -Ktrap=fp, -traceback, -O0
fobis build --mode prism-fnl-nvf-debug --varset local_nvf
cd src/tests/prism/regression/<case>/work-fnl   # or run from a scratch dir
mpirun -np 1 ../../../../../../exe/adam_prism_fnl input.ini
```

The debug mode catches several bug classes the release `-fast` build silently
tolerates — uninitialised pointers (`-Mchkptr`), out-of-bounds access
(`-Mbounds`), FP exceptions (`-Ktrap=fp`). It is the right tool for "release
crashes somewhere in a device routine" — but two caveats:

- **Stale objects.** FoBiS does not always recompile a `.F90` when an
  `#include`d `.INC` it depends on changes (notably the vendored FUNDAL
  templates). If a debug rebuild seems not to pick up a source edit, delete
  the specific stale objects under `exe/obj/prism/nvf/debug/` (and `exe/mod/prism/...`)
  and rebuild.
- **`-fast`-only bugs.** Some failures appear *only* in the release build —
  the optimiser exposes undefined behaviour the `-O0` debug build steps past.
  If debug passes but release crashes, the bug is real and optimisation-
  sensitive; do not assume "debug works" means "fixed".
