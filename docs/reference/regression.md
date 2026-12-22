# Regression suites

ADAM is tested in two layers. The **regression suites** run on every change and detect any change of a committed
result, wanted or not. The **verification legs** assert the physics (an exact solution, a reference, a symmetry, a
conservation property) and run for the part a change touches. This page is the reference for the suites; the tasks
(run a suite, add a case, refresh a golden, bring up a new machine) are in the [regression cookbook](/cookbook/regression).

| Suite | Directory | Cases | Backends | Built modes |
|---|---|---|---|---|
| FLUME | `src/tests/flume/regression/` | 81 | CPU (CI), FNL (workstation) | `flume-cpu-gnu` + `flume-cpu-gnu-fft`, `flume-fnl-nvf` + `flume-fnl-nvf-fft` |
| PRISM | `src/tests/prism/regression/` | 24 | CPU (CI), FNL (workstation) | `prism-cpu-gnu`, `prism-fnl-nvf` |

## The harness

Both suites share one harness pattern, `run.sh {cpu|fnl} [--no-build] [--varset <name>]`:

1. It runs the lints: the GPU race-shape check (`src/tests/lint/check-gpu-race-shapes.sh`), the device array-constructor
   check (`src/tests/lint/check-device-array-constructors.sh`, #157), then the removed-keys check
   (`src/tests/lint/check-removed-input-keys.sh`).
2. It creates a Python venv at `exe/.regression-venv/` on the first run and installs `h5py` and `numpy` for
   `digest.py`. The venv lives under `exe/`, not `src/`, because `fobis` and the API-doc generator scan `src/`.
3. It builds the backend (skipped with `--no-build`).
4. It discovers the cases: every immediate subdirectory with an `input.ini`.
5. On `fnl`, after the build, it runs the device heap-call check on the executables it is about to run
   (`src/tests/lint/check-device-heap-calls.sh`, [#184](https://github.com/szaghi/adam/issues/184)): a `malloc` or
   `free` in their device code stops the suite with the list of device functions and source lines
   ([the rule](/developer/fnl#device-heap-temporaries-of-nvfortran)).
6. It runs each case under `mpirun -np 2` in `<case>/work-<backend>/` and compares the outputs with `<case>/golden/<backend>/`.

| Control | Effect |
|---|---|
| `--no-build` | reuse the executables in `exe/`; FLUME refuses an executable older than any of its sources |
| `--varset <name>` | build with that varset ([install](/start/install#varsets-one-per-machine-and-toolchain)) |
| `REGRESSION_CASES="a b"` | run only the named cases; in PRISM a name that is not a case directory stops the harness with exit 2 before the build |
| `REGRESSION_RUN_GOLDENLESS=1` | run the cases that have no golden for the backend (golden capture) |
| `REGRESSION_ALLOW_MPIRUN_FAILURE=1` | turn the failure of a run that exits non-zero into a warning, on an environment whose crash is known |
| `REGRESSION_JOBS=N` | run up to N cases at once ([#80](https://github.com/szaghi/adam/issues/80) P5): after the lints and the build, each case is a child `run.sh --no-build` restricted to it, its log printed in the case order, then one summary. On `fnl` every worker owns its GPUs and there are never more workers than GPU groups |
| `REGRESSION_GPUS_PER_JOB` | fnl, with `REGRESSION_JOBS`: GPUs per case (default 2, one per rank; `CUDA_VISIBLE_DEVICES` set per worker) |
| `REGRESSION_GPUS` | fnl, with `REGRESSION_JOBS`: the GPU indexes to split (default every GPU `nvidia-smi` lists), e.g. `0,1,2,3` |
| `ADAM_UNUSED_KEYS` | exported as `error` unless set: a committed input with a key no parser reads fails its case ([parsing rules](/reference/library-input#parsing-rules)) |
| `ADAM_MEMORY_FRACTION` | exported unless set as `0.05`, or as the fraction that is 2.5 GB of the node when 5 % is less (a 16 GB CI runner: about `0.15`; at 5 % its AMR cases ran out of blocks): caps `[amr] memory_fraction` of every case, so a case does not allocate and initialize a block pool that fills the node (it was most of a PRISM FNL case's time, [#80](https://github.com/szaghi/adam/issues/80) P5) |

A case **fails** when its outputs differ from its goldens, and also when its run exits non-zero (a crash or the hard
timeout), even if the outputs match: a crash after the last checkpoint is still a crash. The outputs are compared
anyway, for the report. The one exemption is the harness's own termination of a run that hung in `MPI_Finalize` after
its end-of-run marker. A case **skips** when it has no golden for the backend. The summary is `PASS: n FAIL: m SKIP: k`,
and the exit status is non-zero on any failure.

Every case runs on 2 ranks, so a golden is a two-rank golden: a one-rank rerun does not match it.

With `REGRESSION_JOBS` the cases share a node: the harness turns MPI core binding off in them, else every
`mpirun -np 2` binds its ranks to cores 0 and 1 and the cases pile onto two cores
(`PRTE_MCA_hwloc_default_binding_policy=none` for Open MPI 5, `OMPI_MCA_hwloc_base_binding_policy=none` for Open MPI 4),
and `ADAM_MEMORY_FRACTION` keeps every case's block pool small. Under Slurm every `mpirun` is a job step: give the job
2 tasks per worker (`--ntasks-per-node=16` for `REGRESSION_JOBS=8`). On a node
with 4 GPUs, `REGRESSION_JOBS=2 run.sh fnl` runs two cases at a time on two GPUs each.

### Goldens and tolerance

The raw HDF5 checkpoints (about 100 MB per rank for PRISM) are not committed. Each case commits compact references,
compared tolerance-aware:

| Golden | Content | Comparison |
|---|---|---|
| `digest.txt` | for every checkpoint and every field variable, `count, min, max, sum, sum_sq` over all blocks, ranks and (for forests) realms (`src/tests/prism/regression/digest.py`, shared by both suites) | `digest.py compare`, `rtol = 1e-6`, `atol = 1e-3` |
| `*-residuals.dat` | per-iteration residuals | header verbatim, integer columns exact, float columns within the same tolerances |
| `*-conservation_history.dat` (FLUME) | per-iteration volume integrals of the conservative variables (and $W$, $E + W$ under self-gravity) | as the residuals |

The digest reads a save in either layout: one HDF5 file per rank, `<basename>-<step>-procNNNNNN.h5`, or one for all the
ranks, `<basename>-<step>.h5` (`[IO] shared_file`, [#185](https://github.com/szaghi/adam/issues/185); the file names are
listed by `src/tests/common/checkpoints.py`). A shared file's datasets are reduced rank by rank, in the order of the
per-rank files, so the two layouts of one run give the same digest bit for bit, and the goldens serve both.
`REGRESSION_SHARED_FILE=1 run.sh <backend>` runs every case with `shared_file = .true.` added to the `[IO]` sections of
the run directory's copies of its inputs (the committed inputs keep the default).

`rtol = 1e-6` absorbs FMA, libm and MPI-reduction-order differences between compilers and machines (about 9
significant digits are still checked); `atol = 1e-3` is the floor for antisymmetric fields whose `sum` is pure
cancellation noise. The `div_*` diagnostics are excluded from the digest (constraint residues at round-off). Per-block
metadata that differs only by block partitioning (`dxdydz`, `origin`, `time_iteration`) is downgraded to
`SKIP_METADATA`, which lets a multi-realm run be compared with a single-realm golden.

Bitwise identity is checked separately where it is the contract: FLUME's OpenMP build against the serial one
(`run-omp-bitwise.sh`, in CI), and RIPPLE's rank and CRLF legs.

**Golden authority.** The CPU goldens are checked in CI (the fortran-toolchains `gnu-16.2` image: gfortran 16.2.0, Open MPI 5.0.11, varset `ci_gnu`), the
workstation's toolchain; a golden captured with another compiler can fail in CI with no real change. The FNL goldens are captured on the GPU
workstation; the CI runners have no GPU.

## Running

```bash
src/tests/flume/regression/run.sh cpu                      # builds flume-cpu-gnu and flume-cpu-gnu-fft; the CI job (REGRESSION_JOBS=2)
src/tests/flume/regression/run.sh fnl --varset local_nvf   # builds flume-fnl-nvf and flume-fnl-nvf-fft
src/tests/prism/regression/run.sh cpu                      # builds prism-cpu-gnu; the CI job (REGRESSION_JOBS=2)
src/tests/prism/regression/run.sh fnl --varset local_nvf   # builds prism-fnl-nvf
REGRESSION_CASES="sod-x brio-wu" src/tests/flume/regression/run.sh cpu --no-build
```

On the WSL2 workstation the FNL suites run through `run-fnl-local.sh [--no-build]` in each suite directory: it loads
the `nvhpc` module, exports the WSL-only MPI settings of [GPU5](/cookbook/gpu#gpu5-run-on-a-development-box-with-wsl2-not-on-a-cluster)
and calls `run.sh fnl --varset local_nvf`. It needs Lmod; on any other machine call `run.sh` directly.

On medooza a gate builds the four FNL modes (`flume-fnl-nvf`, `flume-fnl-nvf-fft`, `prism-fnl-nvf`, `ripple-fnl-nvf`)
in parallel (their object and module directories are separate) with the `fastlink` overlay, `--varset "iac_nvf
fastlink"`: a regression gate checks correctness, not timings, and the split device link halves the link
([#131](https://github.com/szaghi/adam/issues/131)). Timings stay with the plain `iac_nvf` build.

On a one-GPU box the two ranks share the device. Each FNL rank counts the node-local ranks bound to its device
(through `CUDA_VISIBLE_DEVICES`, `ROCR_VISIBLE_DEVICES`, `HIP_VISIBLE_DEVICES` and the device it picks) and sizes its
block pool for its share; the startup log prints `device shared by N rank(s)`.

### A/B: two executables, bit for bit

`run.sh` compares a run with its goldens within the tolerances above, so it cannot tell an identical result from one
that moved at round-off. A refactoring that must not change the arithmetic (ADAM's integrators replaced by
[SELAH](https://github.com/szaghi/SELAH)'s, [#132](https://github.com/szaghi/adam/issues/132)) is checked with
`src/tests/regression-ab.sh`: one case, run by executable A (the build before the change) and by executable B (after),
one run at a time, every history log compared byte for byte and every checkpoint dataset bit for bit
(`src/tests/regression_ab.py`). On a difference it prints the first divergent row and the largest deviation.
`regression_ab.py RUN_A RUN_B` also compares two run directories of the same case written in the two checkpoint layouts
(one file per rank against one for all the ranks, [#185](https://github.com/szaghi/adam/issues/185)): save by save, every
dataset by name, bit for bit, and the block table of the headers.
`--scheme` overrides `[runge_kutta] scheme` in the run directory's copies of the inputs, so the integrators no
committed case runs are checked without committing an input:

```bash
src/tests/regression-ab.sh --case src/tests/flume/regression/vortex-rk3 \
   --exe-a exe-develop/adam_flume_cpu --exe-b exe/adam_flume_cpu --scheme runge-kutta-2
```

`--set SECTION.KEY=VALUE` (repeatable) overrides any other key in the same way: it replaces the key where the section
sets it and adds it at the end of the section where it does not, in every INI that has the section; a section no INI
has is an error. The overrides are named in the run directory.

**The Riemann matrix** ([#167](https://github.com/szaghi/adam/issues/167)). The committed cases run the ideal-gas
Riemann solvers at width 5 only (HLLC in `sod-hllc`, the LLF of the positivity backbone in `sinks-shu`), so
`src/tests/regression-ab-riemann.sh` runs every model with every solver on two builds, through `--set`: 12 variants of
`sod-hllc` (`euler`, `euler-de`, `euler` with two passive scalars, `euler-de` with two passive scalars: widths 5, 6, 9,
10; each with `llf`, `hll`, `hllc`) and 4 of `sinks-shu` (the backbone at each width):

```bash
src/tests/regression-ab-riemann.sh --backend cpu --exe-a exe-develop --exe-b exe --jobs 4
```

`--family` widens it to the other models whose solvers are RUTH's: `baro` (the isothermal and barotropic Euler cases
`iso-collide-hllc`, `baro-collide-hllc`, each with `llf`, `hll`, `hllc`: 6 variants), `mhd` (ideal MHD on `rj2a-hlld` without
divergence control, with GLM and with EGLM, each with `llf`, `hll`, `hlld`; isothermal MHD on `iso-mhd-tube2` moved to
`weno-riemann`, without and with GLM, and its positivity backbone; barotropic MHD on `baro-mhd-glm-hlld` with and without
GLM; the ideal-MHD positivity backbone without cleaning, `ruth_mhd_backbone_flux`, on `blast-limiter-none`
([#176](https://github.com/szaghi/adam/issues/176) 1.1): 23 variants) and `all` (45). A model may carry an environment
token, `env:NAME=VALUE`: the barotropic MHD case without GLM keeps its `glm_*` keys, so its runs read them as unused-key
warnings (`ADAM_UNUSED_KEYS=warn`, that variant only). A backbone enters the results only on the faces the limiter
limits, so a backbone variant's line also reports `faces limited N`, summed over the steps of run A: N = 0 means the
variant does not cover its backbone. The two MHD backbone variants run `iso-mhd-tube2-limiter` and `blast-limiter-none`
(#176 1.3): `iso-mhd-tube2` with the limiter, the former variant, and `blast-limiter` without cleaning limit no face.

`exe-develop` and `exe` hold `adam_flume_<backend>` and `adam_flume_<backend>_fft`. Each variant prints
`RIEMANN-AB <case>-<model>-<solver> rc <rc>` with the width and the solver its run reported; the exit status is 0 when
every variant is bitwise. A planted sign error in ADAM's former HLL (`+ S_L S_R (q_R - q_L)` made `-`) fails exactly
the four HLL variants, whose B runs abort, and leaves the other twelve bitwise (#167, step 1.2, medooza job 1371552).

The outputs go to `<case>/work-ab-<scheme>/{a,b}`; the exit status is 0 bitwise, 1 different, 3 a run that did not
complete. A block dataset that differs only in its ghost layers (`[grid] ngc` of the case) is a note, not a difference:
two runs of the same FNL executable store different values in some edge and corner ghost cells of a null axis
(3 of the 56 FLUME cases on an A30, their histories and interiors bitwise). The arrays are zeroed at allocation, so the
cells are written with run-dependent values; the cause is not identified.

## FLUME suite

Each case directory `src/tests/flume/regression/<case>/` holds a frozen `input.ini` (a multi-realm case: a forest
manifest plus one INI per realm), most of them copies of a [verification](/applications/flume/verification/) input cut to
a few dozen steps, and the goldens `golden/cpu/` and `golden/fnl/`.

| Script | Role |
|---|---|
| `run.sh cpu` | builds `flume-cpu-gnu` and `flume-cpu-gnu-fft`, runs every case, compares; runs in CI |
| `run-fnl-local.sh` | the same on the GPU (`flume-fnl-nvf` and `flume-fnl-nvf-fft`, `--varset local_nvf`); a workstation gate |
| `run-omp-bitwise.sh` | checks that the OpenMP build reproduces the serial one bit for bit (CI) |

Two executables per backend: every case with `self_gravity = .true.` runs on the `-fft` executable (FFTW on the CPU,
cuFFT on FNL), since every self-gravity solve needs an FFT; the CI job installs `libfftw3-dev`.

### FLUME cases

| Case | Freezes | Issue |
|---|---|---|
| `sod-x`, `sod-y`, `sod-z` | [Sod shock tube](/applications/flume/verification/euler/sod), along each axis | [#35](https://github.com/szaghi/adam/issues/35) |
| `long-block` | the `sod-x` shock tube on blocks of 640 cells: the FNL local fill's copy rows beyond the 511 cells per axis that #157 C4's packed indices held | [#173](https://github.com/szaghi/adam/issues/173) |
| `sod-hllc` | [Sod](/applications/flume/verification/euler/sod) on `weno-riemann`, HLLC | [#47](https://github.com/szaghi/adam/issues/47) |
| `vortex-periodic` | [isentropic vortex](/applications/flume/verification/euler/isentropic-vortex), 100 steps | [#35](https://github.com/szaghi/adam/issues/35) |
| `vortex-rk3` | `vortex-periodic` on the low-storage `runge-kutta-3` at CFL 0.8, final state digested: the only case on the low-storage stage update (every other case runs an SSP scheme, and a low-storage scheme is refused on AMR seams and multi-realm runs). At CFL 0.1 the two schemes agree to $10^{-7}$, inside the digest tolerances; at 0.8 the digest rejects the SSP-54 run | [#95](https://github.com/szaghi/adam/issues/95) |
| `amr-periodic-reflux` | [conservation across AMR seams](/applications/flume/verification/euler/amr-conservation): init-time AMR, reflux | [#35](https://github.com/szaghi/adam/issues/35) |
| `strat2d-amr-balanced` | the [well-balanced mode](/applications/flume/verification/gravity/well-balanced) (`[gravity] equilibrium = atmosphere`) on 2:1 seams with a pressure pulse, 20 steps (GV-8 of `verification/gravity`): the equilibrium residual on the time integrator's register; the same input unbalanced fails its goldens | [#132](https://github.com/szaghi/adam/issues/132) |
| `amr-periodic-reflux-stage` | the same with `reflux_cadence = stage` | [#81](https://github.com/szaghi/adam/issues/81) |
| `shock-cylinder-ib` | [shock over a cylinder](/applications/flume/verification/euler/shock-cylinder), immersed boundary, 120 steps | [#35](https://github.com/szaghi/adam/issues/35) |
| `shock-cylinder-curve` | `shock-cylinder-ib` with the cylinder a [FOSSIL](/applications/flume/verification/euler/fossil-geometry) curve (a 256-gon, `cylinder-256.loop` next to the input): the FOSSIL distance function, the stored wall normals | [#170](https://github.com/szaghi/adam/issues/170) |
| `shock-sphere-stl` | a Mach 2 shock over a sphere, the sphere a FOSSIL STL (an icosphere of 1280 facets, binary, `sphere-1280.stl`), 32³ cells, 20 steps | [#170](https://github.com/szaghi/adam/issues/170) |
| `shock-cylinder-ib-silw`, `shock-cylinder-curve-silw`, `shock-sphere-stl-silw` | the three cases above with the sharp closure (`[solids] closure = silw`, the default since #178 3.4; the three above state `closure = legacy`, their goldens unchanged): CPU goldens from the gnu-16.2 image, FNL goldens from the A30 (within $10^{-6}$ of the CPU's, #178 4.2); figure below | [#178](https://github.com/szaghi/adam/issues/178) |
| `sod-2realm`, `sod-2realm-blocks`, `sod-amr`, `sod-amr-2realm`, `sod-amr-refined` | [multi-realm runs](/applications/flume/verification/euler/multi-realm): mirror seams lined up or not, a 2:1 face, the refined coupling | [#37](https://github.com/szaghi/adam/issues/37), [#51](https://github.com/szaghi/adam/issues/51), [#52](https://github.com/szaghi/adam/issues/52) |
| `rj2a-x`, `rj2a-y`, `rj2a-z` | [Ryu–Jones 2a](/applications/flume/verification/mhd/ryu-jones-2a) | [#41](https://github.com/szaghi/adam/issues/41) |
| `rj2a-hlld` | Ryu–Jones 2a on `weno-riemann`, HLLD | [#47](https://github.com/szaghi/adam/issues/47) |
| `rj2a-2realm` | Ryu–Jones 2a in two realms | [#41](https://github.com/szaghi/adam/issues/41) |
| `rj2a-2realm-alpha` | `rj2a-2realm` with the lagged seam cadence (`end_of_step`, α): the time integrator's copy of the end-of-step seam ghosts into its stages ([#113](https://github.com/szaghi/adam/issues/113)); goldens captured with the executables before SELAH | [#132](https://github.com/szaghi/adam/issues/132) |
| `brio-wu` | [Brio–Wu](/applications/flume/verification/mhd/brio-wu-rj4d) | [#41](https://github.com/szaghi/adam/issues/41) |
| `glm-pulse` | [GLM cleaning](/applications/flume/verification/mhd/glm-cleaning) | [#41](https://github.com/szaghi/adam/issues/41) |
| `orszag-tang` | [Orszag–Tang](/applications/flume/verification/mhd/orszag-tang) | [#41](https://github.com/szaghi/adam/issues/41) |
| `orszag-tang-dflux` | `orszag-tang` with `[diagnostics] divb_flux = .true.`, final state digested: the D_flux diagnostic, whose residual evaluation borrows the time integrator's registers between steps; its div(B) history (`*-divb_history.dat`) is compared with an absolute floor of $10^{-12}$ (the norms are $10^{-6}$–$10^{-4}$) | [#132](https://github.com/szaghi/adam/issues/132) |
| `orszag-tang-eglm` | Orszag–Tang with [EGLM](/applications/flume/verification/mhd/eglm) | [#47](https://github.com/szaghi/adam/issues/47) |
| `rotor` | [MHD rotor](/applications/flume/verification/mhd/rotor) | [#41](https://github.com/szaghi/adam/issues/41) |
| `field-loop` | [field loop](/applications/flume/verification/mhd/field-loop) | [#41](https://github.com/szaghi/adam/issues/41) |
| `rotated-shock-tube` | [rotated shock tube](/applications/flume/verification/mhd/rotated-shock-tube) | [#41](https://github.com/szaghi/adam/issues/41) |
| `uniform-amr-mhd` | MHD on a uniform state across 2:1 faces | [#41](https://github.com/szaghi/adam/issues/41) |
| `blast-limiter`, `blast3d-limiter` | the Balsara–Spicer blast with the [positivity limiter](/applications/flume/verification/mhd/positivity-limiter), 2-D and 3-D | [#47](https://github.com/szaghi/adam/issues/47) |
| `blast-amr-limiter` | the limited blast across two 2:1 seams | [#50](https://github.com/szaghi/adam/issues/50) |
| `shear-viscous` | [viscous waves](/applications/flume/verification/dissipative/viscous-waves) | [#65](https://github.com/szaghi/adam/issues/65) |
| `couette` | [Couette flow](/applications/flume/verification/dissipative/couette) | [#65](https://github.com/szaghi/adam/issues/65) |
| `becker-shock` | [Becker's viscous shock](/applications/flume/verification/dissipative/becker-shock) | [#65](https://github.com/szaghi/adam/issues/65) |
| `alfven-resistive` | [the visco-resistive Alfvén wave](/applications/flume/verification/dissipative/ohmic-alfven) | [#65](https://github.com/szaghi/adam/issues/65) |
| `seam-viscous-amr` | [the dissipative fluxes across 2:1 seams](/applications/flume/verification/dissipative/seam-conservation) | [#65](https://github.com/szaghi/adam/issues/65) |
| `vortex-regrid` | [runtime regrids](/applications/flume/verification/runtime-amr/runtime-regrids): the vortex, 6 regrids | [#74](https://github.com/szaghi/adam/issues/74) |
| `field-loop-regrid` | [runtime regrids](/applications/flume/verification/runtime-amr/runtime-regrids) on MHD: the field loop, 10 regrids | [#74](https://github.com/szaghi/adam/issues/74) |
| `kolmogorov-channel` | the local Kolmogorov resolution marker $r = h/\eta$ (`[amr_marker_N] mode = 7`) at runtime regrids: a 2-D laminar plane channel (Re 100, Mach 0.3, isothermal walls), base level 2 on anisotropic cells ($\Delta x = 2\Delta y$), a regrid every 5 steps, 10 steps, 2 regrids (every block refined, then the wall layers); per-backend goldens | [#133](https://github.com/szaghi/adam/issues/133) |
| `selfgravity-jeans` | [Jeans modes](/applications/flume/verification/self-gravity/jeans): the unstable mode at amplitude $10^{-2}$, FFT solver, 20 steps | [#81](https://github.com/szaghi/adam/issues/81) |
| `selfgravity-amr-stage` | [self-gravity on a static AMR grid](/applications/flume/verification/self-gravity/amr-jeans): multigrid, the seam gravity work, per-stage reflux | [#81](https://github.com/szaghi/adam/issues/81) |
| `selfgravity-star` | [the n = 1 polytrope](/applications/flume/verification/self-gravity/polytrope), isolated boundaries, $16^3$ | [#81](https://github.com/szaghi/adam/issues/81) |
| `selfgravity-star-amr` | [the n = 1 polytrope on AMR](/applications/flume/verification/self-gravity/star-amr) (SV-14): isolated boundaries by the multigrid's James step, the star of radius 0.3 collapsing, the box refined over $32^3$, per-stage reflux, 20 steps | [#87](https://github.com/szaghi/adam/issues/87) |
| `sod-ps` | [passive scalars](/applications/flume/verification/euler/passive-scalars) (PS ps1): the `sod-x` shock tube with two scalars, 1 left and 0 right of the diaphragm | [#92](https://github.com/szaghi/adam/issues/92) |
| `radiative-shock` | [radiative cooling](/applications/flume/verification/euler/radiative-cooling) (CO co7): two streams at the cooling floor $T = 0.1$ collide, 100 cells to $t = 1$, $\Lambda = 0.18\,(T/0.1)^{1.5}$: the shock heating, the cooling layer, the dense layer | [#93](https://github.com/szaghi/adam/issues/93) |
| `noh-de` | [dual energy](/applications/flume/verification/euler/dual-energy) (DE de2): the cold planar Noh shock, Mach 845, with `physical_model = euler-de`, 50 cells, $t = 0.6$; every cell starts cold, so the entropy floor acts every step | [#91](https://github.com/szaghi/adam/issues/91) |
| `iso-tube` | [isothermal equation of state](/applications/flume/verification/euler/isothermal-eos) (EO eo1): the isothermal shock tube, $\rho = 1 \mid 0.125$, $v = 0.3 \mid -0.2$, 100 cells in four blocks, $y$ active, WENO5 flux splitting, $t = 0.2$: the isothermal library, the inert energy slot | [#100](https://github.com/szaghi/adam/issues/100) |
| `periodic-1block` | the isothermal acoustic wave of [EO](/applications/flume/verification/euler/isothermal-eos) on one block not refined at init, every face periodic, 48 cells, $t = 1$: the tree and the maps rebuilt after the BC types are known ([#103](https://github.com/szaghi/adam/issues/103)); equal to the 8-block run bitwise on CPU and FNL; the BC crown map with no row | [#103](https://github.com/szaghi/adam/issues/103) |
| `iso-collide-hllc` | [isothermal equation of state](/applications/flume/verification/euler/isothermal-eos) (EO eo2): two Mach-5 isothermal streams colliding, 100 cells, `weno-riemann` with the isothermal HLLC, $t = 0.5$: the isothermal Riemann kernels, the dense layer at $M_1^2$ | [#100](https://github.com/szaghi/adam/issues/100) |
| `baro-tube` | [barotropic equation of state](/applications/flume/verification/euler/barotropic-eos) (EO eb1): the tube $\rho = 10 \mid 0.5$ on the convex table `POLY`, its left fan crossing the break $\rho = 8$, 100 cells in four blocks, WENO5 flux splitting, $t = 0.15$: the table registry, the barotropic library | [#100](https://github.com/szaghi/adam/issues/100) |
| `baro-collide-hllc` | [barotropic equation of state](/applications/flume/verification/euler/barotropic-eos) (EO eb2): the collision $(1, 3.4) \mid (1.5, -2.6)$ on `POLY`, both shocks into the $\Gamma = 5/3$ segment, 100 cells, `weno-riemann` HLLC, $t = 0.3$: the barotropic Riemann kernels, the Roe secant speed | [#100](https://github.com/szaghi/adam/issues/100) |
| `baro-jeans-box` | [barotropic gases under gravity](/applications/flume/verification/euler/barotropic-gravity) (EO eg4): the barotropic Jeans collapse (`POLY` on $\rho_0 = 5$, amplitude $10^{-2}$), 32² base with the central box refined 2:1, the multigrid Poisson solver, the seam reflux, 20 steps: gravity on the momentum only, the energy row cleared | [#100](https://github.com/szaghi/adam/issues/100) |
| `iso-sinks-shu` | [barotropic gases under gravity](/applications/flume/verification/euler/barotropic-gravity) (EO eg6): the overdense singular isothermal sphere ($A = 29.3$, $c_0 = 0.5$) with a seed sink, isothermal, 16³, isolated self-gravity, the density-only positivity limiter, 30 steps: the sinks' $c_s^2 = c_0^2$; per-backend goldens | [#100](https://github.com/szaghi/adam/issues/100) |
| `iso-mhd-tube2` | [isothermal and barotropic MHD](/applications/flume/verification/mhd/barotropic-mhd) (EO em4): Mignone's isothermal tube 2 (rotational discontinuities), 200 cells in four blocks of one transverse cell, WENO5 flux splitting on Kim's eigenvectors, $t = 0.2$: the isothermal MHD library, the inert energy slot; per-backend goldens | [#100](https://github.com/szaghi/adam/issues/100) |
| `baro-mhd-glm-hlld` | [isothermal and barotropic MHD](/applications/flume/verification/mhd/barotropic-mhd) (EO em4): tube 2 with the densities times 5 on `POLY` (the $\Gamma = 1.4$ segment), mixed GLM, `weno-riemann` with the isothermal HLLD on $P(\rho)$, 200 cells, $t = 0.2$: the barotropic MHD library, the HLLD and GLM kernels; per-backend goldens | [#100](https://github.com/szaghi/adam/issues/100) |
| `sinks-shu` | [sink particles](/applications/flume/verification/sinks/sink-particles) (SI si11): the overdense singular isothermal sphere ($A = 29.3$, $\gamma = 1.001$) with a seed sink at the centre, $16^3$, 30 steps: the deposit into the Poisson source, the CIC gather, threshold accretion, the kick-drift-kick, the sink columns of the history | [#94](https://github.com/szaghi/adam/issues/94) |
| `tgv-small` | [the Taylor–Green vortex](/applications/flume/verification/turbulence/iles-baseline) (T0.2): Re 1600, Mach 0.4, $16^3$ cells on 8 blocks, 20 steps, with the turbulence history on | [#119](https://github.com/szaghi/adam/issues/119) |
| `sod-weno1`, `sod-weno3`, `sod-weno7`, `sod-weno9` | `sod-x` at the other upwind WENO orders (`weno-u-1/3/7/9`; `ngc` 4 and 5 for the last two): the face kernels of every stencil width, which the other cases (all `weno-u-5`) never run; per-backend goldens | [#139](https://github.com/szaghi/adam/issues/139) S0 |
| `sod-hllc-weno7` | `sod-hllc` at `weno-u-7`, `ngc` 4: the interpolation kernels with the weights ratio at a width other than 3; per-backend goldens | [#139](https://github.com/szaghi/adam/issues/139) S0 |
| `tgv-hybrid` | `tgv-small` on `scheme_space = hybrid-kep-weno`: the KEEP-PE central flux and the Ducros sensor; per-backend goldens | [#139](https://github.com/szaghi/adam/issues/139) S0 |
| `sod-amr-weno6` | `sod-amr` with `[amr] seam_ghost_fill = weno6` and `seam_restriction = weno6`, `nj = nk = 6` (the 6-point footprint check covers the null axes): the nonlinear 2:1 seam transfer; per-backend goldens | [#139](https://github.com/szaghi/adam/issues/139) S0 |
| `sod-amr-troubled` | `sod-amr` with `[numerics] reflux_policy = troubled`: the seam WENO-5 sensor that selects the corrected faces; per-backend goldens | [#139](https://github.com/szaghi/adam/issues/139) S0 |
| `sod-hll` | `sod-hllc` with `riemann_solver = hll`: the HLL flux, which no other case runs | [#167](https://github.com/szaghi/adam/issues/167) D3 |
| `sod-hllc-de-ps` | `sod-hllc` with `physical_model = euler-de` and `passive_scalars = 2` (`s1 = s2 = 1` left of the diaphragm): HLLC at width 10, the largest ideal-gas width. With `sod-hll` it keeps RUTH's solvers under the regression although RUTH is fetched from its `main` | [#167](https://github.com/szaghi/adam/issues/167) D3 |
| `iso-collide-hll` | `iso-collide-hllc` with `riemann_solver = hll`: RUTH's isothermal HLL, `ruth_euler_iso_hll` (`ruth_euler_baro_hll` through the EOS hooks before #176 3.3) | [#176](https://github.com/szaghi/adam/issues/176) 1.2 |
| `baro-collide-hll` | `baro-collide-hllc` with `riemann_solver = hll`: `ruth_euler_baro_hll` with the table `POLY` | [#176](https://github.com/szaghi/adam/issues/176) 1.2 |
| `baro-collide-llf` | `baro-collide-hllc` with `riemann_solver = llf`: `ruth_euler_baro_llf` with a table (`iso-sinks-shu` runs it under the isothermal gas only) | [#176](https://github.com/szaghi/adam/issues/176) 1.2 |
| `rj2a-glm-hll` | `rj2a-hlld` with `divergence_control = glm` and `riemann_solver = hll`: `ruth_mhd_glm_hll`, the ideal `frame_hll` and `hll_select` | [#176](https://github.com/szaghi/adam/issues/176) 1.3 |
| `rj2a-eglm-llf` | `rj2a-hlld` with `divergence_control = eglm` and `riemann_solver = llf`: `ruth_mhd_eglm_llf`, the ideal `frame_llf` | [#176](https://github.com/szaghi/adam/issues/176) 1.3 |
| `blast-limiter-none` | `blast-limiter` without cleaning (its GLM keys dropped) and with Wu & Shu's stronger blast ($p = 10^4$ in the disk, $\lvert B\rvert = 1000/\sqrt{4\pi}$, $\beta = 2.5\cdot10^{-6}$): the ideal positivity backbone `ruth_mhd_backbone_flux` on 41392 limited faces over its 100 steps (with `blast-limiter`'s own field the limiter limits none); per-backend goldens | [#176](https://github.com/szaghi/adam/issues/176) 1.3 |
| `iso-mhd-tube2-llf` | `iso-mhd-tube2` on `weno-riemann` (characteristic, 6th-order correction, WENO sensor) with `llf`, no cleaning: `ruth_mhd_baro_llf`, the private `frame_llf` of `ruth_mhd_baro` | [#176](https://github.com/szaghi/adam/issues/176) 1.3 |
| `iso-mhd-tube2-glm-hll` | the same with `divergence_control = glm` and `hll`: `ruth_mhd_baro_glm_hll`, the private `frame_hll` and `hll_select` of `ruth_mhd_baro` | [#176](https://github.com/szaghi/adam/issues/176) 1.3 |
| `iso-mhd-tube2-limiter` | `iso-mhd-tube2` with `positivity_limiter = cell` and the right density $10^{-6}$ (an expansion into near vacuum), 100 steps: `ruth_mhd_baro_backbone_flux` on 6640 limited faces (with the tube's own states the limiter limits none); per-backend goldens | [#176](https://github.com/szaghi/adam/issues/176) 1.3 |

**RUTH's Riemann cores under a golden** ([#176](https://github.com/szaghi/adam/issues/176), phase 1). RUTH is fetched from its `main` with no pin, so only a golden
sees a change of its results between two fetches. Each RUTH Riemann core FLUME calls (frame solver, wrapper, positivity
backbone, Euler entry point) runs in at least one golden of its own module:

| RUTH core | Module | Golden |
|---|---|---|
| `frame_hlld`, no-cleaning HLLD wrapper | `ruth_mhd_solvers` | `rj2a-hlld` |
| `frame_hll`, `hll_select`, GLM wrapper | `ruth_mhd_solvers` | `rj2a-glm-hll` |
| `frame_llf`, EGLM wrapper | `ruth_mhd_solvers` | `rj2a-eglm-llf` |
| EGLM positivity backbone | `ruth_mhd_solvers` | `blast-limiter`, `blast-amr-limiter`, `blast3d-limiter` |
| no-cleaning positivity backbone `ruth_mhd_backbone_flux` | `ruth_mhd_solvers` | `blast-limiter-none` |
| `frame_hlld`, GLM HLLD wrapper | `ruth_mhd_baro` | `baro-mhd-glm-hlld` |
| `frame_llf`, no-cleaning LLF wrapper | `ruth_mhd_baro` | `iso-mhd-tube2-llf` |
| `frame_hll`, `hll_select`, GLM HLL wrapper | `ruth_mhd_baro` | `iso-mhd-tube2-glm-hll` |
| `ruth_mhd_baro_backbone_flux` | `ruth_mhd_baro` | `iso-mhd-tube2-limiter` |
| `ruth_euler_baro_hllc`, `ruth_euler_iso_hllc` | `ruth_euler_baro` | `baro-collide-hllc`, `iso-collide-hllc` |
| `ruth_euler_baro_hll`, `ruth_euler_iso_hll` | `ruth_euler_baro` | `baro-collide-hll`, `iso-collide-hll` |
| `ruth_euler_baro_llf`, `ruth_euler_iso_llf` | `ruth_euler_baro` | `baro-collide-llf`, `iso-sinks-shu` |

Wrapper combinations that run in the [Riemann matrix](#a-b-two-executables-bit-for-bit) only, their cores being under a golden
above: the ideal LLF and HLL without cleaning, the GLM HLLD, the EGLM HLL and HLLD, the barotropic HLLD without cleaning
and the barotropic GLM LLF.

The self-gravity goldens agree across the backends to $9\cdot10^{-14}$ relative in the volume integrals and $E + W$,
and to $1.8\cdot10^{-18}$ absolute in the momentum, which is round-off.



**The default switch** ([#178](https://github.com/szaghi/adam/issues/178) 3.4). The three solid cases with the legacy
closure (their goldens) and the sharp one (the `-silw` cases), final steps: the pressure of the fluid cells within 1.5 h
of the wall against the angle from the upstream stagnation point, and along the line through the body's centre
(`make_doc_figures.py ib-closure-switch`):

![The three solid regression cases, legacy against the sharp closure](/flume/ib-closure-switch.png)

The shocks stand at the same places. Right after the impact (the cylinders at t = 0.126, 0.04 after the incident shock
reached the front), the sharp closure's pressure at the upstream stagnation point is below the legacy one (the mean of
the fluid cells within 1.5 h of the wall and 10° of the stagnation point: 11.41 against 12.03). Under refinement of the
solid band (the case's input with `max_level` 4 and 5, to the same time; medooza job 1374417) the gap closes, not
monotonically: legacy 12.03, 12.14 at h = 1/128, 1/256; sharp 11.41, 12.56, 12.08 at h = 1/128, 1/256, 1/512. The
golden change is a discretisation difference at the regression's resolution. Both closures keep the cylinders' mirror
symmetry to round-off (density: legacy 2e-15 and 1e-14, sharp 1.4e-14 and 7e-14 on the analytic circle and the 256-gon)
since the tie rule of `convex_edge_foot` (#178 3.4: the 256-gon's feet at its vertices depended on the segment order,
1e-2).

## PRISM suite

The suite is the structural-change baseline of PRISM. Each case runs in about a minute per backend and is checked
against committed goldens or, for the seam cases, against a physics oracle. The operational details (golden capture,
tolerance rationale) are also in the suite's
[`README.md`](https://github.com/szaghi/adam/blob/develop/src/tests/prism/regression/README.md).

::: tip Coverage
The suite has 24 case directories (an `input.ini` each). 15 carry a digest golden for the CPU backend and 16 for FNL
(`rmf-fwl` is FNL-goldened only), so a green sweep reports **15 PASS, 11 SKIP** on CPU and **16 PASS, 10 SKIP** on FNL.
A SKIP is a case with no golden for that backend, or one of the two non-case directories `reproducers/` and `slices/`.
The other cases are checked by their own `check.sh`, `scaling.sh` or `coils.sh`.
:::

### Design

- **Structural regressions, not physics.** The cases are CI-sized: `16³` or `8×16×16` cells per realm, `it_max` of
  5 to 10, per-step residual logging. A refactor that changes a reduction, a kernel chain or a seam fill shows up here.
- **Two backends, one baseline.** Every case runs on `prism-cpu-gnu` and `prism-fnl-nvf`; a case is fully covered only
  when it has goldens for both.
- **Fixed two-rank runs.** Every case runs at `mpirun -np 2`, so every run exercises the MPI ghost exchange and the
  decomposition.
- **Deterministic across compilers.** Runtime refinement is off (`amr_iterations = 0`, `[amr] frequency = 999999`), so
  no refinement decision depends on a floating-point comparison mid-run; the initial uniform refinement
  (`iu_ref_levels = 2`) gives 64 leaf blocks over the two ranks.

### PRISM cases

All cases use `fdv_order = 6`. The `rmf*`, `coil-dc-split`, `periodic-pulse-blocks` and `memory-scaling*` cases are `physical_model = EM`; the four `pic-*` cases are `physical_model = PIC`. The `pic-*`, `rmf-open-t0` and `rmf-pec-t0` cases use `ngc = 6`, every other case `ngc = 3`. All but `rmf-hyperbolic` run without divergence correction (`constrained_transport = no`, `divergence_correction = no`); `rmf-hyperbolic` is the only case with hyperbolic (GLM) cleaning, on D and B (`nv = 11`).

#### Digest/residuals-goldened cases

| Case | Realm | Cadence | Scheme | Exercises |
|---|---|---|---|---|
| `rmf`                  | single | — | fd | baseline EM case (4 AC coils); the digest anchor and the β cross-config reference target |
| `rmf-2realm`           | inter (x-split) | α | fd | single-realm `rmf` split at x=0; aggregated digest vs the `rmf` golden ([#13](https://github.com/szaghi/adam/issues/13) Phase D) |
| `rmf-2realm-asymK`     | inter | α | fd | the asymmetric-K validation: realm_1 SSP-33 (K=3) ∥ realm_2 SSP-54 (K=5), the α K-equality-guard removal ([#16](https://github.com/szaghi/adam/issues/16)) |
| `rmf-2realm-stagesync` | inter | β | fd | the load-bearing β oracle — digest must match the single-realm `rmf` golden bit-for-bit ([#18](https://github.com/szaghi/adam/issues/18)) |
| `rmf-fwl`              | single | — | fd | the only fWLayer case (six faces) + 4 coils — guards the FNL fWLayer host→device transfer fix ([#31](https://github.com/szaghi/adam/issues/31)); **FNL-goldened, CPU golden pending CI** |
| `rmf-fwl-amr`          | single | — | fd | `rmf-fwl` with an init-time box marker refining the x-minus slab to level 3: the fWLayer ranges rebuilt on the refined blocks ([#95](https://github.com/szaghi/adam/issues/95) P5.1) |
| `rmf-pml-amr`          | single | — | fd | the same grid with a CFS PML instead of the layer: the PML support and its RK storage rebuilt on the refined blocks ([#95](https://github.com/szaghi/adam/issues/95) P5.1) |
| `pml-exact-decay`      | single | — | fd | the `pml-restart` pulse into a 20-cell classic PML backed by PEC, `[PML] exact_decay = .true.` (SELAH integrates the decay of ψ exactly, [#134](https://github.com/szaghi/adam/issues/134) 2.4a): its `check.sh <cpu\|fnl>` measures the energy sent back into the interior, against the explicit-decay run, within 10 % and below 1.1 × the sampled design reflection |
| `pml-amr-pulse`        | single | — | fd | the same pulse with the y > 0 half refined one level more: the staged path with field in the layer, coarse-fine faces across it ([#134](https://github.com/szaghi/adam/issues/134) 2.4b, the L1 fix of 1.2: the CPU staged path did not advance ψ); `check.sh run <cpu\|fnl>` then `check.sh compare`: CPU = FNL on every cell field to 1e-12 of its vector's scale (measured 9.1e-15) |
| `rmf-hyperbolic`       | single | — | fd | `rmf` with hyperbolic cleaning on D and B (`chi = 1`, damping `alpha = 1e9` 1/s): the GLM state layout, φ and ψ in slots 7 and 8, J in 9..11 ([#61](https://github.com/szaghi/adam/issues/61)). Its two init refusals (`hyperbolic` without constrained transport, `poisson`) are legs of `refusals.sh` |
| `rmf-weno`             | single | — | weno | `rmf` on `scheme_space = weno` (`weno-u-5`): PRISM's WENO path (the Lax-Friedrichs split, the characteristic decomposition, the descaler); **CPU golden only**, FNL refuses `weno` at initialization ([#139](https://github.com/szaghi/adam/issues/139) S0) |
| `periodic-pulse-blocks` | single | — | fd | a Gaussian pulse along +x in a box periodic on every face, 48³ cells as 64 blocks split 32/32 over the two ranks, 192 steps = one period: library periodicity across blocks and ranks |
| `rmf-pec-t0`           | single | — | fd | the four `rmf` coils carrying their current at t0 inside PEC walls: the t0 solves of A (ELISHA) give a divergence-free B ([#84](https://github.com/szaghi/adam/issues/84) E3b); its `check.sh` asserts `max\|div B\| h / max\|B\| ≤ 1e-12` and np 1 = np 2 to 1e-12 |
| `rmf-open-t0`          | single | — | fd | the same coils inside exact/open faces (`Neumann`): the free-space potential in the ghosts, summed on rank 0 ([#84](https://github.com/szaghi/adam/issues/84) E3c); same `check.sh` acceptance, away from the faces |
| `coil-dc-split`        | single | — | fd | two DC coils outside Maxwell (`[coils_input] split`): their static field from the t0 solve of A added in the gather, output and diagnostics, around an AC coil in Maxwell (the device keeps its J only); PEC faces, 10 steps |
| `pic-pec-t0`           | single | — | fd | the t0 electric field of a PIC plasma box between PEC walls: `div D = rho` up to the checkerboard mode ([#84](https://github.com/szaghi/adam/issues/84) E3b); `check.sh` bound `1e-12 max\|rho\|`, np 1 = np 2 |
| `pic-open-t0`          | single | — | fd | the same plasma inside exact/open faces ([#84](https://github.com/szaghi/adam/issues/84) E3c); `check.sh` bound `1e-11 max\|rho\|` beyond 3 cells of the faces, np 1 = np 2 |
| `pic-pml-t0`           | single | — | fd | the `pic-pec-t0` plasma with a classic PML on every PEC face: the layer stands for open space in the t0 solves (exact/open kind, free-space ghosts); `check.sh` as `pic-open-t0`, and no t0 solve by the direct FFT of the PEC closure |

#### PIC cases (`check.sh`-driven, goldens in `golden-check/`)

Both run the production PIC path (TSC, conserving current `esirkepov_Q10` with the coherent gather, the t0 elliptic solves (ELISHA),
FD6, SSP(5,4), fixed seed) through the shared driver `pic_check.sh`, as legs: CPU np 1 on one block for the first 4
steps, FNL np 1, and FNL np 2 on the same grid as 64 blocks. Every leg also asserts Gauss's law at t0 and charge
conservation to round-off. Their goldens sit in `golden-check/`, not `golden/`, because `run.sh` runs every goldened case
at `-np 2`, which the single-rank CPU leg refuses; `run.sh` reports them as SKIP.

| Case | Exercises |
|---|---|
| `pic-periodic`   | uniform plasma periodic on every face, plane wave of one box length, 32×24×24 cells, 40 steps: periodic current fold and particle wrap on three axes |
| `pic-slab-pulse` | a plasma slab 3 c/ω_pe thick, PEC along x and periodic in y, z, `gaussian_derivative_pulse` through the slab, 384×24×24 cells, 1152 steps |

`pic-t0-current` (own `check.sh <cpu|fnl>`, no golden): one electron at a TSC cell face moving at 0.2 c in a uniform
B_z, TSC + `esirkepov_Q10`, 24³ cells, step 0 at CFL 0.5 and 0.25: the t0 conserving current, the Δt → 0 limit of the
Esirkepov chord, must not depend on the step (J equal to 1e-12; the finite chord gave 1.0e-3).

`pic-ext-gather` (own `check.sh <cpu|fnl>`, reference `reference-probes.dat`): one electron gyrating in a uniform B_z
of 0.43 T, 20 steps: the probe D and B equal the CPU reference to 1e-10. The external fields reach the gather on a copy
of the field, never through the state.

#### Capacity probes (no golden)

`memory-scaling` runs a minimal EM case (`it_max = 1`) at `-np 1` and `-np 2` and asserts, through `scaling.sh`, how the
per-rank block capacity `nb` scales: it halves on the CPU (host memory shared by the ranks of a node) and stays constant
on FNL (one device per rank). `memory-scaling-coils` is the same case with the four `rmf` coils; `coils.sh` asserts that
the capacity budget counts 3 block-sized fields per coil.

#### Inter-realm 1:1 seam anchor

`rmf-2realm-fd-pulse` — a source-free Gaussian pulse split at x=0 into two same-resolution realms glued by a **β** mirror seam. It isolates the seam *mechanism* (inter-realm peer copy) from any resolution *jump*: a 1:1 seam must be div-free exactly like a 1:1 intra-block interface, and it holds `div(B) = div(D) = 0` — **but only under β**. Under α the seam ghosts go unfilled during RK substages and div(B) leaks (this is the [#31](https://github.com/szaghi/adam/issues/31) diagnosis). For a 1:1 same-`dt` seam, β is correct and required.

It carries a **`check.sh` oracle** (three legs, `-np 1`, CPU by default, `PRISM_EXE=` to override):

1. **β cadence, as committed** — `max|div(D)|` and `max|div(B)|` must both sit at round-off (`1.0E-13`) on **both** realms. Measured: **exactly `0.0`** for all four quantities.
2. **Health** — both realms reach 100% with no error/abort/NaN and both divergence histories exist.
3. **α cadence, negative control** — rewriting `coupling_cadence` to `end_of_step` must push `div(B)` *above* tolerance. Measured: **`4.56E+02`**, identically on both realms. Without this leg the first two could pass vacuously (a seam that stopped being exercised would also read zero), so it is what gives the oracle teeth. It asserts only *that* α leaks, not a magnitude — α's drift is not a quantity this suite has reason to hold fixed.

::: warning Not run by `run.sh`
Like the AMR-seam oracles, this `check.sh` is invoked **by hand**, not by the sweep — and the case has no digest golden, so `run.sh` reports it as a SKIP. Run it directly after touching `fill_seam_from_peer_forest`, `post_step_forest`, or any forest seam path.
:::

#### FV reflux on a capped last step

`rmf-amr-fv-pulse-timed` ([#38](https://github.com/szaghi/adam/issues/38)) — the source-free pulse of `rmf-amr-fd-pulse` on the FV path, a band x ∈ [-0.03, 0.03] refined 2:1 (two seam planes, both x boundaries coarse) and **time-driven**: `time_max` is 4.5 steps, so PRISM caps the fifth step at half a step. With J = 0 the FV update with reflux keeps the domain integrals of D and B constant, and the Berger-Colella correction must be scaled by the step the update used, not by the forest's uncapped `dt`. Its `check.sh` asserts that the last step is capped, that the reflux diagnostic is printed, and that every integral drifts by at most `1e-9` (relative to the largest D, or B, integral). The y extent is twice that of `rmf-amr-fd-pulse` (12σ each side): with the narrower box the Gaussian tails leak through the y faces and even the grid without seams drifts by 1e-8 per step. The reflux-sensitive integral is ∫Dz (its x-flux is Hy); ∫Bx has no x-flux and cannot see the defect. Measured on CPU and FNL: ∫Dz drifts 1.0e-11 over the four full steps (the seams' disturbance reaching the x boundaries) and 2.2e-11 after the capped one. **Negative control** (the fix reverted): the same drift up to step 4, then **1.4e-7** on the capped step, 6500 times larger; the tolerance sits 45× above the fixed run and 140× below the reverted one.

#### Inter-realm misaligned-block anchor

`rmf-2realm-fv-pulse-blocks` ([#51](https://github.com/szaghi/adam/issues/51)) — the 1:1 mirror pulse on the FV path (`fv_centered`, 20 steps) with the seam blocks of the two realms not lined up: one realm on 4 blocks per axis (the same cells), first realm 1 (the register side: each register face holds 2x2 realm-2 faces), then realm 2 (each realm-2 face scattered into 4 register faces). Its `check.sh` asserts that the register closes exactly, `max|F_coarse-F_fine_sum|` = 0 on every face and step (320 and 80 lines), and that the fields match the single-realm FV pulse within `1e-13`. They are not compared bitwise: PRISM FV is not invariant under a change of block layout at round-off (the single realm alone on 4 blocks per axis instead of 2 differs by 6.6e-16). Measured on CPU and FNL: mismatch 0, fields within 3.7e-15.

#### Inter-realm 2:1 seam anchor

`rmf-2realm-fd-pulse-refined` ([#52](https://github.com/szaghi/adam/issues/52)) — `rmf-amr-fd-pulse` split at its 2:1 face x=0 into a fine realm (x<0, one level finer, no marker) and a coarse realm (x>0) glued by `coupling = refined`, β cadence. The union is the single-realm cell set, so the split must reproduce `rmf-amr-fd-pulse` **bit for bit**, including its [#29](https://github.com/szaghi/adam/issues/29) seam div(B) source: the inter-realm 2:1 seam reuses the intra-realm formulas, so the source must be neither smaller nor larger. Its `check.sh` (`-np 2` by default, `--np N`, `PRISM_EXE=` to override) runs both and asserts:

1. **Health** — both runs reach 100% with no error/abort/NaN.
2. **Fields** — every checkpoint field (B, D, J, `div_*`, `res_*`) bitwise on every cell (`multirealm_oracle.py --fields-only --tol 0`). Measured: 147456 cells, 27 fields, CPU and FNL.
3. **Divergence histories** — at every step the single-realm `max|div(D)|` and `max|div(B)|` equal the larger of the two realms' values. Measured: `max|div(B)|` 6.86 → 12.65 in both, the coarse realm holding the maximum at steps 1–2 and the fine one at steps 3–5.
4. **Seam div(B) monitor** — `[IO].seam_divB_tol = 1` (warn-only) fires on the split.

At `-np 2` the refined split leaves one rank with no block of a realm, so the case also exercises the collective ghost update on an empty rank. Like the 1:1 anchor, the case has no digest golden and is run by hand.

#### AMR-seam cases (digest-goldened **and** `check.sh`-driven)

Three single-realm cases carry a static intra-realm **2:1 AMR jump** (`markers_number = 1`, an AMR_GEO box marker covering the x<0 half). They are doubly covered: digest + residuals goldens on **both** backends ([#24](https://github.com/szaghi/adam/issues/24)), which `run.sh` checks like any other case, **plus** a bespoke `check.sh` asserting a physics oracle with a marker-off control leg for contrast. The oracles are *not* invoked by `run.sh` — run them directly (they are the only thing that checks the seam `div(B)` behaviour).

| Case | Scheme | `check.sh` oracle |
|---|---|---|
| `rmf-amr`          | `fv_centered` | refinement happens → 2:1 jump exists; the AMR seam registers (`SEAM_KIND_INTRA_REALM_AMR`); Berger-Colella reflux fires non-zero; np1 ≡ np2 register parity ([#28](https://github.com/szaghi/adam/issues/28)) |
| `rmf-amr-fd`       | `fd_centered` | control `max\|div(B)\| ≤ 1e-13` (interior identity intact); seam `max\|div(B)\|` within ±5% of a pinned baseline; div(J) truthfulness within a factor-3 band ([#26](https://github.com/szaghi/adam/issues/26)) |
| `rmf-amr-fd-pulse` | `fd_centered` | source-free two-invariant oracle (`div(D)` structural-zero, `div(B)` seam baseline ±5%); a `--convergence` `p_obs ≥ 0.8` refinement ladder; and the RK-contract legs — leap-splitting refusal + SSP-11 instrument ([#25](https://github.com/szaghi/adam/issues/25)) |

The pulse case is the valid convergence instrument: with `J = 0` the Maxwell system conserves both discrete divergences, so any seam `div(B)` is attributable to the 2:1 jump alone (no coil `h⁻²` contamination). Its `--convergence` leg is what pins the seam `div(B)` source as O(h^p) truncation-order (see [`div(B)` at 2:1 seams](/concepts/forest#the-2-1-seam-is-not-div-free-accept-truncation)).

### Reproducers

`src/tests/prism/regression/reproducers/` holds standalone minimal reproducers (not cases): `fnl_mpi_rndv.sh` for the FNL UCX-rendezvous SIGABRT on WSL ([#12](https://github.com/szaghi/adam/issues/12), the `UCX_RNDV_THRESH=inf` workaround) and a gfortran-16 debug-mode `-fcheck=bounds` false-positive reproducer.


### Research cases

Research and development inputs live under `src/tests/prism/<backend>/{fd,fv}/<family>/`: long integrations, full AMR,
sized for physics validation. They are not regression anchors, and `run.sh` never descends into them.

## Unit tests

The library and application unit tests are separate build modes (`test-*` in [build modes](/reference/build-modes)),
run as `mpirun -np <N> exe/<test_executable>`. The families are AMR (`test-amr-*`, `test-tree-closest-block`, `test-periodic-ghost`), seams
(`test-seam-interpolation`, `test-quadtree-seam-ghost`), the elliptic adapter (`test-elliptic-adapter`, its
`-xfail` twin: ELISHA's own solvers are tested in ELISHA), the SELAH time integrators (`test-selah-stepper-smoke`, CPU and FNL: the
dependency builds and steps on each backend; `test-stepper-object`, `test-stepper-object-xfail`: the adapter,
[#132](https://github.com/szaghi/adam/issues/132)), PRISM reflux (`test-prism-reflux-apply`),
turbulence (`test-sgs`, `test-kep`, `test-wm`, `test-df`), and FLUME's libraries and user criteria (`test-flume-*`,
`test-ripple-crest-criterion`). The tests the FLUME cases rely on are described in
[FLUME unit tests](/applications/flume/verification/unit-tests).

Changes to core numerics or parallel logic are gated on both maintained toolchains (versions in
[install](/start/install)): gfortran for the CPU backend (the `*-debug` modes add bounds checking and FPE traps) and
nvfortran for FNL.

## See also

- [Regression cookbook](/cookbook/regression): run a suite, add a case, refresh a golden, bring up a new machine.
- [Forest (multi-realm)](/concepts/forest): the seam machinery the PRISM cases exercise.
- [`kernel_inventory.md`](https://github.com/szaghi/adam/blob/develop/src/tests/prism/regression/kernel_inventory.md):
  the PRISM-FNL OpenACC kernel-class audit.
