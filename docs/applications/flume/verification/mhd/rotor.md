# MHD rotor

| ID | Group | Milestone | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|---|
| MV-13 | Ideal MHD | M2 ([#41](https://github.com/szaghi/adam/issues/41)) · P6b | P | CPU, FNL | yes | `rotor` |

## Case and scope

A dense disc spins in a magnetised ambient gas (Balsara & Spicer 1999; the first rotor of Tóth 2000) and launches
torsional Alfvén waves that brake it, compresses the field and drives strong shocks: a stringent 2-D test of positivity
and of the multi-dimensional field evolution. There is no exact solution; the oracle checks:

- **symmetry:** the 180° rotation composed with $\mathbf{B} \to -\mathbf{B}$ (the ambient field is uniform) maps the
  solution to itself. A symmetry defect of the scheme is at truncation level ($10^{-3}$) from the first steps; a correct
  scheme leaves a round-off seed amplified by the flow;
- **positivity:** the floors are disabled, so a non-positive density or pressure stops the run.

There is no conservation check: the outflow boundaries do not conserve.

## Models and numerics

| Item | Choice | Code |
|---|---|---|
| Equations | ideal MHD, $\gamma = 1.4$ ($c_p = 3.5$, $c_v = 2.5$) | [models](../../models#ideal-mhd) |
| Space | WENO5 flux splitting on characteristic variables; `weno-riemann` under `--numerics` | `compute_residuals_weno`, `compute_residuals_riemann`, [`adam_flume_cpu_object.F90`](https://github.com/szaghi/adam/blob/develop/src/app/flume/cpu/adam_flume_cpu_object.F90) |
| Divergence control | GLM, $c_h = 6$ (`glm_ch_check = error`), `glm_alpha = 0.18`, `glm_damping_length = 1.0` | `mhd_glm_face_split_fluxes`, [`adam_flume_mhd_library.F90`](https://github.com/szaghi/adam/blob/develop/src/app/flume/common/adam_flume_mhd_library.F90); [models](../../models#divergence-control-mixed-glm) |
| Floors | disabled | [models](../../models#positivity-floors) |
| Time | SSP Runge–Kutta, 5 stages (`runge-kutta-ssp-54`), CFL 0.4 | [`adam_stepper_object.F90`](https://github.com/szaghi/adam/blob/develop/src/lib/common/adam_stepper_object.F90) (SELAH) |
| Boundaries | zeroth-order extrapolation (outflow) | `set_boundary_conditions`, [`adam_flume_cpu_object.F90`](https://github.com/szaghi/adam/blob/develop/src/app/flume/cpu/adam_flume_cpu_object.F90); [boundary conditions](../../boundary-conditions#extrapolation-zeroth-order-constant) |
| FNL backend | the same kernels on the device | [`adam_flume_fnl_object.F90`](https://github.com/szaghi/adam/blob/develop/src/app/flume/fnl/adam_flume_fnl_object.F90) |

## Initial and boundary conditions

| Item | Value |
|---|---|
| Domain | $[0, 1]^2$, $z$ null |
| Grid | the vortex grid of [V2](../euler/isentropic-vortex) (quadtree, $4 \times 4$ blocks), $256^2$ cells ($64^2$ per block); a power of two, so the cell centres are exact binary fractions and the initial state is bitwise symmetric (Tóth uses $200^2$) |
| Ranks | 2 |
| Initial condition | [`mhd-rotor`](../../initial-conditions#mhd-rotor): ambient $\rho = 1$ at rest, $p = 1$, $\mathbf{B} = (5/\sqrt{4\pi}, 0, 0)$; disc $\rho = 10$ for $r < 0.1$ around $(0.5, 0.5)$, rigid rotation at speed 2 at $r = 0.1$, linear taper to $r = 0.115$ |
| Boundaries | `extrapolation` on $x$ and $y$ |
| Final time | $t = 0.15$ (1152 steps) |

## Input files

| File | Role |
|---|---|
| `src/tests/flume/verification/mhd/rotor/make_rotor.py` | writes the input from `vortex/vortex-n064.ini` (`--cells`, `--cfl`, `--time-max`, `--glm-ch`, `--it-save`) |
| `src/tests/flume/verification/mhd/rotor/check.sh` | runs the case (`--np N`, `--numerics SPEC`, `--legs mv13`) |
| `src/tests/flume/verification/mhd/orszag-tang/orszag_tang_oracle.py` | the symmetry check, `--field-parity even` (the $\mathbf{B} \to -\mathbf{B}$ composition) |
| `src/tests/flume/verification/make_doc_figures.py` `fig_rotor` | draws `rotor.png` from `<runs>/rotor` (`--only rotor`) |

```bash
cd src/tests/flume/verification/mhd
rotor/check.sh                                                     # CPU (about 10 min)
FLUME_EXE=$PWD/../../../../../exe/adam_flume_fnl rotor/check.sh    # FNL
rotor/check.sh --numerics hlld:primitive                           # weno-riemann, HLLD, primitive interpolation
```

`make_doc_runs.sh <runs> mhd` writes the figure run (`<runs>/rotor`: $256^2$); `make_doc_figures.py --runs <runs>` draws it.

## Results

![MHD rotor](/flume/rotor.png)

*Density and magnetic pressure $\lvert B\rvert^2/2$ of the rotor.*

| Check | Bound | CPU | FNL |
|---|---|---|---|
| symmetry (180° rotation with $\mathbf{B} \to -\mathbf{B}$), splitting, $t = 0.15$ | $10^{-8}$ | $6.5\cdot10^{-10}$ (2026-11-22; $1.8\cdot10^{-9}$ at M3-P3c; $10^{-11}$ at step 100) | $6.4\cdot10^{-10}$ |
| positivity (floors disabled) | run completes | pass | pass |
| `--numerics`: symmetry at step 100 | $10^{-8}$ | HLL $5.0\cdot10^{-13}$, HLLD primitive $3.6\cdot10^{-12}$ (without the sensor $3.0\cdot10^{-12}$), HLLD characteristic $3.8\cdot10^{-12}$ | $3.9\cdot10^{-13}$, $4.2\cdot10^{-12}$ ($4.3\cdot10^{-12}$), $3.2\cdot10^{-12}$ |
| `--numerics`: symmetry at the end, HLL | $5\cdot10^{-10}$ | $4.4\cdot10^{-11}$ | $1.2\cdot10^{-11}$ |
| `--numerics`: symmetry at the end, HLLD primitive | $7\cdot10^{-4}$ (one sensor flip, see below) | $6.08\cdot10^{-5}$ | $6.08\cdot10^{-5}$ |
| `--numerics`: symmetry at the end, HLLD primitive without the sensor | $4\cdot10^{-6}$ | $3.4\cdot10^{-7}$ | $1.8\cdot10^{-8}$ |
| `--numerics`, since [#138](https://github.com/szaghi/adam/issues/138) (night 2026-11-30): symmetry at step 100 and at the end, HLLD primitive (with and without the sensor), HLL primitive | as above | $0$ at CFL 0.4 and $0.4\,(1+10^{-8})$ (bit for bit); HLL characteristic $7.3\cdot10^{-14}$, HLLD characteristic $2.8\cdot10^{-10}$, splitting $6.3\cdot10^{-13}$ | default build: $1.9\cdot10^{-7}$, $2.5\cdot10^{-4}$ (one flip); `-gpu=nofma`: $0$ at both CFLs (bit for bit) |
| `--numerics`, since [#166](https://github.com/szaghi/adam/issues/166) (night 2026-12-01): symmetry at step 100 and at the end, HLLD and HLL characteristic, HLLD primitive, at CFL 0.4 and $0.4\,(1+10^{-8})$ | as above | $0$ for all (bit for bit; characteristic $2.8\cdot10^{-10}$ and $7.3\cdot10^{-14}$ before) | `nofma` overlay: $0$ for all; default build: HLLD characteristic $5.7\cdot10^{-10}$, $3.4\cdot10^{-10}$, HLL characteristic $5.0\cdot10^{-14}$, $7.6\cdot10^{-14}$, HLLD primitive $1.9\cdot10^{-7}$, $2.5\cdot10^{-4}$ (one flip) |
| `--numerics`, since #166 G1 (2026-12-02): symmetry at step 100 and at the end, HLLD and HLL characteristic and primitive, HLLD primitive without the sensor, at CFL 0.4 and $0.4\,(1+10^{-8})$ | $10^{-8}$ for all five (the rows above and below are the bounds before) | $0$ for all (rows since #138 and #166) | default build (no FMA): $0$ for all (job 1371272; check.sh with the new bounds, 1371277) |
| `--numerics`: symmetry at the end, HLLD characteristic | $8\cdot10^{-9}$ | $7.4\cdot10^{-10}$ | $3.6\cdot10^{-10}$ |
| `--numerics`: symmetry at the end, any other spec | $10^{-4}$ (gross failures only) | not measured | not measured |

*Measured: ADAM `0bcdf870`, CPU gfortran 16.2.0 + Open MPI 5.0.11 (`iac_gnu`) on medooza, FNL nvfortran 26.9, CUDA
12.9 (`iac_nvf`) on NVIDIA A30, 2026-11-22 (`rotor/check.sh --numerics <spec>`, job 1369317): the `--numerics` rows at
the end. Repeated on ADAM `0bcdf870` + the night-2026-11-22 tree, medooza (gnode22) and
A30, 2026-11-23 (`rotor/check.sh`, `rotor/check.sh --numerics <spec>` for the four specs, jobs 1369376 CPU, 1369378
FNL): every end value the same to the printed digits, plus the splitting row and the step-100 row. Repeated again on
ADAM `95ffd728` + the night-2026-11-22 tree (part 3), medooza and A30, 2026-11-23 (`rotor/check.sh --numerics <spec>`
for the four specs, job 1369637): the same to the printed digits. The positivity row is from M3-P3c (2026-10-01). The
row since #138: ADAM develop `45646cc6` + the night 2026-11-30 (SETH `4b1786e`), medooza CPU and A30 (jobs 1371014
CPU, 1371034 A30 default, 1371043 A30 `-gpu=nofma`; the other CPU specs on WSL, the same toolchain).*

$w$ and $B_z$ stay exactly 0 on the CPU.

Related cases: [Orszag–Tang](./orszag-tang) shares the symmetry oracle; [MHD on `weno-riemann`](./weno-riemann)
explains the two-point symmetry check; [multi-realm runs](../euler/multi-realm) split this rotor on a quadtree.

## Findings

- The final symmetry defect grows from round-off and orders by the dissipation of the solver and by the backend's
  round-off: the least dissipative interpolations amplify the seed most, and FNL contracts differently into FMAs. The
  exception is a flip of a switch, below.
- A single end-of-run tolerance cannot separate a round-off seed from a defect across solvers, so under `--numerics`
  the symmetry is asserted twice: at step 100, before the flow amplifies the seed, within $10^{-8}$, and at the end
  within a bound per spec (`rotor/check.sh`): 10 times the larger of the CPU and FNL defects measured on 2026-11-22,
  rounded up to one digit; a spec never measured keeps $10^{-4}$, which catches only a truncation-level defect
  ($10^{-3}$).
- **HLLD primitive with the sensor flips a switch.** Its end defect is $6.08\cdot10^{-5}$ on both backends, against
  $2.2\cdot10^{-9}$ before `a2258f41` ("FLUME CPU integrates with SELAH", [#132](https://github.com/szaghi/adam/issues/132)).
  The commit changed only the order of the Runge–Kutta sums: SELAH adds $\Delta t\sum_k a_{sk}R_k$ to $q$ once, the
  order of the former FNL kernels, where `rk_object` added each term to $q$ in turn. With the former order restored in
  SELAH's two kernels (a scratch build), the run is bitwise that of `a8f3fbd2`, $2.22\cdot10^{-9}$ at the end. The
  defect is a jump: the time series reads $6\cdot10^{-10}$ at step 910 and $5\cdot10^{-7}$ at step 920. At step
  912, stage 5, the WENO sensor of the flux correction ($\min_k w_k/d_k \ge \tau = 0.2$) reads
  $\tau - 7.2\cdot10^{-10}$ at the $x$ face $(0.371, 0.693)$ and $\tau + 3.4\cdot10^{-10}$ at its image: the round-off
  seed, $10^{-9}$ by then, is larger than the distance to $\tau$, so the correction is dropped on one side only. Both
  summation orders are a lottery on the seed: with the CFL moved by $10^{-8}$ (relative) the end defect is
  $3.4\cdot10^{-7}$ or $2.5\cdot10^{-4}$ with SELAH's order, $3.1\cdot10^{-7}$ or $1.9\cdot10^{-4}$ with the former one.
  CPU and FNL give the same value because they now sum in the same order and meet the same face. The end bound of
  this spec is therefore the rule's $7\cdot10^{-4}$, which admits a flip; the step-100 check, before the seed reaches
  $\tau$, is the one that catches a defect of the scheme. The other specs with the sensor flipped no face in the runs
  measured, and could on another seed (medooza CPU, gfortran 16.2, 2026-11-23, jobs 1369623, 1369628; reproduced on
  2026-11-29: $6.08\cdot10^{-5}$ at CFL 0.4, $2.48\cdot10^{-4}$ at $0.4\,(1+10^{-8})$, job 1370809, with
  `check.sh --cfl`).
- **A ramp of the sensor does not remove the lottery: it makes the symmetry worse**
  ([#154](https://github.com/szaghi/adam/issues/154), tried and not kept). With the correction weight
  $s = \min(1, \max(0, (\min_k w_k/d_k - \tau + r)/(2r)))$ instead of the step, $r = 0.05$ gives an end defect of
  $1.5\cdot10^{-2}$ ($1.7\cdot10^{-2}$ with the CFL moved by $10^{-8}$) and $1.1\cdot10^{-5}$ ($6.0\cdot10^{-6}$) already
  at step 100 (256$^2$, job 1370809). At 64$^2$ and step 100 the defect
  grows with $r$: $4.4\cdot10^{-12}$ for the step and for $r = 10^{-9}$ (bitwise the same run), $3.7\cdot10^{-12}$ to
  $6.0\cdot10^{-11}$ for $r = 0.01$ to $0.1$ (job 1370814). So $\min_k w_k/d_k$ is not itself mirror-symmetric to
  round-off: a continuous function of it carries its asymmetry into the flux at every face of the ramp, the step only at
  a face that crosses $\tau$. The likely source (not measured face by face) is the WENO weights' evaluation order,
  which is not mirrored for a face and its image, and their sensitivity where the smoothness indicators are small; a
  remedy would make that evaluation mirror-symmetric (SETH's kernels).
- **The lottery is gone on the CPU: the run is mirror-symmetric bit for bit** ([#138](https://github.com/szaghi/adam/issues/138),
  [SETH#8](https://github.com/szaghi/SETH/issues/8) G2, night 2026-11-30). SETH's WENO-JS kernels alone (the mirror
  order, SETH#8's fold) were not enough: the CPU still flipped at CFL 0.4 ($6.08\cdot10^{-5}$), its state off by 1 ulp
  from the first step. A step-by-step probe of the symmetry showed LLF and HLL exactly symmetric and HLLD not, and a
  driver over random state pairs found the three causes in FLUME's HLLD: the contact speed subtracted the two total
  pressures one at a time, the star pressure multiplied the two $S - u_n$ left to right (the image multiplies in the
  other order), and at a tie at zero speed ($B_n = 0$, $S_M = 0$: the fluid at rest outside the disc) the branch
  `ssL >= 0` sent a face and its image (`-0 >= 0`) to the same side. Grouped, and with the tie taking the mean of the
  two candidate fluxes, the CPU run is $0$ at step 100 and at the end, at both CFLs; HLLD without the sensor and HLL
  too. With the scale-invariant weights the descaler $\mu$ sums the stencil in mirror pairs for the same reason.
- **On the A30 FMA contraction breaks it.** With the default build (nvfortran 26.9, `-fast`, `-gpu=lto`) products are
  contracted into FMAs, which round a face and its image differently: 1 ulp from the first step, then
  $1.9\cdot10^{-7}$ at CFL 0.4 and a flipped face ($2.5\cdot10^{-4}$) at $0.4\,(1+10^{-8})$. Built with
  `-gpu=nofma` the A30 run is exactly symmetric step by step and at the end, $0$ at both CFLs (job 1371043); on three small regression cases it costs $-0.4$ to
  $+1.2\,\%$ of the wall time (job 1371048, not a production timing). The bound of the HLLD primitive spec stays the rule's
  $7\cdot10^{-4}$, since the FNL default build still flips.
- **The bounds since #166 G1** (2026-12-02): the NVF builds no longer contract FMAs, and the default A30 build gives
  $0$ for HLLD and HLL, characteristic and primitive, and HLLD primitive without the sensor, at step 100 and at the end
  and at both CFLs (job 1371272), as the CPU does. Every bound of these five specs is the rule's floor, $10^{-8}$ (10
  times the larger defect, 0); a spec never measured keeps $10^{-4}$.
- **The characteristic reconstruction is mirror-exact since #166.** Two drivers over random states,
  `test_flume_mirror_projection` and `test_flume_mirror_riemann` (the latter RUTH's `ruth_test_mhd_mirror` since
  [#176](https://github.com/szaghi/adam/issues/176) 4.2, the solvers being RUTH's), compare a face with its mirror image bit for bit. The
  eigenvectors, the projected fields and the descaler were already exact; the back-projection summed the waves left to
  right, and the image, whose waves of each pair are swapped, rounded differently. Summed in mirror pairs, the CPU run is
  $0$ with HLLD and HLL characteristic at both CFLs. On the A30 the `nofma` build was still off ($3\cdot10^{-10}$): the same
  driver compiled with nvfortran found the slow rows 3 and 5 of the left eigenvectors, four-term sums the compiler
  re-associated; written with explicit grouping, the A30 run with `nofma` is $0$ for every spec measured (jobs 1371245 CPU,
  1371253 A30 `nofma`, 1371255 A30 default). The default A30 build of that night still contracted FMAs and still
  flipped at $0.4\,(1+10^{-8})$; since #166 G1 the default build is `nofma` (above).
- **The noise of the smoothness indicators is a different defect.** SETH evaluates them as a quadratic form of the raw
  values, which cancels on large data: the amplifier of the MV-15 blast's layer drift
  ([quadtree AMR](./quadtree-amr)). Evaluated in difference form (a scratch build of SETH) they leave this flip in
  place: $6.08\cdot10^{-5}$ and $3.5\cdot10^{-4}$. The flip is the evaluation order, the drift is the cancellation.
- The end defects moved since M3-P3c (the SSP(5,4) tableau fix #104 and SELAH #132 changed the round-off seed): HLLD
  characteristic $1.1\cdot10^{-7} \to 7.4\cdot10^{-10}$, splitting $1.8\cdot10^{-9} \to 6.5\cdot10^{-10}$, HLLD primitive
  without the sensor $7.4\cdot10^{-8} \to 3.4\cdot10^{-7}$ (CPU).
