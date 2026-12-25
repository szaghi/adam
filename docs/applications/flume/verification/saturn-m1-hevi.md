# Saturn polar polygons: M1 3-D HEVI-IMEX verification

| ID | Group | Milestone | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|---|
| SM1 (`3.1`–`G3`) | Rotating planetary atmospheres | Phase 3 ([#186](https://github.com/szaghi/adam/issues/186)) · G3 | P + C | CPU, FNL | yes | `test_stepper_imex`, `test_quadtree_seam_ghost`, `baro-jeans-box`, `tgv-hybrid` |

## Case and scope

Phase 3 of the Saturn polar-polygon roadmap ([#186](https://github.com/szaghi/adam/issues/186)) lifts FLUME from the
[Phase-2 1.5-layer shallow-water solver `M0`](./saturn-m0-rsw) to the 3-D compressible baroclinic solver `M1` spanning
five pressure decades (`10 bar -> 0.1 mbar`, $nk = 120$, $\Delta z = 4.836\ \mathrm{km}$ against horizontal block spacing
$\Delta x = 375\text{–}1\,500\ \mathrm{km}$, $\Delta x / \Delta z \in [77.5, 310]$):

1. **`3.1` 3-D horizontal-only quadtree column AMR (`[amr] ratio = 4`, `null_z = .false.`, $nk = 120$):** verifies
   tricubic coarse-to-fine seam ghost filling, Berger–Colella horizontal flux refluxing with equilibrium-flux
   subtraction (`reflux_check = .true.` under `[gravity] equilibrium = atmosphere`), and horizontal-axis-restricted
   runtime gradient/Löhner regrid and coarsening on full-height vertical columns ([3-D quadtree column AMR](./quadtree-column));
2. **`3.2` SELAH additive IMEX Runge–Kutta steppers (`adam_stepper_object`):** exposes SELAH's seven verified L-stable
   additive IMEX pairs (`ars-222`, `ars-232`, `ars-343`, `ars-443`, `kc-ark-3`, `kc-ark-4`, `kc-ark-5`) with
   `iterations = 0` stiff-safe caller stage solves, low-storage dispatch for `ars-222` (4 registers) and `ars-232`
   (6 registers), and explicit-only integrator guards ([library reference](../../../developer/library));
3. **`3.3` Warp-coalesced batched vertical HEVI-IMEX column solver and atmospheric forcing (`[hevi]`):** splits the
   semi-discrete Euler operator into horizontal explicit advection/Coriolis (`is_null_sp = [F, F, T]`, `g_sp = 0`) and a
   register-streaming scalar-pentadiagonal Helmholtz/Newton vertical column solve (`HEVI_NK_MAX = 160`, stride-1 across
   blocks `b` on `q_gpu(b, i, j, k, v)`, zero inter-block communication on `ratio = 4` full-height blocks) with
   density-scaled specific hydrostatic face/cell equilibrium defects (`dp_eq`, `s_eq`), top Klemp $\sin^2$ vertical
   Rayleigh sponge, implicit Newtonian thermal relaxation, and degree-14 Chebyshev basal Rayleigh drag
   ([numerics](../numerics#vertically-implicit-hevi-imex-column-solver-hevi), [performance](../performance));
4. **Milestone `G3` (`saturn-m1-hevi`):** extends `[initial_conditions] type = polar-jet` to 3-D compressible baroclinic
   thermal-wind balance on Saturn's oblate conformal polar chart (`jet_p_base`, `jet_t0`, `jet_z_min`, `jet_shear_height`)
   and integrates a 3-level horizontal-AMR North $78.33^\circ\mathrm{N}$ thermal-wind jet ($ni = nj = 16$, $nk = 120$,
   `91` blocks across $L \in \{2, 3, 4\}$) for **10 Saturn rotations** ($383\,630.1\ \mathrm{s}$) with `ars-343`
   HEVI-IMEX at $\mathrm{CFL}_{\mathrm{ac}, z} = 12.27 \ge 10$ and stratified `hybrid-kep-weno` (central skip active),
   asserting vertical velocity RMS $w_{\mathrm{rms}} \le 10^{-3}\,U_0$, false WENO tripping $\le 2\%$ of smooth interior
   faces, and $\ge 5\times$ net physical-time speedup over explicit `runge-kutta-ssp-33` on NVIDIA A30 GPUs
   ([initial conditions](../initial-conditions#polar-jet-1-5-layer-cyclogeostrophic-polar-jet-and-vortex)).

What the four Phase-3 gates catch:
- **seam mass/energy leaks or stratified coarsening lock-up on anisotropic 3-D quadtree columns (`3.1`):** 200-step
  diagonal thermal-bubble advection across a `2:1` horizontal seam (`max_ulp <= 1.15`, `0` unexpected `reflux_check`
  cells, $|\Delta M|/M_0 \le 2.4\cdot 10^{-16}$ vs $1.62\cdot 10^{-5}$ without reflux) and 4-event runtime
  refine/coarsen tracking (`+3 / -3`, `check_step31.py`);
- **IMEX splitting order loss or device-register corruption (`3.2`):** coupled stiff-split ODE and 1-D periodic
  advection–diffusion PDE convergence across `ars-232` ($p_{\mathrm{obs}} = 2.00$), `ars-343` ($2.99$), `kc-ark-4`
  ($4.00\text{–}4.07$), and `kc-ark-5` ($4.99\text{–}5.03$) with bitwise explicit-limit parity (`check_step32.py`);
- **hydrostatic column drift, vertical acoustic instability, top-lid reflection, or uncoalesced GPU column solves (`3.3`):**
  1 000-step 5-decade hydrostatic rest and 3-D acoustic-gravity wave stability at $\mathrm{CFL}_{\mathrm{ac}, z} = 10$
  and $20$, 3-D coupled HEVI temporal order ($1.985$ for `ars-232`, $2.968$ for `ars-343`), Klemp top-sponge acoustic
  energy reflection $0.038\% \le 1\%$ ($59.8\%$ unsponged), and A30 GPU column cost $\le 2\times$ one explicit stage
  ($1.944\times$ on `ars-222`, $9.25\times\text{–}30.57\times$ net speedup at $\Delta x / \Delta z = 20\text{–}40$,
  `check_step33.py`);
- **baroclinic thermal-wind imbalance, 2:1 quadtree seam wave radiation, false Ducros tripping at `0.1 mbar`, or GPU LTO
  regression (`G3`):** 10-Saturn-rotation 3-level quadtree holding of Saturn's North $78.33^\circ\mathrm{N}$ thermal-wind
  jet ($w_{\mathrm{rms,vol}}/U_0 = 8.56\cdot 10^{-4} \le 10^{-3}$, $w_{\mathrm{rms,mass}}/U_0 = 2.09\cdot 10^{-5}$,
  $0.0000\%$ false WENO faces, $26.50\times$ net A30 GPU speedup, `check_g3.py`).

## Models and numerics

| Item | Choice | Code |
|---|---|---|
| 3-D quadtree column AMR (`3.1`) | `[amr] ratio = 4`, `null_z = .false.`, $ni = nj = 16$, $nk = 120$; gradient/Löhner markers restricted to refined axes `d = 1..2`; `reflux_check` subtracts `seam_e(f)%d` | `adam_flume_common_object.F90`, `test_quadtree_seam_ghost.F90`, `test_amr_regrid_roundtrip.F90` |
| SELAH IMEX steppers (`3.2`) | `ars-222`, `ars-232` (`FORM_IMEX_LOW_STORAGE`, 4 / 6 registers) and `ars-343`, `ars-443`, `kc-ark-3`, `kc-ark-4`, `kc-ark-5` (`FORM_BUTCHER`, `iterations = 0`); `stage_uses_{explicit,implicit}_residual` skips zero-column ARS stages | `adam_stepper_object.F90`, `test_stepper_imex.F90` |
| Vertical HEVI-IMEX & forcing (`3.3`) | Scalar-pentadiagonal Helmholtz/Newton solve on interface mass-flux increments $\delta f_{\rho, 1\dots nk-1}$ (`newton_iters = 2`, `acoustic_damping = 0.015`); density-scaled specific hydrostatic defects $\Delta p_{\mathrm{eq}, k}$ and $s_{\mathrm{eq}, k}$; Klemp $\sin^2$ top sponge, Newtonian relaxation, Chebyshev $\cos^2$ basal drag | `adam_flume_hevi_object.F90`, `adam_flume_{cpu,fnl}_hevi_kernels.F90`, `adam_flume_{cpu,fnl}_object.F90` |
| 3-D thermal-wind `polar-jet` (`G3`) | Separable log-pressure potential $p(r,z) = p_{\mathrm{base}}\exp((g_z(z - z_{\min}) + \mathcal{B}(z)\Phi_{\mathrm{jet}}(r))/(R T_0))$, $\mathcal{B}(z) = [1 + ((z - z_{\min})/H_{\mathrm{shear}})^2]^{-1}$, discrete pressure-ratio density $\rho_k = \rho_{\mathrm{eq},k}\,\delta_z p_{3\mathrm{D}}/\delta_z p_{1\mathrm{D}}$, oblate cyclogeostrophic root $v_{\theta,k}(r)$ | `adam_flume_ic_object.F90` (`set_polar_jet_3d_column`), `adam_flume_reference_object.F90` |
| `G3` spatial & temporal scheme | `[numerics] scheme_space = hybrid-kep-weno` (`seth_keep_pe6` + `weno-u-5, weights = si`, characteristic, `reflux = .true.`, `hybrid_threshold = 0.2`, `hybrid_floor = 1.0e-4`, `hybrid_jump = 0.1` on $\rho - \rho_{\mathrm{eq}}$), `[runge_kutta] scheme = ars-343`, `[hevi] active = .true.`, `CFL = 0.54` | `src/tests/flume/polar/check_g3.py` |

## Initial and boundary conditions

| Parameter | Value (`check_g3.py`) | Physical meaning |
|---|---|---|
| Oblate planet & frame | $a = 60\,268\ \mathrm{km}$, $b = 54\,364\ \mathrm{km}$, $T_{\mathrm{Sat}} = 38\,363.01\ \mathrm{s}$, `hemisphere = north`, $\varphi_{\min} = 12^\circ\mathrm{N}$ | Snyder oblate conformal North polar chart (`[planetary] metric = conformal`) |
| Thermodynamics & gravity | $c_p = 13\,643\ \mathrm{J\,kg^{-1}\,K^{-1}}$, $c_v = 9\,745\ \mathrm{J\,kg^{-1}\,K^{-1}}$ ($\gamma = 1.40$, $R = 3\,898\ \mathrm{J\,kg^{-1}\,K^{-1}}$), $g_z = -10.44\ \mathrm{m\,s^{-2}}$ | Saturn $\mathrm{H_2/He}$ ideal gas; $T_0 = 135\ \mathrm{K}$ ($H_p = 50.41\ \mathrm{km}$, $c_0 = 858.35\ \mathrm{m\,s^{-1}}$) |
| Vertical domain | $z \in [0, 580.311\ \mathrm{km}]$, $nk = 120$ ($\Delta z = 4.836\ \mathrm{km}$), $p_{\mathrm{base}} = 10\ \mathrm{bar} \to p_{\mathrm{top}} = 0.1\ \mathrm{mbar}$ | Five pressure decades ($11.51\,H_p$), `wall-inviscid` impermeable hydrostatic lids at $z_{\min}, z_{\max}$ |
| Horizontal 3-level quadtree | $(x, y) \in [-36, +60]^2\ \mathrm{Mm}$, $ni = nj = 16$, $ngc = 4$, `ratio = 4`, $L \in \{2, 3, 4\}$ (`91` blocks = $2.80\cdot 10^6$ cells) | `64` Level-4 blocks ($[-24, +24]^2\ \mathrm{Mm}$, $\Delta x_4 = 375\ \mathrm{km}$, $\Delta x_4 / \Delta z = 77.5$), `20` Level-3 ($\Delta x_3 = 750\ \mathrm{km}$), `7` Level-2 ($\Delta x_2 = 1\,500\ \mathrm{km}$); `extrapolation` lateral faces |
| 3-D thermal-wind jet & sponge | `jet_preset = north_hexagon_78N` ($78.33^\circ\mathrm{N}$, $r_{\mathrm{jet}} = 13.70\ \mathrm{Mm}$, $U_0 = 104\ \mathrm{m\,s^{-1}}$), $\mathrm{FWHM} = 6\,500\ \mathrm{km}$, $H_{\mathrm{shear}} = 120\ \mathrm{km}$ ($\mathrm{Ri}_{\min} = 187$), `include_polar_vortex = .false.`, Klemp sponge $z_{\mathrm{sp}} = 0.50\,L_z$, $\sigma_{\mathrm{sp}} = 0.045\ \mathrm{s^{-1}}$ | Rayleigh–Kuo- and symmetrically stable baroclinic thermal-wind benchmark ($3.73\sigma$ clearance to nearest `2:1` seam, $10\,T_{\mathrm{Sat}} = 383\,630.1\ \mathrm{s}$) |

## Input files

| File | Role |
|---|---|
| `src/tests/flume/polar/check_step31.py` | Step `3.1` harness: `test_quadtree_seam_ghost`, `test_amr_regrid_roundtrip`, 200-step 3-D column seam `reflux_check`, 4-event runtime regrid/coarsen |
| `src/tests/flume/polar/check_step32.py` | Step `3.2` harness: `test_stepper_imex` stiff-split ODE & 1-D advection–diffusion PDE temporal convergence across all 7 SELAH IMEX pairs |
| `src/tests/flume/polar/check_step33.py` | Step `3.3` harness: 1 000-step 5-decade hydrostatic rest, $\mathrm{CFL}_{\mathrm{ac}, z} = 10/20$ stability, 3-D HEVI temporal order, Klemp reflection, forcing, and $\Delta x/\Delta z = 20/40$ speedup |
| `src/tests/flume/polar/check_g3.py` | Milestone `G3` harness: 10-Saturn-rotation 3-level quadtree thermal-wind balance, Ducros false-WENO audit, explicit `ssp-33` vs HEVI `ars-343` speedup, and Couette $24^3$ A/B gate |
| `src/tests/flume/polar/plot_{quadtree_column,imex_order,hevi_speedup,g3_saturn_m1}.py` | renderers for the Phase-3 light/dark documentation figures (`--theme both`) |

```bash
exe/.regression-venv/bin/python src/tests/flume/polar/check_step31.py --exe exe/adam_flume_fnl --np 2
exe/.regression-venv/bin/python src/tests/flume/polar/check_step32.py --test-exe exe/test_stepper_imex_fnl
exe/.regression-venv/bin/python src/tests/flume/polar/check_step33.py --exe exe/adam_flume_fnl --np 1 --legs all --require-gpu-speedup
exe/.regression-venv/bin/python src/tests/flume/polar/check_g3.py --exe exe/adam_flume_fnl --np 1 --rotations 10.0 --require-gpu-speedup --json-out g3_fnl.json
exe/.regression-venv/bin/python src/tests/flume/polar/check_g3.py --exe exe/adam_flume_cpu --np 32 --rotations 10.0 --compare-json g3_fnl.json --json-out g3_cpu.json
```

## Results

### Building blocks: 3-D quadtree column AMR (`3.1`), SELAH IMEX (`3.2`), and batched vertical HEVI (`3.3`)

![3-D horizontal-only quadtree column AMR seam reflux and runtime regrid check](/flume/quadtree-column-seam-check.png)

![SELAH additive IMEX Runge-Kutta temporal convergence on stiff-split ODE and PDE](/flume/selah-imex-convergence.png)

![Vertical HEVI-IMEX temporal order, Klemp top sponge reflection, and A30 GPU speedup](/flume/hevi-imex-speedup.png)

| Check | Target | CPU (`iac_gnu`) | FNL (`iac_nvf`, A30) |
|---|---|---|---|
| `3.1` 200-step $16\times 16\times 120$ `2:1` seam `reflux_check` ULP, unexpected cells & $\max|\Delta M|/M_0$ | $0$ cells, $\le 10^{-13}$ | $1.15\ \mathrm{ULP}$, $0$, $1.20\cdot 10^{-16}$ (no-reflux $1.62\cdot 10^{-5}$) | $1.09\ \mathrm{ULP}$, $0$, $2.40\cdot 10^{-16}$ (no-reflux $1.62\cdot 10^{-5}$) |
| `3.1` Runtime 3-D quadtree regrid/coarsen events, block delta & mass drift | $+N / -N$, $\le 10^{-13}$ | $4$ events ($+3 / -3$), $1.20\cdot 10^{-16}$ | $4$ events ($+3 / -3$), $2.40\cdot 10^{-16}$ (`-np 2`) |
| `3.2` Stiff-split ODE / 1-D PDE observed order (`ars-232`, `ars-343`, `kc-ark-4`, `kc-ark-5`) | $\ge 1.95, 2.90, 3.90$ | $2.006/1.998$, $2.990/2.992$, $4.067/4.000$, $5.019/4.989$ | $2.006/1.998$, $2.990/2.992$, $4.067/3.999$, $5.026/4.988$ |
| `3.3` 1 000-step `10 bar -> 0.1 mbar` hydrostatic rest ($\mathrm{CFL}_{\mathrm{ac}, z} = 20$) $\max|\Delta q|$, $\max|w|$ | $\le 10^{-11}$ | $2.55\cdot 10^{-14}$, $6.35\cdot 10^{-15}$ | $2.51\cdot 10^{-14}$, $4.46\cdot 10^{-15}$ |
| `3.3` 3-D coupled HEVI wave order (`ars-232`, `ars-343`) & Klemp top-sponge acoustic reflection | $\ge 1.95, 2.90$; $\le 1.0\%$ | $1.985$, $2.968$; $0.0377\%$ (unsponged $59.8\%$) | $1.985$, $2.967$; $0.0377\%$ (unsponged $59.8\%$) |
| `3.3` $64\times 16^2\times 120$ ($\Delta x/\Delta z = 20$) `ars-222` step/stage ratio & `ars-343` net speedup ($\Delta x/\Delta z = 20 / 40$) | $\le 2.0\times$; $\ge 5.0\times$ | $1.68\times$; $10.78\times$ | $1.944\times$ ($37.74/19.42\ \mathrm{ms}$); $9.25\times$ / $17.90\times$ |

### Milestone G3: 10-Saturn-rotation 3-D thermal-wind balance and A30 GPU performance

![Milestone G3 3-D Saturn M1 thermal-wind balance, 3-level quadtree Ducros map, and A30 HEVI speedup](/flume/saturn-m1-hevi.png)

*(a) Meridional $(r, z)$ azimuthal wind cross-section $v_\theta(r, z)$ across `10 bar -> 0.1 mbar` ($z \in [0, 580.3]\ \mathrm{km}$,
$nk = 120$) on Saturn's North $78.33^\circ\mathrm{N}$ thermal-wind jet ($r_{\mathrm{jet}} = 13.70\ \mathrm{Mm}$,
$U_0 = 104\ \mathrm{m\,s^{-1}}$, $H_{\mathrm{shear}} = 120\ \mathrm{km}$): $[25, 50, 75, 100]\ \mathrm{m\,s^{-1}}$ contours
at $t = 0$ (dashed) and $t = 10\,T_{\mathrm{Sat}}$ (solid blue), with the Klemp top-sponge onset at $z_{\mathrm{sp}} = 0.50\,L_z$
(dotted orange). (b) Volume-weighted and mass-weighted vertical velocity RMS $w_{\mathrm{rms}}(t)/U_0$ over 10 Saturn
rotations ($5\,731$ steps at $\mathrm{CFL}_{\mathrm{ac}, z} = 12.27 \ge 10$) against the $10^{-3}\,U_0$ Milestone G3
ceiling. (c) Three-level horizontal-only quadtree AMR mesh (`ratio = 4`, `91` blocks across $L \in \{2, 3, 4\}$,
$\Delta x = 1\,500 / 750 / 375\ \mathrm{km}$) confirming $0.0000\% \le 2\%$ false WENO interior-face tripping
($\max\phi_{\mathrm{Ducros}} = 1.27\cdot 10^{-5}$). (d) Wall-clock cost per Saturn rotation and net physical-time speedup
of HEVI-IMEX `ars-343` against explicit `runge-kutta-ssp-33`.*

| Milestone G3 metric (`saturn-m1-hevi`, $10\,T_{\mathrm{Sat}} = 383\,630.1\ \mathrm{s}$) | Target | CPU (`iac_gnu`, 32 ranks) | FNL (`iac_nvf`, 1x A30) |
|---|---|---|---|
| Coexisting quadtree levels & block inventory ($16\times 16\times 120$, `ratio = 4`) | $\ge 3$ levels | $3$ (`7` L2, `20` L3, `64` L4 = `91` blks) | $3$ (`7` L2, `20` L3, `64` L4 = `91` blks) |
| Steps, mean $\Delta t$, and vertical acoustic $\mathrm{CFL}_{\mathrm{ac}, z} = c_{\max}\Delta t / \Delta z$ | $\mathrm{CFL}_{\mathrm{ac}, z} \ge 10.0$ | $5\,731$, $66.95\ \mathrm{s}$, $12.27$ ($c_0\Delta t/\Delta z = 11.88$) | $5\,731$, $66.95\ \mathrm{s}$, $12.27$ ($c_0\Delta t/\Delta z = 11.88$) |
| Final volume-weighted / mass-weighted vertical RMS $w_{\mathrm{rms}} / U_0$ ($U_0 = 104\ \mathrm{m\,s^{-1}}$) | $\le 1.0\cdot 10^{-3}$ | $8.562\cdot 10^{-4}$ (vol) / $2.086\cdot 10^{-5}$ (mass; $|\Delta_{\mathrm{CPU-FNL}}| = 4.45\cdot 10^{-11}$) | $8.562\cdot 10^{-4}$ (vol) / $2.086\cdot 10^{-5}$ (mass) |
| Smooth interior horizontal faces falsely tripping WENO (`hybrid-kep-weno`, $\phi \ge 0.2$) | $\le 2.0\%$ | $0.0000\%$ ($\max\phi = 1.27\cdot 10^{-5}$) | $0.0000\%$ ($\max\phi = 1.27\cdot 10^{-5}$) |
| 10-rotation global mass conservation drift $|\Delta M| / M_0$ | — | $2.235\cdot 10^{-10}$ | $2.235\cdot 10^{-10}$ |
| Explicit `ssp-33` vs HEVI `ars-343` step time & $\Delta t$ ratio on `91`-block G3 mesh | — | $686.69\ \mathrm{ms}$ ($1.843\ \mathrm{s}$) vs $928.82\ \mathrm{ms}$ ($66.95\ \mathrm{s}$, $36.32\times$) | $104.34\ \mathrm{ms}$ ($1.843\ \mathrm{s}$) vs $143.04\ \mathrm{ms}$ ($66.95\ \mathrm{s}$, $36.34\times$) |
| Wall-clock per Saturn rotation & net physical-time HEVI speedup | $\ge 5.0\times$ on A30 | $14\,291.8\ \mathrm{s} \to 532.23\ \mathrm{s}$ (**$26.85\times$**) | $2\,172.5\ \mathrm{s} \to 81.97\ \mathrm{s}$ (**$26.50\times$**) |

| Phase-3 standing gate (`medooza` `prod-gn` / `dev-gn`) | Target | CPU (`iac_gnu`) | FNL (`iac_nvf`, A30) |
|---|---|---|---|
| Device heap-allocation check (`check-device-heap-calls.sh`) | $0$ `malloc`/`free` | — | $0$ (`flume_fnl`, `flume_fnl_fft`, `prism_fnl`, `test_stepper_imex_fnl`) |
| `flume-fnl-nvf-debug` bounds/pointer/FP-trap compile (`-C -Mbounds -Mchkptr -Ktrap=fp -O0`) | clean build | — | passed (`445/445` modules) |
| Full FLUME & PRISM regression suites (`run.sh --no-build`) | $84/84$ & $20/20$ | $84/84$ & $20/20$ | $84/84$ & $20/20$ |
| Inactive-path Couette $24^3$ uniform step-loop overhead vs `2df7d9e4` | $\le +3.0\%$ | $-1.10\%$ ($433.44\ \mathrm{s} \to 428.65\ \mathrm{s}$) | $-0.18\%$ ($56.10\ \mathrm{s} \to 56.00\ \mathrm{s}$) |

*Measured: ADAM Phase 3 (#186, base `2df7d9e4`), `flume-cpu-gnu` (`iac_gnu`: gfortran 16.2.0 + Open MPI 5.0.11, 16–32 MPI ranks on Intel Xeon Gold 6338 @ 2.00 GHz, `medooza` jobs `1378331`, `1378373`, `1378391`, `1378456`, `1378463`, `1378498`, `1378518`) and `flume-fnl-nvf` (`iac_nvf`: nvfortran 26.9, CUDA 12.9, `-gpu=cc80,cuda12.9,lto,nofma`, 1–2 MPI ranks on NVIDIA A30 24 GB, `medooza` jobs `1378369`, `1378373`, `1378391`, `1378458`, `1378461`, `1378467`, `1378471`, `1378490`, `1378501`, `1378502`, `1378517`), 2026-12-25.*

## Findings

- **Density-scaled specific hydrostatic equilibrium defects eliminate 3-D baroclinic boundary jumps.** Under
  `[gravity] equilibrium = atmosphere`, FLUME's horizontal residual subtracts a 1-D resting atmosphere
  $p_{\mathrm{eq}}(z) = p_{\mathrm{base}}\exp(g_z z / (R T_0))$ so $\mathbf{R}^E(\mathbf{q}_e) \equiv \mathbf{0}$ without
  introducing spurious horizontal body forces, while actual 3-D cyclogeostrophic / thermal-wind columns carry horizontally
  varying pressure $p(r, z) = \Lambda(r, z)\,p_{\mathrm{eq}}(z)$. Storing additive vertical pressure/momentum defects
  $\Delta p_{\mathrm{eq}} = (p_{\mathrm{eq}, k+1} - p_{\mathrm{eq}, k}) - g_z\bar{\rho}_{\mathrm{eq}}\Delta z$ leaves a
  $(\Lambda - 1)\mathcal{O}((\Delta z / H_p)^3)$ truncation mismatch in the Rhie–Chow mass flux and forces $\mathcal{O}(\Delta z / H_p)$
  one-sided density kinks at $k = 1, nk$. Storing specific per-unit-density defects
  $\Delta p_{\mathrm{eq}, k} = (p_{\mathrm{eq}, k+1} - p_{\mathrm{eq}, k})/\bar{\rho}_{\mathrm{eq}, k+1/2} - g_z\Delta z$
  and $s_{\mathrm{eq}, k}$ paired with $\rho_k = \rho_{\mathrm{eq}, k}\,\delta_z p_{3\mathrm{D}}/\delta_z p_{1\mathrm{D}}$
  cancels the vertical truncation factor $\exp(\pm g_z\Delta z/(R T_0))$ across all $k = 1\dots nk$ while retaining
  $2.5\cdot 10^{-14}$ exact rest on 1-D columns.
- **Concave `2:1` quadtree corners and Ducros `hybrid_floor` scaling across five pressure decades.** Two non-obvious
  effects emerged on 10-rotation 5-decade (`10 bar -> 0.1 mbar`) integrations: (i) cross-shaped fine-level AMR patches
  place four concave `2:1` corners inside the outer jet skirt, radiating stationary $m = 4$ internal gravity waves whose
  velocity amplitude grows vertically as $\rho(z)^{-1/2} \approx 316\times$ by `0.1 mbar` — enclosing the jet ring inside
  a convex, corner-free Level-4 square (`[-24, +24]^2 Mm`, $3.73\sigma$ clearance to the nearest `2:1` seam) suppresses
  seam wave generation across all 10 rotations; and (ii) in irrotational upper-stratospheric cells
  ($|\nabla\times\mathbf{u}| \approx 0$), the default Ducros denominator floor `hybrid_floor = 1.0e-8` sets
  $\sqrt{\varepsilon} = 10^{-4}(a / \Delta z) \iff \Delta w \approx 0.085\ \mathrm{m\,s^{-1}}$ ($\mathrm{Ma} = 10^{-4}$),
  causing sub-Mach-$10^{-3}$ linear acoustic-gravity waves at `0.1 mbar` to trip $\phi_{\mathrm{Ducros}} \ge 0.2$.
  Raising `hybrid_floor = 1.0e-4` ($\sqrt{\varepsilon} = 10^{-2}\,a/\Delta z$) holds false WENO tripping at $0.0000\%$
  ($\max\phi = 1.27\cdot 10^{-5}$) over $5\,731$ steps while keeping genuine compressible shocks above threshold.
- **Register-streaming HEVI-IMEX achieves $26.5\times$ physical-time A30 speedup on the 3-level Saturn M1 mesh.** Because
  `ars-343` paired with `hybrid-kep-weno` central-face skipping (`100\%` central interior faces) and the warp-coalesced
  scalar-pentadiagonal column solver (`q_gpu(b, i, j, k, v)`, `0` device heap allocations, full `-gpu=cc80,cuda12.9,lto,nofma`)
  costs only $143.04\ \mathrm{ms/step}$ versus $104.34\ \mathrm{ms/step}$ for explicit 3-stage `runge-kutta-ssp-33`
  ($1.371\times$ per step) while enlarging $\Delta t$ by $36.34\times$ ($1.843\ \mathrm{s} \to 66.95\ \mathrm{s}$,
  $\mathrm{CFL}_{\mathrm{ac}, z} = 12.27$), one Saturn rotation drops from $2\,172.5\ \mathrm{s}$ to $81.97\ \mathrm{s}$
  on a single NVIDIA A30 GPU ($26.50\times$ net speedup, $> 5\times$ above the Milestone G3 target, and $6.49\times$
  faster than 32 Intel Xeon Gold 6338 CPU cores at $928.82\ \mathrm{ms/step}$, $26.85\times$ net CPU speedup).
