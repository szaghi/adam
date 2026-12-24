# Saturn polar polygons: M0 shallow-water verification

| ID | Group | Milestone | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|---|
| SM0 (`2.1`–`G2`) | Rotating planetary atmospheres | Phase 2 ([#186](https://github.com/szaghi/adam/issues/186)) · G2 | P + C | CPU, FNL | yes | `baro-*`, `tgv-hybrid`, `sod-hllc` |

## Case and scope

Phase 2 of the Saturn polar-polygon roadmap ([#186](https://github.com/szaghi/adam/issues/186)) adds the low-dissipation
spatial discretisations required to integrate balanced rotating planetary jets over 100+ planetary rotations without
upwind acoustic damping or barometric shock-sensor saturation, and validates FLUME's oblate 1.5-layer rotating
shallow-water solver (`M0`, built on the [Phase-1 conformal polar frame](./polar-frame)):

1. **`2.1` Sixth-order energy-conserving two-point split shallow-water flux (`[numerics] scheme_space = rsw-ec6`):**
   combines the Fjordholm–Mishra–Tadmor / Wintermeyer et al. (2017) shallow-water two-point split flux in Pirozzoli's
   (2010) locally conservative sixth-order telescoping stencil ($A = [\tfrac{3}{4}, -\tfrac{3}{20}, \tfrac{1}{60}]$)
   on `MODEL_EULER_BARO` ($P = \tfrac{1}{2}g' H^2$), conserving discrete total mechanical energy
   $\sum (\tfrac{1}{2}H|\mathbf{u}|^2 + \tfrac{1}{2}g' H^2)\Delta V$ to machine precision on smooth periodic flows
   ([numerics](../numerics#scheme-space-rsw-ec6-sixth-order-energy-conserving-shallow-water-split-flux));
2. **`2.2` Stratified-atmosphere `hybrid-kep-weno` skip (`equilibrium = atmosphere`):** orders the central Pirozzoli
   KEP flux pass ahead of the well-balanced gravity correction, evaluates `hybrid_jump` on hydrostatic perturbation
   density $\rho' = \rho - \rho_{\mathrm{eq}}(z)$ rather than total barometric $\rho$, and cuts WENO face-kernel cost on
   smooth multi-scale atmospheres by $> 10\times$ on A30 GPUs ([turbulence](../turbulence), [performance](../performance));
3. **`2.3` Targeted ENO (`teno-5`, `teno-6`) and low-Mach HLLC (`hllc-thornber`, `hllc-apc`) on `weno-riemann`:** binds
   SETH's `seth_teno{5,6}_interp` / `seth_teno{5,6}` reconstructions and RUTH's Thornber et al. (2008) / Chen et al.
   (2020) all-speed HLLC solvers across Euler, isothermal, and barotropic models
   ([numerics](../numerics#weno-reconstruction),
   [Riemann path](../numerics#scheme-space-weno-riemann-interpolation-riemann-flux-and-correction));
4. **Milestone `G2` (`saturn-m0-rsw`):** verifies FLUME `M0` against the independent 1-D Chebyshev spectral normal-mode
   eigensolver `saturn_hexagon.linear_stability` (`T2` oracle) over $> 3$ $e$-foldings at
   $c_{\mathrm{gw}} = 1\,024\ \mathrm{m\,s^{-1}}$ (`G2-L`), then integrates broad-spectrum ($m \in [2, 20]$)
   100-Saturn-rotation nonlinear spin-ups (`G2-NL`, $3\,836\,301.0\ \mathrm{s} = 44.40\ \mathrm{Earth\ days}$) across
   all three Saturn high-latitude jets (`north_hexagon_78N` at $78.33^\circ\mathrm{N}$, `south_decagon_60S` at
   $60.50^\circ\mathrm{S}$, and the non-polygonal control `south_subpolar_74S` at $73.85^\circ\mathrm{S}$) on both
   `rsw-ec6` and sixth-order `weno-riemann` (`teno-6 + hllc`), asserting cross-scheme agreement on saturated dominant
   azimuthal wavenumber $m_{\mathrm{sat}}$ and System-III mean phase drift $c_p$ to $\le 1.5\ \mathrm{m\,s^{-1}}$
   ([initial conditions](../initial-conditions#polar-jet-1-5-layer-cyclogeostrophic-polar-jet-and-vortex),
   [models](../models#rotating-polar-stereographic-frame)).

What the four Phase-2 gates catch:
- **entropy/energy drift or loss of sixth-order accuracy in `rsw-ec6`:** 1 000-step inviscid co-rotating shallow-water
  vortex merger mass and mechanical-energy conservation ($\max|\Delta E|/E_0 \le 10^{-11}$) and $64^2 \to 128^2 \to 256^2$
  traveling-vortex spatial convergence ($p_{\mathrm{obs}} \ge 5.8$, `check_step21.py`);
- **barometric sensor saturation or broken hydrostatic balance in `hybrid-kep-weno`:** 5-decade `10 bar -> 0.1 mbar`
  ($nk = 120$) hydrostatic column central-face fraction ($\ge 99\%$ vs $0\%$ on raw $\rho$), 100-step machine-zero
  hydrostatic residual, $+1$-component host memory budget, and $\ge 10\times$ A30 WENO face-kernel speedup
  (`check_step22.py`);
- **acoustic upwind over-dissipation or rotational $C_4$ symmetry breaking at $\mathrm{Ma} \le 0.05$:** periodic
  $\mathrm{Ma} = 0.05$ and $0.01$ isentropic-vortex and $\mathrm{Fr} = 0.02$ barotropic-vortex dissipation reduction
  ($\ge 5\times$, achieving $457\times\text{–}1\,070\times$ with `teno-6 + hllc-apc`), $C_4$ symmetry to $\le 2\cdot 10^{-13}$,
  and Sod shock-capturing robustness (`check_step23.py`);
- **oblate shallow-water dispersion errors, artificial inverse-cascade arrest, or scheme-dependent polygon drift:**
  $\le 2\%$ growth-rate agreement with the spectral Chebyshev RSW eigensolver over $> 3$ $e$-foldings at
  $c_{\mathrm{gw}} = 1\,024\ \mathrm{m\,s^{-1}}$ for $m = 6$ ($78.33^\circ\mathrm{N}$) and $m = 10$
  ($60.50^\circ\mathrm{S}$), and 100-rotation broad-spectrum coarsening cross-verified between `rsw-ec6` and
  `teno-6 + hllc` across all three Saturn polar jets (`check_g2.py`).

## Models and numerics

| Item | Choice | Code |
|---|---|---|
| `rsw-ec6` split flux (`2.1`) | Pirozzoli 6th-order telescoping sum ($A = [\tfrac{3}{4}, -\tfrac{3}{20}, \tfrac{1}{60}]$) over Wintermeyer/FMT two-point shallow-water flux via `seth_keep_pe6(gamma=2)` | `adam_flume_cpu_rsw_kernels.F90`, `adam_flume_fnl_rsw_kernels.F90` |
| Stratified hybrid skip (`2.2`) | `overwrite_hybrid_fluxes` ordered ahead of `compute_gravity_correction`; `hybrid_jump` evaluated on $|\rho'_{+} - \rho'_{-}|/(\rho_{+} + \rho_{-})$ under `equilibrium = atmosphere`; central boundary-edge gravity mass flux via `seth_keep_pe6` | `adam_flume_sensor_library.F90`, `adam_flume_{cpu,fnl}_hybrid_kernels.F90`, `adam_flume_{cpu,fnl}_gravity_edge_hybrid*_body.INC` |
| TENO5/6 & low-Mach HLLC (`2.3`) | `[weno] scheme = teno-5 \| teno-6` (`seth_teno{5,6}_interp`, `seth_sensor_teno`) and `[numerics] riemann_solver = hllc-thornber \| hllc-apc` (`ruth_{euler,euler_baro,euler_iso}_hllc_{thornber,apc}`, primitive reconstruction) | `adam_weno_object.F90`, `adam_flume_{cpu,fnl}_euler*_hllc_kernels.F90` |
| Broad-spectrum polar seed (`G2`) | `[initial_conditions] type = polar-jet`, `pert_m = 2, pert_m_max = 20`: equal-amplitude streamfunction superposition $\sum_{m=m_1}^{m_2} (A/\sqrt{N_m})\cos(m\theta + \phi_m)$ with deterministic golden-angle phases $\phi_m = 2\pi\,\mathrm{frac}((m - m_1 + 1)\varphi^{-2})$ | `adam_flume_planetary_library.F90` (`eval_polar_jet_point`), `adam_flume_ic_object.F90` |
| `M0` two-scheme pair (`G2`) | Scheme A: `scheme_space = rsw-ec6` (`weno-u-5, weights = si` for passive PV `s1`); Scheme B: `scheme_space = weno-riemann`, `teno-6` (`weights = si`, `characteristic`, `riemann_solver = hllc`, `flux_correction = 6th`, `flux_correction_sensor = weno`); `runge-kutta-ssp-33`, `CFL = 0.45` | `src/tests/flume/polar/check_g2.py` |

## Initial and boundary conditions

| Sub-gate | Jet preset & physical parameters | Domain, collar & resolution |
|---|---|---|
| `G2-L` North ($m = 6$) | `north_hexagon_78N` ($78.33^\circ\mathrm{N}$, $U_0 = 104\ \mathrm{m\,s^{-1}}$, FWHM $2\,275\ \mathrm{km}$, NPV $141.5\ \mathrm{m\,s^{-1}}$), $c_{\mathrm{gw}} = 1\,024\ \mathrm{m\,s^{-1}}$, $H_0 = 10\ \mathrm{km}$, $T_{\mathrm{deep}} = 38\,018.0\ \mathrm{s}$, $A_6 = 0.015\ \mathrm{m\,s^{-1}}$, $\nu_4 = 3\cdot 10^{14}\ \mathrm{m^4\,s^{-1}}$ | $[-25, 25]\ \mathrm{Mm}^2$, $\varphi_{\min} = 52^\circ$, sponge $[20.5, 23.8]\ \mathrm{Mm}$, $320^2$ ($\Delta x = 156.25\ \mathrm{km}$), $15.5\,T_{\mathrm{Sat}}$, fit window $[5.0, 14.5]\,T_{\mathrm{Sat}}$ |
| `G2-L` South ($m = 10$) | `south_decagon_60S` ($60.50^\circ\mathrm{S}$, $U_0 = 116\ \mathrm{m\,s^{-1}}$, FWHM $3\,100\ \mathrm{km}$, no central cyclone), $c_{\mathrm{gw}} = 1\,024\ \mathrm{m\,s^{-1}}$, $H_0 = 10\ \mathrm{km}$, $T_{\mathrm{deep}} = 38\,018.0\ \mathrm{s}$, $A_{10} = 0.015\ \mathrm{m\,s^{-1}}$, $\nu_4 = 1\cdot 10^{15}\ \mathrm{m^4\,s^{-1}}$ | $[-50, 50]\ \mathrm{Mm}^2$, $\varphi_{\min} = 20^\circ$, sponge $[44.8, 48.8]\ \mathrm{Mm}$, $384^2$ ($\Delta x = 260.4\ \mathrm{km}$), $20.5\,T_{\mathrm{Sat}}$, fit window $[5.5, 19.5]\,T_{\mathrm{Sat}}$ |
| `G2-NL` North ($78.33^\circ\mathrm{N}$) | `north_hexagon_78N`, broad-spectrum $m \in [2, 20]$, $A = 0.5\ \mathrm{m\,s^{-1}}$, $c_{\mathrm{gw}} = 560\ \mathrm{m\,s^{-1}}$ ($R_d = 1.75\ \mathrm{Mm}$, $s_{\mathrm{jet}}/R_d = 7.71$), $H_0 = 30\ \mathrm{km}$, $T_{\mathrm{deep}} = 38\,018.0\ \mathrm{s}$, $\nu_4 = 3\cdot 10^{15}\ \mathrm{m^4\,s^{-1}}$ | $[-25, 25]\ \mathrm{Mm}^2$, $\varphi_{\min} = 52^\circ$, sponge $[20.5, 23.8]\ \mathrm{Mm}$, $256^2$ ($\Delta x = 195.3\ \mathrm{km}$), $100\,T_{\mathrm{Sat}}$ ($3\,836\,301.0\ \mathrm{s}$) |
| `G2-NL` South ($60.50^\circ\mathrm{S}$) | `south_decagon_60S`, broad-spectrum $m \in [2, 20]$, $A = 0.5\ \mathrm{m\,s^{-1}}$, $c_{\mathrm{gw}} = 720\ \mathrm{m\,s^{-1}}$ ($R_d = 2.53\ \mathrm{Mm}$, $s_{\mathrm{jet}}/R_d = 12.68$), $H_0 = 30\ \mathrm{km}$, $T_{\mathrm{deep}} = 38\,018.0\ \mathrm{s}$, $\nu_4 = 3\cdot 10^{16}\ \mathrm{m^4\,s^{-1}}$ | $[-45.5, 45.5]\ \mathrm{Mm}^2$, $\varphi_{\min} = 22^\circ$, sponge $[40.2, 43.8]\ \mathrm{Mm}$, $256^2$ ($\Delta x = 355.5\ \mathrm{km}$), $100\,T_{\mathrm{Sat}}$ ($3\,836\,301.0\ \mathrm{s}$) |
| `G2-NL` South ($73.85^\circ\mathrm{S}$ control) | `south_subpolar_74S` ($73.85^\circ\mathrm{S}$, $U_0 = 88\ \mathrm{m\,s^{-1}}$, FWHM $2\,700\ \mathrm{km}$, SPV $157.5\ \mathrm{m\,s^{-1}}$), broad-spectrum $m \in [2, 20]$, $A = 0.5\ \mathrm{m\,s^{-1}}$, $c_{\mathrm{gw}} = 620\ \mathrm{m\,s^{-1}}$ ($R_d = 1.97\ \mathrm{Mm}$, $s_{\mathrm{jet}}/R_d = 9.35$), $H_0 = 30\ \mathrm{km}$, $\nu_4 = 6\cdot 10^{15}\ \mathrm{m^4\,s^{-1}}$ | $[-30, 30]\ \mathrm{Mm}^2$, $\varphi_{\min} = 46^\circ$, sponge $[25.5, 28.6]\ \mathrm{Mm}$, $256^2$ ($\Delta x = 234.4\ \mathrm{km}$), $100\,T_{\mathrm{Sat}}$ ($3\,836\,301.0\ \mathrm{s}$) |

## Input files

| File | Role |
|---|---|
| `src/tests/flume/polar/check_step21.py` | Step `2.1` harness: 1 000-step RSW vortex-merger energy conservation, $64^2 \to 256^2$ 6th-order convergence, `baro-*` regressions |
| `src/tests/flume/polar/check_step22.py` | Step `2.2` harness: 5-decade stratified `hybrid-kep-weno` central-face fraction, hydrostatic balance, `+1` field budget, A30 speedup |
| `src/tests/flume/polar/check_step23.py` | Step `2.3` harness: $\mathrm{Ma} = 0.05/0.01$ and $\mathrm{Fr} = 0.02$ low-Mach dissipation, $C_4$ symmetry, Sod shock capturing, `weno-riemann` regressions |
| `src/tests/flume/polar/check_g2.py` | Milestone `G2` harness: `G2-L` T2 linear-growth validation, `G2-NL` 100-rotation broad-spectrum coarsening & two-scheme cross-verification, Couette $24^3$ A/B timing |
| `src/tests/flume/polar/plot_{rsw_ec6,hybrid_strat,lowmach_vortex,g2_saturn_m0}.py` | renderers for the Phase-2 light/dark documentation figures (`--theme both`) |

```bash
exe/.regression-venv/bin/python src/tests/flume/polar/check_step21.py --exe exe/adam_flume_fnl --np 2
exe/.regression-venv/bin/python src/tests/flume/polar/check_step22.py --exe exe/adam_flume_fnl --np 2 --bench
exe/.regression-venv/bin/python src/tests/flume/polar/check_step23.py --exe exe/adam_flume_fnl --np 2 --hllc-bench
exe/.regression-venv/bin/python src/tests/flume/polar/check_g2.py --exe exe/adam_flume_fnl --np 2 --legs all --json-out g2_fnl.json
exe/.regression-venv/bin/python src/tests/flume/polar/check_g2.py --exe exe/adam_flume_cpu --np 16 --legs linear --compare-json g2_fnl.json --json-out g2_cpu.json
```

## Results

### Low-dissipation spatial operators (`2.1`–`2.3`)

![Sixth-order energy-conserving shallow-water split flux rsw-ec6](/flume/rsw-ec6-energy-convergence.png)

![Stratified hybrid-kep-weno barometric skip and A30 GPU speedup](/flume/hybrid-stratified-speedup.png)

![Low-Mach TENO5/6 and HLLC-APC/Thornber isentropic vortex benchmark](/flume/lowmach-vortex-compare.png)

| Check | Target | CPU (`iac_gnu`) | FNL (`iac_nvf`, A30) |
|---|---|---|---|
| `2.1` 1 000-step inviscid RSW vortex merger $\max|\Delta M|/M_0$, $\max|\Delta E|/E_0$ (`rsw-ec6` vs `weno-u-5`) | $\le 10^{-14}$, $\le 10^{-11}$ | $1.43\cdot 10^{-16}$, $8.30\cdot 10^{-14}$ (`weno-u-5`: $2.55\cdot 10^{-5}$) | $1.43\cdot 10^{-16}$, $8.30\cdot 10^{-14}$ (`weno-u-5`: $2.55\cdot 10^{-5}$) |
| `2.1` Traveling RSW vortex $L_2(H)$ observed order ($64^2 \to 128^2 \to 256^2$) | $p_{\mathrm{obs}} \ge 5.8$ | $5.894$, $5.974$ | $5.894$, $5.974$ |
| `2.2` `10 bar -> 0.1 mbar` ($nk = 120$) central-face fraction & 100-step hydrostatic residual | $\ge 99\%$, $\le 10^{-12}$ | $99.17\%$ ($100\%$ non-skin), $0.00$ | $99.17\%$ ($100\%$ non-skin), $0.00$ |
| `2.2` `hybrid-kep-weno` host field budget $\Delta N_{\mathrm{fields}}$ & $128^3$ WENO face-kernel speedup | $+1$, $\ge 10\times$ (A30) | $43$ vs $42$ ($+1$) | $10.52\times$ ($50.54 \to 4.81\ \mathrm{ms/step}$) |
| `2.3` $\mathrm{Ma} = 0.05$ / $0.01$ vortex KE dissipation reduction (`teno-6 + hllc-apc` vs `weno-5 + hllc`) | $\ge 5\times$ | $457.1\times$ / $1\,069.9\times$ ($100.00\%$ KE) | $476.7\times$ / $999.7\times$ ($100.00\%$ KE) |
| `2.3` Stationary $\mathrm{Ma} = 0.01$ $C_4$ defect & barotropic RSW $\mathrm{Fr} = 0.02$ reduction | $\le 10^{-12}$, $\ge 5\times$ | $1.62\cdot 10^{-13}$, $951.3\times$ | $1.68\cdot 10^{-13}$, $979.6\times$ |

### Milestone G2-L: linear dispersion against the T2 spectral Chebyshev eigensolver

![Milestone G2-L oblate RSW linear dispersion and exponential growth fits](/flume/saturn-m0-linear-growth.png)

*Left: linear normal-mode growth curves $\gamma_m$ ($\mathrm{day}^{-1}$) of the 1.5-layer oblate Saturn RSW eigensolver
`saturn_hexagon.linear_stability` ($N = 128$ Chebyshev–Gauss–Lobatto nodes, $c_{\mathrm{gw}} = 1\,024\ \mathrm{m\,s^{-1}}$,
$T_{\mathrm{deep}} = 38\,018.0\ \mathrm{s}$) across $78.33^\circ\mathrm{N}$, $60.50^\circ\mathrm{S}$, and
$73.85^\circ\mathrm{S}$, overlaid with FLUME `rsw-ec6` (circles) and `teno-6 + hllc` (triangles) growth rates. Centre and
right: exponential fits over $> 3$ $e$-foldings (shaded windows) for $m = 6$ on `north_hexagon_78N` ($320^2$, 21 455 steps)
and $m = 10$ on `south_decagon_60S` ($384^2$, 22 390 steps).*

| Preset, mode & scheme ($c_{\mathrm{gw}} = 1\,024\ \mathrm{m\,s^{-1}}$) | $T_2$ oracle ($\gamma_m^{\mathrm{T2}}$, $c_p^{\mathrm{T2}}$) | CPU (`iac_gnu`, 16 ranks) | FNL (`iac_nvf`, 2x A30) | Error vs $T_2$ (target $\le 2.0\%$, $\ge 3$ $e$-fold) |
|---|---|---|---|---|
| `north_hexagon_78N` ($m = 6$), `rsw-ec6` | $0.78188\ \mathrm{d}^{-1}$, $+30.73\ \mathrm{m\,s^{-1}}$ | $0.78125\ \mathrm{d}^{-1}$, $+30.73\ \mathrm{m\,s^{-1}}$ | $0.78125\ \mathrm{d}^{-1}$, $+30.73\ \mathrm{m\,s^{-1}}$ | $0.082\%$ ($3.25$ $e$-fold, $\Delta c_p = -0.004\ \mathrm{m\,s^{-1}}$) |
| `north_hexagon_78N` ($m = 6$), `teno-6 + hllc` | $0.78188\ \mathrm{d}^{-1}$, $+30.73\ \mathrm{m\,s^{-1}}$ | $0.78117\ \mathrm{d}^{-1}$, $+30.72\ \mathrm{m\,s^{-1}}$ | $0.78119\ \mathrm{d}^{-1}$, $+30.73\ \mathrm{m\,s^{-1}}$ | $0.089\%$ ($3.25$ $e$-fold, $\Delta c_p = -0.003\ \mathrm{m\,s^{-1}}$) |
| `south_decagon_60S` ($m = 10$), `rsw-ec6` | $0.56304\ \mathrm{d}^{-1}$, $+33.10\ \mathrm{m\,s^{-1}}$ | $0.56325\ \mathrm{d}^{-1}$, $+33.15\ \mathrm{m\,s^{-1}}$ | $0.56325\ \mathrm{d}^{-1}$, $+33.15\ \mathrm{m\,s^{-1}}$ | $0.038\%$ ($3.50$ $e$-fold, $\Delta c_p = +0.050\ \mathrm{m\,s^{-1}}$) |
| `south_decagon_60S` ($m = 10$), `teno-6 + hllc` | $0.56304\ \mathrm{d}^{-1}$, $+33.10\ \mathrm{m\,s^{-1}}$ | $0.56325\ \mathrm{d}^{-1}$, $+33.15\ \mathrm{m\,s^{-1}}$ | $0.56325\ \mathrm{d}^{-1}$, $+33.15\ \mathrm{m\,s^{-1}}$ | $0.039\%$ ($3.50$ $e$-fold, $\Delta c_p = +0.050\ \mathrm{m\,s^{-1}}$) |

### Milestone G2-NL: 100-Saturn-rotation broad-spectrum coarsening and two-scheme cross-verification

![Milestone G2-NL 100-Saturn-rotation modal FFT inverse-cascade coarsening](/flume/saturn-m0-coarsening.png)

*Normalized azimuthal radial-velocity spectrum $|u_{r,m}(t)|/\max_k |u_{r,k}(t)|$ ($m = 2..18$) over 100 Saturn rotations
($3\,836\,301.0\ \mathrm{s}$, $256^2$) from flat equal-energy broad-spectrum streamfunction noise ($m \in [2, 20]$), with
the instantaneous dominant wavenumber $m_{\mathrm{dom}}(t)$ of `rsw-ec6` (white curve) and `teno-6 + hllc` (open circles).*

![Milestone G2-NL 100-Saturn-rotation potential-vorticity planforms and saturated modal spectra](/flume/saturn-m0-polygons.png)

*Top: active-layer potential vorticity $Q = (f_{\mathrm{cor}} + \zeta)/H$ at $t = 100\,T_{\mathrm{Sat}}$, showing the
`rsw-ec6` PV field with jet-core PV contours of `rsw-ec6` (solid white) and `teno-6 + hllc` (dashed) for (a)
`north_hexagon_78N`, (b) `south_decagon_60S`, and (c) `south_subpolar_74S`. Bottom: early linear emergence spectrum
(dashed markers) against $[75, 100]\,T_{\mathrm{Sat}}$ saturated modal RMS spectra across `rsw-ec6` and `teno-6 + hllc`.*

| Jet preset ($100\,T_{\mathrm{Sat}}$, $256^2$, $m_{\mathrm{init}} \in [2, 20]$) | `rsw-ec6` ($m_{\mathrm{lin}} \to m_{\mathrm{sat}}$, $E_{\mathrm{dom}}$, $c_p^{\mathrm{Sys\,III}}$) | `teno-6 + hllc` ($m_{\mathrm{lin}} \to m_{\mathrm{sat}}$, $E_{\mathrm{dom}}$, $c_p^{\mathrm{Sys\,III}}$) | Cross-scheme agreement (target $m_{\mathrm{sat}}$ match, $|\Delta c_p| \le 1.5\ \mathrm{m\,s^{-1}}$) |
|---|---|---|---|
| `north_hexagon_78N` ($78.33^\circ\mathrm{N}$, $c_{\mathrm{gw}} = 560\ \mathrm{m\,s^{-1}}$, 67 967 / 67 810 steps) | $11 \to 5$, $58.7\%$, $+18.26\ \mathrm{m\,s^{-1}}$ | $11 \to 5$, $44.5\%$, $+17.38\ \mathrm{m\,s^{-1}}$ | $m_{\mathrm{sat}} = (5, 5)$, $|\Delta c_p| = 0.884\ \mathrm{m\,s^{-1}}$ |
| `south_decagon_60S` ($60.50^\circ\mathrm{S}$, $c_{\mathrm{gw}} = 720\ \mathrm{m\,s^{-1}}$, 65 119 / 65 138 steps) | $19 \to 11$, $34.2\%$, $+30.31\ \mathrm{m\,s^{-1}}$ | $19 \to 11$, $23.5\%$, $+29.40\ \mathrm{m\,s^{-1}}$ | $m_{\mathrm{sat}} = (11, 11)$, $|\Delta c_p| = 0.917\ \mathrm{m\,s^{-1}}$ |
| `south_subpolar_74S` ($73.85^\circ\mathrm{S}$ control, $c_{\mathrm{gw}} = 620\ \mathrm{m\,s^{-1}}$, 63 962 / 63 828 steps) | $13 \to$ multi-mode ($E_{\max} = 32.8\% < 50\%$, $+21.09\ \mathrm{m\,s^{-1}}$) | $13 \to$ multi-mode ($E_{\max} = 42.8\% < 50\%$, $+21.58\ \mathrm{m\,s^{-1}}$) | no locked low-$m$ polygon, $|\Delta c_p| = 0.487\ \mathrm{m\,s^{-1}}$ |

| Phase-2 standing gate (`medooza` `prod-gn` / `dev-gn`) | Target | CPU (`iac_gnu`) | FNL (`iac_nvf`, A30) |
|---|---|---|---|
| Device heap-allocation check (`check-device-heap-calls.sh`) | $0$ `malloc`/`free` | — | $0$ ($26$ device calls, none to `malloc`/`free`) |
| Full FLUME & PRISM regression suites (`run.sh --no-build`) | $84/84$ & $20/20$ | $84/84$ & $20/20$ | $84/84$ & $20/20$ |
| Inactive-path Couette $24^3$ uniform step-loop overhead vs `7079594b9` | $\le +3.0\%$ | $-1.37\%$ ($424.24\ \mathrm{s} \to 418.45\ \mathrm{s}$) | $-0.43\%$ ($58.26\ \mathrm{s} \to 58.01\ \mathrm{s}$) |

*Measured: ADAM Phase 2 (#186, base `7079594b9`), `flume-cpu-gnu` (`iac_gnu`: gfortran 16.2.0 + Open MPI 5.0.11, 16 MPI ranks on Intel Xeon Gold 6338 @ 2.00 GHz, `medooza` jobs `1377812`, `1377980`, `1378101`, `1378130`, `1378162`, `1378165`, `1378178`) and `flume-fnl-nvf` (`iac_nvf`: nvfortran 26.9, CUDA 12.9, `-gpu=cc80,cuda12.9,lto,nofma`, 1–2 MPI ranks on NVIDIA A30 24 GB, `medooza` jobs `1377892`, `1378010`, `1378102`, `1378163`, `1378168`, `1378169`, `1378177`, `1378248`, `1378249`), 2026-12-23.*

## Findings

- **Why `teno-6 + hllc` (characteristic, scale-invariant weights, 6th-order flux correction) is the entropy-consistent
  `weno-riemann` partner for rotating geostrophic shallow water (`M0`), whereas `hllc-apc` / `hllc-thornber` target
  non-rotating and 3-D stratified low-Mach flows (`M1`).** On a non-rotating homentropic vortex (`check_step23.py`),
  $\nabla H = \mathcal{O}(\mathrm{Fr}^2)$, so scaling only the HLLC velocity-jump dissipation
  $-\tfrac{1}{2}\rho c(u_R - u_L)$ by $z = |\mathbf{u}|/c$ (`hllc-apc`, `hllc-thornber`) cuts acoustic dissipation by
  $457\times\text{–}1\,070\times$ while remaining stable ($100.00\%$ kinetic energy retained over 28 787 steps). On a
  **rotating cyclogeostrophic jet** ($f_{\mathrm{cor}} H\,\mathbf{k}\times\mathbf{u} + g' H\nabla(H + h_B) = \mathbf{0}$),
  the balanced free-surface gradient satisfies $\nabla(H + h_B) = \mathcal{O}(\mathrm{Fr}/\mathrm{Ro}) \gg \mathcal{O}(\mathrm{Fr}^2)$
  even on the outer flanks where $|\mathbf{u}| \to 0$. Because barotropic HLLC uses the HLL mass flux, its thickness
  diffusion $\mathbf{F}^\rho_{\mathrm{diss}} \approx -\tfrac{c}{2}(H_R - H_L)$ remains $\mathcal{O}(c)$ while momentum
  dissipation is scaled down to $\mathcal{O}(z c)$; the unpaired mass-flux diffusion injects mechanical energy
  $+\int (g'\nabla h_B - \mathbf{u}\cdot\nabla\mathbf{u})\cdot\mathbf{F}^\rho_{\mathrm{diss}}\,\mathrm{d}A > 0$ into
  outer-flank inertia-gravity waves faster than $\mathcal{O}(z c)$ momentum damping can absorb it (consistent with the
  low-Mach Godunov imbalance analysed by Dellacherie 2010 *J. Comput. Phys.* **229**, 978 and Barsukow 2021
  *J. Sci. Comput.* **86**, 3). Conversely, `seth_teno6_interp` selects the symmetric 6-point stencil
  ($\tfrac{15}{32}, \tfrac{5}{16}, \tfrac{1}{32}, \tfrac{3}{16}$) wherever all four candidate stencils pass
  $C_T = 10^{-7}$, making $q_L \equiv q_R$ on every smooth face (**zero** upwind acoustic dissipation on the smooth jet)
  while preserving full entropy-paired HLLC mass–momentum damping at TENO stencil cutoffs.
- **100-rotation `M0` spin-ups falsify barotropic 1.5-layer self-arrest over Saturn's bulk-seismic interior
  ($T_{\mathrm{int}} = 38\,018.0\ \mathrm{s}$).** Both `rsw-ec6` and `teno-6 + hllc` agree within $< 0.92\ \mathrm{m\,s^{-1}}$
  that rooting the 1.5-layer shallow-water jets directly over a solid-body Mankovich et al. (2019) interior slows the
  saturated wave phase speed relative to linear dispersion by $\Delta c_{\mathrm{NL}} \approx -12.9\ \mathrm{m\,s^{-1}}$
  in the North ($+30.73 \to +18.26/+17.38\ \mathrm{m\,s^{-1}}$) and $-3.3\ \mathrm{m\,s^{-1}}$ at $60.50^\circ\mathrm{S}$
  ($+33.15 \to +30.31/+29.40\ \mathrm{m\,s^{-1}}$), while the non-outcropping deformation speeds ($c_{\mathrm{gw}} = 560$
  and $720\ \mathrm{m\,s^{-1}}$, $s_{\mathrm{jet}}/R_d = 7.71$ and $12.68$) arrest the inverse cascade at
  $m_{\mathrm{sat}} = 5$ and $m_{\mathrm{sat}} = 11$ ($m_{\mathrm{sat}} R_d / s_{\mathrm{jet}} \approx 0.65\text{–}0.87$).
  Achieving simultaneous $m = 6$ / $m = 10$ wavenumber selection and System-III phase arrest ($0.0\ \mathrm{m\,s^{-1}}$
  north, $+2.5\ \mathrm{m\,s^{-1}}$ south) requires vertical baroclinic structure and flanking retrograde-trough critical
  levels (`M1`, Phases 3–4).
- **Outer collar placement for mid-high-latitude jets ($60.50^\circ\mathrm{S}$).** At $60.50^\circ\mathrm{S}$
  ($r_{\mathrm{jet}} = 34.18\ \mathrm{Mm}$, $R_d = 3.56\ \mathrm{Mm}$ at $c_{\mathrm{gw}} = 1\,024\ \mathrm{m\,s^{-1}}$),
  placing the outer sponge onset at $40.2\ \mathrm{Mm}$ ($1.7\,R_d$ equatorward of the jet axis, where the $m = 10$
  eigenfunction still retains $13\%$ of its peak amplitude) clips the outer evanescent tail and depresses $\gamma_{10}$
  by $-4.6\%$. Extending the `G2-L` stereographic box to $[-50, 50]\ \mathrm{Mm}^2$ ($\varphi_{\min} = 20^\circ$,
  sponge $[44.8, 48.8]\ \mathrm{Mm}$, $|u_{\mathrm{eig}}|/\max = 3.1\%$) eliminates boundary damping and matches the
  spectral Chebyshev growth rate to $0.038\%$.
