# Saturn polar polygons: flagship 3-D North/South verification

| ID | Group | Milestone | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|---|
| SF4 (`4.1`–`G4`) | Rotating planetary atmospheres | Phase 4 ([#186](https://github.com/szaghi/adam/issues/186)) · G4 | P + C | CPU, FNL | yes | `test_polar_diag`, `test_stepper_imex`, `test_quadtree_seam_ghost` |

## Case and scope

Phase 4 closes the Saturn polar-polygon solver roadmap ([#186](https://github.com/szaghi/adam/issues/186)), coupling the
[Phase-3 3-D compressible baroclinic HEVI-IMEX quadtree solver `M1`](./saturn-m1-hevi) with streaming GPU/CPU polar
spectral diagnostics (`4.1`) to execute the 70-Saturn-rotation flagship North/South polar-polygon verification ensemble
(`G4`) across all three Cassini-observed high-latitude eastward jets:

1. **`4.1` In-situ GPU/CPU polar azimuthal FFT, dual-frame phase-drift, 3-D Ertel PV, and Lorenz energy-budget diagnostics
   (`[polar_diagnostics]`):** samples cylindrical/stereographic `(r, \lambda, z)` polar rings directly inside owning
   finest-level AMR blocks via $C^1$ quadratic B-spline reconstruction (`0` atomic operations, `0` device heap calls,
   `0` 3-D host transfers), evaluates 3-D baroclinic Ertel potential vorticity
   $Q_E = (\boldsymbol{\zeta}_a \cdot \nabla\theta)/\rho$ (and shallow-water PV $(f_{\mathrm{cor}} + \zeta)/H$), computes
   the exact azimuthal DFT ($m = 0\dots m_{\max}$), tracks unwrapped vertex phase speeds $c_{p,m}$ simultaneously in the
   simulation rotating frame ($\Omega_{\mathrm{hex}}$) and the deep-interior System III frame ($\Omega_{\mathrm{int}}$),
   and integrates the Lorenz barotropic/baroclinic eddy-mean conversions plus upward stratospheric wave-energy flux
   $\int \overline{p' w'}\,\mathrm{d}A$ ([input reference](../input), [overview](../overview));
2. **Milestone `G4` (`saturn-flagship-g4`):** integrates the 3-D compressible baroclinic `M1` weather-to-stratosphere
   column (`5 bar -> 5 mbar`, three pressure decades, $L_z = 348.187\ \mathrm{km}$, $nk = 44$, $\Delta z = 7.913\ \mathrm{km}$)
   for **70 Saturn rotations** ($2\,685\,410.7\ \mathrm{s}$) on 4 NVIDIA A30 GPUs across all three Cassini polar jets —
   `north_hexagon_78N` ($78.33^\circ\mathrm{N}$, eastward jet + central North Polar Vortex cyclone),
   `south_subpolar_74S` ($73.85^\circ\mathrm{S}$, eastward jet + intense South Polar Vortex hurricane), and
   `south_decagon_60S` ($60.50^\circ\mathrm{S}$, eastward jet without a central polar cyclone) — cross-verified
   independently with both `hybrid-kep-weno` (`seth_keep_pe6` + `weno-u-5`) and low-Mach `teno-6 + hllc-apc`, followed
   by a **+15-rotation convective-storm survival leg** (`70 -> 85` Saturn rotations) injecting a localized $+25\ \mathrm{K}$
   3-D Gaussian convective thermal plume (`[hevi] storm_*`) directly onto the equilibrated $78.33^\circ\mathrm{N}$ jet core.

What the two Phase-4 gates catch:
- **ring-sampling interpolation bias, frame-conversion sign slips, Ertel-PV gradient error, or 3-D PCIe diagnostic stalls
  (`4.1`):** rotating synthetic 3-D baroclinic $m = 6$ and $m = 10$ Rossby waves on a multi-block oblate Saturn polar
  domain verify modal amplitude accuracy $\le 7.8\cdot 10^{-8} \le 10^{-6}$, dual-frame vertex phase-speed accuracy
  $\le 2.1\cdot 10^{-7}\ \mathrm{m\,s^{-1}} \le 10^{-4}\ \mathrm{m\,s^{-1}}$, 3-D Ertel PV accuracy
  $\le 5.0\cdot 10^{-7} \le 10^{-6}$, exact `-np 1` vs `-np 2` MPI reduction parity, and $+0.040\% \le 1.0\%$ end-to-end
  step-loop wall-clock overhead on 2 NVIDIA A30 GPUs (`check_step41.py`);
- **2-D `M0` inverse-cascade over-coarsening ($m_{\mathrm{sat}} = 5$ in [`G2-NL`](./saturn-m0-rsw)), collocated vertical
  HEVI checkerboard instability, scheme-dependent polygonal lock-in, or failure to reproduce Saturn's North/South
  dichotomy (`G4`):** in 3-D baroclinic `M1` ($N = 4.91\cdot 10^{-3}\ \mathrm{s^{-1}}$, first baroclinic Rossby
  deformation radius $L_{d,1} = N H_p / |f| = 1\,208\ \mathrm{km}$, $s_{\mathrm{jet}} / L_{d,1} = 10.2$), North
  $78.33^\circ\mathrm{N}$ coarsens from $m = 10$ and arrests cleanly at persistent dominant **$m = 6$** on both
  `hybrid-kep-weno` ($E_6 / E_{\mathrm{tot}} = 22.1\%$) and `teno6-hllc-apc` ($20.1\%$) with two-scheme phase-speed
  agreement $|\Delta c_{p,6}| = 0.198\ \mathrm{m\,s^{-1}} \le 2.0\ \mathrm{m\,s^{-1}}$ ($c_{p,6}^{\mathrm{Sys\,III}} =
  -0.044 / +0.153\ \mathrm{m\,s^{-1}}$, quasi-stationary in System III), ducts $m = 6$ upward into the middle stratosphere
  while filtering $m = 12$ via the Charney–Drazin refractive index, recovers dominant $m = 6$ ($E_6 / E_{\mathrm{tot}} =
  31.3\%$) after a $+25\ \mathrm{K}$ ($6.53\cdot 10^{17}\ \mathrm{W}$) convective storm outbreak, while South
  $73.85^\circ\mathrm{S}$ remains non-polygonal ($N_{\mathrm{eff}} = 6.08 / 8.19$) and South $60.50^\circ\mathrm{S}$
  selects higher-$m$ meandering ($m_{\mathrm{dom}} = 14 / 12$, $|\Delta c_{p,14}| = 0.061\ \mathrm{m\,s^{-1}} \le
  2.0\ \mathrm{m\,s^{-1}}$; `check_g4.py`).

## Models and numerics

| Item | Choice | Code |
|---|---|---|
| In-situ polar diagnostics (`4.1`) | `[polar_diagnostics] active = .true.`, `nr_bins = 12`, `n_theta = 256`, `m_max = 16`, `nz_bins = 11`, `save_frequency = 150`; $C^1$ quadratic B-spline ring sampling inside owning finest-level blocks (`0` atomics), rank-0 DFT + Lorenz conversions + `<basename>-polar_{spectra,budget}.csv` | `adam_flume_polar_diag_object.F90`, `adam_flume_{cpu,fnl}_polar_diag_kernels.F90`, `test_polar_diag.F90` |
| Scheduled convective storm (`4.1`/`G4`) | `[hevi] storm_active = .true.`, 3-D Gaussian thermal/buoyancy heating rate $\dot{Q}_{\mathrm{storm}}(\mathbf{x}, t)$ (`+25 K` over $0.5\,T_{\mathrm{Sat}}$ at $r = r_{\mathrm{jet}}$, $z = 65\ \mathrm{km}$, $R_{xy} = 1\,650\ \mathrm{km}$, $R_z = 55\ \mathrm{km}$), plus `[hevi] thermal_eq_3d = .true.` relaxing toward $T_{\mathrm{eq}}(r, z)$ | `adam_flume_hevi_object.F90`, `adam_flume_{cpu,fnl}_polar_diag_kernels.F90` |
| Two-scheme `G4` cross-check | Scheme A: `[numerics] scheme_space = hybrid-kep-weno` (`seth_keep_pe6` + `weno-u-5, weights = si`, characteristic, `hybrid_threshold = 0.20`, `hybrid_floor = 1.0e-4`, `reflux = .true.`); Scheme B: `weno-riemann` + `[weno] scheme = teno-6` + `reconstruction_variables = primitive` + `riemann_solver = hllc-apc` (`reflux = .true.`) | `src/tests/flume/polar/check_g4.py` |
| Vertical HEVI-IMEX & damping (`G4`) | `[runge_kutta] scheme = ars-343`, `CFL = 0.35` ($\mathrm{CFL}_{\mathrm{ac}, z} = 4.99\text{–}7.37$), `[hevi] active = .true.`, `newton_iters = 3`, `acoustic_damping = 0.18` ($2.71\,\alpha_{\mathrm{ac,crit}}$), Klemp top sponge `sponge_z_start = 0.72 * L_z`, `sponge_rate = 0.002`, `thermal_relax_rate = 1.5e-6`, `basal_drag_rate = 3.0e-7` (`depth = 60 km`, `target = hex`) | `adam_flume_hevi_object.F90`, `src/tests/flume/polar/check_g4.py` |

## Initial and boundary conditions

| Parameter | Value (`check_g4.py`) | Physical meaning |
|---|---|---|
| Oblate Saturn & dual frames | $a = 60\,268\ \mathrm{km}$, $b = 54\,364\ \mathrm{km}$, $T_{\mathrm{hex}} = 38\,363.01\ \mathrm{s}$, $T_{\mathrm{int}} = 38\,018.0\ \mathrm{s}$ | Snyder oblate conformal polar chart (`[planetary] metric = conformal`), rotating in $\Omega_{\mathrm{hex}}$ and reporting $c_{p,m}$ in both $\Omega_{\mathrm{hex}}$ and $\Omega_{\mathrm{int}}$ |
| 3-D weather-to-stratosphere column | $p_{\mathrm{base}} = 5\ \mathrm{bar} \to p_{\mathrm{top}} = 5\ \mathrm{mbar}$, $T_0 = 135\ \mathrm{K}$ ($H_p = 50.41\ \mathrm{km}$, $c_0 = 858.35\ \mathrm{m\,s^{-1}}$), $z \in [0, 348.187\ \mathrm{km}]$, $nk = 44$ ($\Delta z = 7.913\ \mathrm{km}$), $H_{\mathrm{shear}} = 260\ \mathrm{km}$ | Three pressure decades ($6.91\,H_p$) spanning deep weather layer to Cassini CIRS middle-stratosphere wave duct (`34.5 -> 5 mbar`); `wall-inviscid` hydrostatic lids |
| `north_hexagon_78N` ($78.33^\circ\mathrm{N}$) | $(x, y) \in [-28.8, +48.0]^2\ \mathrm{Mm}$, `91` blocks ($L \in \{2, 3, 4\}$, `64` L4 in $[-19.2, +19.2]^2\ \mathrm{Mm}$, $\Delta x_4 = 300\ \mathrm{km}$), $U_0 = 104\ \mathrm{m\,s^{-1}}$, $\mathrm{FWHM} = 2\,275\ \mathrm{km}$, $U_{\mathrm{NPV}} = 141.5\ \mathrm{m\,s^{-1}}$, $R_{\mathrm{NPV}} = 2\,800\ \mathrm{km}$, $\nu_4 = 4\cdot 10^{15}\ \mathrm{m^4\,s^{-1}}$ | North eastward jet ($r_{\mathrm{jet}} = 13.70\ \mathrm{Mm}$, $s_{\mathrm{jet}} = 13.46\ \mathrm{Mm}$) + sub-inertial central NPV cyclone ($4\Omega_{\mathrm{NPV}} < |f_{\mathrm{cor}}|$, $5.81\sigma$ seam clearance) |
| `south_subpolar_74S` ($73.85^\circ\mathrm{S}$) | $(x, y) \in [-37.2, +62.0]^2\ \mathrm{Mm}$, `91` blocks ($L \in \{2, 3, 4\}$, `64` L4 in $[-24.8, +24.8]^2\ \mathrm{Mm}$, $\Delta x_4 = 387.5\ \mathrm{km}$), $U_0 = 88\ \mathrm{m\,s^{-1}}$, $\mathrm{FWHM} = 2\,700\ \mathrm{km}$, $U_{\mathrm{SPV}} = 157.5\ \mathrm{m\,s^{-1}}$, $R_{\mathrm{SPV}} = 3\,200\ \mathrm{km}$, $\nu_4 = 9\cdot 10^{15}\ \mathrm{m^4\,s^{-1}}$ | South subpolar eastward jet ($r_{\mathrm{jet}} = 18.77\ \mathrm{Mm}$) + intense central SPV hurricane ($5.24\sigma$ seam clearance) |
| `south_decagon_60S` ($60.50^\circ\mathrm{S}$) | $(x, y) \in [-57.6, +57.6]^2\ \mathrm{Mm}$, `172` blocks ($L \in \{3, 4\}$, `144` L4 in $[-43.2, +43.2]^2\ \mathrm{Mm}$, $\Delta x_4 = 450\ \mathrm{km}$), $U_0 = 116\ \mathrm{m\,s^{-1}}$, $\mathrm{FWHM} = 3\,100\ \mathrm{km}$, $U_{\mathrm{SPV}} = 0$, $\nu_4 = 1.4\cdot 10^{16}\ \mathrm{m^4\,s^{-1}}$ | South $60.5^\circ\mathrm{S}$ eastward jet ($r_{\mathrm{jet}} = 34.48\ \mathrm{Mm}$, $s_{\mathrm{jet}} = 32.04\ \mathrm{Mm}$) without a central polar cyclone ($6.62\sigma$ seam clearance) |
| Broad-spectrum seed | Equal-energy solenoidal streamfunction noise across $m \in [2, 14]$ (`perturbation_amplitude = 2.5 m/s`, deterministic phases) | Unbiased broad-spectrum barotropic/baroclinic initial perturbation (no pre-seeded $m = 6$ bias) |

## Input files

| File | Role |
|---|---|
| `src/tests/flume/polar/test_polar_diag.F90` | Step `4.1` unit/MPI test (`test-polar-diag-gnu`, `test-polar-diag-fnl-nvf`): rotating 3-D baroclinic $m = 6 + m = 10$ field, dual-frame phase speeds, analytic Ertel PV $Q_E$, South parity, and `-np 1/-np 2` reduction invariance |
| `src/tests/flume/polar/check_step41.py` | Step `4.1` end-to-end FLUME integration, CSV audit, and 3-round interleaved `save_frequency = 50` vs `0` GPU/CPU wall-clock overhead gate ($\le 1.0\%$) |
| `src/tests/flume/polar/check_g4.py` | Milestone `G4` 3-D `M1` ensemble runner (`70.0` Saturn rotations $\times$ 3 jets $\times$ 2 schemes + `+15.0`-rotation convective-storm survival), shard merger, scientific gate verifier (`--assert-gates`), and CSV table exporter (`--export-tables`) |
| `src/tests/flume/polar/plot_{polar_diag,g4_saturn_flagship}.py` | renderers for the Phase-4 light/dark verification figures (`--theme both`) |

```bash
exe/.regression-venv/bin/python src/tests/flume/polar/check_step41.py --unit-exe exe/test_polar_diag_fnl --flume-exe exe/adam_flume_fnl --np 2 --require-overhead --json-out step41_fnl.json
exe/.regression-venv/bin/python src/tests/flume/polar/check_g4.py --exe exe/adam_flume_fnl --np 4 --rotations 70.0 --storm --storm-rotations 15.0 --assert-gates --json-out g4_fnl.json
python3 -s src/tests/flume/polar/plot_g4_saturn_flagship.py --json g4_fnl.json --out-dir docs/public/flume --theme both
```

## Results

### Step 4.1: in-situ GPU polar azimuthal DFT, dual-frame phase speed, Ertel PV, and overhead

![Step 4.1 in-situ polar azimuthal FFT, dual-frame phase speed, Ertel PV, and GPU overhead](/flume/polar-fft-diagnostic-test.png)

| Step `4.1` check (`test_polar_diag` + `check_step41.py`) | Target | CPU (`iac_gnu`) | FNL (`iac_nvf`, 2x A30) |
|---|---|---|---|
| Synthetic 3-D baroclinic $m = 6$ / $m = 10$ modal amplitude relative error | $\le 1.0\cdot 10^{-6}$ | $3.273\cdot 10^{-8}$ / $7.798\cdot 10^{-8}$ | $3.273\cdot 10^{-8}$ / $7.798\cdot 10^{-8}$ |
| Dual-frame ($\Omega_{\mathrm{hex}}$, $\Omega_{\mathrm{int}}$) $m = 6$ / $m = 10$ vertex phase-speed error | $\le 1.0\cdot 10^{-4}\ \mathrm{m\,s^{-1}}$ | $1.139\cdot 10^{-7}$ / $2.082\cdot 10^{-7}\ \mathrm{m\,s^{-1}}$ | $1.139\cdot 10^{-7}$ / $2.082\cdot 10^{-7}\ \mathrm{m\,s^{-1}}$ |
| 3-D baroclinic Ertel PV $Q_E = (\boldsymbol{\zeta}_a\cdot\nabla\theta)/\rho$ relative error ($m = 0$ / $m = 6$) | $\le 1.0\cdot 10^{-6}$ | $2.493\cdot 10^{-14}$ / $4.961\cdot 10^{-7}$ | $1.998\cdot 10^{-14}$ / $4.961\cdot 10^{-7}$ |
| Multi-rank MPI reduction parity (`-np 1` vs `-np 2`) & device heap calls | exact; $0$ calls | machine precision (`19/19` PASS) | machine precision (`19/19` PASS, $0$ heap calls) |
| 150-step 3-D Saturn HEVI step-loop overhead (`save_frequency = 50` vs `0`, 3-round median) | $\le +1.0\%$ | $-0.006\%$ ($29.401\ \mathrm{s} \to 29.399\ \mathrm{s}$) | **$+0.040\%$** ($1.7578\ \mathrm{s} \to 1.7585\ \mathrm{s}$) |

### Milestone G4: 70-Saturn-rotation 3-D baroclinic North/South verification ensemble and storm survival

![Milestone G4 3-D baroclinic Saturn polar-polygon North/South verification ensemble](/flume/saturn-flagship-g4.png)

*Top: 3-D cloud-deck vertical relative vorticity $\zeta_z$ ($10^{-5}\ \mathrm{s^{-1}}$) at $t = 70\,T_{\mathrm{Sat}}$
from `hybrid-kep-weno`, overlaid with jet-core wind-speed contours of `hybrid-kep-weno` (solid) and `teno6-hllc-apc`
(dashed), across (a) `north_hexagon_78N` ($78.33^\circ\mathrm{N}$, persistent 6-sided hexagon $m_{\mathrm{dom}} = 6$,
$|\Delta c_{p,6}| = 0.20\ \mathrm{m\,s^{-1}}$), (b) `south_subpolar_74S` ($73.85^\circ\mathrm{S}$, intense SPV hurricane
eye and non-polygonal multi-mode ring $N_{\mathrm{eff}} = 6.1$), and (c) `south_decagon_60S` ($60.50^\circ\mathrm{S}$,
higher-$m$ decagonal meandering $m_{\mathrm{dom}} = 14 / 12$ without a central cyclone). Bottom: (d) two-scheme
$[42, 70]\,T_{\mathrm{Sat}}$ equilibrium azimuthal wavenumber spectra ($m = 2\dots 15$); (e) vertical stratospheric
Charney–Drazin ducting profile (`5 bar -> 5 mbar`) on `north_hexagon_78N` showing upward propagation of $m = 6$ across
the `34.5 mbar` Cassini CIRS duct (dotted) versus stratospheric evanescence of $m = 12$; (f) North $m = 6$ inverse
cascade ($m = 10 \to m = 6$) and survival across a localized $+25\ \mathrm{K}$ convective storm outbreak at
$t = 70\,T_{\mathrm{Sat}}$ (`70 -> 85` rotations, post-storm $E_6 / E_{\mathrm{tot}} = 31.3\%$, peak
$|C_{\mathrm{BC,buoy}}| = 6.53\cdot 10^{17}\ \mathrm{W}$).*

| Jet & 3-D `M1` leg (`5 bar -> 5 mbar`, $nk = 44$, `4x A30`) | `hybrid-kep-weno` (`steps`, $\mathrm{CFL}_{\mathrm{ac}, z}$, $m_{\mathrm{dom}}$, $E_{\mathrm{dom}}$, $c_p^{\mathrm{hex}} / c_p^{\mathrm{Sys\,III}}$) | `teno6-hllc-apc` (`steps`, $\mathrm{CFL}_{\mathrm{ac}, z}$, $m_{\mathrm{dom}}$, $E_{\mathrm{dom}}$, $c_p^{\mathrm{hex}} / c_p^{\mathrm{Sys\,III}}$) | Milestone `G4` scientific verdict |
|---|---|---|---|
| `north_hexagon_78N` ($78.33^\circ\mathrm{N}$, $70\,T_{\mathrm{Sat}}$, `91` blks, $\Delta x_4 = 300\ \mathrm{km}$) | $53\,854$, $5.41$, **$m_{\mathrm{dom}} = 6$** ($22.1\%$), $+19.96 / -0.04\ \mathrm{m\,s^{-1}}$ (strat ratio $1.33$, tilt $+37.4^\circ$) | $58\,418$, $4.99$, **$m_{\mathrm{dom}} = 6$** ($20.1\%$), $+20.16 / +0.15\ \mathrm{m\,s^{-1}}$ | **PASS**: persistent $m = 6$ on both schemes, $|\Delta c_{p,6}| = 0.198 \le 2.0\ \mathrm{m\,s^{-1}}$, quasi-stationary in System III, upward Charney–Drazin stratospheric tracking |
| `north_hexagon_78N` `+25 K` storm survival ($70 \to 85\,T_{\mathrm{Sat}}$, `+15` rots) | $11\,392$, $5.48$, **$m_{\mathrm{dom}} = 6$** ($31.3\%$), $+25.64 / +5.63\ \mathrm{m\,s^{-1}}$, $\max|C_{\mathrm{BC,buoy}}| = 6.53\cdot 10^{17}\ \mathrm{W}$ | — (restarted from `70`-rot equilibrium) | **PASS**: survives localized $+25\ \mathrm{K}$ core plume and strengthens dominant $m = 6$ ($22.1\% \to 31.3\%$) |
| `south_subpolar_74S` ($73.85^\circ\mathrm{S}$ + SPV, $70\,T_{\mathrm{Sat}}$, `91` blks, $\Delta x_4 = 387.5\ \mathrm{km}$) | $45\,922$, $6.34$, multi-mode ($m_{\mathrm{dom}} = 9$, $\max_{3..8} E_m = 8.3\% < 50\%$, $N_{\mathrm{eff}} = 6.08$) | $44\,911$, $6.49$, multi-mode ($m_{\mathrm{dom}} = 8$, $\max_{3..8} E_m = 23.0\% < 50\%$, $N_{\mathrm{eff}} = 8.19$) | **PASS**: non-polygonal multi-mode variability on both schemes ($N_{\mathrm{eff}} \ge 1.8$, no locked low-$m$ polygon) |
| `south_decagon_60S` ($60.50^\circ\mathrm{S}$, no SPV, $70\,T_{\mathrm{Sat}}$, `172` blks, $\Delta x_4 = 450\ \mathrm{km}$) | $56\,244$, $5.18$, **$m_{\mathrm{dom}} = 14$** ($27.0\%$), $c_{p,14} = +19.01 / -28.61\ \mathrm{m\,s^{-1}}$ | $39\,538$, $7.37$, **$m_{\mathrm{dom}} = 12$** ($35.1\%$), $c_{p,14} = +19.07 / -28.55\ \mathrm{m\,s^{-1}}$ ($c_{p,12} = +11.72\ \mathrm{m\,s^{-1}}$) | **PASS**: higher-$m$ meandering $m_{\mathrm{dom}} \in [8, 14]$, $|\Delta m_{\mathrm{dom}}| = 2 \le 2$, $|\Delta c_{p,14}| = 0.061 \le 2.0\ \mathrm{m\,s^{-1}}$ |

| Phase-4 standing gate (`medooza` `prod-gn` / `dev-gn`) | Target | CPU (`iac_gnu`) | FNL (`iac_nvf`, A30) |
|---|---|---|---|
| Device heap-allocation check (`check-device-heap-calls.sh`) | $0$ `malloc`/`free` | — | $0$ (`flume_fnl`, `flume_fnl.debug`, `flume_fnl_fft`, `prism_fnl`, `test_polar_diag_fnl`) |
| `flume-fnl-nvf-debug` bounds/pointer/FP-trap compile (`-C -Mbounds -Mchkptr -Ktrap=fp -O0`) | clean build | — | passed (`449/449` modules) |
| Full FLUME & PRISM regression suites (`run.sh --no-build`) | $84/84$ & $20/20$ | $84/84$ & $20/20$ | $84/84$ & $20/20$ |
| Inactive-path Couette $24^3$ uniform step-loop overhead vs `63c8a03f` | $\le +3.0\%$ | $-0.03\%$ ($554.32\ \mathrm{s} \to 554.15\ \mathrm{s}$) | $-0.25\%$ ($47.15\ \mathrm{s} \to 47.03\ \mathrm{s}$) |

*Measured: ADAM Phase 4 (#186, base `63c8a03f`), `flume-cpu-gnu` (`iac_gnu`: gfortran 16.2.0 + Open MPI 5.0.11, 4–16 MPI ranks on Intel Xeon Gold 6338 @ 2.00 GHz, `medooza` jobs `1378744`, `1378753`) and `flume-fnl-nvf` (`iac_nvf`: nvfortran 26.9, CUDA 12.9, `-gpu=cc80,cuda12.9,lto,nofma`, 1–4 MPI ranks on NVIDIA A30 24 GB, `medooza` jobs `1378744`, `1378802`, `1378803`, `1378809`, `1379078`, `1379152`, `1379154`, `1379157`, `1379160`, `1379163`, `1379169`, `1379171`, `1379201`), 2026-12-26.*

## Findings

- **3-D baroclinic deformation scale $L_{d,1}$ resolves 2-D `M0` over-coarsening and selects Saturn's North $m = 6$ hexagon.**
  In the 1.5-layer shallow-water `M0` ensemble ([`G2-NL`](./saturn-m0-rsw)), free broad-spectrum inverse cascade on
  `north_hexagon_78N` over-coarsened past $m = 6$ to a pentagon ($m_{\mathrm{sat}} = 5$) at $c_{\mathrm{gw}} = 560\ \mathrm{m\,s^{-1}}$.
  In 3-D compressible baroclinic `M1` (`5 bar -> 5 mbar`, $H_{\mathrm{shear}} = 260\ \mathrm{km}$, isothermal background
  $N = |g_z|/\sqrt{c_p T_0} = 4.91\cdot 10^{-3}\ \mathrm{s^{-1}}$), the first internal Rossby deformation radius
  $L_{d,1} = N H_p / |f_{\mathrm{cor}}| = 1\,208\ \mathrm{km}$ ($s_{\mathrm{jet}} / L_{d,1} = 10.2$ at $78.33^\circ\mathrm{N}$)
  emerges without a tunable reduced-gravity speed $c_{\mathrm{gw}}$: broad-spectrum perturbations first amplify the fastest
  linear mode $m = 10$ ($t \approx 19\,T_{\mathrm{Sat}}$) and arrest cleanly at persistent **$m_{\mathrm{dom}} = 6$** across
  $[35, 70]\,T_{\mathrm{Sat}}$ on both `hybrid-kep-weno` and `teno6-hllc-apc`, with System III phase speeds
  $-0.044$ and $+0.153\ \mathrm{m\,s^{-1}}$ ($|\Delta c_{p,6}| = 0.198\ \mathrm{m\,s^{-1}}$) reproducing Cassini's
  quasi-stationary System III hexagon while the same 3-D formulation reproduces South $73.85^\circ\mathrm{S}$ non-polygonal
  variability ($N_{\mathrm{eff}} = 6.08 / 8.19$) and South $60.50^\circ\mathrm{S}$ higher-$m$ meandering ($m_{\mathrm{dom}} = 14 / 12$).
- **Analytical collocated-HEVI vertical checkerboard stability criterion $\alpha_{\mathrm{ac}} > \Delta z / (2\sqrt{\gamma}\,H_p)$.**
  While axisymmetric balanced jets ([`G3`](./saturn-m1-hevi)) remain smooth at `[hevi] acoustic_damping = 0.015`, nonlinearly
  breaking 3-D baroclinic Rossby waves excite grid-scale vertical fluctuations at $t \approx 5\text{–}6\,T_{\mathrm{Sat}}$.
  A 3-D HDF5 column autopsy isolated an alternating $(-1)^k$ vertical checkerboard mode: on a collocated column, interface
  pressure averaging $\tfrac{1}{2}(p_k + p_{k+1})$ annihilates $-\partial_z p'$ on $(-1)^k$ while cell-centered buoyancy
  $+g_z \rho'_k$ survives un-averaged, yielding the $2\times 2$ isothermal checkerboard growth eigenvalue
  $$\lambda_+ = \frac{c_0}{H_p}\left(\frac{1}{\sqrt{\gamma}} - \frac{2\alpha_{\mathrm{ac}} H_p}{\Delta z}\right),$$
  which is exponentially unstable whenever $\alpha_{\mathrm{ac}} < \alpha_{\mathrm{ac,crit}} \equiv \Delta z / (2\sqrt{\gamma}\,H_p)$
  ($= 0.0663$ at $\Delta z = 7.913\ \mathrm{km}$, $H_p = 50.41\ \mathrm{km}$, $\gamma = 1.40$). Setting
  `[hevi] acoustic_damping = 0.18` ($2.71\,\alpha_{\mathrm{ac,crit}}$, `newton_iters = 3`) suppresses spurious vertical
  checkerboard buoyancy power by $> 4\,700\times$ across all 70+15 rotations while adding zero horizontal momentum diffusion.
- **Amplitude-weighted jet-band phase-rate estimation and atomic-free $+0.040\%$ GPU spectral streaming.**
  Two diagnostic subtleties govern multi-decade polar Rossby-wave tracking: (i) for a radially meandering jet $U(r)$ with
  $\mathrm{d}U/\mathrm{d}r = 0$ at $r = r_{\mathrm{jet}}$, the Eulerian azimuthal velocity perturbation
  $u'_\theta \approx -\eta\,\mathrm{d}U/\mathrm{d}r$ has a radial sign-change node on the jet peak while modal beating
  periodically drives $A_m(t) \to 0$, so unweighted single-ring `unwrap` accumulates $\pm 2\pi$ winding slips — pooling
  wrapped single-step increments across the jet-core ring pair $r \in \{r_{\mathrm{core}}, r_{\mathrm{core}} + \Delta r\}$
  weighted by $A_m(t_n, r_i) A_m(t_{n-1}, r_i)$ eliminates $2\pi$ slips and collapses two-scheme phase-speed discrepancies
  to $0.198\ \mathrm{m\,s^{-1}}$ ($78.3^\circ\mathrm{N}$) and $0.061\ \mathrm{m\,s^{-1}}$ ($60.5^\circ\mathrm{S}$); and
  (ii) assigning each `(r, \lambda, z)` quadrature point strictly to its owning finest-level AMR block eliminates device
  atomics and 3-D PCIe transfers, holding end-to-end A30 GPU diagnostic overhead to $+0.040\%$ (`0.7 ms` over 150 steps).
