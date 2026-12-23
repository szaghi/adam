# Rotating conformal polar frame: balance and covariance

| ID | Group | Milestone | Type | Backends | Figure | Regression |
|---|---|---|---|---|---|---|
| PF (`1.1`–`G1`) | Rotating planetary atmospheres | Phase 1 ([#186](https://github.com/szaghi/adam/issues/186)) · G1 | P + C | CPU, FNL | yes | `test-flume-planetary-gnu` |

## Case and scope

Phase 1 of the Saturn polar-polygon roadmap ([#186](https://github.com/szaghi/adam/issues/186)) adds an oblate conformal
polar stereographic metric, Coriolis integration, 1.5-layer barotropic shallow-water extensions (passive potential-vorticity
tracer, isotropic biharmonic momentum hyperviscosity, axisymmetric deep-wind geopotential and outer circular sponge collar)
and a nonlinear cyclogeostrophic polar-jet initialiser (`[initial_conditions] type = polar-jet`;
[models](../models#rotating-polar-stereographic-frame), [initial conditions](../initial-conditions#polar-jet-1-5-layer-cyclogeostrophic-polar-jet),
[input](../input#planetary-optional-rotating-polar-stereographic-frame)).

Before adding low-dissipation shallow-water fluxes (Phase 2) or tracking adaptive refinement (Phase 3), Milestone **G1**
verifies that the physical flow on an oblate spheroid is independent of the rotating coordinate frame in which the PDEs
are integrated. Integrating Saturn's $78.33^\circ\mathrm{N}$ eastward jet and North Polar Vortex (`north_hexagon_78N`)
at fixed deep-interior rotation ($T_{\mathrm{int}} = 38\,018.0\ \mathrm{s}$, Mankovich et al. 2019) in two rotating
frames — the Cassini System III / hexagon frame ($\Omega_{\mathrm{hex}} = 2\pi / 38\,363.01\ \mathrm{s}^{-1}$) and the
bulk-interior frame ($\Omega_{\mathrm{int}} = 2\pi / 38\,018.0\ \mathrm{s}^{-1}$, where the jet core translates by
$(\Omega_{\mathrm{hex}} - \Omega_{\mathrm{int}}) s_{\mathrm{jet}} = -20.02\ \mathrm{m\,s^{-1}}$) — must produce the same
physical $m = 6$ barotropic instability growth rate, the same System-III-translated hexagon phase drift, and bitwise
discrete rotational symmetry on CPU and no-FMA GPU builds.

What the four Phase-1 gates catch:
- **oblate metric or curvature sign errors:** Snyder's conformal factor $m_{\mathrm{map}}(r)$, $r^{-1}\mathrm{d}m_{\mathrm{map}}/\mathrm{d}r$,
  $\sin|\varphi_{\mathrm{pg}}|$ and the metric curvature identity $m_{\mathrm{map}}/r - \mathrm{d}m_{\mathrm{map}}/\mathrm{d}r = \sin|\varphi_{\mathrm{pg}}|/s$
  against exact oblate trigonometry across $|\varphi_{\mathrm{pg}}| \ge 45^\circ$, plus 20-rotation Cayley inertial
  oscillations and conformal area conservation across 2:1 AMR seams (`test_flume_planetary.F90`);
- **non-well-balanced basal topography or anisotropic hyperviscosity:** conformal lake-at-rest over non-flat $h_B(r)$ on
  uniform and 2:1 AMR grids, isotropic $k^4$ biharmonic decay across $k = 4, 8, 16$ and diagonal $(4, 4)$, and passive
  tracer mass conservation without perturbing the hydrodynamic variables (`check_step12.py`);
- **cyclogeostrophic balance quadrature or polar-core stencil noise:** direct agreement of $H(r)$ with the spectral
  Chebyshev reference `saturn_hexagon.linear_stability.build_balanced_jet_state`, exact 1.5-layer frame invariance of
  initial $(H, Q)$ between $\Omega_{\mathrm{hex}}$ and $\Omega_{\mathrm{int}}$, and 10-Saturn-rotation inviscid
  axisymmetric stationarity (`check_step13.py`);
- **frame-dependent boundary artifacts, symmetry breaking, or CPU–FNL drift:** 20-Saturn-rotation nonlinear $m = 6$
  growth and saturation in $\Omega_{\mathrm{hex}}$ against $\Omega_{\mathrm{int}}$ on CPU and FNL, checking growth-rate
  covariance ($\le 0.5\%$), System-III-translated vertex drift covariance ($\le 0.05\ \mathrm{m\,s^{-1}}$), unperturbed
  radial balance ($\le 5\cdot 10^{-4}\,U_0$) in both frames, and bitwise $C_4$ / $C_2$ rotational symmetry (`check_g1.py`).

## Models and numerics

| Item | Choice | Code |
|---|---|---|
| Metric & Coriolis | Snyder oblate conformal polar stereographic ($a = 60\,268\ \mathrm{km}$, $b = 54\,364\ \mathrm{km}$, degree-14 Chebyshev in $r^2$), `coriolis_integrator = explicit` (steady balance) and `cayley` (inertial orbits) | `adam_flume_planetary_library.F90`, `adam_flume_planetary_object.F90` |
| 1.5-layer RSW & deep jet | `physical_model = euler`, `[eos] type = barotropic, exponents = 2` ($P = \tfrac12 g' H^2$, $g' = 2c_0^2/\rho_{\mathrm{ref}} = 20.167\ \mathrm{m\,s^{-2}}$, $c_{\mathrm{gw}} = 777.8\ \mathrm{m\,s^{-1}}$ at $H_0 = 30\ \mathrm{km}$), degree-64 Chebyshev deep geopotential $h_B(r)$ (`deep_rotation_period = 38018.0 s`) | `adam_flume_physics_object.F90`, `adam_flume_planetary_library.F90` (`build_deep_jet_chebyshev`) |
| Passive PV & $\nabla^4$ damping | `passive_scalars = 1` (`s1` initialised to potential vorticity $(f_{\mathrm{cor}} + \zeta)/H$, SETH mirror-symmetric WENO5 mass-flux upwind), `[physics] hyperviscosity = 4.0e15` ($\mathrm{m^4\,s^{-1}}$, scaled by $m_{\mathrm{map}}^4$) | `adam_flume_cpu_object.F90`, `adam_flume_fnl_kernels.F90` (`inert_scalar_flux_1d`, `add_hyperviscosity_dev`) |
| Polar-jet IC & symmetry | 4 097-node Simpson balance quadrature, $C^2$ odd-quintic NPV core regularisation ($r_c = 600\ \mathrm{km}$), solenoidal streamfunction $m = 6$ seed evaluated via complex-power $(\cos m\theta, \sin m\theta)$ recurrence (zero `atan2`/`cos`/`sin` asymmetry) | `adam_flume_planetary_library.F90` (`build_polar_jet_table`, `eval_polar_jet_point`), `adam_flume_ic_object.F90` |
| Circular outer collar | Degree-32 Chebyshev equilibrium tables in $r^2$ on $[R_{\mathrm{sponge}}^2, R_{\max}^2]$, $-\sigma_{\max}\sin^2(\tfrac{\pi}{2}\tfrac{r^2 - R_{\mathrm{sponge}}^2}{R_{\mathrm{outer}}^2 - R_{\mathrm{sponge}}^2})(\mathbf{q} - \mathbf{q}_{\mathrm{eq}})$ on $[19.5, 22.8]\ \mathrm{Mm}$, $\partial_t\mathbf{q} \equiv \mathbf{0}$ for $r \ge 22.8\ \mathrm{Mm}$ | `adam_flume_cpu_object.F90` (`add_planetary_sponge`), `adam_flume_fnl_kernels.F90` (`add_planetary_sponge_dev`) |
| Space, time | `weno-riemann` (`weno-u-5`, `weights = si`, characteristic reconstruction, `hllc`, `flux_correction = 6th` with `weno` sensor), `runge-kutta-ssp-33`, `CFL = 0.45` | — |

## Initial and boundary conditions

| Gate | Setup |
|---|---|
| `1.1` metric & Cayley | Snyder oblate Saturn ($a = 60\,268\ \mathrm{km}$, $b = 54\,364\ \mathrm{km}$, $\varphi_{\min} = 35^\circ$) sampled across $|\varphi_{\mathrm{pg}}| \in [45^\circ, 89.99^\circ]$; 20-rotation uniform `f-plane` inertial oscillation (`coriolis_integrator = cayley`, WENO5 SSP-RK33, 3 702 steps); conformal uniform and 2:1 AMR rest & pulse conservation |
| `1.2` RSW, $h_B$, $\nabla^4$, PV | 500-step conformal uniform and 2:1 AMR `lake-at-rest` over Gaussian ring + deep-jet $h_B(r)$ (code units and `[reference]` dimensional input); 1-D $k \in \{4, 8, 16\}$ and 2-D $(4, 4)$ periodic shear-wave $\nabla^4$ decay; 1 000-step conformal 2:1 AMR passive-tracer conservation and zero hydrodynamic feedback |
| `1.3` polar-jet balance | `jet_preset = north_hexagon_78N` ($U_0 = 104\ \mathrm{m\,s^{-1}}$ at $78.33^\circ\mathrm{N}$, FWHM $2\,275\ \mathrm{km}$, NPV $141.5\ \mathrm{m\,s^{-1}}$, $H_0 = 30\ \mathrm{km}$, $c_0 = 550\ \mathrm{m\,s^{-1}}$) against `saturn_hexagon` ($N = 256$ Chebyshev); $\Omega_{\mathrm{hex}}$ vs $\Omega_{\mathrm{int}}$ initial $(H, Q)$ invariance; 10-Saturn-rotation ($383\,630.1\ \mathrm{s}$, $384^2$, $\nu_4 = 0$) unperturbed balance |
| `G1` 20-rotation covariance | `north_hexagon_78N` seeded with $m = 6$, $A_6 = 0.6\ \mathrm{m\,s^{-1}}$ on $[-24, 24]\ \mathrm{Mm}^2$ ($320^2$, $\Delta x = 150.0\ \mathrm{km}$, $\nu_4 = 4\cdot 10^{15}\ \mathrm{m^4\,s^{-1}}$, $R_{\mathrm{sponge}} = 19.5\ \mathrm{Mm}$, $R_{\mathrm{outer}} = 22.8\ \mathrm{Mm}$, $\sigma_{\max} = 2\cdot 10^{-4}\ \mathrm{s}^{-1}$) for $20\,T_{\mathrm{Sat}} = 767\,260.2\ \mathrm{s}$ in $\Omega_{\mathrm{hex}}$ and $\Omega_{\mathrm{int}}$, plus unperturbed balance ($C_4$ symmetry) and closed-box conservation |

**A rotating polar cap in a square stereographic box.** Under a rigid rotation-rate shift $\Omega_1 \to \Omega_2$ at
fixed deep interior $\Omega_{\mathrm{deep}}$, the physical velocity transforms as
$u_r^{(2)} = u_r^{(1)}$ and $v_\theta^{(2)} = v_\theta^{(1)} + (\Omega_1 - \Omega_2)s(r)$. In $\Omega_{\mathrm{hex}}$
the low-latitude ambient fluid ($r > 18\ \mathrm{Mm}$) is at rest ($v_\theta = 0$), so a square `wall-inviscid` box
$[-24, 24]\ \mathrm{Mm}^2$ disturbs nothing. In $\Omega_{\mathrm{int}}$ that same ambient fluid rotates clockwise at
$-30\text{ to }-48\ \mathrm{m\,s^{-1}}$: on an unguarded square slip box, the circular wind collides with the four flat
walls (`max |u_r| = 59.97 m/s` within 500 steps), radiating gravity waves inward that retard the jet mean flow by
$5.0\ \mathrm{m\,s^{-1}}$ and shift the translated hexagon drift speed by $-1.54\ \mathrm{m\,s^{-1}}$. Inscribing the
axisymmetric circular sponge and clamped equilibrium collar ($R_{\mathrm{sponge}} = 19.5\ \mathrm{Mm}$,
$R_{\mathrm{outer}} = 22.8\ \mathrm{Mm} < 24.0\ \mathrm{Mm} - 3\Delta x = 23.55\ \mathrm{Mm}$) isolates every active
WENO-5 and $\nabla^4$ stencil from the square walls and makes the outer boundary condition strictly covariant under
$\Omega_{\mathrm{hex}} \leftrightarrow \Omega_{\mathrm{int}}$.

## Input files

| File | Role |
|---|---|
| `src/tests/flume/unit/test_flume_planetary.F90` | unit suite (`test-flume-planetary-gnu`): Snyder metric, curvature identity, Cayley machine-precision KE conservation |
| `src/tests/flume/polar/check_step12.py` | Step `1.2` harness: conformal uniform & 2:1 AMR lake-at-rest, $\nabla^4$ $k^4$ decay, passive tracer conservation |
| `src/tests/flume/polar/check_step13.py` | Step `1.3` harness: `saturn_hexagon` spectral oracle check, 1.5-layer frame invariance, 10-rotation $384^2$ inviscid balance |
| `src/tests/flume/polar/check_g1.py` | Milestone `G1` harness: 20-rotation $m = 6$ $\Omega_{\mathrm{hex}}$ vs $\Omega_{\mathrm{int}}$ covariance, $C_2$/$C_4$ rotational symmetry, CPU vs FNL parity |
| `src/tests/flume/polar/plot_{metric,hypervisc,polar_jet_ic,g1_polar_frame}.py` | renderers for the four light/dark documentation figures (`--theme both`) |

```bash
fobis build --mode test-flume-planetary-gnu && mpirun -np 1 exe/test_flume_planetary
exe/.regression-venv/bin/python src/tests/flume/polar/check_step12.py --exe exe/adam_flume_cpu --np 4
exe/.regression-venv/bin/python src/tests/flume/polar/check_step13.py --exe exe/adam_flume_cpu --np 16
exe/.regression-venv/bin/python src/tests/flume/polar/check_g1.py --exe exe/adam_flume_cpu --np 16 --json-out step_g1_cpu.json
exe/.regression-venv/bin/python src/tests/flume/polar/check_g1.py --exe exe/adam_flume_fnl --np 1 --compare-json step_g1_cpu.json --json-out step_g1_fnl.json
```

## Results

### Metric, hyperviscosity and initial balance (`1.1`–`1.3`)

![Oblate conformal polar stereographic map factor](/flume/conformal-map-factor.png)

![Barotropic RSW biharmonic hyperviscosity decay](/flume/baro-hypervisc-decay.png)

![Saturn polar-jet 1.5-layer cyclogeostrophic balance](/flume/polar-jet-ic-balance.png)

| Check | Target | CPU (`iac_gnu`) | FNL (`iac_nvf`, A30) |
|---|---|---|---|
| Snyder $m_{\mathrm{map}}(r)$, $r^{-1}\mathrm{d}m_{\mathrm{map}}/\mathrm{d}r$, $\sin|\varphi_{\mathrm{pg}}|$ ($|\varphi_{\mathrm{pg}}| \ge 45^\circ$) | $\le 10^{-12}$ | $1.57\cdot 10^{-13}$, $1.57\cdot 10^{-13}$, $2.02\cdot 10^{-15}$ | identical polynomial |
| 20-rotation Cayley inertial KE drift & phase error (3 702 steps) | $\le 10^{-13}$, $\le 10^{-4}$ | $1.33\cdot 10^{-14}$, $2.40\cdot 10^{-5}$ | $1.33\cdot 10^{-14}$, $2.40\cdot 10^{-5}$ |
| 500-step conformal 2:1 AMR lake-at-rest $\max|\mathbf{u}|/c_{\mathrm{gw}}$ | $\le 10^{-12}$ | $3.00\cdot 10^{-14}$ | $7.84\cdot 10^{-13}$ |
| $\nabla^4$ decay rate error ($k = 4, 8, 16$; 2-D $(4, 4)$) | $\le 1\%$ | $0.641\%$; $0.603\%$ | $0.641\%$; $0.603\%$ |
| 1 000-step conformal 2:1 AMR passive-tracer mass drift | $\le 10^{-13}$ | $1.48\cdot 10^{-16}$ | $2.97\cdot 10^{-16}$ |
| Initial $H(r)$, $U(r)$ vs `saturn_hexagon` ($N = 256$) | $\le 10^{-6}$ | $6.13\cdot 10^{-8}$, $3.84\cdot 10^{-9}$ | $6.13\cdot 10^{-8}$, $3.84\cdot 10^{-9}$ |
| 1.5-layer $\Omega_{\mathrm{hex}}$ vs $\Omega_{\mathrm{int}}$ initial $(H, Q)$ difference | $\le 10^{-12}$ | $2.93\cdot 10^{-16}$, $4.21\cdot 10^{-15}$ | $0$, $4.54\cdot 10^{-15}$ |
| 10-Saturn-rotation unperturbed `north_hexagon_78N` $\mathrm{RMS}(u_r)/U_0$ ($384^2$, $\nu_4 = 0$) | $\le 5\cdot 10^{-4}$ | $1.50\cdot 10^{-4}$ | $1.50\cdot 10^{-4}$ |

### Milestone G1: 20-Saturn-rotation $m = 6$ covariance and symmetry

![Milestone G1 polar-frame verification: 20-Saturn-rotation m = 6 hexagon PV planform, exponential growth, and frame-translated vertex drift](/flume/polar-frame.png)

*Left: active-layer potential vorticity $Q = (f_{\mathrm{cor}} + \zeta)/H$ after 20 Saturn rotations ($767\,260.2\ \mathrm{s}$)
in $\Omega_{\mathrm{hex}}$, with the jet-core PV contour in $\Omega_{\mathrm{hex}}$ (solid white) overlaid by the
$\Omega_{\mathrm{int}}$ contour rotated forward by $(\Omega_{\mathrm{int}} - \Omega_{\mathrm{hex}})t_{\mathrm{end}}$ (dashed).
Centre: exponential growth and nonlinear saturation of the $m = 6$ radial-wind amplitude $|u_{r,6}(t)|$ across
$\Omega_{\mathrm{hex}}$ and $\Omega_{\mathrm{int}}$ on CPU and FNL. Right: raw vertex azimuth $\theta_6(t)$ in each frame
and $\Omega_{\mathrm{int}}$ translated back to System III (CPU open circles, FNL open triangles).*

| Quantity (20 Saturn rotations, `north_hexagon_78N`, $m = 6$, $320^2$) | Target | CPU (`iac_gnu`, 16 ranks) | FNL (`iac_nvf`, 1 A30) |
|---|---|---|---|
| $m = 6$ growth rate $\gamma_6$ in $\Omega_{\mathrm{hex}}$ ($\mathrm{day}^{-1}$, 27 227 steps) | $> 0.25$ | $0.65799$ | $0.65799$ ($|\Delta_{\mathrm{CPU-FNL}}|/\gamma_6 = 3.8\cdot 10^{-15}$) |
| $m = 6$ growth rate $\gamma_6$ in $\Omega_{\mathrm{int}}$ ($\mathrm{day}^{-1}$, 26 826 steps) | $|\Delta\gamma_6|/\gamma_6 \le 0.5\%$ | $0.65840$ | $0.65840$ ($|\Delta_{\mathrm{CPU-FNL}}|/\gamma_6 = 4.1\cdot 10^{-15}$) |
| Frame growth-rate discrepancy $|\gamma_6^{\mathrm{hex}} - \gamma_6^{\mathrm{int}}| / \bar{\gamma}_6$ | $\le 0.5\%$ | $0.0621\%$ | $0.0621\%$ |
| System-III vertex drift $c_p^{\mathrm{Sys\,III}}$ ($\Omega_{\mathrm{hex}}$ vs translated $\Omega_{\mathrm{int}}$) | $|\Delta c_p| \le 0.05\ \mathrm{m\,s^{-1}}$ | $+29.9819$ vs $+29.9754\ \mathrm{m\,s^{-1}}$ ($|\Delta c_p| = 6.44\cdot 10^{-3}\ \mathrm{m\,s^{-1}}$, $|\Delta\theta_{\mathrm{end}}| = 0.0310^\circ$) | $+29.9819$ vs $+29.9754\ \mathrm{m\,s^{-1}}$ ($|\Delta c_p| = 6.44\cdot 10^{-3}\ \mathrm{m\,s^{-1}}$, $|\Delta_{\mathrm{CPU-FNL}}| = 7.3\cdot 10^{-13}\ \mathrm{m\,s^{-1}}$) |
| $C_2$ ($180^\circ$) rotational symmetry $\max(|H(-\mathbf{x}) - H(\mathbf{x})|/H_0, |\mathbf{u}(-\mathbf{x}) + \mathbf{u}(\mathbf{x})|/U_0, |Q(-\mathbf{x}) - Q(\mathbf{x})|/Q_0)$ | $\le 10^{-12}$ | $0$, $0$, $0$ | $0$, $0$, $0$ |
| Unperturbed $C_4$ ($90^\circ$) symmetry & radial balance $\mathrm{RMS}(u_r)/U_0$ ($\Omega_{\mathrm{hex}}$, $\Omega_{\mathrm{int}}$) | $\le 10^{-12}$, $\le 5\cdot 10^{-4}$ | $0$, $9.50\cdot 10^{-6}$ / $1.02\cdot 10^{-5}$ | $0$, $9.50\cdot 10^{-6}$ / $1.02\cdot 10^{-5}$ |
| Closed-box conformal mass & PV conservation drift | $\le 10^{-12}$ | $0$, $0$ | $1.30\cdot 10^{-16}$, $0$ |
| Inactive-path Couette $24^3$ uniform step-loop overhead vs `cc795a01` | $\le +3.0\%$ | $-0.00\%$ ($51.3055\ \mathrm{s} \to 51.3036\ \mathrm{s}$) | $+0.09\%$ ($5.8424\ \mathrm{s} \to 5.8478\ \mathrm{s}$) |

*Measured: ADAM Phase 1 (#186, base `cc795a01`), `flume-cpu-gnu` (`iac_gnu`: gfortran 16.2.0 + Open MPI 5.0.11, 16 MPI ranks on Intel Xeon Gold 6338 @ 2.00 GHz, `medooza` job `1377515`) and `flume-fnl-nvf` (`iac_nvf`: nvfortran 26.9, CUDA 12.9, `-gpu=cc80,cuda12.9,lto,nofma`, 1 MPI rank on NVIDIA A30 24 GB, `medooza` job `1377522`), 2026-12-22.*

## Findings

- **Polar cyclone $C^2$ core regularisation eliminates WENO shock-sensor activation at the pole.** Saturn's North Polar
  Vortex profile $u_{\mathrm{NPV}}(\ell) \propto \ell^\alpha e^{-(\ell/\ell_{\mathrm{dec}})^\beta}$ has $\alpha = 0.45 < 1$
  (infinite vorticity gradient at $\ell = 0$). Matching an odd-quintic $a_1\xi + a_3\xi^3 + a_5\xi^5$ ($C^2$ continuous in
  $u$, $u'$, $u''$) inside $r_c = 600\ \mathrm{km}$ leaves $[600\ \mathrm{km}, 23\,000\ \mathrm{km}]$ bitwise identical to
  the analytical profile while dropping the 10-rotation inviscid radial velocity residual on $384^2$ to
  $1.50\cdot 10^{-4}\,U_0$.
- **Exact rotational symmetry requires trigonometric-free azimuthal evaluation.** Evaluating $\cos(6\,\mathrm{atan2}(y, x))$
  introduces up to 6 ULP of inversion asymmetry between $(x, y)$ and $(-x, -y)$ because $\mathrm{atan2}(-y, -x)$ rounds
  $\theta \pm \pi$ before multiplication by 6. Computing $(\cos m\theta, \sin m\theta)$ by complex-power recurrence from
  $(x/r, y/r)$ — together with $r^2$-polynomial Chebyshev evaluation in the circular sponge and `-gpu=nofma` on NVIDIA
  devices — preserves exact `0.00e+00` ULP $C_2$ ($m = 6$) and $C_4$ ($m = 0$) symmetry over 20+ Saturn rotations.
- **Circular outer collar restores Galilean rotational covariance on Cartesian grids.** Because a square boundary box is
  not invariant under time-dependent frame rotations, integrating in $\Omega_{\mathrm{int}}$ without an axisymmetric outer
  collar generates $60\ \mathrm{m\,s^{-1}}$ wall-collision gravity waves that bias $c_p^{\mathrm{Sys\,III}}$ by
  $-1.54\ \mathrm{m\,s^{-1}}$. Clamping $\partial_t\mathbf{q} = \mathbf{0}$ beyond $R_{\mathrm{outer}} = 22.8\ \mathrm{Mm}$
  behind the smooth $[19.5, 22.8]\ \mathrm{Mm}$ circular sponge completely decouples the polar jet from the square box.
