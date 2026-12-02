# The hybrid central/WENO scheme

| ID | Milestone | Type | Legs | Backends | Figure |
|---|---|---|---|---|---|
| HY | [#119](https://github.com/szaghi/adam/issues/119) · T2.1–T2.7 | P+C | hy1–hy13 | CPU, FNL | yes |

## Case and scope

`scheme_space = hybrid-kep-weno` ([turbulence](../../turbulence#hybrid-central-weno)) uses a 6th-order
kinetic-energy- and pressure-equilibrium-preserving central flux at the faces away from shocks and keeps WENO where a
Ducros-type sensor flags a cell (T2.1–T2.3). WENO is kept on the skin of 2:1 seams and physical faces by default
(`hybrid_skin`, T2.4). The legs check the central flux, pressure equilibrium (T2.5), the model masked to central cells
(T2.6), conservation on every grid path and robustness at shocks (T2.7). The campaign reruns the
[ILES baseline](./iles-baseline) cases and compares every scheme with the 512³ DNS.

## Legs

`src/tests/flume/verification/turbulence/check.sh`, CPU and FNL.

| Leg | Phase | What it verifies | Measured |
|---|---|---|---|
| hy1 | T2.7 | inviscid Taylor-Green: dissipated $K$, hybrid against WENO | 47 times less on FNL |
| hy2 | T2.3 | one rank against 2 with the hybrid scheme on the random field, where the sensor fires | not recorded |
| hy3 | T2.2 | the central flux (`test_kep`): order, kinetic energy identity, pressure equilibrium | order 5.96–5.99; $4\cdot10^{-16}$; $dp/dt$ $9\cdot10^{-15}$ across 100:1 |
| hy4 | T2.1 | contact of density ratio 8 and 100 | $u$, $p$ within $9\cdot10^{-14}$ |
| hy5 | T2.4 | 2:1 box, conservation; passes with any skin | mass $10^{-16}$ |
| hy6 | T2.4 | Sod against WENO | L1 $8.3\cdot10^{-5}$ |
| hy7 | T2.4 | runtime regridding; a forest with open ends | $10^{-16}$; $5.7\cdot10^{-10}$, the single realm's drift |
| hy8 | T2.5 | density wave, amplitude 0.2; WENO holds it too, so this does not separate them | $p$, $u$ $10^{-14}$ |
| hy9 | T2.6 | model only off flagged cells; one rank against 2; conservation (does not prove the mask on ghost cells) | $\varepsilon_\mathrm{sgs}$ exactly 0 with all flagged; $7\cdot10^{-14}$; $2.3\cdot10^{-16}$ with a model on a 2:1 box; whether a flagged cell faces a free one at an interface is not checked |
| hy10 | T2.4 | the skin relaxed on 2:1 seams (the hy5 case, `central-seams`): what conservation does, the last history rows | a measure with no bound: printed, never fails the script |
| hy11 | T2.4 | relaxing the skin changes the density: seams, open ends (does not catch a shifted band) | $1.6\cdot10^{-4}$, $6.4\cdot10^{-5}$ |
| hy12 | T2.4 | restart on a refined grid, every cell | 0 |
| hy13 | T2.7 | against WENO, L1: a vortex through a shock (2-D), Shu-Osher and a shock through 2:1 seams (1-D, no vorticity, so the Ducros ratio flags any varying flow): robustness, no accuracy claim | $1.0\cdot10^{-4}$, $1.7\cdot10^{-5}$, $3.4\cdot10^{-5}$ |

## Taylor-Green vortex and isotropic turbulence

| Setup | |
|---|---|
| cases | the [ILES baseline](./iles-baseline) inputs with `scheme_space = hybrid-kep-weno` |
| sensor | thresholds 0.2 and 0.1 and the floor at their defaults (the threshold measured in [the sensors on ADAM's flows](#the-sensors-on-adam-s-flows)) |
| model | none, or Vreman acting off flagged cells only (T2.6) |
| run | `turbulence/tgv_campaign.sh`, 4 ranks on A30 |

![The hybrid scheme on the Taylor-Green vortex](/flume/tgv-hybrid.png)

*Top: M 0.1, the hybrid against WENO-5; middle: with Vreman; bottom: $M_0 = 1.25$. Left $-dK/dt$, right the enstrophy; dashed: the 512³ spectral DNS, on the M 0.1 rows.*

| Case, M 0.1 | Peak $-dK/dt$, raw | Over $\Delta t = 0.5$ | at $t$ | Flicker, $7<t<10$ | Peak $Z$ | Numerical share to the peak |
|---|---|---|---|---|---|---|
| WENO-5, $64^3$ | 0.01377 | 0.01357 | 5.09 | 0.3 % | 1.71 | 77 % |
| hybrid, $64^3$ | 0.01591 | 0.01334 | 8.09 | 7.2 % | 3.82 | 50 % |
| hybrid + Vreman, $64^3$ | 0.01347 | 0.01173 | 8.21 | 3.5 % | 2.92 | |
| WENO-5, $128^3$ | 0.01242 | 0.01216 | 8.29 | 0.5 % | 3.40 | 58 % |
| hybrid, $128^3$ | 0.01389 | 0.01317 | 8.48 | 2.0 % | 6.86 | 18 % |
| hybrid + Vreman, $128^3$ | 0.01258 | 0.01226 | 8.58 | 0.8 % | 5.53 | |
| WENO-5, $256^3$ | 0.01272 | 0.01261 | 8.72 | 0.7 % | 6.18 | 27 % |

The flicker is the rms of $-dK/dt$ about its running mean, over the smoothed peak. The share with Vreman is left out: it
does not separate the model from the scheme. Against the same runs with the model everywhere, $Z$ moves under 1 % at
M 0.1, where the sensor rarely fires.

| Case, $M_0 = 1.25$ | Peak $-dK/dt$ | Peak $Z$ | Numerical share |
|---|---|---|---|
| WENO-5, $64^3$ / $128^3$ / $256^3$ | 0.01383 / 0.01081 / 0.01101 | 1.81 / 3.34 / 5.95 | 80 % / 46 % / 20 % |
| hybrid, $64^3$ / $128^3$ / $256^3$ | 0.01266 / 0.01057 / 0.01112 | 2.20 / 4.83 / 7.21 | 73 % / 36 % / 10 % |

| Isotropic turbulence | Peak $Z$, $64^3$ / $128^3$ | $K(t/\tau=4)$, $64^3$ / $128^3$ |
|---|---|---|
| WENO-5 | 34.5 / 51.0 (60.5 at $256^3$) | 0.303 / 0.384 (0.413 at $256^3$) |
| hybrid | 41.0 / 57.4 | 0.367 / 0.408 |
| hybrid + Vreman | 37.8 / 54.1 | |

**What it shows.**
- **At M 0.1 the hybrid at $128^3$ reaches a higher enstrophy peak than WENO-5 at $256^3$**, and at $64^3$ more than
  WENO-5 at $128^3$, with the dissipation peak where the finer runs have it. $Z$ is still below the DNS's 10.3.
- **At $M_0 = 1.25$ the gain is smaller**: the sensor keeps WENO around the shocklets.
- **The raw peak of $-dK/dt$ is not a measure on the hybrid.** It flickers, 7 % at $64^3$, 2 % at $128^3$. The source is
  not established; the sensor switching on and off is the first candidate. Smoothed, the hybrid is 4–6 % above WENO-5 at
  $256^3$.
- **Vreman on the hybrid** removes half of the flicker and lowers $Z$ by 20 %. At $64^3$ it lands below the finer runs
  (0.0117). Against the DNS it makes the hybrid worse at both resolutions (below).

## On a 2:1 box, and what the skin costs

| Setup | |
|---|---|
| grid | M 0.1, base $64^3$, a box of half the side refined once |
| skin | `hybrid_skin = weno` (default) or `central-seams` |

![The hybrid scheme on a 2:1 box](/flume/tgv-hybrid-box.png)

*M 0.1, a box of half the side refined once on $64^3$. Left $-dK/dt$, right the enstrophy.*

| Case | Smoothed peak $-dK/dt$ | Peak $Z$ |
|---|---|---|
| WENO-5, box | 0.01304 | 1.87 |
| hybrid, box, WENO skin (default) | 0.01239 | 3.69 |
| hybrid, box, central skin | 0.01319 | 4.13 |
| hybrid, uniform $64^3$ | 0.01333 | 3.82 |

**What it shows.**
- **With the WENO skin the box ends below the uniform run in $Z$**: the skin takes more than the extra cells give.
- **The central skin is stable to $t = 20$ and above the uniform run.** Against the DNS it is the closer one (table
  below), on this smooth flow; the case with a shock has no reference.
- **A shock through the seams runs with the central skin.** A vortex after Jiang & Shu (the code's profile, same strength
  and radius, unit square) through a Mach 1.1 shock crossing the box seams differs from the WENO skin by at most
  $2.8\cdot10^{-4}$ in density at $t = 0.35$.

## Against the DNS

M 0.1 against the 512³ DNS, from `turbulence/tgv_dns.py`. Peak $-dK/dt$ over a window of 0.5; L2 errors over
$0.3 < t < 19.7$ relative to the DNS, $-dK/dt$ over the same window. This table collects every T0, T1 and T2 run at M 0.1.

| Case | Peak $-dK/dt$ | at $t$ | Peak $Z$ | at $t$ | L2 $-dK/dt$ | L2 $Z$ | L2 $K$ |
|---|---|---|---|---|---|---|---|
| DNS | 0.01286 | 8.97 | 10.29 | 8.97 | | | |
| WENO-5, $64^3$ | 0.01357 | 5.09 | 1.709 | 6.25 | 0.660 | 0.844 | 0.187 |
| WENO-5, $128^3$ | 0.01216 | 8.29 | 3.400 | 8.11 | 0.278 | 0.643 | 0.083 |
| WENO-5, $256^3$ | 0.01260 | 8.72 | 6.182 | 8.56 | 0.090 | 0.331 | 0.020 |
| HLLC, $128^3$ | 0.01235 | 8.32 | 3.585 | 8.11 | 0.260 | 0.623 | 0.070 |
| WENO-7, $128^3$ | 0.01215 | 8.11 | 3.171 | 8.14 | 0.291 | 0.688 | 0.101 |
| WENO-9, $128^3$ | 0.01274 | 8.27 | 4.454 | 8.03 | 0.177 | 0.539 | 0.037 |
| Vreman, $64^3$ | 0.01373 | 5.11 | 1.591 | 6.23 | 0.671 | 0.854 | 0.200 |
| Vreman, $128^3$ | 0.01193 | 8.28 | 3.177 | 8.15 | 0.295 | 0.662 | 0.092 |
| WALE, $128^3$ | 0.01183 | 8.26 | 3.164 | 8.16 | 0.296 | 0.660 | 0.091 |
| Sigma, $128^3$ | 0.01192 | 8.29 | 3.184 | 8.14 | 0.293 | 0.660 | 0.091 |
| WENO-5, 2:1 box | 0.01304 | 6.41 | 1.865 | 6.39 | 0.617 | 0.829 | 0.178 |
| hybrid, $64^3$ | 0.01333 | 8.09 | 3.822 | 7.86 | 0.237 | 0.615 | 0.057 |
| **hybrid, $128^3$** | 0.01317 | 8.47 | 6.856 | 8.25 | 0.067 | 0.271 | 0.014 |
| hybrid + Vreman, $64^3$ | 0.01173 | 8.21 | 2.917 | 8.09 | 0.283 | 0.678 | 0.086 |
| hybrid + Vreman, $128^3$ | 0.01226 | 8.58 | 5.529 | 8.33 | 0.114 | 0.400 | 0.029 |
| hybrid, 2:1 box, WENO skin | 0.01239 | 8.14 | 3.688 | 7.88 | 0.269 | 0.618 | 0.063 |
| hybrid, 2:1 box, central skin | 0.01319 | 8.11 | 4.134 | 7.91 | 0.236 | 0.580 | 0.059 |

**What it shows.**
- **The hybrid at $128^3$ is closer than WENO-5 at $256^3$** on all three errors, with one eighth of the cells. At
  $64^3$ it is closer than WENO-5 at $128^3$.
- **Its peak of $-dK/dt$ is 2.4 % above the DNS** and comes at $t = 8.47$ rather than 8.97; $Z$ at $128^3$ reaches two
  thirds of the DNS peak, so the gradients are not converged.
- **A model makes it worse.** Vreman takes the $-dK/dt$ error from 0.067 to 0.114 and the $Z$ error from 0.27 to 0.40 at
  $128^3$. All three models also worsen WENO-5. At Re 1600 the subgrid scales are not far from resolved, and the
  constants were not tuned; on these integrals no model is recommended.
- **WENO-9** at $128^3$ (0.177) is much closer than WENO-5 (0.278); **WENO-7** is further (0.291), see
  [the ILES baseline](./iles-baseline#taylor-green-vortex).
- **The skin.** On the 2:1 box the WENO skin (0.269) is further than uniform $64^3$ (0.237); the central skin ties it on
  $-dK/dt$ (0.236) and beats it on $Z$ (0.580 against 0.615). Smooth flow only.

## The sensors on ADAM's flows

[#165](https://github.com/szaghi/adam/issues/165) (the ADAM half of SETH#4 step 5.2) measures SETH's four stencil sensors
against the Ducros sensor the hybrid switches on, on three flows. `[numerics] hybrid_sensor_diagnostics = .true.` writes,
with every field output, `s_lcr`, `s_tau`, `s_teno`, `s_ren` (SETH's sensors at the papers' thresholds, the minimum over the
cell's faces along every direction and over $\rho$ and $p$, each normalised by its range over the realm) and `ducros`
(the hybrid's sensor, density-jump override included) and `ducros0` (the ratio alone). It is a diagnostic: the flux never
reads it, and with the key off every regression case is bit for bit the same (67 of 67, CPU). `sensor_compare.py` turns the
outputs into flagged fractions (a stencil sensor flags $s < 1$; Ducros $\psi \ge$ the threshold) and overlaps.

| Flow | Run | Cells | Li, Chen & Ren | Wan & Xia | TENO (Fu) | Ren | Ducros 0.05 / 0.1 / **0.2** / 0.5 |
|---|---|---|---|---|---|---|---|
| Taylor-Green, $t = 0$ | M 0.1, Re 1600, hybrid, $64^3$ | all | 0 % | 0 % | 0 % | 71.5 % | 0 / 0 / **0** / 0 % |
| Taylor-Green, $t = 9.4$ | $64^3$ | all | 83.4 % | 100 % | 100 % | 97.9 % | 12.5 / 6.0 / **2.1** / 0.2 % |
| Taylor-Green, $t = 20$ | $64^3$ | all | 86.0 % | 100 % | 100 % | 98.5 % | 7.0 / 2.9 / **1.1** / 0.1 % |
| Taylor-Green, $t = 0$ | $128^3$ | all | 0 % | 0 % | 0 % | 31.9 % | 0 / 0 / **0** / 0 % |
| Taylor-Green, $t = 9.4$ | $128^3$ | all | 80.2 % | 100 % | 100 % | 97.3 % | 8.3 / 3.3 / **1.05** / 0.1 % |
| Taylor-Green, $t = 20$ | $128^3$ | all | 85.2 % | 100 % | 100 % | 98.7 % | 2.0 / 0.7 / **0.25** / 0.02 % |
| Channel, M 1.5, $Re_\tau \approx 218$ | the T3.5 resolved run, 10 checkpoints | $y^+ < 30$ | 13.0 % | 99.1 % | 65.6 % | 78.7 % | 0.16 / – / **0.15** / – % |
| | | $30 < y^+ < 100$ | 10.8 % | 98.4 % | 51.6 % | 74.9 % | 0.50 / – / **0.08** / – % |
| | | core | 4.1 % | 97.5 % | 26.8 % | 66.1 % | 0.87 / – / **0.13** / – % |
| Shock/boundary layer, M 2.28 | the S4 run at $t = 1200$, 3 checkpoints | shock cells | 55.6 % | 100 % | 100 % | 57 % | 99.7 / 99.5 / **99.2** / 98.1 % |
| | | boundary layer upstream | 60 % | 100 % | 99.8 % | 98.3 % | 12.7 / 9.7 / **8.4** / 7.6 % |
| | | elsewhere | 9.4 % | 26.7 % | 13.7 % | 19.4 % | 77.2 / 74.4 / **70.9** / 63.5 % |

*Shock cells: compression with $h\lvert\nabla p\rvert/p \ge 0.1$; the boundary layer upstream: $20 < x < 35$, $y < 1.2$,
away from the shock. Cells within 3 of a non-periodic face are counted apart. Measured: ADAM `f5b997fa` + the night tree,
FNL on 4 A30 (medooza), 2026-12-02 (`turbulence/tgv_campaign.sh` with `tgv_cases_sensors.txt`, jobs 1371246; the channel and
the interaction restarted from the T3.5 and S4 dumps with the key, jobs 1371249, 1371254).*

![Flagged fraction of each sensor against time on the Taylor-Green vortex](/flume/tgv-sensors.png)

*The flagged fraction of the cells against time, Taylor-Green at M 0.1; solid $64^3$, dashed $128^3$.*

**SETH's findings, checked on ADAM's flows:**

| SETH's finding (1-D and analytic data) | Here |
|---|---|
| Li, Chen & Ren's flags nothing on the Taylor-Green field | confirmed at $t = 0$ (0 %, both resolutions); from $t \approx 4$ it flags 80–86 % |
| Ren's flags every extremum | confirmed: 71.5 % at $t = 0$ on $64^3$, 31.9 % on $128^3$ |
| Ducros never flags the Taylor-Green vortex | confirmed at $t = 0$; 1–2 % at the dissipation peak |
| Li, Chen & Ren's is the most selective stencil sensor | confirmed on every flow (channel core 4.1 % against 27–98 %) |
| Ducros misses a shock inside a strong vortex | not separable here: Ducros flags 99.2 % of the shock cells, Li, Chen & Ren's 55.6 % |

**What it shows.**
- **The stencil sensors are smoothness tests, not shock tests.** On the developed Taylor-Green flow they flag 80–100 % of the
  cells, at $64^3$ and at $128^3$ alike; computed again on $\rho$, $p$ and $u$ separately (Li, Chen & Ren's, $t = 20$, $64^3$),
  each field alone is flagged in 78 %, 77 % and 54 % of the cells: the fields are not smooth at the grid scale, as an
  under-resolved turbulent field is not. A hybrid switched by them would run WENO almost everywhere on these flows.
- **Ducros is the selective one on turbulence and the inclusive one at shocks:** 0.1–2 % of the turbulent cells, 99.2 % of the
  shock cells at the default threshold. It is not selective in the interaction's irrotational free stream (71 % of the cells
  away from the shock): there $\omega \approx 0$, and the ratio $\theta^2/(\theta^2 + \omega^2)$ reads any dilatation as a
  shock. That costs WENO where the flow is smooth, not accuracy.
- **Calibration** (#119 T2.1, the criterion of #165 3.1: the largest threshold at which every shock cell is flagged): no
  threshold of 0.05–0.5 flags all of them; 0.05 flags 99.7 %, 0.2 flags 99.2 %, 0.5 flags 98.1 %. Lowering the threshold
  from 0.2 to 0.05 gains half a percent of the shock cells and flags 6 to 8 times more of the Taylor-Green flow (12.5 %
  against 2.1 % at $64^3$, $t = 9.4$). **The default 0.2 stays**, and so do the floor and the density override (not varied).
  A stencil sensor is not recommended in place of Ducros on these flows; a combination is not motivated by these numbers.

## The flow

![Vorticity of the Taylor-Green vortex and of the isotropic turbulence](/flume/tgv-fields.png)

*`hybrid-kep-weno` at $128^3$ (`tgv_cases_vis.txt`). Taylor-Green, Re 1600, Mach 0.1: $\omega_x$ on the
periodic face $x\approx0$ at $t=4.2$ and $9.4$ (the peak of the dissipation is at $t\approx9$; the Workshop's figures show the vorticity norm on
this face) and $\omega_z$ on the symmetry plane $z=\pi$ at $t=9.4$. Isotropic turbulence, $M_t$ 0.6, $Re_\lambda$ 100, $k_0=4$: $\omega_z$ on
$z=\pi$ at $t=2$. Planes from `turbulence/field_slices.py --time`; `make_doc_figures.py --only tgv-fields`.*

- **At $t=4.2$ the vorticity is still in sheets; by $t=9.4$ they have rolled up and broken into the small structures of the transition.**
- **The flow's mirror symmetries survive the breakdown.** On the face $x\approx0$, $\omega_x$ is antisymmetric about $y=\pi$ and about $z=\pi$ to
  $8\cdot10^{-13}$ of its maximum at $t=9.4$ (0 at $t=4.2$), as the initial condition is.
- **On $z=\pi$ the flow is still large-scale at $t=9.4$**: four counter-rotating cells with thin layers at their edges.
- **The isotropic field shows no visible imprint of the blocks** ($2^2$ per direction). One plane, one time: a description, not a measurement.

## Cost

200 steps on $128^3$, two A30, three samples:

| Case | Wall time |
|---|---|
| WENO | 24.1–24.6 s |
| hybrid, every cell flagged | 24.2–24.7 s |
| hybrid, every cell central | 26.7–26.9 s |

The sensor costs under 1 %, the central flux about 10 % on top of WENO, startup included. The scheme runs both flux
kernels; a single kernel with a mask was not tried, so what skipping WENO would save is not measured.

## Not done

- Calibration of the floor and of the density-jump override (the threshold: [the sensors on ADAM's flows](#the-sensors-on-adam-s-flows)).
- The source of the flicker of $-dK/dt$.
- A model masked by face rather than by cell; the mask on ghost cells at an interface.
- `central-bcs` on a forest seam (the sensor ghost is computed locally there).
- A shock case with a reference for the relaxed skin.
- A single flux kernel with a mask.
