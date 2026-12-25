# Numerical methods

FLUME discretises the [conservation laws](./models) with high-order **finite differences on point values**: the state
$\mathbf{q}_i$ is the value at the centre of cell $i$ of a uniform Cartesian block, and the semi-discrete update is the
conservative flux difference

$$\frac{d\mathbf{q}_i}{dt} = -\sum_{d} \frac{\hat{\mathbf{F}}_{d,i+1/2} - \hat{\mathbf{F}}_{d,i-1/2}}{\Delta x_d} + \mathbf{S}(\mathbf{q}_i),$$

integrated in time by an explicit Runge–Kutta scheme, [SELAH](https://github.com/szaghi/SELAH)'s: every update rule,
coefficient and stage time is SELAH's, ADAM supplies the residuals ([#134](https://github.com/szaghi/adam/issues/134);
the schemes and their theory: [SELAH documentation](https://szaghi.github.io/SELAH/)). The numerical flux $\hat{\mathbf{F}}_{i+1/2}$ is built so that the
difference is a high-order approximation of $\partial\mathbf{F}/\partial x$ (Shu & Osher 1989). Four space operators are
available, selected by `[numerics] scheme_space`:

| `scheme_space` | Face flux | Models |
|---|---|---|
| `weno` | WENO / TENO reconstruction of the Lax–Friedrichs-split fluxes, per characteristic field | Euler (`weno-u-*`, `teno-5`, `teno-6`), MHD (`weno-u-*`) |
| `weno-riemann` | WENO / TENO interpolation of the face states, a Riemann solver and a high-order correction (Chen, Tóth & Gombosi 2016) | Euler (LLF, HLL, HLLC, HLLC-Thornber, HLLC-APC); MHD (LLF, HLL, HLLD) |
| `hybrid-kep-weno` | `weno`, with a 6th-order kinetic-energy- and pressure-equilibrium-preserving central flux at the faces away from shocks ([turbulence](./turbulence#hybrid-central-weno)) | Euler |
| `rsw-ec6` | 6th-order Pirozzoli combination of the two-point energy-conserving shallow-water split flux (Fjordholm, Mishra & Tadmor 2011; Wintermeyer et al. 2017) | Euler (`[eos] barotropic`, `exponents = 2`) |

All operators store the face flux at the same place, so seams, AMR reflux and the flux difference are shared.

## Grid, blocks and ghost cells

The domain is a forest of Cartesian blocks of `ni × nj × nk` cells, organised by an octree (or quadtree) with Morton
ordering. Each block carries `ngc` ghost cells per side, filled before every residual evaluation from the neighbouring
blocks (MPI exchange across ranks), from the physical [boundary conditions](./boundary-conditions), or by the coarse–fine
interpolation at an AMR seam. A direction flagged `null_x/y/z = .true.` is inactive: its fluxes are not computed and the
solution is constant along it (1-D and 2-D problems are 3-D runs with null directions). The ghost width must cover the
stencil: `ngc ≥ S` for WENO of order $2S-1$ (`ngc = 3` for WENO5; `ngc ≥ max(S, 3) + 1` when `hybrid-kep-weno` runs with
the fourth-order constant-gravity energy correction), and `ngc ≥ 2` for `weno-riemann`.

## WENO reconstruction

A WENO scheme of order $2S-1$ (`[weno] scheme = weno-u-{3,5,7,9}`, $S = 2 \ldots 5$) combines $S$ candidate
polynomials $p_k$, each on $S$ points, with nonlinear weights

$$\hat v_{i+1/2} = \sum_{k=0}^{S-1} \omega_k\, p_k, \qquad
\omega_k = \frac{\alpha_k}{\sum_j \alpha_j}, \qquad \alpha_k = \frac{d_k}{(\varepsilon + \beta_k)^{m}},$$

with the optimal (linear) weights $d_k$, the Jiang–Shu smoothness indicators $\beta_k$, $\varepsilon = 10^{-6}$ and the
exponent $m = S$ ($S - 1$ for $S > 4$), the same on the host and on the device. The kernels are
[SETH](https://github.com/szaghi/SETH)'s (`seth_weno<2S-1>_js`, one per width, compile-time coefficients;
[#139](https://github.com/szaghi/adam/issues/139)): on the CPU since S3a and on the GPU since S3b, each the same results
as ADAM's former kernels bit for bit (no table crosses the device kernel boundary any more). On smooth data $\omega_k \to d_k$ and the
combination reaches order $2S-1$; the stencils crossing a discontinuity get $\omega_k \to 0$. The centred schemes
`weno-c-*` are refused by FLUME.

The absolute $\varepsilon$ ties the weights to the units of the data: $\beta_k$ scales as the square of the field, so
on a field of magnitude $10^{-4}$ the ratio $\beta_k/\varepsilon$ is $10^{8}$ times smaller than on the same field at
magnitude 1, the weights collapse to the linear ones and the scheme stops limiting (measured on Sod at an interstellar
density, $10^{-21}$ kg/m³: the total variation of the density grows by 33%, and by 178% with `weno-riemann`, whose
sensor reads the same weights; [NV-6](./verification/infrastructure/scaling-covariance)). Two cures: the
[reference layer](./models#units-and-scaling), which hands the solver numbers of order 1, or `[weno] weights = si`,
scale-invariant weights after Don, Li, Wang and Wang (2022):

$$\alpha_k = \frac{d_k}{(\varepsilon + \beta_k/\mu^2)^{m}},$$

$\mu$ a magnitude of the reconstructed field with its units, so that $\beta_k/\mu^2$ does not depend on them. The mean
of $|v|$ over the stencil (the descaler of Don et al.) fails on the characteristic fields: a field such as the shear wave
$\rho(v - v_\text{Roe})$, or one carrying only a small wave, is near zero by construction, $\varepsilon\mu^2 \to 0$, and
the weights turn fully nonlinear on smooth data (the isentropic vortex falls from order 5.79 to 4.10,
[#49](https://github.com/szaghi/adam/issues/49)). FLUME takes instead the magnitude of the state that the field projects,

$$\mu_k = \Big\langle \sum_v |l_{kv}|\,\tfrac12\big(|f_v| + \alpha_\text{max}\,\hat q_v\big) \Big\rangle_\text{stencil}$$

for the split fluxes ($\langle \sum_v |l_{kv}|\,\hat q_v \rangle$ for the interpolated fields of `weno-riemann`), $l_k$
the left eigenvector (the identity for conservative variables), $\alpha_\text{max}$ the largest speed of the stencil
(MHD: $\max(|u_n| + c_f)$, never $c_h$) and $\hat q_v \ge |q_v|$ a reference magnitude of each component: $|\rho|$,
$|E|$, $\|\rho\mathbf{u}\|_1 + \sqrt{\rho p}$ for every momentum component, $\|\mathbf{B}\|_1 + \sqrt{p}$ for every field
component, $|\psi| + c_h \hat q_B$ (GLM) or $|\psi| + \hat q_B$ (EGLM). With $|q_v|$ instead, a field built on vanishing
or exponentially small components (the far field of the magnetised vortex, $\sim 10^{-21}$) gets a descaler of its own
size, the weights treat round-off as data, and the vortex goes unstable at 256² (MV-7).

$\mu_k$ never vanishes on a physical state and at unit scale acts like the absolute $\varepsilon$ (isentropic vortex:
$L_1 = 7.22\cdot10^{-8}$ at 256², order 4.97, against $8.38\cdot10^{-8}$ with `js`). Every term scales exactly like the
field, so multiplying the data by $2^n$ multiplies the reconstruction by $2^n$ bit for bit (unit tests
`test_flume_weno_weights`, on SETH's kernels; the whole solver: the
[scaling oracle](./verification/infrastructure/scaling-covariance)). $\mu$ is floored at the smallest normal number.
Primitive variables have no projection, so `si` with `weno-riemann` on `primitive` variables is refused. A uniform field
in a non-uniform state (the $B_n$ of a 1-D MHD problem) is reconstructed with face values that differ in the last bits,
because the `si` descaler varies from face to face (RJ2a: GLM equals the run without cleaning to $10^{-13}$, not bitwise).

The default `js` is the first formula, bitwise unchanged: the kernel receives $1/\mu$, which is exactly 1 for `js`, so
the choice costs no branch in the kernels.

**Round-off sensitivity of `js` on low-β MHD, and its cause.** On the flux-splitting scheme at low β (the
Balsara–Spicer blast, $\beta = 2.5\cdot10^{-4}$, characteristic variables) a round-off difference in the data is
amplified at the blast front, by about $10^{6}$ at the worst face of an early stage. Measured on two states equal in exact arithmetic, the
identical $z$ layers of an octree run with a null $z$ axis ([quadtree AMR](./verification/mhd/quadtree-amr), MV-15),
they differ by $1.9\cdot10^{-3}$ ($\psi$) at $t = 0.006$. The amplifier is the evaluation of the smoothness
indicators ([#138](https://github.com/szaghi/adam/issues/138), night 2026-11-29):
- SETH computes them as a quadratic form of the raw values, $\beta_k = \sum_{l,m} d^k_{lm} v_l v_m$. On data of size
  $|v|$ the result carries an absolute round-off of about $|v|^2\cdot10^{-16}\sum|d|$, whatever its true value.
- At the worst face (a characteristic field of size 564), $\beta_0$ (true $1.0\cdot10^{-10}$) comes out
  $2.9\cdot10^{-10}$, $5.8\cdot10^{-11}$ and $-8.7\cdot10^{-10}$ in four identical layers. $\beta_1$ sits at
  $8.4\cdot10^{-7}$, next to the absolute $\varepsilon = 10^{-6}$ of `js`, where the weights respond, and carries
  $2\cdot10^{-4}$ relative noise.
- The same indicators in the Jiang–Shu difference form, $\tfrac{13}{12}(v_0 - 2v_1 + v_2)^2 + \dots$, equal in exact
  arithmetic (a scratch build of SETH), bring the layers to $4.2\cdot10^{-8}$ with `js`.
- `si` multiplies $\varepsilon$ by the field's magnitude squared ($\mu^2 \approx 3\cdot10^{5}$ there), which puts
  the noise far below it: $4.7$ to $7.8\cdot10^{-8}$.

The remedy was SETH's, not a change of weights: since [SETH#11](https://github.com/szaghi/SETH/issues/11) the WENO-JS
indicators are sums of squares, an exact $LDL^T$ factorisation of the quadratic form (as WENO-Z and TENO already
were), whose round-off is linear in the data. With the default `js` the layers now differ by $2.8$ to
$3.1\cdot10^{-8}$ ($\psi$, CPU) and $5.6\cdot10^{-8}$ (FNL) at $t = 0.006$, the level `si` gave, and MV-15's blast leg
runs on `js` again under its $10^{-6}$ bound (night 2026-11-30). The splitting scheme's low-β instability then grows
whatever seed is left by an e-fold about every 10 steps (the
[MHD blast symmetry study](./verification/runtime-amr/mhd-blast-symmetry)).

**`si` against `js` on the MHD verification** (CPU, gfortran 16.2, medooza, 2026-11-29, each leg's own oracle; FNL not
measured): the scale-invariant weights cost nothing measurable in accuracy, and keep the symmetric setups symmetric
longer. Two legs fail their bounds, which are calibrated on `js` within 2 % and 0.06 %.

| Leg | `js` | `si` |
|---|---|---|
| MV-5 linear waves, order of every family | 4.97 to 5.02 | the same, errors equal to 3 digits |
| MV-6 circularly polarised wave, order / error at 128 | 4.99 / $1.089\cdot10^{-6}$ | 5.01 / $1.075\cdot10^{-6}$ |
| MV-4 RJ2a, $L_1$ summed over the variables, $N = 256$ | $3.842\cdot10^{-2}$ | $3.716\cdot10^{-2}$ |
| MV-8 rotated shock tube, mean errors | $4.02$, $5.33$, $2.549\cdot10^{-2}$ | $4.04$, $5.31$, $2.548\cdot10^{-2}$; `dB_par` $6.1496\cdot10^{-3}$ over its bound $6.146\cdot10^{-3}$ |
| MV-9 field loop, $\langle|B_z|\rangle/A_0$ / $E_B(T)/E_B(0)$ | $1.020\cdot10^{-3}$ / 0.872 | $1.095\cdot10^{-3}$ (over its bound $1.040\cdot10^{-3}$) / 0.884 |
| MV-12 Orszag–Tang, symmetry defect | $2.7\cdot10^{-9}$ | $1.6\cdot10^{-10}$ |
| MV-13 rotor (splitting), symmetry defect | $6.5\cdot10^{-10}$ | $1.1\cdot10^{-10}$ |
| MV-15 blast, octree $z$ spread ($\psi$) | $1.9\cdot10^{-3}$ | $4.7$ to $7.8\cdot10^{-8}$ |

`js` stays the default: the indicators' fix in SETH (SETH#11) gives `js` the same benefit on MV-15, which runs on
`js` again. The table above predates that fix (the `js` column used the raw quadratic form).

**Mirror symmetry.** A face and its mirror image (cells $m \leftrightarrow 1-m$, normal components negated) must get
results equal bit for bit, or a switch on them (the WENO sensor of the flux correction, $\min_k w_k/d_k \ge \tau$) can
decide differently at the two ([#154](https://github.com/szaghi/adam/issues/154)): the MV-13 rotor (`weno-riemann`
HLLD primitive with the sensor) jumped from $10^{-9}$ to $6\cdot10^{-5}$ on one flipped face, a lottery on the
round-off seed ([#138](https://github.com/szaghi/adam/issues/138)). Five pieces make the evaluation mirror-exact:
- SETH's WENO-JS kernels evaluate every face in the mirror order ([SETH#8](https://github.com/szaghi/SETH/issues/8)'s
  fold, the default since SETH 9d04f510c; `[weno] mirror` is deprecated and has no effect);
- the scale-invariant descaler $\mu$ of the model adapters sums the stencil in mirror pairs $(m, 1-m)$;
- the HLLD fluxes (adiabatic and isothermal) group the pressure jump and the product of the two $S - u_n$ so that both
  sides round alike, and at a tie at zero speed ($B_n = 0$ and $S_M = 0$, a fluid at rest; `-0 >= 0` sends the image
  to the same branch) take the mean of the two candidate fluxes, equal in exact arithmetic;
- the back-projection from the characteristic variables sums the waves in mirror pairs, $(u_n - c, u_n + c)$ first, in
  every model ([#166](https://github.com/szaghi/adam/issues/166)): the mirror of a face swaps the two waves of each pair,
  and a left-to-right sum over the waves rounds the image differently. The eigenvectors, the projected fields and the
  descaler were already exact (`test_flume_mirror_projection`);
- the three-term sums of MHD (`mhd_sum3`) add (smallest + largest) + median: independent of the order of the
  components (rotated problems stay bitwise equal) and odd under negation, so that $u\cdot B$ of a face and of its image
  are exact opposites. The increasing order used before #166 was not odd, which showed only with three non-zero terms.

With them the CPU rotor stays symmetric bit for bit: $0$ at step 100 and at the end, at CFL 0.4 and 0.4 $(1 + 10^{-8})$
(night 2026-11-30); LLF and HLL were already exact. The A30's default build contracts products into FMAs, which round
a face and its image differently: 1 ulp from the first step, then $1.9\cdot10^{-7}$ or a flipped face
($2.5\cdot10^{-4}$) depending on the CFL. Built with `-gpu=nofma` the A30 run is exactly symmetric too
($0$ at step 100 and at the end, at both CFLs). Its cost, measured on the speedup study's sphere
(4 A30) and on the Couette profile (one A30), three interleaved repetitions: $-1.0$ to $+0.9\,\%$ of the step, of either
sign ([speedup README](https://github.com/szaghi/adam/tree/develop/src/tests/flume/speedup#the-cost-of-the-nofma-build-166-2026-12-01)); no
MHD production case was timed. Since #166 G1 the NVF varsets build without FMA ([install](/start/install#varsets-one-per-machine-and-toolchain);
the overlay `fma` restores it for timing), and the FNL goldens are that build's. With #166 the CPU rotor is exactly symmetric with the characteristic
reconstruction too ($0$ at step 100 and at the end, at both CFLs, HLLD; $2.8\cdot10^{-10}$ before), and so is a 3-D state symmetric
under the inversion, with every component of $\mathbf u$ and $\mathbf B$ non-zero (`mhd/mirror3d/check.sh`: $0$ at
steps 10 and 100 for HLLD, HLL and LLF, characteristic and primitive, GLM and EGLM; the code before #166 gives
$2.6\cdot10^{-16}$ to $1.6\cdot10^{-15}$). Not covered: the flux splitting ($6.3\cdot10^{-13}$ at the
end of the rotor, night 2026-11-30; not located, $f^- = g - f^+$ is the candidate by inspection). It has no switch to flip.

The WENO kernel takes its coefficient tables as arguments, so one kernel serves two purposes:

- **reconstruction** (`weno`): from point values of a flux, the face value whose difference approximates the derivative;
- **interpolation** (`weno-riemann`): from point values of the state, the state at the face. The interpolation tables
  (for WENO5: candidates exact to degree 2, combination $(3, -20, 90, 60, -5)/128$, linear weights $1/16, 10/16, 5/16$)
  are generated with exact rational arithmetic by `riemann-flux/weno_interpolation_tables.py`.

**Targeted ENO (`teno-5`, `teno-6`).** `[weno] scheme = teno-5` and `teno-6` (`S = 3`, so `ngc = 3` as for `weno-u-5`;
[#186](https://github.com/szaghi/adam/issues/186) 2.3) bind SETH's targeted ENO operators of Fu, Hu & Adams (2016),
`seth_teno5` / `seth_teno6` for flux splitting and `seth_teno5_interp` / `seth_teno6_interp` for point-value face
interpolation, with SETH's compile-time scale-separation parameters ($\varepsilon = 10^{-40}$, $q = 6$, cutoff
$C_T = 10^{-5}$ for `teno-5` and $C_T = 10^{-7}$ for `teno-6`). Rather than continuously distorting the candidate weights
on smooth shear and vortex cores, TENO assigns binary ENO-like stencil indicator flags $b_k \in \{0, 1\}$ from
$\gamma_k = (1 + \tau_K/(\beta_k + \varepsilon))^6$: wherever all candidate stencils are smooth ($b_k = 1$), `teno-5`
recovers the exact fifth-order upwind linear stencil and `teno-6` recovers the exact symmetric sixth-order six-point
stencil across cells $i-2 \ldots i+3$ (giving sixth-order dispersion/dissipation accuracy inside the `ngc = 3` halo of
WENO-5), while dropping any candidate stencil that crosses a discontinuity ($b_k = 0$). Companion passive-scalar WENO-5
advection on barotropic/isothermal models keeps `SETH_WENO_JS_EPS` ($10^{-6}$). Host-only dispatch via `weno%kernel_id`
keeps every inner loop branch-free on both CPU and OpenACC/FNL.

## `scheme_space = weno`: flux splitting

At each face $i+1/2$ of direction $d$, over the stencil of cells $i-S+1 \ldots i+S$:

1. the eigenvectors are evaluated at the face (Euler: the Roe average of cells $i$, $i+1$; MHD: their arithmetic average);
2. the state and the physical flux of every stencil cell are projected on the left eigenvectors,
   $w_k = \mathbf{l}_k\cdot\mathbf{q}$, $g_k = \mathbf{l}_k\cdot\mathbf{F}$ (`reconstruction_variables = characteristic`), or
   kept component by component (`conservative`);
3. each field is split with a local Lax–Friedrichs speed, $g_k^\pm = \tfrac12(g_k \pm \alpha_k w_k)$, where
   $\alpha_k = \max_{\text{stencil}}|\lambda_k|$ per characteristic field (`conservative`: one speed $\max(|u_n| + c)$,
   and with GLM at least $c_h$);
4. $g^+$ is reconstructed from the left-biased stencil and $g^-$ from the right-biased one, and the face flux is
   projected back, $\hat{\mathbf{F}} = \sum_k \mathbf{r}_k (\hat g_k^+ + \hat g_k^-)$.

For MHD the characteristic decomposition is block-diagonal: the 7×7 wave core plus the $(B_n, \psi)$ pair with speeds
$\mp c_h$ (without cleaning the $B_n$ row has speed 0 and its face flux is exactly zero). The core is the Roe–Balsara
set in the normalisation of Stone et al. (2008, appendix B), with $\alpha_f^2 = (a^2 - c_s^2)/(c_f^2 - c_s^2)$ and
$\alpha_s^2 = (c_f^2 - a^2)/(c_f^2 - c_s^2)$. At high β with $\mathbf{B}$ near the face normal one of the two numerators
is a difference of $O(a^2)$ speeds far smaller than them, so FLUME evaluates the smaller one without subtracting,
$2a^2c_t^2/\big((c_f^2 - c_s^2) \pm (v_{A,n}^2 + c_t^2 - a^2)\big)$ with $c_t^2 = B_t^2/\rho$, and the other as its
complement. Subtracted directly, the normalisation carried an absolute error of $\sim\varepsilon^{1/2}$ that the
characteristic WENO turned into a $10^{-6}$ difference of $\mathbf{B}$ between compilers
([#79](https://github.com/szaghi/adam/issues/79)).

## `scheme_space = weno-riemann`: interpolation, Riemann flux and correction

The face flux of the hybrid scheme (Chen, Tóth & Gombosi 2016) is

$$\hat{\mathbf{F}}_{i+1/2} = \mathbf{F}^{RS} + s\,\Big[c_1\,\mathbf{F}^{RS} + c_2\,(\mathbf{f}_i + \mathbf{f}_{i+1}) + c_3\,(\mathbf{f}_{i-1} + \mathbf{f}_{i+2}) - \mathbf{F}^{RS}\Big],$$

with $\mathbf{F}^{RS}$ the Riemann flux of the two interpolated face states, $\mathbf{f}_m$ the physical flux of cell $m$ and
$s \in \{0, 1\}$ a per-face sensor:

1. **Face states.** The fields of the stencil are interpolated to the face from the left and from the right
   (`reconstruction_variables`: `characteristic`, the recommended default for Euler and MHD, with the eigenvectors of
   the face; or `primitive`, $(\rho, u, v, w, p)$, plus $\mathbf{B}$ and $\psi$ for MHD). A face state with non-positive
   density or pressure is replaced by the adjacent cell's state.
2. **Riemann flux** (`riemann_solver`):
   - `llf`: $\mathbf{F}^{RS} = \tfrac12(\mathbf{f}_L + \mathbf{f}_R) - \tfrac12\alpha(\mathbf{q}_R - \mathbf{q}_L)$,
     $\alpha = \max(|u_{n}| + a)$ of the two states;
   - `hll` (Harten, Lax & van Leer 1983) with the Einfeldt speeds
     $S_L = \min(u_{n,L} - a_L, \tilde u_n - \tilde a)$, $S_R = \max(u_{n,R} + a_R, \tilde u_n + \tilde a)$ (Roe averages):
     $\mathbf{F}^{RS} = \big(S_R\mathbf{f}_L - S_L\mathbf{f}_R + S_L S_R(\mathbf{q}_R - \mathbf{q}_L)\big)/(S_R - S_L)$ for $S_L < 0 < S_R$,
     the upwind physical flux otherwise;
   - `hllc` (Toro, Spruce & Speares 1994) with the same outer speeds and the contact speed of Batten et al. (1997),
     $S_M = \dfrac{p_R - p_L + \rho_L u_{n,L}(S_L - u_{n,L}) - \rho_R u_{n,R}(S_R - u_{n,R})}{\rho_L(S_L - u_{n,L}) - \rho_R(S_R - u_{n,R})}$;
     it resolves an isolated contact exactly;
   - `hllc-thornber` (Thornber et al. 2008; RUTH `ruth_euler_hllc_thornber`, [#186](https://github.com/szaghi/adam/issues/186) 2.3):
     scales the reconstructed interface velocity jump by the local Mach/Froude factor
     $z = \min\!\big(1,\,\max(|\mathbf{v}_L|/a_L,\,|\mathbf{v}_R|/a_R)\big)$ into $\mathbf{v}_{L,R}^* =
     \tfrac12(\mathbf{v}_L + \mathbf{v}_R) \mp \tfrac{z}{2}(\mathbf{v}_R - \mathbf{v}_L)$ (at constant $p_{L,R}, \rho_{L,R}$)
     before evaluating standard HLLC, cutting normal-momentum acoustic jump dissipation from
     $O(\rho a\,\Delta u_n)$ to $O(z\,\rho a\,\Delta u_n) = O(\rho |\mathbf{v}|\,\Delta u_n)$ in the low-Mach / low-Froude
     regime while reducing identically to `hllc` for $z = 1$. Because Thornber's modification also averages tangential
     velocity jumps across the contact wave as $z \to 0$, pair it with upwind `weno-u-*` or with `flux_correction = none`
     (finite-volume mode) rather than zero-jump central `teno-6` + `flux_correction = 6th`;
   - `hllc-apc` (Chen et al. 2022 anti-dissipation pressure correction; RUTH `ruth_euler_hllc_apc`,
     [#186](https://github.com/szaghi/adam/issues/186) 2.3): adds $(z - 1)p_{\mathrm{apc}}$ directly to the subsonic
     ($S_L < 0 < S_R$) HLLC normal-momentum flux (and $(z - 1)p_{\mathrm{apc}} S_M$ to the energy flux), cancelling
     $(1 - z)$ of HLLC's acoustic jump term while keeping upwind contact/shear advection intact. Available on all six
     hydrodynamic Euler models (`euler`, `euler-de`, with or without passive scalars, plus `isothermal` and `barotropic`
     Euler). Both `hllc-thornber` and `hllc-apc` require `reconstruction_variables = primitive` (fatal otherwise):
     in a balanced low-Mach flow ($\Delta u \sim \mathrm{Ma}\,a_0$, $\Delta p \sim \mathrm{Ma}^2\,p_0$), nonlinear
     stencil switching on the acoustic characteristic amplitudes $w_\pm \propto \delta p \mp \rho_0 a_0\,\delta u$
     injects $O(h^r \rho_0 a_0\,\Delta u) = O(h^r \mathrm{Ma})$ interface pressure jumps that standard HLLC cancels
     against $-\tfrac12 \rho_0 a_0 (u_R - u_L)$ but a $z$-scaled low-Mach flux leaves unbalanced by $1/\mathrm{Ma}$;
     interpolating primitive variables $(\rho, \mathbf{v}, p)$ independently keeps $p_R - p_L = O(h^r \mathrm{Ma}^2)$
     matched to $z\,\rho_0 a_0 (u_R - u_L)$.

   For the ideal-gas Euler models (`euler`, `euler-de`, with or without passive scalars) the three solvers, and the
   conversions, physical flux, Roe average and eigensystem the projection uses, are
   [RUTH](https://github.com/szaghi/RUTH)'s ([#167](https://github.com/szaghi/adam/issues/167)): each model's library
   imports RUTH's instance of its width (5, 6, 9, 10) under ADAM's name, bitwise ADAM's former kernels
   ([RUTH's verification](https://szaghi.github.io/RUTH/verification/adam)). The isothermal and barotropic Euler
   solvers and every MHD solver (LLF, HLL, HLLD, with and without GLM or EGLM, the positivity backbones) are RUTH's too:
   the adiabatic MHD routines under ADAM's names; the isothermal Euler solvers are RUTH's isothermal entry points
   (`ruth_euler_iso_*`, the closure `p = c0^2 rho` is RUTH's, [#176](https://github.com/szaghi/adam/issues/176)); the
   tabulated barotropic Euler solvers and the barotropic MHD ones go through thin bindings that evaluate the equation of
   state with FLUME's hooks and pass the pressures and sound speeds to RUTH (the table is FLUME's).
3. **Correction** (`flux_correction`), coefficients derived with sympy so that the flux difference approximates the
   derivative of point values:

   | `flux_correction` | $c_1$ | $c_2$ | $c_3$ | Order of the flux difference |
   |---|---|---|---|---|
   | `6th` | $64/45$ | $-13/60$ | $1/180$ | 6 (the WENO5 interpolation limits the scheme to 5) |
   | `4th` | $4/3$ | $-1/6$ | $0$ | 4 |
   | `none` | $1$ | $0$ | $0$ | 2 |

4. **Sensor** (`flux_correction_sensor`): with `weno`, $s = 1$ where every interpolated field keeps its nonlinear
   weights close to the linear ones ($\min_k \omega_k/d_k \ge 0.2$ on both sides of the face for `weno-u-*`, or Fu's
   2019 six-point `seth_sensor_teno` smoothness flag evaluated mirror-symmetrically on both biases for `teno-5` and
   `teno-6`), and $s = 0$ elsewhere: the correction, which amplifies jumps by $64/45$, is switched off at
   discontinuities. `none` keeps it everywhere.

For MHD (`riemann_solver = llf | hll | hlld`) the solvers (RUTH's, imported by `adam_flume_mhd_riemann_library`) work in the frame of the
direction, so the x, y and z runs of a rotated problem stay bitwise equal. HLLD (Miyoshi & Kusano 2005) handles its
degenerate cases and falls back to HLL per face when a star state is not admissible or the wave speeds are out of order;
the log counts the fallbacks per stage (`HLLD fallbacks to HLL: N faces`). With GLM the $(B_n, \psi)$ subsystem is
solved exactly at the face and both states take the resulting $\tilde B_n$; with EGLM the same in field units, the
cleaning energy $\psi^2/2$ kept out of the solver states and added to the energy flux
([EGLM](./models#divergence-control-eglm)). Both interpolations agree on smooth waves; at discontinuities characteristic
interpolation is more accurate (the recommended default), and primitive keeps the 7×7 eigenvector projection out of the
face kernel.

**Measured** (WENO5, 6th-order correction, np 2, CPU and FNL identical to the printed digits;
[verification gallery](./verification/)):

| Case | Result |
|---|---|
| Isentropic vortex, Euler HLLC | order 6.5 between 128² and 256², $L_1(\rho) = 8.0\cdot10^{-8}$ (splitting: $8.4\cdot10^{-8}$) |
| Sod, Shu–Osher, Lax, Euler HLLC | $L_1$ 9 % and 7 % below the splitting scheme's, 1.6 % above on Lax |
| Ryu–Jones 2a, 256 cells | HLLD $L_1 = 3.76\cdot10^{-2}$ characteristic, $5.13\cdot10^{-2}$ primitive (splitting $3.84\cdot10^{-2}$; HLL $4.32$, $5.98\cdot10^{-2}$) |
| MHD linear waves, circularly polarised Alfvén wave | order 4.96–5.00 |
| Brio–Wu, Ryu–Jones 4d | no floor and no HLLD fallback needed |
| Orszag–Tang | symmetric, conserved to $10^{-16}$ |

![Low-Mach isentropic vortex kinetic-energy retention and velocity-peak dissipation](/flume/lowmach-vortex-compare.png)

## `scheme_space = rsw-ec6`: sixth-order energy-conserving shallow-water split flux

For rotating shallow-water runs (`[physics] physical_model = euler`, `[eos] type = barotropic, exponents = 2` so
$P(h) = K_1 h^2 = \tfrac12 g' h^2$, [#186](https://github.com/szaghi/adam/issues/186) 2.1), long inviscid or
biharmonically damped spin-ups ($10^2$ planetary rotations) cannot tolerate fifth-order upwind numerical dissipation on
smooth geostrophic eddies. `[numerics] scheme_space = rsw-ec6` replaces the inviscid face flux with Pirozzoli's (2010)
sixth-order locally conservative combination ($a_1 = 3/4,\ a_2 = -3/20,\ a_3 = 1/60$, evaluated through SETH's
`seth_keep_pe6` with $f_E = 0$) of the Fjordholm–Mishra–Tadmor / Wintermeyer two-point entropy-conserving shallow-water
flux between cells $c$ and $r$ ($\langle\phi\rangle = \tfrac12(\phi_c + \phi_r)$):

$$
f_h(c,r) = \langle h\rangle\langle u_d\rangle,\qquad
f_{hu_n}(c,r) = f_h(c,r)\langle u_n\rangle + \delta_{dn}\,K_1\langle h^2\rangle,\qquad
f_E(c,r) = 0,
$$

$$
\hat{\mathbf{F}}_{d,i+1/2} = 2\sum_{l=1}^{3} a_l \sum_{m=0}^{l-1} \mathbf{f}(i - m,\, i - m + l).
$$

For shallow-water mechanical energy $\mathcal{E}(h, h\mathbf{u}) = \tfrac12 h|\mathbf{u}|^2 + K_1 h^2$, the entropy
variables $\boldsymbol{\eta} = (\partial\mathcal{E}/\partial h,\,\partial\mathcal{E}/\partial(h\mathbf{u})) =
(-\tfrac12|\mathbf{u}|^2 + 2K_1 h,\,\mathbf{u})$ satisfy the exact algebraic telescoping identity

$$
(\boldsymbol{\eta}_r - \boldsymbol{\eta}_c)\cdot\mathbf{f}(c,r) = K_1 h_r^2 u_{d,r} - K_1 h_c^2 u_{d,c}
$$

for every stencil separation $l \in \{1, 2, 3\}$, so $\sum_i \boldsymbol{\eta}_i\cdot(\hat{\mathbf{F}}_{i+1/2} -
\hat{\mathbf{F}}_{i-1/2}) = 0$ to machine precision on periodic domains. Because `rsw-ec6` writes the standard face-flux
arrays (`flx_f`, `fly_f`, `flz_f`), it composes without special cases with passive-scalar potential-vorticity upwind
advection, Snyder's oblate conformal polar stereographic metric, Cayley/RK Coriolis integration, basal topography and
`lake-at-rest` equilibrium subtraction, AMR Berger–Colella reflux, and `[physics] hyperviscosity` (which supplies
scale-selective enstrophy dissipation at grid cutoff without damping resolved vortices). Requires `[grid] ngc >= 3` and
refuses `positivity_limiter = cell` and immersed solids.

![Sixth-order shallow-water energy conservation and vortex convergence](/flume/rsw-ec6-energy-convergence.png)

## Positivity limiter

`[numerics] positivity_limiter = cell` ([#47](https://github.com/szaghi/adam/issues/47); both space schemes) makes each
stage keep the density and the pressure positive, so the floors are not needed on hard problems.

**Backbone.** Per cell, the backbone is the forward-Euler update with the first-order Lax–Friedrichs fluxes of the cell
states: Rusanov for Euler (RUTH's LLF for the ideal gas); for MHD the Wu speed, which adds $|\mathbf{B}_L - \mathbf{B}_R| / (\sqrt{\rho_L} + \sqrt{\rho_R})$
to the fastest wave, and with EGLM at least $c_h$. EGLM also takes the second-order nonconservative sources. With the
Godunov–Powell (EGLM) sources the backbone is admissible under the CFL bound (Wu 2018, Wu & Shu 2018).

**Cell factor.** Each face carries the antidiffusive difference $\pm\Delta t/\Delta x\,(F - F^{LF})$ of the high-order
flux $F$ (EGLM also the difference of the high- and second-order sources). The cell factor $\Lambda$ is the largest
value in $[0, 1]$ for which every corner of the box $[0, \Lambda]^{\text{faces}}$ keeps $\rho$ and the internal energy
above their floors. Both are concave in the conservative state, so each corner has a closed-form factor (Zhang & Shu
2012), and $2^{2D}$ corners (16 in 2-D, 64 in 3-D) bound every combination.

**Floors.** The floor of a quantity is $\kappa$ times its backbone value, $\kappa = 0.1$, so a stage may not take a cell
below a tenth of its first-order update. Positivity alone leaves a state admissible but not usable: on the planar Sedov
blast with HLLC an absolute floor of $10^{-13}$ let one stage drain the centre cell to $\rho = 10^{-13}$ with its energy
kept, and the next stage had no admissible backbone. The floor is relative only, because an absolute one makes the
solution depend on the units of the input ([#49](https://github.com/szaghi/adam/issues/49)). A smooth update differs
from the backbone by $O(\Delta x)$, so the relative floor does not act there.

**Face blend.** A face takes the smaller factor of its two cells, $F \leftarrow F^{LF} + \theta(F - F^{LF})$ (Xu 2014;
Christlieb et al. 2015). The update is conservative and the forward-Euler step of the stage is admissible. An SSP
Runge–Kutta stage is a convex combination of forward-Euler steps, which is why the limiter requires an SSP scheme
(SELAH's SSP coefficient $C > 0$). The step is the one the stage's residual actually takes in the scheme's Shu–Osher form,
$f_k\,\Delta t$ with $f_k = \max_i \beta_{ik}/\alpha_{ik}$ (SELAH's `stage_euler_fraction`, $\max_k f_k = 1/C$): a stage
state plus $f_k\Delta t$ times its residual kept admissible keeps every later stage and the step admissible. $f_k = 1$ for
every stage of SSP-11/22/33; SSP-54 has $f_k = 0.392, 0.663, 0.663, 0.663, 0.584$, so its stages are limited less than a
step of the whole $\Delta t$ would ([#134](https://github.com/szaghi/adam/issues/134) D4). A face whose
two cells keep $\Lambda = 1$ is not touched, so smooth runs are bitwise unchanged. The cell factors are exchanged like a
field (intra-realm copies and MPI); a physical-boundary face takes the interior cell's factor.

**With immersed solids** ([#170](https://github.com/szaghi/adam/issues/170), part 2). Each stage extends the fluid
state into the solid cells and inverts their momentum before its fluxes, and both operations keep a cell admissible (the
extension is a convex combination of the cell and its upwind neighbours, the inversion changes only the momentum's
direction): the limiter's backbone and cell factors work there as everywhere, and the solid cells are limited like the
others. A flat base needs it: behind its convex 90° edge the inviscid flow of an impulsive start expands towards vacuum
(at Mach 1.7 a 90° turn takes a Prandtl–Meyer angle of about 108° of the 130° available), and without the limiter the
first cell behind the base reached $p \approx 8\times10^{-3}\,p_\infty$ and then a negative pressure (fig. 259 with its
base, level 3: non-finite at $t \approx 0.64$).

**Log.** Per stage the log reports the limited faces and the cells whose backbone is inadmissible (zero in every
verified case; they would fall back to the floors). A cell with a non-finite high-order face flux takes $\Lambda = 0$
and its faces the backbone flux itself, since a NaN would pass every comparison of the corner factors and survive the
blend. Such cells are logged on a line of their own; none occurs in the verified cases.

On the Balsara–Spicer blast (β = 2.5·10⁻⁴, EGLM) the splitting scheme fails at step 3 without the limiter and reaches
$t = 0.01$ with it (at most 4% of the faces limited per stage); `weno-riemann` HLLD passes with or without it.

**At a 2:1 AMR seam** the end-of-step reflux replaces the coarse face flux with the restricted fine one, a correction
that no cell factor bounds: on the blast across a refined box it drives coarse cells beside the seam to $\rho e < 0$
([#50](https://github.com/szaghi/adam/issues/50)). A limited run therefore synchronises the seam flux at every stage,
before the update. The fine seam faces take the backbone $F^{LF}(q_C, q_f)$, with the coarse cell $q_C$ as outer state.
The coarse factor $\Lambda_C$ uses the means of the four fine backbone and high-order fluxes on the seam face; the
coarse backbone update is then a convex combination of Lax–Friedrichs updates of $q_C$, so it is admissible. Both sides
blend with $\theta_s = \min(\Lambda_C, \min \Lambda_f)$, so the coarse flux is exactly the mean of the fine ones, the
stage is conservative, and the reflux only corrects round-off. The seam data travel over the ranks in seam skins (four
reductions of seam size per stage); on the GPU the seam cells are gathered to the host, which recomputes their factors.

With self-gravity the register also carries the seam gravity work, so the end-of-step correction is not round-off: on a
star whose surface a 2:1 seam cuts it drives a coarse atmosphere cell to $\rho e < 0$
([#88](https://github.com/szaghi/adam/issues/88)). A limited run gives each coarse cell the largest fraction
$\theta \in [0, 1]$ of its correction that keeps $\rho$ and $\rho e$ at least $\kappa$ times their values before it
(`reflux_positivity_theta`, a bisection on the concave $\rho e(\theta)$). A cell whose full correction is admissible
receives it exactly; a clipped cell gives up conservation by the part it did not receive, and the step logs
`reflux positivity: +N coarse cells limited`. `reflux_cadence = stage` needs no such bound: its correction acts inside
the stages, before the limiter.

## Physics extensions

The equations of these extensions are on the [models](./models) page; this section gives their discretisation.

### Dual energy

The entropy $\rho s$ of `euler-de` ([model](./models#dual-energy)) is a sixth characteristic field of eigenvalue $u_n$,
carried by the acoustic and entropy waves of the Euler system, and is refluxed and prolonged like the other variables.
The switch `sync_dual_energy` runs once per step, after the reflux and any regrid; CPU and FNL run the same rule
(`sync_dual_energy`, `sync_dual_energy_dev`).

### Passive scalars

Each scalar $\rho s_k$ ([model](./models#passive-scalars)) rides the machinery of the dual-energy entropy on the
ideal-gas models: a characteristic field of eigenvalue $u_n$, its specific value averaged like the velocity, refluxed and
prolonged like the other variables. On the isothermal and barotropic Euler models (`MODEL_EULER_ISO`, `MODEL_EULER_BARO`,
[#186](https://github.com/szaghi/adam/issues/186)), the 5-variable hydrodynamic face kernels run unchanged on slots
`1..5` while a companion pass evaluates conservative mass-flux-upwind mirror-symmetric WENO reconstructions
(`inert_scalar_flux_1d`, SETH's `seth_weno{1,3,5,7,9}_js`) on slots `6..9` ($F_{\rho s_k} = F_\rho\,s_{k,\mathrm{up}}$)
before conformal metric scaling and 2:1 AMR seam accumulation, keeping the hydrodynamic fields bit-for-bit identical to
`passive_scalars = 0`. The capacity is fixed: four slots, the first $N$ used and the others zero. A scalar may vanish (a
face state needs it non-negative, the entropy positive). WENO keeps it bounded only to its own accuracy: across a Sod
contact a mass fraction moving from 1 to 0 over- and undershoots by $5\cdot10^{-4}$.

### Isothermal and barotropic equations of state

Each gas ([model](./models#isothermal-and-barotropic-gases)) is its own model, `MODEL_EULER_ISO` and
`MODEL_EULER_BARO`, on one pointwise library body behind the interface of the Euler library, so the model-agnostic
kernel bodies run it unchanged. The body takes the EOS from four hooks of the including module (the pressure, the
temperature, the sound speed and the speed of the Roe average); the isothermal hooks are the closed forms, the
barotropic ones read the realm's table. The kernels receive the EOS through one scalar (`physics%eos_arg`: $\gamma$,
$c_0^2$ or the table id). The tables live in a fixed-size registry (`adam_flume_eos_tables_library`): each realm
registers its table at initialization, identical tables share an entry, and the FNL backend copies the registry to the
device once. CPU and FNL instantiate the same kernel bodies on the same library.

**Eigensystem.** In direction $\mathbf n$ the acoustic eigenvectors are

$$\mathbf r_{1,5} = (1,\ \mathbf u \mp c_0\mathbf n,\ 0),\qquad \mathbf l_{1,5} = \Big(\pm\frac{u_n \pm c_0}{2c_0},\
\mp\frac{\mathbf n}{2c_0},\ 0\Big),$$

the transverse ones $\mathbf r = (0, \mathbf t, 0)$, $\mathbf l = (-\mathbf u\cdot\mathbf t, \mathbf t, 0)$. The Roe
average of two isothermal states is the $\sqrt\rho$-weighted velocity with the same $c_0$. For the barotropic gas the Roe
average keeps that velocity and takes the secant speed $\tilde c^2 = [P]/[\rho]$, the one for which the Roe matrix
satisfies $[F] = \tilde A[U]$ for any $P(\rho)$; $P$ increases with $\rho$, so it is positive, also across breaks. Below
a relative density jump of $10^{-6}$ the secant loses digits to cancellation (about $\varepsilon$ over the jump) while
$c^2$ at the mean density errs by the jump squared, so there the mean is used.

**Fluxes.** `weno` splits on this eigensystem; `weno-riemann` interpolates the characteristic fields or the primitives
$(\rho, \mathbf u)$, the inert slot in place of the pressure, and a face state is admissible when $\rho > 0$. `llf` and
`hll` (Einfeldt speeds) are the standard fluxes on the two acoustic speeds. The isothermal HLLC is HLL on the mass and
the normal momentum, and the transverse momenta (and any advected scalar) are the HLL mass flux times the upwind specific
value: the contact carries only the transverse velocity, so the star state needs no pressure. A Riemann flux always
returns 0 in the inert slot. A null direction freezes its momentum (`null_freeze`), as for every Euler model.

**Gravity.** The residual of the energy slot is cleared after the sources (`clear_inert_energy`), the fourth-order
energy correction of the constant gravity is not computed (nor its `ngc >= 4` stencil required), and the AMR reflux
carries no seam gravity work.

**Positivity.** The cell limiter is the density-only one: the models' admissible quantity is the density, so a stage
and the end-of-step reflux keep every cell's density above `POSITIVITY_LIMITER_KAPPA` times its first-order backbone
value, and an inadmissible seam ghost takes its interior cell. A corner whose density the chord takes to the floor would
keep its momentum, so its velocity $\rho\mathbf{u}/\rho$ would be extrapolated up to $1/\kappa$ times the backbone's.
These gases therefore take a **kinetic chord**, the same closed form on the concave
$f = \rho W - |\mathbf{m}|^2/(2\rho)$ with $W = (4|\mathbf{u}_b|^2 + c^2)/2$ of the backbone ($c^2 = dP/d\rho$ at its
density; the reflux limiter $c_0^2$). $f \ge \kappa f_b$ bounds the corner's speed by about
$\sqrt{4|\mathbf{u}_b|^2 + c^2}$, twice the backbone's. The factor 4 matters for cold gas: with
$W = (|\mathbf{u}_b|^2 + c^2)/2$ a stage at Mach $M$ that outruns its backbone by $0.45\,c/M$ is already clipped, and
the sinks' cold accretion drifted its momentum by 13 % of the exchange, against 2.6 % with the factor
([EO gravity](./verification/euler/barotropic-gravity)).

#### Isothermal and barotropic MHD

The MHD gases ([model](./models#isothermal-and-barotropic-mhd)) are `MODEL_MHD_ISO`, `MODEL_MHD_BARO` and their
mixed-GLM twins `MODEL_MHD_GLM_ISO`, `MODEL_MHD_GLM_BARO`, on one library body (`adam_flume_mhd_iso_library_body.INC`)
behind the EOS hooks. The normal field is a parameter of the 1-D core, as in the adiabatic library.

**Eigensystem.** The eigenvectors of Kim et al. (1999, ApJ 514, 506, eqs. 2-9 to 2-53) serve both gases with
$a^2 = c_0^2$ or the table's $dP/d\rho$. Kim's fast normalisation $\alpha_f = \sqrt{c_f^2 - b_n^2}/\sqrt{c_f^2 - c_s^2}$
is the Ryu–Jones $\alpha_f$ times $c_f/a$. FLUME computes it from the cancellation-free pair of the adiabatic core
([#79](https://github.com/szaghi/adam/issues/79)), with that core's degenerate values and the sign of Kim's eq. 2-53.
The characteristic projection takes the eigenvectors of the arithmetic face average.

**HLLD.** The isothermal HLLD of Mignone (2007, section 3) has three states between the outer speeds $S_{L,R}$ and the
rotational speeds $S^*_{L,R} = u^* \mp |B_n|/\sqrt{\rho^*}$:

- $\rho^*$, $m_n^*$ and the first two flux components are the HLL averages, with $u^* = F_\rho^\mathrm{hll}/\rho^\mathrm{hll}$;
- the transverse components follow eqs. 30–37, and the flux eq. 38.

The outer speeds are those of the adiabatic library (Miyoshi & Kusano 2005, eq. 67). They bound Mignone's Davis
estimates, whose eq. 39 is misprinted with $S_R$ a minimum: it must be the maximum. In the degenerate case,
$(S - S^*_L)(S - S^*_R) \to 0$, the outer transverse state is kept. The flux falls back to HLL when $\rho^* \le 0$ or
when the speeds are out of order. They can be: $u^*$ is the advective velocity, which a strong density jump drives far
off, and on Mignone's own tube 1 ($\rho_L/\rho_R = 10$) the first face has $S^*_R = 3.90 > S_R = 3.37$. LLF and HLL use
each state's own $B_n$, so its jump is dissipated as in the adiabatic library; HLLD uses the average. With
$\mathbf B = 0$ the HLLD flux is the isothermal HLLC's, and an isolated rotational discontinuity is resolved exactly.

`src/tests/flume/verification/eos/mhd_oracle.py` checks the two papers independently of the code ($LR = I$ and
$R\Lambda L = \partial F/\partial U$ at random and degenerate states, both gases; HLLD consistency, exactness and its
hydrodynamic limit), and the Fortran library agrees with it to $2\cdot10^{-15}$ on 525 cases.

**Positivity.** `positivity_limiter = cell` takes the density and the kinetic chord of the Euler gases, $c^2 = dP/d\rho$
of the backbone, and an inadmissible seam ghost takes its interior cell. It is refused with GLM, as for the ideal gas.
The FNL kernels are the device twins of the CPU ones on the same library; the barotropic table is read from the device
registry.

### Radiative cooling

Cooling ([model](./models#radiative-cooling)) is operator split: once per step, after the dual-energy sync,
`apply_cooling` cools every cell isochorically over the step just advanced. The coupling with the dynamics is first order
in $\Delta t$ (Lie splitting, the field step first); the cooling itself is exact. SELAH owns the composition
(`additive_splitting`, `lie`): the post-step flows, cooling and sinks, run over its flow substep, one of the whole
$\Delta t$ after the forest's field step.

$\Lambda$ is a piecewise power law, so Townsend's exact integration (Townsend 2009) applies. Isochorically
$dT/dt = -(\gamma - 1)\rho\Lambda(T)/(m^2 R)$. With the temporal evolution function
$Y(T) = (\Lambda_N/T_N)\int_T^{T_N} dT'/\Lambda(T')$, closed form on each segment, $dY/dt$ is the constant
$(\gamma - 1)\rho\Lambda_N/(m^2 R T_N)$. One step adds $\Delta t$ times it to $Y(T)$ and inverts $Y$ on the segment that
holds the result: exact and unconditionally stable for any $\Delta t/t_\mathrm{cool}$. A cell whose $Y$ passes $Y(T_1)$
stops exactly at $T_1$. Near a segment exponent $\alpha_k = 1$ both the closed form and its inverse are
$(1 - x^\varepsilon)/\varepsilon$ with $\varepsilon$ small; they are evaluated through `expm1` and `log1p` (written as
series below $10^{-2}$), so every exponent keeps full precision. A cell that does not cool keeps its bits.

On a uniform box the temperature follows the ODE solution to $4\cdot10^{-14}$ relative, at the CFL step as with the
limiter, on CPU and FNL alike ([CO](./verification/euler/radiative-cooling)). The FNL device kernels
(`apply_cooling_dev`, `apply_cooling_entropy_dev`) run the same library arithmetic, with tables of fixed size 64 nodes.

### Sink particles

**Replicated list.** Every rank holds every sink ([model](./models#sink-particles)) and updates it identically from
MPI-reduced sums, so no sink is owned and none migrates; the replicated tree locates any sink's block on any rank.

**Deposit and gather.** Each sink's mass is spread over its cloud-in-cell stencil (the 8 cell centres of the level of
its block around it) and added to the Poisson source through the packed path of both solvers. A sink feels the centred
difference of $\Phi$ at those cells, interpolated with the same weights: the deposit-interpolation pair of Hockney &
Eastwood (1988), free of self-force on a uniform grid. The gas feels $\Phi$ through its face gradients, so gas and sinks
exchange momentum equal and opposite to truncation ($4\cdot10^{-5}$ relative on a uniform box). Near a point mass the
gas's face gradients and the sink's CIC gather differ by about 1 %, so the gravity exchange during accretion is not
exact. A sink at rest on a composite grid that is not symmetric about it feels its own potential through the 2:1 seams:
a constant truncation force, $3\cdot10^{-2}$ finest cells over $t = 0.5$ on a refined box, against $1.4\cdot10^{-4}$ on
a uniform one ([verification](./verification/sinks/sink-particles)).

**Time stepping.** The gas step runs with the sinks at their positions $x^n$ in the Poisson source. Then, once per step
on the committed state, kick-drift-kick: $v \mathrel{+}= \tfrac{\Delta t}2 a$, $x \mathrel{+}= \Delta t\,v$, the
potential re-solved, $a$ gathered at the new positions, $v \mathrel{+}= \tfrac{\Delta t}2 a$. The kick-drift-kick is
SELAH's Strang splitting of the velocities (the kick, residual $a$) and the positions (the drift, residual $v$), each an
exact sub-flow: SELAH gives the fractions and the update, FLUME the accelerations, re-solved after the drift. This is
second order for the sinks and first order in their coupling with the gas (the Lie composition above). Two time-step limits apply: a sink moves at most half a cell
of its level per step, and gas a cell away from it, pulled by $Gm/h^2$, at most half a cell from rest,
$\Delta t \le \tfrac12\sqrt{h^3/(Gm)}$ (the acceleration limit of Federrath et al. 2010: a cold dense medium has a CFL
step far longer than its fall onto a sink, and the self-gravity source is not limited by the CFL condition). Creation,
accretion and mergers run once per step on the committed state, its ghost cells and its potential refreshed.

**Backends.** CPU and FNL run the same arithmetic, and their sink histories agree to round-off. The deposit and the
gather are host work on both (FNL solves the Poisson equation on the host); the kick-drift-kick runs where SELAH's
kernels run (the few sinks packed into a SELAH field, on the device in the FNL build). Accretion runs on the
cells within the radii, which FNL gathers from the device and scatters back. Creation reads the whole committed state,
which FNL copies to the host every step when `creation` is on: correct, not scalable.

## Dissipative fluxes (Navier–Stokes)

The viscous, heat and Ohmic fluxes of the [dissipative terms](./models#dissipative-terms) are one pure pointwise
routine shared by both backends (`adam_flume_dissipation_library`). The Ohmic fluxes have their own kernels, with the
same stencils on $W = \mathbf B$, called only when the resistivity is on; the viscous and heat kernels serve the MHD
models unchanged ($(u, v, w, T)$ sit at the same auxiliary indexes). The psi equation and the EGLM sources are untouched.

**Where it enters.** The dissipative face fluxes are computed by their own kernels, after the inviscid face fluxes and
**before** the seam accumulation and the flux difference, in both space schemes. Two consequences: the AMR reflux and
the inter-realm flux register see the total flux, so conservation across seams needs no new machinery; and the WENO
face kernels are untouched (their FNL register count does not change). A run without coefficients never calls the
kernels and stays bitwise identical to the ideal solver. The kernels read $(u, v, w, T)$ from the auxiliary variables,
whose indexes are common to every model, and the host picks the kernel of the order (`[numerics]
dissipative_order`), never a branch inside a loop.

**Face derivatives.** The scheme stores point values, so a face flux of order $p$ does not by itself give a flux
difference of order $p$: the conservative numerical flux is $h = G - \tfrac{\Delta x^2}{24}G'' + O(\Delta x^4)$
(Shu & Osher 1989). Face $i+\tfrac12$ along $d$, cells $m = -1 \dots 2$ counted from the left one:

| | `dissipative_order = 2` | `dissipative_order = 4` (default) |
|---|---|---|
| face state | $(W_0 + W_1)/2$ | $\big(9(W_0 + W_1) - (W_{-1} + W_2)\big)/16$ |
| normal derivative | $(W_1 - W_0)/\Delta x$ | $\big(27(W_1 - W_0) - (W_2 - W_{-1})\big)/(24\,\Delta x)$ |
| tangential derivative | mean of the 2nd-order central differences of cells 0 and 1 | the 4th-order central differences $D_m$ of cells $-1 \dots 2$, interpolated as the state |
| flux | $G(W_f, \nabla W_f)$ | $G(W_f, \nabla W_f) - (G_2 - G_1 - G_0 + G_{-1})/48$ |

where $G_m$ is the flux of cell $m$ from 2nd-order central gradients, so the correction term is
$\Delta x^2 G''/24$ to second order. The same form serves the linear and the nonlinear terms ($u_i\tau_{di}$,
$\mu(T)$). Across a strong temperature jump the four-point face temperature undershoots, possibly below zero, where a
power law $(T/T_\mathrm{ref})^\omega$ is NaN (a wall 300 times hotter than the gas); where it is not positive, the face takes the mean of its two cells for the laws, which a smooth positive $T$
never triggers. For constant $\mu$ it is a 4th-order $u_{xx}$ on six points, not the compact five-point one; its Fourier
symbol is non-positive at every wavenumber ($-4.67\,\nu/\Delta x^2$ at the grid Nyquist mode against $-5.33$ for the compact
operator), so it damps every mode, and its error is $O(\theta^6)$ in the wavenumber $\theta$. The 4th-order fluxes read
cells $-2 \dots 3$ along $d$ and $\pm 2$ along the tangents, so they need `[grid] ngc` $\ge 3$ (fatal otherwise); the
tangential differences read the edge ghosts, whose fill is exact on every path (the ghost probe GP,
[verification](./verification/infrastructure/ghost-probe)). A null direction has a zero step, so its derivatives are zero exactly and
its ghosts are never read.

**Walls.** `wall-noslip` and `wall-isothermal` ([boundary conditions](./boundary-conditions)) are mirrors, second-order
at the wall: a 4th-order interior with them converges at order 2 overall (VV-3).

**Time step.** The explicit unsplit integration adds the diffusive limit to the cell sum of the CFL bound,

$$
\Delta t = \frac{\mathrm{CFL}}{\max_\text{cells}\Big[\sum_d \frac{|u_d| + a}{\Delta x_d} + 2\,\nu\sum_d\frac{1}{\Delta x_d^2}\Big]},
\qquad \nu = \max\Big(\tfrac{4}{3}\tfrac{\mu}{\rho},\ \gamma\tfrac{k}{\rho c_p},\ \eta\Big),
$$

so under AMR the diffusive part tightens four times per level, against twice for the hyperbolic one. With a power law
and an isothermal wall the laws in $\nu$ are evaluated at $\max(T, T_{w,\max}^2/T)$, the ghost temperature beside the
hottest wall, since such a face has a coefficient above every cell's (a wall 330 times hotter than the gas blew up at
CFL 0.5 without it). The first step logs both maxima, the minimum cell Reynolds number
$\sum_d (|u_d|+a)/\Delta x_d \big/ (\nu\sum_d \Delta x_d^{-2})$, and whether the run is hyperbolic- or diffusion-limited.

**Limits.** Explicit only: a diffusion-limited run pays $\Delta t \propto \Delta x^2$. The positivity limiter is refused
with dissipative terms: its first-order backbone with a central dissipative flux is not admissible without the extension
of Zhang (2017), which is not implemented. Immersed solids are refused too, since their walls are inviscid. A null
direction freezes the momentum normal to it, so a shear layer or a Couette flow needs its velocity axis active, if thin.

**Across seams.** The dissipative fluxes enter the AMR reflux and the inter-realm register with the inviscid ones, so a
2:1 face conserves to round-off (VV-7). A 2:1 face is second order, for them as for the inviscid fluxes: the mean
restriction of the coarse ghosts and the reflux of point-value fluxes each cap the order at 2 ([#68](https://github.com/szaghi/adam/issues/68)); without
the reflux the dissipative flux at the face is first order
([VV-8](./verification/dissipative/seam-accuracy)).

**Biharmonic hyperviscosity** (`[physics] hyperviscosity` $= \nu_4$, [#186](https://github.com/szaghi/adam/issues/186)).
Evaluated directly on the auxiliary velocity components $(u, v, w)$ in a dedicated cell kernel (`add_hyperviscosity`,
`add_hyperviscosity_dev`) with mirror-symmetric parenthesised sums of the 5-point fourth-derivative stencil
$\big[(u_{i+2} + u_{i-2}) - 4(u_{i+1} + u_{i-1}) + 6u_i\big]/\Delta x^4$ along each active axis and the 9-point mixed
stencil $2\big[(u_{++} + u_{--} + u_{+-} + u_{-+}) - 2(u_{+0} + u_{-0} + u_{0+} + u_{0-}) + 4u_{00}\big]/(\Delta x^2\Delta y^2)$
across each active axis pair (`[grid] ngc >= 2`, fatal otherwise). Its Fourier symbol
$-\nu_4 m_{\mathrm{map}}^4 \big[\sum_d (2\sin(k_d\Delta x_d/2)/\Delta x_d)^2\big]^2$ is non-positive at every wavevector
and reaches $-16\,\nu_4 m_{\mathrm{map}}^4 (\sum_d \Delta x_d^{-2})^2$ at the Nyquist corner, which sets the explicit
time-step rate added to `compute_local_dt_forest`.

## Turbulence

<a id="subgrid-scale-models"></a><a id="hybrid-central-weno"></a><a id="no-slip-walls-closed-inviscid-fluxes"></a><a id="wall-model"></a><a id="digital-filter-inflow"></a><a id="turbulence-diagnostics"></a>

The subgrid-scale models, the hybrid central/WENO scheme, the closed fluxes of no-slip walls, the wall models, the
digital-filter inflow, the mass-flow forcing and the turbulence diagnostics are on the [turbulence](./turbulence) page.

## Time integration

The library Runge–Kutta schemes (`[runge_kutta] scheme`, listed in the [input reference](./input)) integrate the
semi-discrete system: strong-stability-preserving (SSP) and low-storage schemes. On both backends the integrator is
[SELAH](https://github.com/szaghi/SELAH)'s, through the library adapter `adam_stepper_object`
([#132](https://github.com/szaghi/adam/issues/132); the FNL backend runs SELAH's OpenACC build on the device fields):
the low-storage `runge-kutta-1/2/3` are SELAH's two-register Shu–Osher forms of Euler, SSP(2,2)
and SSP(3,3), every stage on the solution itself, and the `runge-kutta-ssp-*` schemes its Butcher forms, every stage on
its own state register. The coefficients are ADAM's, bit for bit. SELAH sums the stages of the Butcher update in the FNL
order (`q + dt sum_s b_s R_s`), so the CPU SSP runs moved at round-off from the former stage-by-stage sum (the FNL runs are bitwise the former ones,
whose kernels summed in that order), and with
immersed solids the step residual is 0 in the solid cells ([#128](https://github.com/szaghi/adam/issues/128) D4).
Each stage refills the ghost cells,
recomputes the auxiliary variables, applies the positivity floors (MHD) and evaluates the residual. The time step follows
the [CFL bound](./models#time-step-bound), with the diffusive part of the
[dissipative fluxes](#dissipative-fluxes-navier–stokes) when they are on; `[time] it_max` and `time_max` stop the run.

The SSP Butcher tableaux have one source, SELAH's (every backend, PRISM's PIC particles and PML auxiliary fields
included); they are the numbers of ADAM's former `ssp_tableau`, bit for bit (SELAH's `selah_test_adam_parity`). SSP(5,4) is the optimal five-stage fourth-order scheme of Spiteri & Ruuth (2002, SIAM J. Numer. Anal.
40, 469), SSP coefficient 1.508, stored in the Shu–Osher form printed with 15 digits by Isherwood, Grant & Gottlieb
(2018, arXiv:1810.04800, §4). The
order conditions then hold to $6\cdot10^{-16}$, and a refinement in time keeps fourth order down to $10^{-13}$. SELAH's tests pin every SSP tableau (order
conditions, SSP coefficients); ADAM's `test_stepper_object` the adapter ([unit tests](./verification/unit-tests)).

### Vertically implicit HEVI-IMEX column solver (`[hevi]`)

Thin stratified planetary atmospheres (`[amr] ratio = 4`, full-height blocks $k = 1 \ldots nk$ with horizontal cell
aspect ratio $\Delta x / \Delta z \sim 10$–$100$) suffer a severe vertical acoustic time-step bottleneck under explicit
integration. `[hevi] active = .true.` ([#186](https://github.com/szaghi/adam/issues/186) 3.3) splits the semi-discrete
operator into an explicit horizontal part $\mathbf{R}^E(\mathbf{q}) = \mathbf{R}_{xy}(\mathbf{q})$ (every existing WENO,
`weno-riemann` or `hybrid-kep-weno` horizontal face flux, horizontal biharmonic hyperviscosity, Coriolis force and outer
lateral sponge, with `is_null_sp(3) = .true.` and `g_sp(3) = 0`) and a stiff 1-D vertical column operator
$\mathbf{R}^I(\mathbf{q}) = -\partial_z\mathbf{F}_z(\mathbf{q}) + \mathbf{S}_z(\mathbf{q})$ integrated by SELAH's L-stable
additive IMEX Runge–Kutta pairs (`ars-222`, `ars-232`, `ars-343`, `ars-443` of Ascher, Ruuth & Spiteri 1997; `kc-ark-3`,
`kc-ark-4`, `kc-ark-5` of Kennedy & Carpenter 2003; `iterations = 0`, `test_stepper_imex`):

- **Vertical column flux and well-balanced equilibrium.** Across interior vertical faces $k+1/2$ ($1 \le k \le nk - 1$),
  the collocated vertical flux uses Rhie–Chow low-Mach pressure stabilisation against the precomputed density-scaled
  specific hydrostatic face defect $\Delta p_{\mathrm{eq}, k} = (p_{\mathrm{eq}, k+1} - p_{\mathrm{eq}, k})/\bar{\rho}_{\mathrm{eq}, k+1/2} - g_z\Delta z$
  ($\bar{\rho}_{k+1/2} = \tfrac12(\rho_k + \rho_{k+1})$),
  $$f_{\rho, k+1/2} = \tfrac12\big((\rho w)_k + (\rho w)_{k+1}\big) - \frac{\alpha_{\mathrm{ac}}}{2 c_{k+1/2}}\Big((p_{k+1} - p_k) - \bar{\rho}_{k+1/2}\big(g_z\Delta z + \Delta p_{\mathrm{eq}, k}\big)\Big),$$
  upwind transport of $(u, v, s_m)$ by $f_{\rho, k+1/2}$, low-Mach acoustic-stabilised momentum and enthalpy fluxes
  $f_{mz, k+1/2} = \tfrac12(w_k + w_{k+1}) f_{\rho, k+1/2} + \tfrac12(p_k + p_{k+1}) - \tfrac12\alpha_{\mathrm{ac}} c_{k+1/2}\big((\rho w)_{k+1} - (\rho w)_k\big)$ and
  $f_{E, k+1/2} = \tfrac12(H_k + H_{k+1}) f_{\rho, k+1/2} - \tfrac14\alpha_{\mathrm{ac}} c_{k+1/2}(w_k + w_{k+1})\big((\rho w)_{k+1} - (\rho w)_k\big)$, no-penetration hydrostatic boundary pressures
  $p_1 - \tfrac12 g_z\rho_1\Delta z$ and $p_{nk} + \tfrac12 g_z\rho_{nk}\Delta z$ at $k = 1/2, nk + 1/2$, specific cell
  vertical-momentum defect $\rho_k s_{\mathrm{eq}, k}$, and cell gravity work $\tfrac12 g_z(f_{\rho, k-1/2} + f_{\rho, k+1/2})$.
  Under `[gravity] equilibrium = atmosphere`, `hevi_build_equilibrium{,_dev}` records $\Delta p_{\mathrm{eq}, k}$,
  $s_{\mathrm{eq}, k}$ and $T_{\mathrm{eq}, k}$ once on the resting state so $\mathbf{R}^I(\mathbf{q}) = \mathbf{0}$
  identically to round-off both on the 1-D reference profile and on horizontally varying 3-D cyclogeostrophic /
  thermal-wind columns $p(x, y, z) = \Lambda(x, y, z)\,p_{\mathrm{eq}}(z)$ at any vertical acoustic CFL.
- **Atmospheric column forcing.** Optional column sources included implicitly inside $\mathbf{R}^I$ are:
  (i) a top Klemp $\sin^2$ vertical-momentum Rayleigh sponge (Klemp, Dudhia & Hassiotis 2008)
  $-\sigma_{\mathrm{sp}}(z)\,\rho w$ (and kinetic-energy sink $-\sigma_{\mathrm{sp}}(z)\,\rho w^2$) for
  $z > z_{\mathrm{sp}}$, conserving column mass to machine precision; (ii) Newtonian thermal relaxation
  $-(\rho c_v/\tau_{\mathrm{rad}})(T - T_{\mathrm{eq}})$ toward a uniform `thermal_eq_temperature` or the local
  hydrostatic $T_{\mathrm{eq}}(b, i, j, k)$; and (iii) a basal $\cos^2$ Rayleigh drag layer
  $-\sigma_{\mathrm{dr}}(z)\,\rho(\mathbf{u}_h - \mathbf{u}_{\mathrm{target}}(r))$ over
  $z \in [z_{\min}, z_{\min} + H_{\mathrm{drag}}]$ toward rest (`zero`), `[planetary]`'s deep zonal jet (`hex`), or
  deep-interior differential rotation plus deep jet (`int`), evaluated branch-free via a host-built degree-14 Chebyshev
  polynomial in $r^2$.
- **Fused scalar-pentadiagonal Helmholtz solve and warp coalescing.** At each implicit IMEX stage
  ($\tau = a^I_{ss}\Delta t > 0$), SELAH supplies the explicit stage state $\mathbf{E}_s$, and
  `hevi_solve_columns{,_dev}` solves $\mathbf{Y}_s - \tau\mathbf{R}^I(\mathbf{Y}_s) = \mathbf{E}_s$ by eliminating cell
  density, pressure and vertical momentum increments in favour of the $nk - 1$ interface mass-flux increments
  $\delta f_{\rho, 1 \ldots nk-1}$. The resulting scalar pentadiagonal system (`newton_iters = 2` by default) is factored
  in place during the forward vertical sweep into five `HEVI_NK_MAX = 160` local arrays (`p_rhs`, `c_k`, `c1`, `c2`,
  `df`) before back-substituting $(\rho, \rho\mathbf{u}, \rho E, \rho s_m)$; SELAH then recovers
  $\mathbf{K}^I_s = (\mathbf{Y}_s - \mathbf{E}_s)/\tau$ without multiplying by stiffness.
  Because `ratio = 4` quadtree blocks span the entire vertical column on one rank, the solve requires **zero MPI or
  inter-block ghost communication**, and on `LAYOUT_V_LAST` (`q_gpu(b, i, j, k, v)`) collapsing `(j, i, b)` with `b`
  innermost makes every vertical read and write 100% stride-1 warp-coalesced across 32 adjacent blocks (`0` device heap
  calls). Stages whose explicit column vanishes (`s = 3` of `ars-222`, `s = 5` of `ars-443`) skip `compute_residuals`
  automatically (`stage_needs_explicit_residual`), and `compute_local_dt_forest` omits $z$ from the explicit hyperbolic
  CFL sum.

## Adaptive mesh refinement

The block tree is refined at initialisation (`[initial_conditions] amr_iterations` passes) by the markers of the `[amr]`
section: a geometric box, a variable gradient, or the surface of an immersed solid. Neighbouring blocks differ by at most
one level (2:1 balance). With markers the tree is an octree (`ratio = 8`, and with a null axis `nk ≥ 4`) or a quadtree
(`ratio = 4`, any `nk`, `nk = 1` for a true 2-D run). A quadtree seam is 2:1 in x and y and 1:1 in z, and every seam
operator below works per axis ([#46](https://github.com/szaghi/adam/issues/46), [MV-15](./verification/mhd/quadtree-amr)).

### Coarse-fine ghosts

The ghost cells of the fine block are interpolated from the coarse one (the library seam ghost fill, tricubic by
default), and the coarse ghosts are restricted from the fine cells. Two FLUME guards keep the fine ghosts admissible:

- **Clamp** ([#101](https://github.com/szaghi/adam/issues/101)). The interpolated density is clamped to the range of the
  coarse cells that bracket the ghost, widened by the curvature of the data ($\tfrac{3}{32}$ of the M4 minmod of the
  second differences, the largest over the bracketing lines; at the edge of the donor block, the widening of a
  quarter-cell extrapolation), in the manner of Suresh and Huynh. The velocity $\rho\mathbf{u}/\rho$ is clamped the same
  way against the coarse cells' velocities, and the momentum is that density times that velocity. A ghost whose clamped
  density is still below a tenth of the coarse cell's (`SEAM_DENSITY_GUARD`) takes that cell's state in every variable.
  The other variables are interpolated unchanged. On smooth data the clamp moves nothing (the order across a 2:1 corner
  is unchanged, AO `euler-l6`). The velocity, not the density and the momenta apart, is what must be bounded: without it
  the tricubic overshoots at the corners of a refined region around a collapsing cloud make the corner cells run away.
- **Blend.** The interpolant works variable by variable, so next to a strong shock it can return an inadmissible state:
  at low β the internal energy is a small residual of $E - |\mathbf{B}|^2/2$, and on the Balsara–Spicer blast across a
  2:1 seam the fine ghosts reach $\rho e < 0$ ([#50](https://github.com/szaghi/adam/issues/50)). After every ghost fill
  an inadmissible face ghost is blended toward the adjacent interior cell, $g \leftarrow q_\text{in} + t\,(g - q_\text{in})$,
  with the largest $t$ that keeps $\rho$ and $\rho e$ above the limiter's floors of $q_\text{in}$; a non-finite ghost
  takes $q_\text{in}$, and so does any inadmissible ghost of the isothermal and barotropic gases. An admissible ghost is
  never touched; the log reports the ghosts blended, per rank.

For MHD, a cell-centred $\mathbf{B}$ cannot be kept divergence-free across a 2:1 face (Tóth & Roe 2002): the seams
inject a truncation-level $\nabla\cdot\mathbf{B}$ that GLM transports and damps; the div(B) history reports it
(`seam_max_divb`).

### Reflux

Conservation is restored by the Berger–Colella reflux (`[numerics] reflux = .true.`): the fluxes of every Runge–Kutta
stage through the seam are accumulated in a flux register, weighted by the stage's coefficient in the step, and at the
end of the step the coarse cells next to the seam are corrected by the difference between the fine fluxes and their own.
With reflux the volume integrals of a periodic box stay constant to round-off; without it they drift at $10^{-5}$
([conservation example](./verification/euler/amr-conservation)).

- Under GLM $\mathbf{B}$ and $\psi$ are refluxed; under EGLM $\mathbf{B}$ is not, since the sources
  $-\mathbf u\,\nabla\cdot\mathbf B$ make it a non-conserved integral ([verification](./verification/seams/eglm-reflux)).
- `reflux_cadence = stage` corrects the coarse seam cells' residual at every stage from that stage's fluxes, so every
  stage advances them with the restricted fine fluxes. Both cadences conserve to round-off; `stage` keeps the order of
  the time integration where `step` leaves an $O(\Delta t)$ inconsistency, e.g. in the $E + W$ of self-gravity on AMR
  ([SV-10](./verification/self-gravity/amr-jeans)). Intra-realm 2:1 faces only.
- `reflux_policy = troubled` ([#68](https://github.com/szaghi/adam/issues/68)) corrects only the seam face cells flagged
  in some stage of the step, by the positivity limiter (a blended seam face) or by the WENO-5 sensor
  ($\min_k \omega_k/d_k < 0.2$ for density, normal velocity or pressure across the face). Elsewhere the coarse flux
  stays, so smooth regions keep the accuracy of the high-order seam operators at the cost of conservation there (Sod
  coarse-to-fine: mass drift $1.5\cdot10^{-7}$, shock unchanged). It lets `seam_restriction = lagrange6` with
  `seam_ghost_fill = quintic` keep sixth order across 2:1 seams (AO `euler-tq`), with a conservation drift of about
  $10^{-5}$ per period on the smooth vortex at N = 64. The default, `always`, conserves exactly.

**Keep shocks off the 2:1 seams.** A captured shock that crosses a 2:1 seam into finer cells leaves a defect behind it
(about 2 % of the jump in density, with an entropy defect of the same size) that does not shrink with the resolution.
No choice of seam operator removes it: restriction, coarse-to-fine fill and reflux move it by at most ±30 %
([verification](./verification/seams/design-record#the-shock-crossing-defect-is-a-capturing-error)). The evidence points to the start-up error of a captured shock
whose numerical structure is squeezed into finer cells. Refine ahead of the shocks instead: a gradient or Löhner marker
on density or pressure with a `buffer` of a few cells and a regrid `frequency` short enough that a shock cannot outrun
the refined region between two regrids (the standard AMR practice; the remedy itself is not measured).

### Runtime regridding

With `[amr] frequency = n > 0` ([#74](https://github.com/szaghi/adam/issues/74)), after every $n$-th step and before its
output, the realm regrids: up to `iters` sweeps, each one refreshing the ghost cells, combining the markers into one set
of flags (a block is refined when any marker asks for it, coarsened only when all agree, never below the base level),
and calling the library regrid (2:1 balance, prolongation, restriction, redistribution, maps). The distance function of
the immersed solids is recomputed, the new state is checked (density and pressure positive, fatal otherwise), and the
forest rebuilds the 2:1 flux register. The time step stays global (no subcycling). The FNL backend regrids by a host
round trip that moves the blocks in use only: a kernel packs them, transposed to the host layout, into a scratch buffer
that one contiguous copy moves ([#75](https://github.com/szaghi/adam/issues/75)); its log line adds the wall time.

The **Löhner marker** (Löhner 1987, mode 4) is the scale-free second-derivative estimator

$$
E = \sqrt{\frac{\sum_d \left(u_{+} - 2u + u_{-}\right)^2}{\sum_d \left(|u_{+} - u| + |u - u_{-}| +
\epsilon\,(|u_{+}| + 2|u| + |u_{-}|) + \delta\right)^2}} \in [0, 1],
$$

in the dimension-sum form of FLASH and PLUTO ($u_\pm$ the neighbours along $d$): about 0 where the variable is smooth on
the grid, about 1 at a jump. The `epsilon` term filters ripples small relative to the variable. On a variable that
vanishes in quiet regions it filters nothing, and round-off noise reads $E \approx 1$; the absolute `floor` $\delta$
(default 0) makes the variations well below it noise. A block takes the largest $E$ over its cells and `buffer` ghost
layers; it is refined above `refine_tol`, coarsened below `derefine_tol`, kept between.

The **Jeans marker** (mode 5, [#91](https://github.com/szaghi/adam/issues/91)) compares on every cell the Jeans length
$\lambda_J = \sqrt{\pi c_s^2/(G\rho)}$, $c_s^2 = \gamma p/\rho$ (magnetic support not counted), with the block spacing
$h$. A block is refined where some cell has $\lambda_J/h$ below `jeans_cells` (default 8; Truelove et al. 1997 ask for at
least 4), coarsened where every cell is above `jeans_cells_derefine` (default twice that, the hysteresis band of
Federrath et al. 2010), kept between. It reads no ghost cell, so it also shapes the initial grid
([SV-16](./verification/self-gravity/star-amr)). It needs self-gravity.

The **Kolmogorov marker** (mode 7, [#133](https://github.com/szaghi/adam/issues/133)) compares the spacing with the
local Kolmogorov length, $r = h/\eta$, $\eta = (\nu^3/\varepsilon)^{1/4}$, $\varepsilon = 2\nu\,S_d:S_d$ ($S_d$ the
deviatoric strain rate, $\nu = \mu(T)/\rho$ by the run's viscosity law, $h$ the geometric mean of the spacings over the
active axes): $r^2 = h^2|U'|/\nu$ in a pure shear, $r = h^+$ at a wall, $h^+/(\kappa y^+)^{1/4}$ in the log layer. A
block is refined where some cell has $r$ above `refine_tol`, coarsened where every cell is below `derefine_tol`
(`< refine_tol / 2`: $r$ halves across a level), kept between. The velocity gradient is the gradient marker's, so it
also shapes the initial grid (refining only there). It needs a viscosity. The formula and its limits are in the
[library input reference](/reference/library-input).

**Regridding transfers.** A derefined parent takes the mean of its children. A refined block's children are filled by
`[amr] regrid_prolongation`:

- `conservative` (FLUME's default): the parent plus monotonized-central slopes (van Leer 1977) times a quarter of a
  cell, one per refined axis, scaled by the largest $\phi \le 1$ that keeps every child within the parent's and its face
  neighbours' range (Barth & Jespersen 1989). The children average to the parent, so a regrid changes no conserved
  integral, a refine followed by a derefine returns the state exactly, a positive variable stays positive, and linear
  data are reproduced.
- `linear` (the library default): tensor interpolation, weights 1/4 and 3/4, second order but not conservative
  ([RG](./verification/runtime-amr/regrid-round-trip)).
- `conservative-state` ([#88](https://github.com/szaghi/adam/issues/88)): the children's mean stays on the parent, built
  from the tensor interpolation of whole coarse states, with one offset factor $\theta \le 1$ for the whole state, the
  largest that keeps every variable of every child within the range of the parent and its $3^d$ neighbours. It keeps
  the runtime-AMR collapse of an under-resolved star admissible where the default drains a cell to a negative pressure
  ([SV-15](./verification/self-gravity/star-amr)). It costs accuracy on smooth flow, since an extremum of any one
  variable flattens the children of every variable: the tracked vortex of AV misses its bound with it (L1 1.68 times
  the uniform fine run's, the bound 1.5).

All three read the parent's first ghost layer.

## Immersed boundary (Euler)

Static rigid solids (`[solids]`, `[solid_N]`, e.g. `definition = analytical_circle`) are imposed as inviscid walls:

1. a signed distance function $\phi$ marks the fluid and the solid cells;
2. the fluid state is extended into the solid by `n_eikonal` sweeps (default `ngc + 1`, at least `ngc`) of a
   first-order upwind extension along the surface normal $n = \nabla\phi/|\nabla\phi|$, $n\cdot\nabla q = 0$ (Jacobi sweeps:
   every increment is computed from the old state, so the result does not depend on the loop order or the thread count,
   and the CPU and FNL backends agree). The upwind weights are
   $w_d = 0.9\,(|g_d|/\Delta_d) / \sum_e (|g_e|/\Delta_e)$, $g$ the gradient of $\phi$ and $\Delta$ the cell spacing, so a
   sweep is the extension at pseudo-CFL 0.9 on any cell shape and involves no length
   ([#178](https://github.com/szaghi/adam/issues/178) 0.3); a cell inside several solids is extended and inverted by its
   owner only (the largest $\phi$);
3. the extended state is inverted into the mirror state of a slip wall (the normal velocity reversed);
4. the fluid cells cut by the surface use the cut spacing in the flux difference, and the solid cells are masked in the
   Runge–Kutta stages. The cut spacing of a fluid cell $c$ with a solid neighbour $s$ is
   $\Delta/2 - \phi_c\,\Delta/(\phi_s - \phi_c)$; the denominator is positive ($\phi_s > 0 > \phi_c$), so it carries no
   guard.

The solid surface can drive the AMR (the refined ring of the [shock-over-a-cylinder example](./verification/euler/shock-cylinder)).
`mhd-ideal` with solids is refused.

### FOSSIL solids

A solid can be an STL surface (3-D) or a curve (2-D) loaded by [FOSSIL](https://github.com/szaghi/FOSSIL)
(`definition = stl` / `curve`, [#170](https://github.com/szaghi/adam/issues/170)). Its $\phi$ is the exact signed
distance to the faceted wall, positive inside (FOSSIL's sign flipped), computed where it is read (decision D4):

- every block is classified by FOSSIL on its box of cell centres, ghosts included, inflated by the band radius
  $r_b = (n_{gc} + n_{eikonal} + 2)\,\Delta_b$ ($\Delta_b$ the block's largest cell spacing);
- a block cut by the wall, or within $r_b$ of it, gets the exact distance on every cell, ghosts included (one batched
  FOSSIL query per chunk of 64 blocks); a curve is queried on one plane of cells and copied along the null axis;
- every other block lies wholly on one side, at least $r_b$ from the wall: $\phi = \pm r_b$. The readers of $\phi$
  need only its sign there (the RK masks, the solid AMR marker) or read it only near the wall (the cut spacing, the
  eikonal extension, the inversion).

The queries map the cell centres into the body frame ($\mathbf{x}_{body} = (\mathbf{x} - \mathbf{t})/s$, keys
`translate_*` and `scale`) and scale the distance back; the surface is never moved. $\phi$ differs from the analytic
body's by at most the sagitta of the faceting (measured: $5.67\times10^{-4}$ against a sagitta of $5.69\times10^{-4}$ on
an icosphere, [FOSSIL geometry](./verification/euler/fossil-geometry), leg `phi`). The cost is that of the band: one
query is ~3.6 µs on one core (icosphere of 20480 facets), and $\phi$ is recomputed at the initial state, at a restart
and after every regrid.

**Wall normals.** The extension (step 2) and the inversion (step 3) of a FOSSIL solid use its exact wall normal, not a
central difference of $\phi$ (decision D3 of #170; the analytic solids keep the differences, so their results are
unchanged): the normal stored on every band cell is minus FOSSIL's outward pseudo-normal at the cell's foot point (into
the solid, the direction of $\nabla\phi$). A solid cell on a medial axis, where FOSSIL finds two feet at the same
distance (the symmetry line of a wedge), takes the bisector of the directions to its two feet, so a symmetric body keeps
symmetric normals whichever facet FOSSIL reports first. The capped blocks carry no normal (zero): their cells are skipped
by the extension and the inversion. The inversion skips every cell whose normal vanishes, analytic solids included: on
a medial axis of an analytic body (a circle centred on a cell centre of an exactly representable grid) the central
difference of $\phi$ is exactly zero, and the division wrote NaN into the momentum (#170, 2.3).

**FNL backend.** The FOSSIL queries run on the host (decision D8, step 3.1): after `compute_phi` (initial state,
restart, every regrid) $\phi$ and the normals are copied to the device by the same transposed copy, the normals stored
as `normal(3 s - 2 : 3 s, i, j, k, b)` on the host and `normal_gpu(b, i, j, k, 3 s - 2 : 3 s)` on the device. The
eikonal and inversion kernels of a FOSSIL solid read the stored normal (`compute_eikonal_dq_normal_dev`,
`invert_eikonal_q_normal_dev`), those of an analytic solid the central differences of $\phi$: the host selects the
kernel per solid, so no kernel branches on the solid's kind. The analytic inversion kernel has the same zero-modulus
guard as the host.

`[solids] fossil_device = .true.` (step 3.2, off by default) runs the distance queries of `compute_phi` on the device
through FOSSIL's `query_many_device` (the geometry is mapped once; the cell centres are staged from the host). The
medial-axis ties of the solid cells the extension reaches are a second `query_many_device` call on that subset, with
FOSSIL's tie outputs (`ambiguous`, `second_foot_points`, FOSSIL #119; step 3.3): until 3.3 they were a second host
query. The two paths are bitwise equal only when the host code is built
without FMA contraction (`test-ib-fossil-phi-fnl-nvf-nofma`): with the template's `-fast` the host's distances differ
from the device's by 1 ulp (4.4e-16 on the sphere of `test_ib_fossil_phi`), the normals are equal, and a FLUME run
differs from the host-query run at round-off (`shock-sphere-stl` and `shock-cylinder-curve` FNL within their goldens'
tolerance).

`compute_phi` of `test_ib_fossil_phi` (two whole block levels; the sphere: an icosphere STL, 345 band blocks of 8³ cells
and 231 capped; the circle: a 256-gon curve, 45 band blocks), host queries against device queries, one rank, three runs
each (medooza job 1371848):

| GPU | Build | Sphere: host → device | Circle: host → device | Device vs host |
|---|---|---|---|---|
| A30 | template (`-fast`) | 11.7 s → 1.87 s (6.2×) | 0.014 s → 0.0075 s (1.9×) | φ 1 ulp (4.4e-16), normals equal |
| A30 | host `-Mnofma` | 13.5 s → 2.05 s (6.6×) | 0.015 s → 0.0076 s (1.9×) | bitwise |
| RTX 4070 (WSL, not a benchmark) | template | 6.9 s → 1.3 s (5.2×) | 1.4× | φ 1 ulp, normals equal |

The device traversal pays where the queries dominate (a 3-D surface); on a curve the staging of the points takes as long
as the queries.

The regrid itself, in a runtime-AMR run: the Album fig. 259 setup (`--base --n-eikonal 4 --limiter`, a cone-cylinder
STL) on one A30, 200 steps with a regrid every 10, the forest's regrid timer (`ADAM_SEAM_TIMING=1`), medooza job
1372932:

| Finest level | Regrid timer, host → device | Per grid-changing regrid | Run wall time |
|---|---|---|---|
| 3 (50 blocks) | 8.38 s → 4.16 s (2.0×) | 3.2 s → 1.1 s (2.9×) | 145 s → 112 s |
| 4 (162–239 blocks) | 87.06 s → 34.46 s (2.5×) | 10.2 s → 3.6 s (2.8×) | 438 s → 370 s (−16 %) |

The rest of a regrid (marking, the device↔host copies, [#149](https://github.com/szaghi/adam/issues/149)) does not
change with the queries.

With the ties on the device too (step 3.3; FOSSIL `b82eab7`), the same setup, three alternated warmed pairs per level
after one warm-up each (medooza job 1373500, one A30), against the host tie search of the same FOSSIL:

| Finest level | Regrid timer, host ties → device ties | Paired saving (2 MAD) | Run wall time |
|---|---|---|---|
| 3 | 4.115 s → 3.568 s | 0.549 s, −13.3 % (0.017 s) | 108.9 s → 107.6–109.0 s (−1.0 %, one device run disturbed: 125.6 s) |
| 4 | 33.82 s → 23.80 s | 10.09 s, −29.8 % (0.081 s) | 359.0 s → 347.9 s (−3.1 %) |

The tie outputs are the host's: `test_ib_fossil_phi` (no-FMA host build) compares φ and the normals of the two paths on
an icosphere, an N-gon, a wedge (ties on its symmetry line) and a cone, 0 mismatches on each; a FLUME run of
`shock-sphere-stl` and of `shock-cylinder-curve` with `fossil_device` gives the same checkpoints bit for bit with the
host tie search and with the device one (`regression-ab.sh`). With the ties, `compute_phi` of the test's sphere takes
0.200 s on the device against 13.30 s on the host.

The default stays the host path: the device's distances differ from the host's by 1 ulp under
`-fast`, so switching it would move the FNL goldens of the FOSSIL cases at round-off. The Album's production runs
(figs. 257–261) set `fossil_device = .true.`.

### Sharp closure (`[solids] closure = silw`)

The new simplified inverse Lax–Wendroff closure (SILW) of Liu, Li, Cheng, Jiang, Shu, Zhang (2024)
([#178](https://github.com/szaghi/adam/issues/178), the method in [#64](https://github.com/szaghi/adam/issues/64)
§4), the default since #178 3.4 where it runs: Euler slip walls (`[solid_N] wall = slip`), the inviscid Euler equations, SSP-33 or SSP-54, the CPU and FNL backends (the FNL fill since #178 4.1: one device thread per ghost point, the same two passes; on an A30 it is the costliest part of a stage, 88 % of the device time of a 32³ sphere where the legacy sweeps take 3 %: [performance](./performance#the-sharp-immersed-boundary-closure-on-an-a30); the conservative wall fluxes `silw_conservative` stay CPU-only and stop an FNL run); elsewhere, or where its point sets are incomplete (checked before the first time step), `[solids] closure` falls back to `legacy` with a note, and `closure = legacy` selects the extension sweeps anywhere. Every solid cell within `ngc`
cells, along an axis, of a fluid cell is a ghost point; its value comes from the wall, not from a mirror:

1. **Wall point and clouds** (`adam_ib_points_object`): the foot point $P_a$ on the wall and the normal $n$ into the
   solid (exact for the analytic solids, FOSSIL's for STL and curves), a cloud of fluid cells within $5h$ of $P_a$ on the
   fluid side of the tangent plane, grown until a degree-4 least-squares fit has full rank, and the weights of 11
   functionals of that fit (values along $-n$ at $P_j = P_a - jhn$, $j = 0..4$; tangential derivatives at $P_a$; values
   at the auxiliary points $A_k = P_a - k\alpha\delta n$, $\delta$ the cell diagonal, $\alpha$ = `silw_alpha`), built at
   every change of $\phi$. Cloud cells on other ranks are gathered once per fill. A ghost point inside a FOSSIL solid
   on the bisector of a convex edge or vertex is equidistant from two faces: it takes the edge point along the bisector
   of the directions to its two feet, and the bisector as its normal (`convex_edge_foot`, built from sums only, so
   mirror-image points get mirror-image feet; with the query's own foot, which depends on the facet order, a 256-gon
   cylinder was $10^{-2}$ asymmetric, #178 3.4). Feet in opposite directions (a thin solid) stop the build, or, under
   the default closure, make the run take `legacy`.
2. **Wall state** (wall frame, $\hat U = (\rho, m\cdot n, m\cdot t_1, m\cdot t_2, E)$): the samples are extrapolated to the
   wall, the left eigenvectors frozen there; with $u_n = 0$ only the family $u_n - a$ enters the fluid, so
   $U^*(0)$ solves $m\cdot n = 0$ and $l_j\cdot U = V_{j,\mathrm{ext}}$, $j = 2..5$; its normal derivative solves the
   normal momentum equation at the static wall, $a_2\cdot\partial_{\hat x}U = -\partial_{t_1}(m_n m_{t_1}/\rho) -
   \partial_{t_2}(m_n m_{t_2}/\rho)$ (the tangential derivatives of the fit along the straight tangents: the curvature
   enters through them, no $\kappa$ is formed), and $l_j\cdot\partial_{\hat x}U = \partial_{\hat x}V_{j,\mathrm{ext}}$.
3. **Ghost value**: per component the degree-4 polynomial through $U^*(0)$, its normal derivative and the auxiliary
   values (Liu et al. 2024, Algorithm 2), at the ghost point; a convex blend towards $U^*(0)$ where density or pressure
   would fall below 0.1 of the wall's, or the wave speed $|u| + c$ rise above twice the largest of the cloud
   (`SPEED_CAP`); rotated back. A wall state faster than that bound takes the fallback (the mean of the cloud with
   $m\cdot n = 0$, counted in the run's `silw_fallbacks`). The cut spacing is not used.

   The speed bound keeps the positivity limiter's first-order backbone admissible: the backbone of a fluid cell takes
   the Lax–Friedrichs flux with its ghost neighbour and reads the ghost's wave speed, which the time step (fluid cells
   only) does not count. On smooth flow it never acts ([Mach 3 cylinder](./verification/euler/ib-slip-cylinder);
   [#178 R-4](https://github.com/szaghi/adam/issues/178#issuecomment-7779797441)).
4. **Two passes**: every ghost value is computed first, then written into the solid cells, so no fill reads another's
   result whatever the order of the ghost points (the clouds hold fluid cells only; the device port fills them all at
   once, where one pass would race, MFC #1901). The flux split then reads the ghost values like any cell: its
   Lax–Friedrichs speed and $F(\hat U_g)$ are those of the filled state (#64 §4.2, ghost fluxes).

`silw_extrapolation` selects the extrapolation weights:
- `linear`: the degree-4 interpolant of the samples, fifth order on smooth walls, unstable at a bow shock;
- `mr-weno`: the multi-resolution WENO weights of Lu, Shu, Tan, Zhang 2021, on the samples divided by their largest
  magnitude (free of units); first order on smooth walls with strong gradients;
- `hybrid` (the default): the linear weights, unless one of two tests flags the ghost point's five samples along the
  normal, then the MR-WENO ones. The ILW papers do the same: Lagrange or least squares where the solution is smooth,
  the WENO-type weights only near shocks (Ding, Shu, Zhang 2020; Lu et al. 2021, Remark 2.3).

The hybrid's first test is the TENO-based discontinuity indicator of Fu (2019b) on the samples of density and of total
energy, from SETH (`seth_sensor_teno_5`). It uses WENO-5's three candidates $\{0,1,2\}$, $\{1,2,3\}$, $\{2,3,4\}$, each
with its Jiang–Shu indicator $\beta_k$ on the middle sample:

$$\gamma_k = (\beta_k + \varepsilon)^{-q},\qquad \chi_k = \frac{\gamma_k}{\sum_l \gamma_l},$$

with Fu's 1-D values $q$ = 6, $\varepsilon$ = 10⁻⁴; the point is flagged when some $\chi_k < C_T$ = 5·10⁻⁴. The samples
are divided by their largest magnitude, because the published $\varepsilon$ is absolute (#49). The second test flags
the steep near-vacuum expansions the indicator calls smooth: the density or the pressure of the samples spans more than
a ratio of 4, or a sample is inadmissible. Neither test fires on the supersonic vortex, where the closure keeps its
fifth order; runs print the fills that took the nonlinear weights (`silw_switches`) next to the fallbacks, and
`ADAM_SILW_SWITCH_STEPS` writes them per ghost point at the listed steps. The tests' effect is shown on the
[Mach 3 cylinder](./verification/euler/ib-slip-cylinder).

**Conservation at the wall** (`silw_conservative`, opt-in). The fluid cells' fluxes on the faces they share with
solid cells come from the ghost values, and the staircase of those faces lets a little mass and energy through the
wall. The leak converges with the closure's order on the [supersonic vortex](./verification/euler/annulus-vortex)
and is about 0.1 % of the stream on the [Mach 3 cylinder](./verification/euler/ib-slip-cylinder). With
`silw_conservative = .true.` the fluxes of these wall faces are corrected at every stage, before the positivity
limiter, after the wall treatment of Ding, Shu and Zhang (2020, sections 2.1 and 2.3): mass and energy fluxes, never
momentum, the defect spread in proportion to the local flux magnitudes. For each body $b$, over its wall faces $f$
(owned by the block of the fluid cell; $\sigma_f = +1$ when the fluid cell is the lower one):

$$R_b = \sum_f \sigma_f F_f A_f,\qquad S_b = \sum_f |F_f| A_f,\qquad F_f \leftarrow F_f - \sigma_f\,|F_f|\,\frac{R_b}{S_b},$$

so the net outflow is zero for both components (one reduction over the ranks per stage). Unlike the paper the conserved
total is the staircase one, $\sum q\,V$ over the fluid cells, and the defect is spread over the whole body. A body whose
wall reaches a non-periodic domain face is skipped and reported: its staircase is open, and correcting it would break
free-stream preservation. The correction is exact where the limiter leaves the wall faces alone; it is not the default
because on the Mach 3 cylinder the limiter's faces leak again and the body-wide spread moves the bow shock
([the measurements](./verification/euler/ib-slip-cylinder); the variants tried, in the
[#178 3.6 report](https://github.com/szaghi/adam/issues/178#issuecomment-7818722257)). Runs print the largest corrected
relative defect $|R_b|/S_b$ at the end.

**Stability.** The closure is stable for every cut fraction when $\alpha$ lies in a window that depends on the
integrator and the CFL number (the 1-D eigenvalue analysis of `src/tests/flume/unit/silw/`, which reproduces Liu et al.
2024, Tables 2.1–2.4, and Li, Shu, Zhang 2017, Tables 3.2–3.3): fifth-order upwind interior, two PDE-derived terms,

| Integrator | CFL | stable $\alpha$ window |
|---|---|---|
| SSP-33 | 1.43 (the paper's) | [0.919, 5.115] |
| SSP-33 | 1.435 (its limit) | [0.928, 5.070] |
| SSP-33 | 0.8 | [0.634, 10] |
| SSP-54 | 0.8 | [0.508, 10] |
| SSP-54 | 1.99 (its limit) | [1.028, 10] |
| Euler, SSP-22 | any | the interior itself is unstable |

`silw_alpha` (default 1.25) must lie in [0.93, 5.07]; the closure refuses forward Euler and SSP-22 (decision D9).

**What reads the solid cells** (#178 3.2, decision D5). Under the sharp closure the solid cells next to the fluid hold
the closure's ghost values and the deeper ones data no fluid stencil reads. The flux difference uses the full cell
spacing (the cut spacing of the legacy closure would count the wall offset twice), the time step's largest signal
speed is taken over the fluid cells only, and the positivity limiter neither limits nor counts a solid cell (factor 1:
a face between a fluid and a solid cell takes the fluid cell's factor). With the dissipative terms the closure runs only
at isothermal no-slip walls (below); slip walls stay inviscid and stop a viscous run. On a faceted FOSSIL
body a ghost point near a convex edge has two closest facets; it takes one of them (both are closest wall points), and
only a ghost point between the two faces of a thin solid stops the run ([library](../../developer/library)).


### Isothermal no-slip walls of the sharp closure

`[solid_N] wall = no-slip-isothermal` with `wall_temperature` ([#178](https://github.com/szaghi/adam/issues/178) 6.1;
CPU, the device port is 6.5) is the inverse Lax-Wendroff wall of Liu, Jiang, Shu, Zhang and Zhang (2023, section 3,
their eqs. 3.11-3.18). It is generalised here to three dimensions and to the code's dimensional variables ($p = \rho
R T$, $c^2 = \gamma R T$; the paper's $1/Re$ and $\gamma/(Pr\,Re)$ are $\mu$ and $\kappa/c_v$). In the frame of the wall
($\hat x$ along $n$ into the solid, $\hat y = t_1$, $\hat z = t_2$) the primitive state $\hat U = (\rho, \hat u, \hat v,
\hat w, T)$ of a ghost point at distance $d$ from its foot $P_a$ is the Taylor polynomial $\hat U^{*(0)} + d\,\hat
U^{*(1)} + \tfrac{d^2}{2}\hat U^{*(2)}$ (third order):

- $\hat U^{*(0)}$: the wall's velocity and temperature. The density comes from the acoustic family that reaches the
  wall from the fluid, frozen at the extrapolated wall state $\hat U_e$:
  $\rho^* = \rho_e\,(2T_e - T_b + c_e(\hat u_e - \hat u_b)/R)/T_e$ (eq. 3.16; three dimensions add nothing, the tangential
  velocities do not enter the family).
- $\hat U^{*(1)}$: the normal momentum equation at the wall,
  $R(T_b\rho_{\hat x} + \rho^* T_{\hat x}) = -\rho^* D\hat u_b/Dt + \mu(\tfrac43\hat u_{\hat x\hat x} + \hat u_{\hat y\hat y}
  + \hat u_{\hat z\hat z} + \tfrac13\hat v_{\hat x\hat y} + \tfrac13\hat w_{\hat x\hat z})$.
  The four other families ($\hat u + c$, the entropy family, two shears) come from the extrapolation. The result is
  blended with the extrapolated derivative by $w = c^2h^2/(c^2h^2 + 9\varepsilon^2)$,
  $\varepsilon = \max(\tfrac{4\mu}{3\rho}, \tfrac{\mu}{\rho}, \tfrac{\kappa}{\rho c_v})$ (eq. 3.17, Lu et al. 2016's blend:
  the inverse Lax-Wendroff value where convection dominates).
- $\hat U^{*(2)}$: the density extrapolated, since continuity has no diffusion. The velocities and the temperature come
  from the momentum and energy equations solved for their second normal derivatives, with the three-dimensional
  dissipation $\Phi$. Each is blended the other way (eq. 3.18,
  $\varepsilon_j = (0, \tfrac{4\mu}{3\rho}, \tfrac{\mu}{\rho}, \tfrac{\mu}{\rho}, \tfrac{\kappa}{\rho c_v})$: the inverse
  Lax-Wendroff value where diffusion dominates).

The extrapolated value, gradient and second derivatives at $P_a$ come from the clouds' degree-4 fit of the primitive
state. With an isothermal wall the point sets also build seven more functionals per ghost point (a separate weight array,
so the slip wall's are unchanged): $\partial_n$ and the six second derivatives in $(n, t_1, t_2)$. The blend's $h$ is the
cell diagonal. One ghost state serves the WENO and the viscous stencils. The tangential derivatives are taken along the
straight tangent lines, so the wall's curvature enters through them. An inadmissible extrapolated state or ghost value
takes the wall state (counted in `silw_fallbacks`).

Limits:
- every wall of the run is isothermal: a slip wall in a viscous run stops it;
- the viscosity and the conductivity are on, with the constant viscosity law: the closure's equations take $\mu$ and
  $\kappa$ constant, and the power and Sutherland laws stop the run;
- the walls are static ($\hat u_b = 0$; moving walls are a later step);
- the legacy closure has no isothermal wall, so a run where the sharp closure cannot run stops instead of falling back.

The library (`adam_flume_silw_ns_library`) is checked against plane Couette flow, an exact compressible solution: its
derivatives are reproduced to round-off and the ghost values converge at third order (`test-flume-silw-ns-gnu`). The
wall in a run is checked on conduction between the IV-0 annulus walls
([verification](./verification/dissipative/ib-noslip-conduction)).

### Conservation monitors of the solids

With `[solids] conservation_history = .true.` ([#178](https://github.com/szaghi/adam/issues/178) 5.1; the method in
[#64](https://github.com/szaghi/adam/issues/64) §4.6) FLUME writes `<output_basename>-ib_conservation.dat`, one row per
step (the first row is the start: the committed state at the run's first stage, before any fill):

- $M_h = \sum_c \alpha_c \rho_c V_c$, the fluid mass with the exact fluid fractions $\alpha_c$ of the cells
  (`adam_ib_fractions_library`: exact for analytic circles and rectangles and for FOSSIL curves, the polygon clipped by
  the cell; slices of exact disc areas by Gauss–Legendre for spheres, about $10^{-10}$ of a cell; a FOSSIL surface has
  no exact fractions yet and takes 0 or 1 from the sign of $\phi$, flagged in the header);
- $B$, the mass out of the non-periodic domain faces next to fluid cells, and $L_h(s)$, the mass the wall faces of
  solid $s$ let into it (the faces between a fluid and a solid cell, the stage fluxes weighted by the stages' Butcher
  weights times $\Delta t$: what the flux difference applies);
- the budget defect $D_h = M_h(t) - M_h(0) + B$, written as $D_h/M_h(0)$: zero for an exactly conservative wall;
- the staircase identity $(M_c - M_c(0) + B + \sum_s L_h(s))/M_c(0)$, $M_c$ the mass of the cells with $\phi \le 0$
  (those the flux difference updates): round-off under the sharp closure on grids without 2:1 seams (the legacy
  closure's cut spacing breaks it), the check that $L_h$ is the sum of the face fluxes. On the refined ring of the
  shock-cylinder it reaches $10^{-2}$ with either closure while the total over every cell matches the domain faces
  exactly: across the 2:1 seams the fluid cells exchange mass that is not the sum of their face fluxes (open, #178 5.1);
  the monitors' $D_h$ on refined grids includes it.

`conservation_tol` bounds $|D_h|/M_h(0)$ (a warning, or a stop with `conservation_error`). The monitors change no result
(every golden is bitwise with them off). $M_h$ also counts the cut cells whose centre is in the solid, at the sharp
closure's ghost values: the monitors run the closure's fill on the committed state and keep its values apart (one
more fill and gather per row, no scatter; the fill counters do not move). The committed state's own solid cells keep their initial values, because the fills write
the stages' states. Counted at those values, a shock that raises the wall density would read as lost mass. Until #178
5.3 the monitors did count them so (11 % of the $D_h$ of the shock-cylinder at $h$ = 1/64, 19 % at 1/128).
Under `closure = legacy` they are the committed state's. So $D_h$ includes how the closure's ghost values differ from
the fluid they stand for, which converges with the wall order; #178 5.2 measures it.

## Multi-realm runs

A forest manifest glues several realms, each with its own input file, through inter-realm seams (mirror coupling of
blocks of the same resolution). The seam ghosts are filled from the peer realm at every Runge–Kutta stage
(`stage_coincident`) or once per step (`end_of_step`); the union of a split problem is bitwise equal to the
single-realm run (verification `multirealm/`).

## Output and diagnostics

Checkpoints are XH5F files (one HDF5 file per rank plus an XDMF description readable by ParaView), written every
`it_save` steps, with optional slices, residual and conservation histories, and restart files. MHD adds the div(B)
history `<basename>-divb_history.dat` (`it time max_divb l1_divb seam_max_divb`, plus the D_flux columns with
`[diagnostics] divb_flux`) and the `divb_tol` monitor, on the normalised D_flux `max h|D_flux| / max|B|`
([#68](https://github.com/szaghi/adam/issues/68)). D_flux is the divergence the cleaning acts on: that of the interface
normal field $B_n = F_\psi/s$ read from the scheme's own $\psi$ face fluxes ($s = c_h^2$ GLM, $c_h$ EGLM), the coarse
2:1 faces taking the fine fluxes, so its integral over a composite periodic domain is round-off. Each history row costs
one residual evaluation of the committed state. The derived output fields are defined in the
[input reference](./input#derived-output-fields).

## References

- Ascher U. M., Ruuth S. J., Spiteri R. J. (1997), Implicit-explicit Runge-Kutta methods for time-dependent partial
  differential equations, *Appl. Numer. Math.* 25, 151–167.
- Barth T. J., Jespersen D. C. (1989), The design and application of upwind schemes on unstructured meshes,
  AIAA paper 89-0366.
- Batten P. et al. (1997), On the choice of wavespeeds for the HLLC Riemann solver, *SIAM J. Sci. Comput.* 18, 1553–1570.
- Berger M. J., Colella P. (1989), Local adaptive mesh refinement for shock hydrodynamics, *J. Comput. Phys.* 82, 64–84.
- Chen Y., Tóth G., Gombosi T. I. (2016), A fifth-order finite difference scheme for hyperbolic equations on
  block-adaptive curvilinear grids, *J. Comput. Phys.* 305, 604–621.
- Chen Z., Huang X., Ren Y.-X., Zhou M. (2022), General low-dissipation shock-capturing schemes using the
  anti-dissipation pressure correction, *AIAA J.* 60, 1460–1474.
- Christlieb A. J., Liu Y., Tang Q., Xu Z. (2015), Positivity-preserving finite difference weighted ENO schemes with
  constrained transport for ideal magnetohydrodynamic equations, *SIAM J. Sci. Comput.* 37, A1825–A1845,
  doi:10.1137/140971208.
- Don W. S., Li R., Wang B.-S., Wang Y. H. (2022), A novel and robust scale-invariant WENO scheme for hyperbolic
  conservation laws, *J. Comput. Phys.* 448, 110724.
- Einfeldt B. et al. (1991), On Godunov-type methods near low densities, *J. Comput. Phys.* 92, 273–295.
- Fjordholm U. S., Mishra S., Tadmor E. (2011), Well-balanced and energy stable schemes for the shallow water
  equations with discontinuous topography, *J. Comput. Phys.* 230, 5587–5609, doi:10.1016/j.jcp.2011.03.042.
- Federrath C., Banerjee R., Clark P. C., Klessen R. S. (2010), Modeling collapse and accretion in turbulent gas
  clouds: implementation and comparison of sink particles in AMR and SPH, *ApJ* 713, 269–290,
  doi:10.1088/0004-637X/713/1/269.
- Fu L., Hu X. Y., Adams N. A. (2016), A family of high-order targeted ENO schemes for compressible-fluid simulations,
  *J. Comput. Phys.* 305, 333–359, doi:10.1016/j.jcp.2015.10.037.
- Fu L. (2019), A hybrid method with TENO based discontinuity indicator for hyperbolic conservation laws,
  *Commun. Comput. Phys.* 26, 973–1007.
- Hockney R. W., Eastwood J. W. (1988), *Computer Simulation Using Particles*, Adam Hilger, Bristol.
- Jiang G.-S., Shu C.-W. (1996), Efficient implementation of weighted ENO schemes, *J. Comput. Phys.* 126, 202–228.
- Kennedy C. A., Carpenter M. H. (2003), Additive Runge-Kutta schemes for convection-diffusion-reaction equations,
  *Appl. Numer. Math.* 44, 139–181.
- Klemp J. B., Dudhia J., Hassiotis A. D. (2008), An upper gravity-wave absorbing layer for NWP applications,
  *Mon. Wea. Rev.* 136, 3987–4004.
- Liu S., Jiang Y., Shu C.-W., Zhang M., Zhang S. (2023), A high order moving boundary treatment for
  convection-diffusion equations, *J. Comput. Phys.* 473, 111752, doi:10.1016/j.jcp.2022.111752.
- Löhner R. (1987), An adaptive finite element scheme for transient problems in CFD, *Comput. Methods Appl. Mech.
  Engrg.* 61, 323–338.
- Lu J., Fang J., Tan S., Shu C.-W., Zhang M. (2016), Inverse Lax-Wendroff procedure for numerical boundary conditions
  of convection-diffusion equations, *J. Comput. Phys.* 317, 276-300, doi:10.1016/j.jcp.2016.04.059.
- Miyoshi T., Kusano K. (2005), A multi-state HLL approximate Riemann solver for ideal MHD, *J. Comput. Phys.* 208, 315–344.
- Shu C.-W., Osher S. (1989), Efficient implementation of essentially non-oscillatory shock-capturing schemes II,
  *J. Comput. Phys.* 83, 32–78.
- Thornber B., Mosedale A., Drikakis D., Youngs D., Williams R. J. R. (2008), An improved reconstruction method for
  compressible flows with low Mach number features, *J. Comput. Phys.* 227, 4873–4894.
- Toro E. F., Spruce M., Speares W. (1994), Restoration of the contact surface in the HLL-Riemann solver,
  *Shock Waves* 4, 25–34.
- Townsend R. H. D. (2009), An exact integration scheme for radiative cooling in hydrodynamical simulations, *ApJS*
  181, 391–397, doi:10.1088/0067-0049/181/2/391.
- Truelove J. K., Klein R. I., McKee C. F., Holliman J. H. II, Howell L. H., Greenough J. A. (1997), The Jeans
  condition: a new constraint on spatial resolution in simulations of isothermal self-gravitational
  hydrodynamics, *ApJ* 489, L179–L183, doi:10.1086/310975.
- Tóth G., Roe P. L. (2002), Divergence- and curl-preserving prolongation and restriction formulas,
  *J. Comput. Phys.* 180, 736–750.
- van Leer B. (1977), Towards the ultimate conservative difference scheme. IV. A new approach to numerical
  convection, *J. Comput. Phys.* 23, 276–299.
- Wintermeyer N., Winters A. R., Gassner G. J., Kopriva D. A. (2017), An entropy stable nodal discontinuous Galerkin
  method for the two dimensional shallow water equations on unstructured curvilinear meshes with discontinuous
  bathymetry, *J. Comput. Phys.* 340, 200–242, doi:10.1016/j.jcp.2017.03.036.
- Wu K. (2018), doi:10.1137/18M1168017; Wu K., Shu C.-W. (2018), doi:10.1137/18M1168042: positivity of the first-order
  and high-order schemes for ideal MHD with the Godunov–Powell source.
- Xu Z. (2014), Parametrized maximum principle preserving flux limiters for high order schemes solving hyperbolic
  conservation laws, *Math. Comp.* 83, 2213–2238, doi:10.1090/S0025-5718-2013-02788-3.
- Zhang X. (2017), On positivity-preserving high order discontinuous Galerkin schemes for compressible
  Navier–Stokes equations, *J. Comput. Phys.* 328, 301–343.
- Zhang X., Shu C.-W. (2012), Positivity-preserving high order finite difference WENO schemes for compressible Euler
  equations, *J. Comput. Phys.* 231, 2245–2258, doi:10.1016/j.jcp.2011.11.020.
