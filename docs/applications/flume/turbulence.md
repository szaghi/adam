# Turbulence

FLUME runs large-eddy simulations of compressible wall-bounded and free turbulence
([#119](https://github.com/szaghi/adam/issues/119)) with these pieces:

| Piece | Selected by | Section |
|---|---|---|
| Algebraic subgrid-scale models (Vreman, WALE, Sigma) | `[turbulence] sgs_model` | [Subgrid-scale models](#subgrid-scale-models) |
| Kinetic-energy-preserving central flux away from shocks | `[numerics] scheme_space = hybrid-kep-weno` | [Hybrid central/WENO](#hybrid-central-weno) |
| Impermeable no-slip walls | `wall-noslip`, `wall-isothermal` faces | [Closed inviscid fluxes](#no-slip-walls-closed-inviscid-fluxes) |
| Equilibrium and inverse-transformation wall models | `wall-modelled` faces | [Wall model](#wall-model) |
| Turbulent boundary-layer inflow | `inflow-digital-filter` faces | [Digital-filter inflow](#digital-filter-inflow) |
| Turbulent boundary-layer inflow from the layer itself | `inflow-recycling` faces | [Recycling-rescaling inflow](#recycling-rescaling-inflow) |
| Constant mass flow in a periodic channel | `[forcing] type = mass-flow` | [Mass-flow forcing](#mass-flow-forcing) |
| Kinetic-energy budget and wall histories | `[diagnostics]` | [Diagnostics](#turbulence-diagnostics) |

All of them are Euler only (`euler`, and `euler-de` where stated); MHD is refused. The keys are in the
[input reference](./input); the results are on the [turbulence verification page](./verification/turbulence/).

## Subgrid-scale models

`[turbulence] sgs_model` ([input](./input#turbulence-optional-algebraic-subgrid-scale-model)) adds an eddy viscosity
$\mu_t = \rho\nu_t$ to the [dissipative fluxes](./numerics#dissipative-fluxes-navier–stokes). $\mathbf{g}$ is the velocity
gradient and $\Delta$ the geometric mean of the active steps of the block:

| Model | $\nu_t$ | Vanishes in |
|---|---|---|
| Vreman (2004) | $c\sqrt{B_\beta/(\alpha_{ij}\alpha_{ij})}$, $\alpha_{ij} = \partial_i u_j$, $\beta_{ij} = \sum_m \Delta_m^2 \alpha_{mi}\alpha_{mj}$ | $\alpha_{ij}$ of rank 1, pure shear among them |
| WALE (Nicoud & Ducros 1999) | $(c\Delta)^2 (S^d_{ij}S^d_{ij})^{3/2} / \left((S_{ij}S_{ij})^{5/2} + (S^d_{ij}S^d_{ij})^{5/4}\right)$ | pure shear |
| Sigma (Nicoud et al. 2011) | $(c\Delta)^2 \varsigma_3(\varsigma_1-\varsigma_2)(\varsigma_2-\varsigma_3)/\varsigma_1^2$, $\varsigma_i$ the singular values of $\mathbf{g}$ | pure shear, 2-D flow, solid rotation |

The model constants are taken from other discretisations and are not calibrated on WENO.

**Where it enters.** $\nu_t$ is computed once per stage from the auxiliary variables with 2nd-order central gradients,
on the interior cells and 2 ghost layers, since the fluxes read it up to the second ghost. The dissipative kernels then
add $\tau$ and the heat flux with $\mu = \mu_t$ and $k = \mu_t c_p/Pr_t$ on top of the molecular ones; the flux is linear
in both. The face value is the mean of the two cells, which cannot go negative where a 4-point interpolant could; the
4th-order correction takes the cell value. The isotropic part of the subgrid stress is dropped. The reflux and the
inter-realm register see the total flux, so conservation is unchanged.

**Time step.** The largest $2\max(4/3, \gamma/Pr_t)\,\nu_t\sum_d 1/\Delta x_d^2$ of the domain is added to the limit of
every cell. It is an over-estimate, independent of the partition, taken from the committed state of the previous step;
the growth of $\nu_t$ during a step is not bounded.

**Limits.** $\Delta$ is per block, so $\mu_t$ jumps at a 2:1 face. The first time step of a multi-realm run takes its
limit from seam ghosts that are not filled yet. A model counts as a dissipative term: the positivity limiter and
immersed solids are refused with it.

## Hybrid central/WENO

`scheme_space = hybrid-kep-weno` ([input](./input#numerics)) computes the WENO flux splitting as `weno` does, then
replaces the flux with a non-dissipative one at the faces away from shocks.

**Sensor.** Ducros et al. (1999), per cell from 2nd-order central velocity gradients:
$\Psi = \theta^2 / (\theta^2 + |\boldsymbol\omega|^2 + \varepsilon)$, $\varepsilon = 10^{-8}(a/\Delta x_\min)^2$
(`hybrid_floor`, not calibrated). A cell is also flagged where the relative density jump across it exceeds
`hybrid_jump` (0.1, not calibrated), because the Ducros ratio is zero at a contact. Under hydrostatic balance
(`[gravity] equilibrium = atmosphere`, [#186](https://github.com/szaghi/adam/issues/186) 2.2), the background density
stratification can exceed `hybrid_jump` across a single vertical cell even at rest; the jump override therefore measures
the perturbation difference against the denominator of the full density,

$$
\frac{|(\rho_{i+1} - \rho_{\mathrm{eq},i+1}) - (\rho_{i-1} - \rho_{\mathrm{eq},i-1})|}{\rho_{i+1} + \rho_{i-1}} > \texttt{hybrid\_jump},
$$

where $\rho_{\mathrm{eq}}$ is captured directly from the ghost-filled equilibrium state during
`refresh_equilibrium_residual` (`rho_eq`, `rho_eq_gpu`, one field slot). A resting isothermal or polytropic atmosphere
spanning 5+ pressure decades then evaluates to $\rho - \rho_{\mathrm{eq}} = 0$ on interior, `hydrostatic`-BC, and 2:1 AMR
seam ghost cells alike ($100\,\%$ non-skin central faces, $100$-step hydrostatic residual $0.0$), while sharp density or
pressure perturbations remain locally flagged. A face takes the central flux when $\Psi <$ `hybrid_threshold` (0.2) in
the 4 cells $-1\ldots2$ along its direction.

**Central flux.** 6th-order, kinetic-energy- and pressure-equilibrium-preserving, in the conservative form of Pirozzoli
(2011) with the two-point flux of Shima et al. (2021), $\langle a\rangle = (a_l+a_r)/2$:

$$
F_{i+1/2} = 2\sum_{l=1}^{3} a_l \sum_{m=0}^{l-1} f(i-m,\,i-m+l),\quad a = (3/4,\,-3/20,\,1/60),
$$
$$
f^\rho = \langle\rho\rangle\langle u_n\rangle,\quad f^{\rho u_i} = \langle\rho\rangle\langle u_n\rangle\langle u_i\rangle + \langle p\rangle\delta_{ni},\quad f^{E} = \langle\rho\rangle\langle u_n\rangle\frac{\mathbf{u}_l\cdot\mathbf{u}_r}{2} + \frac{\langle p\rangle\langle u_n\rangle}{\gamma-1} + \frac{u_{n,l}p_r+u_{n,r}p_l}{2}.
$$

The flux and the Ducros ratio are [SETH](https://github.com/szaghi/SETH)'s `seth_keep_pe6` and `seth_ducros`
([#139](https://github.com/szaghi/adam/issues/139) S3c, bitwise the former FLUME routines); the density-jump override is
FLUME's, applied after the ratio.

Each face holds one flux, so conservation holds whichever kernel set it. Cost: on both the CPU and FNL backends the
1-component sensor (`psi`, `psi_gpu`, `fields_number` overhead $+1$) is computed before the face kernels and, for the
Euler model (`MODEL_EULER`, with or without external gravity), the WENO face kernel skips every face that the central
overwrite writes afterwards through the shared predicate `is_central_face` / `is_central_face_dev`
([#175](https://github.com/szaghi/adam/issues/175) 3.3, [#186](https://github.com/szaghi/adam/issues/186) 2.2). The
central overwrite runs before `close_noslip_fluxes` and `compute_gravity_correction`, so the fourth-order gravity energy
correction reads the final hybrid face mass fluxes on $0\ldots n_d$ while its hybrid edge kernel
(`add_gravity_edge_correction_hybrid`, `add_gravity_edge_correction_hybrid_dev`, requiring `ngc >= max(S, 3) + 1` so the
sensor reaches 3 ghost layers) evaluates `central_face_mass_flux` on central edge faces $-1$ and $n_d + 1$, conserving
the discrete total energy $W$ to $2.1\cdot 10^{-16}$ across multi-block interfaces. Measured on one MI355X on the
unstratified Couette profile: WENO face kernels $13 \to 2.3\ \text{ms/step}$ (overwrite $28.7\ \text{ms}$, sensor
step, the overwrite $28.7\ \text{ms}$, the sensor $1.7\ \text{ms}$). Measured with `nsys` on a $128\times 128\times 128$
3-D stratified column spanning $6.3$ pressure decades: on NVIDIA A30 (`--varset iac_nvf`) WENO face kernels drop
$10.5\times$ ($50.54 \to 4.81\ \text{ms/step}$, $10.2\times$ vs pure `weno` at $49.03\ \text{ms/step}$, total GPU time
$1.78\times$, $70.59 \to 39.71\ \text{ms/step}$), and on RTX 4070 (`--varset local_nvf`) WENO face kernels drop
$27.7\times$ ($263.89 \to 9.52\ \text{ms/step}$, $26.8\times$ vs pure `weno` at $255.55\ \text{ms/step}$) and total GPU
kernel time drops $4.39\times$ ($299.64 \to 68.18\ \text{ms/step}$).

![Stratified hybrid density-jump sensor and GPU kernel speedup](/flume/hybrid-stratified-speedup.png)

**Seams and boundaries.** The central stencil must not read ghost cells that are not a same-level copy. A face along
$d$ whose stencil reaches the ghost cells of a 2:1 face, a physical face or a forest seam normal to $d$ keeps the WENO
flux, so a seam and its reflux stay what they are under `weno`. A flag acts along its own normal only. On such grids
the sensor is exchanged like a state, one more halo exchange per stage: otherwise the two blocks of a same-level
interface can take different fluxes at their common face and lose conservation ($2\cdot10^{-7}$ measured on a 2:1
box).

`hybrid_skin` relaxes this rule for measurement ([input](./input#numerics)). The default stays WENO: on a smooth flow
the central skin is closer to the DNS, but with a shock at a seam there is no reference
([verification](./verification/turbulence/hybrid-scheme#against-the-dns)).

**With a subgrid-scale model.** The eddy viscosity is zero on flagged cells. The rule is per cell: a WENO face next to
a flagged cell, or on a skin, can still carry the model. The sensor and its exchange then run twice per stage.

## No-slip walls: closed inviscid fluxes

At a `wall-noslip` or `wall-isothermal` face of a hydrodynamic model every inviscid face flux except the normal
momentum is set to zero before the dissipative fluxes are added, so the wall is impermeable. The mirrored ghost of an
isothermal wall has another density, and without the closure the split flux carries mass, energy and scalars through
the face at $O(h^3)$: +11 % of the mass over a coarse turbulent channel run. MHD walls keep their fluxes.

## Wall model

A `wall-modelled` face ([input](./input#bc-x-min-bc-x-max-bc-y-min-bc-y-max-bc-z-min-bc-z-max)) mirrors its ghosts as
`wall-inviscid` and replaces the flux through the wall face, after every other dissipative flux:

- no mass flux;
- the parallel momentum flux is $\tau_w$, along the parallel velocity of the sample;
- the energy flux is the wall heat flux $q_w$;
- the normal momentum keeps the mirrored pressure.

The sample is the 3rd cell off the wall, $h = 2.5\,\Delta$, or the height `wall_model_height`, interpolated linearly
between the two cells around it. Kawai & Larsson (2012) place the sample off the first cell. Equilibrium wall models
are usually matched at 0.1–0.3 of $\delta$ with $\Delta/h_{\mathrm{wm}}\lesssim0.3$–0.4: the 3rd cell sits at that bound
and moves with the grid.

### Equilibrium model

The model is the equilibrium thin layer between the wall and the sample, with uniform pressure across it:

$$
\frac{d}{dy}\Big[(\mu+\mu_t)\frac{dU}{dy}\Big]=0,\qquad
\frac{d}{dy}\Big[(\mu+\mu_t)U\frac{dU}{dy}+c_p\Big(\frac{\mu}{Pr}+\frac{\mu_t}{Pr_t}\Big)\frac{dT}{dy}\Big]=0,
$$

with $\mu_t=\kappa y\sqrt{\rho\tau_w}\,\big(1-e^{-y^+/A^+}\big)^2$ and the local density. The damping coordinate is
$y^+=y\sqrt{\tau_w\rho_w}/\mu_w$ (`classical`) or $y^*=y\sqrt{\tau_w\rho}/\mu$ with the local density and viscosity
(`semi-local`, as Yang & Lv 2018 and Chen et al. 2022). $\kappa=0.41$, $A^+=17$, $Pr_t=0.9$; $T=T_w$ and $U=0$ at the
wall, the sample values at $y=h$.

Integrated once, $\tau_w$ and $q_w$ follow from two quadratures for a given temperature profile:

- 40 intervals stretched by 1.3, a rule exact for a coefficient linear on each interval;
- 16 plain fixed-point iterations: the error falls at about the rate 1/2 of the under-relaxed temperature, and over a
  sweep of samples the result is within $7\cdot10^{-5}$ of the fixed point. An Aitken step on $\ln\tau_w$ every
  second iteration, used before, is exact only on a geometric sequence; on the others it stopped a few samples on an
  extrapolated iterate, $\tau_w$ up to 2.7 times the fixed point (more than 5 % off: about 2 samples in 1000 of a random
  sweep, 1.4 % of S4c's mean samples);
- the temperature iterate under-relaxed and kept positive, and the laminar stress if all else fails.

The cost per wall face is fixed, on the device too. Measured by the unit test `test_wall_model`: $\tau_w$ within 0.6 % of
a fine quadrature for $h^+=10^2$–$10^5$ (5.5 % at $10^6$); the Crocco relation to round-off; a hot compressible
layer against an independent solver to $3\cdot10^{-3}$; no non-finite result in $2\cdot10^5$ random samples up to 4.5
wall sound speeds.

### Inverse-velocity-transformation model

`wall_model = inverse-transformation` follows Griffin, Fu & Moin (2023, J. Fluid Mech. 970, A36). It keeps the
constant-property layer above, at the same semi-local height, $S_t^+=1/(1+\kappa y^*D^2)$, $D=1-e^{-y^*/A^+}$, and maps
its strain to the compressible one by inverting the total-stress-based transformation (their Eq. 2.2):

$$
\frac{dU^+}{dy^*}=\left[\frac1{\mu^+S_t^+}-\frac1{\mu^+}+\sqrt{\rho^+}\left(1+\frac{y^+}{2\rho^+}\frac{d\rho^+}{dy^+}-\frac{y^+}{\mu^+}\frac{d\mu^+}{dy^+}\right)\right]^{-1}.
$$

The temperature comes from the Reynolds analogy anchored at the sample (their Eq. 2.5),
$T=T_w+s\,Pr\,(T_r-T_w)\frac{U}{U_e}\big(1-\frac{U}{U_s}\big)+\big(\frac{U}{U_s}\big)^2(T_s-T_w)$,
$T_r=T_e+Pr^{1/3}U_e^2/(2c_p)$, $s=1.14$, so $q_w=s\,c_p\,\tau_w(T_r-T_w)/U_e$. The edge state $U_e$, $T_e$ is an input
(`wall_model_edge_velocity`, `wall_model_edge_temperature`): the paper locates the edge in the flow, which a face kernel
cannot do.

The property gradients follow from $T(U)$ (uniform pressure, power-law viscosity), so for the physical strain
$g=dU/dy$ Eq. 2.2 is the quadratic $F\beta y\,g^2-(E+F+K\beta y)\,g+K=0$, with $E=\kappa y^*D^2\mu_w/\mu$,
$F=\sqrt{\rho/\rho_w}$, $K=\tau_wF/\mu$, $\beta=T'(U)(\tfrac12+\omega)/T$. FLUME takes its positive root when $\beta<0$
(the other is negative), else the root nearer $K/(E+F)$. That value is the strain without the gradients, the exact
laminar $\tau_w/\mu$; the equation also holds the spurious root $1/(\beta y)$ of $dy^*/dy=0$. The layer is integrated
from the wall on the same 40 stretched intervals, each exact for $1/g$ linear in $y$ and corrected twice, and shot on
$\ln\tau_w$ (secant, 8 shots).

Measured by `test_wall_model`:

- in the constant-property limit it equals the equilibrium model to $3\cdot10^{-8}$;
- against Eq. 2.2 integrated as printed on $2\cdot10^5$ intervals, $3.9\cdot10^{-3}$ on a cold wall and
  $7.8\cdot10^{-3}$ on a hot one, falling to $3\cdot10^{-4}$ and $5\cdot10^{-5}$ with 160 and 640 intervals (the error
  is the grid's, not the algebra's);
- no non-finite result in $2\cdot10^5$ random samples.

On a laminar channel ($h^+\approx1$) it equals the equilibrium model, and on a hot wall it departs from it.

### Input filter

`wall_model_filter` $=T_f$ averages the sampled velocity, pressure and density of each wall face in time,
$\bar a\leftarrow(1-e)\,\bar a+e\,a$, $e=\min(\Delta t/T_f,1)$, as Kawai & Larsson (2012) recommend against the noise
of a single LES sample.

- The average takes the sample once per step, at the first stage (from $q^n$). Every stage uses $(1-e)\bar a+e\,a$
  with its own sample, so $T_f\to0$ is the unfiltered model bit for bit.
- The residual of a balanced gravity equilibrium uses the unfiltered model and leaves the averages alone.
- The averages restart from the next sample at the start and after a regrid.
- A checkpoint carries them (`<restart_basename>-proc<rank>.wmf`, each block's averages after its Morton code, checked
  on load), so a restart continues the run bit for bit. A checkpoint without the file restarts them with a warning.

Near the steady state of a laminar channel $T_f=0.05$ moves the force by $3\cdot10^{-4}$, the lag $T_f\,|df/dt|/f$;
over an early transient $T_f=1$ moves it by $1.4\cdot10^{-2}$.

### Eddy viscosity below the matching height

The face takes $\tau_w$ and $q_w$ from the sample, and nothing in the cells between the wall and $h$ carries them there
unless a subgrid model does. At Mach 3 the first cell then drains: colder than the wall, dense, its flow reversed
([channel at Mach 3](./verification/turbulence/channel#mach-3)).

With `wall_model_eddy_viscosity = .true.` the cells whose centre lies below $h$ take the model's own eddy viscosity,
$\mu_t=\kappa y\sqrt{\rho\tau_w}\,D^2$, $D = 1-e^{-y^+/A^+}$ with the damping of the face (semi-local for the inverse
model). $y$ is the cell centre, $\rho$ and $\mu$ are the cell's, and $\tau_w$ comes from the instantaneous sample, never
the filtered one. The cell takes the larger of it and a subgrid model's, after the hybrid mask. It goes through the
subgrid flux kernels ($k_t=\mu_t c_p/Pr_t$) and the subgrid time-step limit. In a log layer $\mu_t\,dU/dy=\tau_w$, so
the resolved layer carries the modelled stress.

The columns of the two ghost layers along the wall are computed from their ghost cells, so the two blocks of a face
agree on its flux: the same cells split into 2 or 4 blocks per direction agree to round-off, against $2\cdot10^{-6}$
with those columns left out. Without the key nothing changes, bit for bit.

### Pressure gradient

The equilibrium model balances a constant stress across the layer, so its $\tau_w$ has the sign of the sample speed:
under the shock of an interaction it can fall, but it cannot reverse while the flow at $h$ still moves downstream
([interaction](./verification/streams/sbli)). With `wall_model_pressure_gradient = .true.` (equilibrium model only)
the momentum balance keeps the pressure gradient along the sample velocity, as Wang & Moin (2002) do:

$$
(\mu+\mu_t)\frac{dU}{dy}=\tau_w+\frac{dp}{dx}\,y,\qquad
U(h)=\tau_w\int_0^h\frac{dy}{\mu+\mu_t}+\frac{dp}{dx}\int_0^h\frac{y\,dy}{\mu+\mu_t},
$$

so an adverse gradient strong enough gives $\tau_w<0$ with $U(h)>0$. The eddy viscosity takes the velocity scale
$\sqrt{(|\tau_w|+|dp/dx|\,y)/\rho}$, $u_\tau$ and the pressure scale combined as Duprat et al. (2011) do, so a zero
gradient is the equilibrium model. The energy flux $c_p k\,dT/dy+(\tau_w+y\,dp/dx)\,U$ is constant across the layer.
The convective terms stay out: the later literature calls keeping one and not the other inconsistent, since the two
partly balance in the wall layer, so the model can over-respond.

- **Gradient.** Per wall-parallel direction, the central difference of the pressure of the sample cell's neighbours
  (both sample cells, weighted as the sample, when $h$ falls between two), projected on the sample velocity. It reads
  the ghost cells along the wall at a block face.
- **Its filter.** `wall_model_pressure_gradient_filter` $=T_p$ averages it in time with an exponential filter of its
  own, as the input filter does the sample (the sixth average of the face, in the `.wmf` of a checkpoint). The
  turbulent wall-pressure gradient of a single LES sample is as large as $\tau_w/h$, and the model is not linear in
  it: on an instantaneous slice of the Mach 2.28 layer upstream of the interaction (S4b, $x = 35$–$50$) the gradient
  has an rms of $1.1\cdot10^{-2}$ against a mean of $8\cdot10^{-4}$, $|dp/dx|\,h/\tau_w$ a median of 1.4, and the
  model with it raises the mean $\tau_w$ of the zero-pressure-gradient layer by 13 %. The mean gradient of an
  interaction lasts much longer than the turbulent one, so a $T_p$ of a few $\delta/U_e$ keeps it and removes most
  of the noise. $T_p=0$ takes the instantaneous gradient.
- **Solve.** The same 16 plain fixed-point steps on the same 40 intervals, within $7\cdot10^{-5}$ of
  $|\tau_w|+|dp/dx|\,h$ of the converged value over a sweep of samples.
- **Below the matching height** the eddy viscosity stays the equilibrium model's: its ghost columns hold no
  filtered gradient, and an unfiltered one would bring the noise back.
- **History.** The wall history evaluates the same model.

Measured by `test_wall_model`:

- the laminar limit, $U(h)=\tau_wh/\mu+(dp/dx)\,h^2/(2\mu)$, of either sign of the gradient, to $2.6\cdot10^{-7}$,
  with $\tau_w<0$ under the adverse one;
- a zero gradient is the equilibrium model to the convergence of the two iterations (test bound $10^{-3}$); with the key off the
  faces call the equilibrium solver itself, bit for bit;
- a hot turbulent layer under Sutherland's law against the same equations on $2\cdot10^5$ intervals with 400
  iterations: within $3.4\cdot10^{-3}$ of $|\tau_w|+|dp/dx|\,h$ for a mild and a strong adverse gradient ($\tau_w<0$
  in both) and a favourable one;
- no non-finite result in $10^5$ random samples.

Without the key nothing changes, bit for bit.

#### Bernoulli-consistent variant

Above the viscous layer of an adverse-gradient layer the convective term balances the pressure gradient (Bernoulli), so a
model that keeps one and drops the other over-responds: Hickel, Touber, Bodart & Larsson (2012), a priori on the
wall-resolved LES of the IUSTI interaction, find it separating much too early. Their parametrised convection is
$-(dp/dx)\min(y/y_{pg},1)$, with $y_{pg}=y^*_{pg}\,(\mu_w^2/(\rho_w\lvert dp/dx\rvert))^{1/3}$ and $y^*_{pg}=4$. With
`wall_model_pressure_gradient_ypg` $=y^*_{pg}>0$ the model takes it: the net forcing $(dp/dx)(1-\min(y/y_{pg},1))$
integrates to the stress $\tau_w+(dp/dx)\,g(y)$,

$$
g(y)=y-\frac{y^2}{2y_{pg}}\quad(y<y_{pg}),\qquad g(y)=\frac{y_{pg}}{2}\quad(y\ge y_{pg}),
$$

and $g$ replaces $y$ in the stress, in the second quadrature and in the velocity scale of the eddy viscosity. The net
forcing vanishes above $y_{pg}$. 0, the default, keeps the model above, bit for bit.

Measured by `test_wall_model`:

- the laminar limit, $U(h)\,\mu=\tau_wh+(dp/dx)\int_0^hg\,dy$, with $y_{pg}$ above and below $h$ and either sign of the
  gradient: within $5.7\cdot10^{-4}$ of $|\tau_w|+|dp/dx|\,h$ (the second quadrature by trapezoids, exact for $g=y$,
  second order on the parabola);
- $y^*_{pg}=0$ is the model above bit for bit, $y_{pg}\gg h$ within $10^{-5}$ of it;
- the hot turbulent layer above against the same equations on $2\cdot10^5$ intervals: within $2.7\cdot10^{-3}$; under
  the strong adverse gradient $\tau_w=1.30\cdot10^{-3}$, where the model above gives $-0.69\cdot10^{-3}$;
- no non-finite result in $10^5$ random samples.

#### Fed with the resolved convection

The thin-boundary-layer balance between the wall and $h$ keeps the convection with the pressure gradient (Wang & Moin
2002; Park & Moin 2014):

$$
(\mu+\mu_t)\frac{dU}{dy}=\tau_w+S(y),\qquad S(y)=\int_0^y\Big(\frac{dp}{dx}+C\Big)dy',
$$

with $C$ the convection along the sample velocity. With `wall_model_convection = .true.` (with
`wall_model_pressure_gradient` and its filter, not with `wall_model_pressure_gradient_ypg`) $C$ comes from the resolved
flow: $\sum_t e_t\sum_j\partial(\rho u_tu_j)/\partial x_j$, $e$ the unit sample velocity, in the cells up to the sample (at
most 4), by central differences along the wall and, along the normal, $(G_2+3G_1)/(3\Delta)$ in the first cell (the
wall's flux $G=0$ half a cell below) and central differences above. The cell values are filtered in time with the
gradient's filter (averages 7 to 10 of the face, in the `.wmf`), and $C$ is linear between the cell centres, 0 at the
wall, constant beyond the last. $S$ replaces $(dp/dx)\,y$ in the stress, in the second quadrature and in the velocity
scale. Where the resolved flow obeys Bernoulli, $C\approx-dp/dx$ and the forcing vanishes; where the near-wall flow is
slow or reversed, it is the pressure gradient ([interaction](./verification/streams/sbli#a-priori-the-wall-model-fed-with-the-resolved-convection)).

Measured by `test_wall_model`:

- a zero convection is the pressure-gradient model within $10^{-10}$;
- the laminar limit with a convection linear in $y$, $U(h)\,\mu=\tau_wh+(dp/dx)\,h^2/2+a\,h^3/6$: within
  $1.03\cdot10^{-3}$ of $|\tau_w|+|dp/dx|\,h+|a|\,h^2$ (the second quadrature by trapezoids, second order on the quadratic $S$);
- the hot turbulent layer under Sutherland's law with a convection opposing and adding to the gradient, against the same
  equations on $2\cdot10^5$ intervals: within $3\cdot10^{-3}$;
- no non-finite result in $10^5$ random samples with random convections.

##### The resolved shear stress

The convection fed to the model is the instantaneous resolved one, and its time mean holds the gradient of the
resolved shear stress, $\partial\langle\rho u'_eu'_\eta\rangle/\partial\eta$ ($\eta$ away from the wall), which the model's
eddy viscosity already represents: counted twice, it raises $\tau_w$ (by 5 to 12 % in the zero-gradient layer of the
interaction runs, [S4h](./verification/streams/sbli#the-run-s4h)). Park & Moin (2014) lower the model's eddy
viscosity by the resolved one, $\mu_{t,wm}=\mu_{t,mix}-\rho\,|\langle u'v'\rangle|/(dU/dy)$; in the model's balance this is
the same as removing the resolved stress from the forcing. With `wall_model_resolved_stress = .true.` (with
`wall_model_convection`)

$$
(\mu+\mu_t)\frac{dU}{dy}=\tau_w+S(y)-R(y),\qquad R=\langle\rho u_eu_\eta\rangle-\frac{\langle\rho u_e\rangle\langle\rho u_\eta\rangle}{\langle\rho\rangle},
$$

$R$ at the centres of the convection cells from four running averages per cell ($\rho$, $\rho u_e$, $\rho u_\eta$,
$\rho u_eu_\eta$, filtered with the gradient's filter; averages 11 to 26 of the face, in the `.wmf`), linear between the
wall ($R=0$) and the centres, constant beyond. The wall-parallel fluctuation terms are not removed.

The same key takes the forcing out of the eddy viscosity: its velocity scale is $\sqrt{|\tau_w|/\rho}$, as in the
thin-boundary-layer model of Wang & Moin (2002), and the forcing enters the balance linearly. The filtered resolved
forcing fluctuates as much as $\tau_w$ itself (on the Mach 2.5 zero-gradient layer, $S(h)$ has an rms of $1.0\cdot10^{-3}$
against a mean $\tau_w$ of $0.97\cdot10^{-3}$), and $|S|$ in the scale raises the mean $\tau_w$: a priori on the filtered
averages of that layer (77760 wall columns), against the equilibrium model, the convection-fed model gives +22.9 %, with
the resolved stress removed +12.4 %, and with the scale $\sqrt{|\tau_w|/\rho}$ as well $-1.5$ %.

That scale fails under a strong adverse gradient. Where $\tau_w$ approaches zero the eddy viscosity vanishes with it, the
balance between the wall and $h$ becomes laminar, and the integrated forcing, of order $(dp/dx)\,h/2$, outweighs
$\mu U(h)/h$ by two orders of magnitude: $\tau_w$ jumps to a large negative value whether or not the resolved flow
reverses. In the interaction ([S4i](./verification/streams/sbli#the-run-s4i)) the key returns $C_f$ down to
$-3.4\cdot10^{-3}$ under a first cell that moves forward everywhere, and the interaction shrinks. The key passes the
zero-gradient layer and fails the interaction: a velocity scale that keeps the mean forcing (the adverse gradient)
without its fluctuation is not in FLUME. Tested a priori on both flows
([interaction](./verification/streams/sbli#a-priori-the-velocity-scale-of-the-eddy-viscosity)), Duprat et al.'s (2011) mixed scale,
the total stress of the slow forcing, a slow pressure gradient, Park & Moin's (2014) local modelled stress and a $\kappa$ matched to the
resolved slope at $h$ each fail one of them or sit at its edge; the forcing filtered much longer than the code's, in both the balance
and S4h's scale, passes both.

`wall_model_velocity_scale = tau | sum` sets the scale apart from the resolved stress (default `tau` with `wall_model_resolved_stress`,
`sum` without: the models above, bit for bit). The slow-forcing model is `wall_model_resolved_stress = .true.`,
`wall_model_velocity_scale = sum` and a `wall_model_pressure_gradient_filter` long against the forcing's fluctuation: the filter acts on
the pressure gradient, the convection and the resolved-stress averages alike.

Measured by `test_wall_model`: with no convection and $R=ry$, the model is the pressure-gradient model with $dp/dx-r$ within
$10^{-10}$; $R=0$ is the convection-fed model; with the scale from $\tau_w$ alone, no forcing is the equilibrium model and
$R=ry$ is the model with $dp/dx-r$, within $10^{-10}$.

### Viscosity coupling

`wall_model_coupling = viscosity` changes how the model's stress reaches the flow, whatever the model ([#126](https://github.com/szaghi/adam/issues/126)).
With the default `flux` the ghosts mirror as `wall-inviscid` and the face takes the model's $\tau_w$ along the sample velocity:
the wall stress can reverse only where the model's output does, which for the equilibrium model means where the velocity at the
matching height reverses on average. In the shock/boundary-layer interaction the first cells reverse in the mean below a
forward sample ([S4k](./verification/streams/sbli#the-matching-height-fixed-s4k)) and the face keeps the drag of a forward flow.

With `viscosity`, after De Vanna, Bernardini, Picano & Benini (2022), the no-slip condition is kept and the model enters through the
wall viscosity: the ghosts are `wall-noslip`'s (velocity reflected about the resting wall, the inviscid fluxes through the face
closed but the pressure, [above](#no-slip-walls-closed-inviscid-fluxes)), and the parallel momentum through the face is the stress of
the first cell's no-slip gradient, $(\mu_w+\mu_w^{sgs})\,2\boldsymbol v_1/\Delta y$, with $\mu_w^{sgs}\ge0$ raised until its
magnitude reaches the model's:

$$\boldsymbol\tau_w=\max\left(\mu_w\frac{2\lvert\boldsymbol v_1\rvert}{\Delta y},\ \lvert\tau_w^{wm}\rvert\right)\frac{\boldsymbol v_1}{\lvert\boldsymbol v_1\rvert},$$

$\boldsymbol v_1$ the wall-parallel velocity of the first cell, $\mu_w$ the viscosity at the wall temperature (`wall_coupling_viscosity`,
`adam_flume_wall_model_library.F90`). The direction follows the first cell, so a reversed first cell reverses the wall stress; the
magnitude is the model's, or the molecular no-slip stress where that is larger (a resolved wall). The heat flux stays the model's:
a conductivity raised on the first cell's temperature difference would flip the heat flux where that difference changes sign near
the recovery temperature (not done). The wall history records the stress applied, so its $C_f$ turns negative where the first cell
reverses. De Vanna et al. also switch the model off where the wall is resolved ($\Delta x^+<40$, $\Delta y^+<3$,
$\Delta z^+<15$); FLUME's wall grids never are (not done).

Measured by `test_wall_model`: forward and reversed first cells, the larger of the two stresses, an oblique velocity, none at rest.
Leg wm14 of `turbulence/check.sh`: the key acts against `flux`, an explicit `flux` agrees with the default, the block layouts and rank
counts agree, the CPU and the GPU agree, and on a laminar channel the history's $\tau_w$ balances the driving force.

In the shock/boundary-layer interaction ([S4l](./verification/streams/sbli#the-viscosity-coupling-s4l)) the wall stress separates
in the mean over $1.66\,\delta_0$, where the flux coupling's stays positive, and $L_{int}$ is 10.3 % above the DNS's. On the zero-gradient
layer it fails: on the Mach 2.5 flat plate $C_f$ falls 8.7 % below the flux coupling's, $-11.3$ % against the DNS
([boundary layer](./verification/turbulence/boundary-layer#the-viscosity-coupling)). Under the flux coupling the first cell runs
faster than its no-slip stress allows (1.08 times the model's there); the maximum takes that stress, slows the first cell to the
DNS's velocity and the cells above it below the DNS's, and the model, reading a slower sample, returns a lower $\tau_w$. De Vanna
et al. match the model's stress exactly with the resolved gradient; the lower bound $\mu_w^{sgs}\ge0$ is FLUME's (the variant
without it is not tested).

### Limits

- Isothermal walls only.
- The inverse model takes a fixed edge state.
- A restart needs the same ranks, as every FLUME checkpoint.
- The wall faces are rebuilt each step, so after a regrid too, but no test regrids along a wall.

## Digital-filter inflow

An `inflow-digital-filter` face ([input](./input#bc-x-min-bc-x-max-bc-y-min-bc-y-max-bc-z-min-bc-z-max)) feeds a
spatially developing turbulent boundary layer: the mean of a profile table plus fluctuations with its Reynolds
stresses. The method is the digital filter of Klein, Sadiki & Janicka (2003) in the form of Touber & Sandham (2009) and
Xie & Castro (2008):

1. **Plane.** A uniform grid over the face, `df_spacing` apart (adjusted to divide the domain), periodic along a
   periodic span.
2. **Filter.** Uniform random numbers of zero mean and unit variance are filtered along both plane axes with
   $b_k=\exp(-\pi|k|/n)$, normalised to unit sum of squares, $n=L/\Delta$ the integral length in nodes, half-width
   $2n$. The filtered field has unit variance and integral length $2L/\pi$, that of $\exp(-\pi r/2L)$; its correlation
   is $(1+\pi r/n)e^{-\pi r/n}$.
3. **Time.** The streamwise correlation is a temporal one,
   $\psi \leftarrow \psi\,e^{-\pi\Delta t/2T} + \psi_\mathrm{new}\sqrt{1-e^{-\pi\Delta t/T}}$, $T=L_x/U_\infty$, once
   per step. Unit variance is kept, and the correlation is $e^{-\pi t/2T}$.
4. **Stresses.** The signals become velocity fluctuations by the Cholesky factor of the table's stress tensor (Lund,
   Wu & Squires 1998), with $R_{13}=R_{23}=0$.
5. **Thermodynamics.** The strong Reynolds analogy, $T'/\bar T=-(\gamma-1)\bar M^2u'/\bar U$, written
   $T'=-(\gamma-1)\bar U u'\bar\rho/(\gamma p_\infty)$ so that it holds at the wall. The pressure is the free stream's,
   and $\rho'/\bar\rho=-T'/\bar T$.

The plane lives on the host, and every rank builds the same one from one random stream and the forest's global step.
Once per step each rank lists the ghost rows beyond the face and interpolates their states bilinearly in the plane. The
CPU writes them after the face pass of every boundary fill; on FNL they are copied to the device and written by a small
kernel. In the edge and corner passes the face is extrapolated. The plane is saved with the restart
(`<restart_basename>.dff`), so a restart continues bit for bit; without the file a fresh field starts, with a warning.

The `boundary-layer` initial condition ([initial conditions](./initial-conditions#boundary-layer-mean-profile-of-a-boundary-layer))
fills the domain with the mean of the same table.

**Limits.**

- Euler only, one face per realm, the wall on the minimum side of its axis.
- With a periodic span, the ghosts beyond the face and the span are filled by the periodic exchange, so they lag the
  plane by one boundary fill.
- A digital filter needs a recovery length after the inlet, about $40\,\delta_i$ at Mach 2.5 against $20\,\delta_i$
  for recycling (Huang, Duan & Choudhari 2022); measured here, $C_f$ is within 4 % of its developed level from
  $x=53\,\delta_i$, 24 % below it at $x\approx27$ ([boundary layer](./verification/turbulence/boundary-layer#recycling-inflow)).

## Recycling-rescaling inflow

An `inflow-recycling` face ([input](./input#bc-x-min-bc-x-max-bc-y-min-bc-y-max-bc-z-min-bc-z-max),
[#121](https://github.com/szaghi/adam/issues/121)) feeds the layer with its own turbulence: the mean of the digital
filter's table plus the fluctuations at a station `rr_x` downstream, rescaled to the face. It is the variant of the
STREAmS solver (Pirozzoli, Bernardini & Grasso; read from the STREAmS-2 source, `recyc_prepare` and `bcrecyc`) of the
method of Lund, Wu & Squires (1998): the mean stays prescribed, only the fluctuations are recycled.

1. **Plane.** The `ngc` cell layers ending at the station, a translation of the ghost layers by
   $L=\mathrm{nint}(x_r/\Delta)\,\Delta$: ghost layer $g$, at $x=-(g-\tfrac12)\Delta$, takes the cells at
   $x=L-(g-\tfrac12)\Delta$. Every rank writes the cells it owns into one global plane and an allreduce sums it, so the
   plane is the same on every rank whatever the decomposition (a count of the writes checks that each entry is written
   once).
2. **Fluctuations.** Per layer and wall-normal row, the spanwise Favre mean $\tilde u=\sum\rho u/\sum\rho$ and the mean
   density: $u''=u-\tilde u$ (three components) and $\rho'=\rho-\bar\rho$.
3. **Rescaling.** A ghost at height $y$ takes the fluctuations at $\beta y$ (inner: the viscous length grows by
   $\beta=\delta_v(x_r)/\delta_v(0)$) and at $(\delta(x_r)/\delta(0))\,y$ (outer), linear between the plane's rows,
   blended by $W(\eta)=\tfrac12\left(1+\tanh\frac{4(\eta-0.2)}{0.2+0.6\eta}/\tanh4\right)$, $\eta=y/\delta$, and damped
   by $\tfrac12(1-\tanh 4(\eta-2))$. The velocity fluctuations are scaled by $\beta$, the friction velocity ratio; the
   density one is clipped to $[-0.75, 4]\,\bar\rho$. A source above the plane gives none.
4. **Span shift.** The plane is read `rr_shift` of the span away (half by default), which breaks the streamwise locking
   of the recycled structures.
5. **State.** The table's mean plus the fluctuations at the free-stream pressure.

$\beta$ and the thickness ratio are keys: `make_tbl.py --inflow recycling` sets them from the momentum integral
$d\theta/dx=C_f/2$ with van Driest II (Kármán–Schoenherr) from the table's $\theta$ to $x_r$, $\delta$ growing as
$\theta$ and $\delta_v$ as $1/\sqrt{C_f}$, as STREAmS sets them from its mean-profile model, never from the run. Unlike
STREAmS, the first cell keeps its fluctuation: STREAmS zeroes it, a DNS cell below $y^+=1$, where here it is the wall
model's log-layer cell.

Once per step, before the first stage, from the committed state: each rank gathers its plane cells (on FNL from the
device), the plane is summed and its fluctuations taken, and the ghost rows are listed where the digital filter's are
(the CPU at every boundary fill, FNL when copying them to the device, also after a map rebuild) and written by the same
kernel. Edges and corners are extrapolated. The face keeps no state: a restart continues bit for bit.

**Measured** on the Mach 2.5 layer at $\delta_i/12$ against the digital filter, same restart, model and window
([boundary layer](./verification/turbulence/boundary-layer#recycling-inflow)): the digital filter's dip, $C_f$ 24 % below
the downstream level at $x\approx27\,\delta_i$, is gone; beyond the station $C_f$ over van Driest II stays within $-2.0$ and
$+3.8$ % of that level and is within 4 % of it from $x=10\,\delta_i$ (the digital filter from 53). The recovery length of the
gate's measure (3 % of the run's own developed mean) is $26\,\delta_i$ against 50; against the common downstream level at
3 %, both reach it at $x=55$, because the recycled layer runs up to 3.8 % above it around $x=50$ (cause not identified).

**Limits.**

- Euler only, one face per realm, the wall on the minimum side of its axis; the cells at the face and at the station on
  one level, at `rr_spacing`.
- The ratios are those of a correlation, fixed for the run.
- Recycling is known to add a spurious frequency, the recycling period $x_r/U$, to the incoming layer (Morgan et al.,
  as cited in the llm-wiki's inflow-generation page); not measured here.
- The plane costs a device gather, an allreduce of $5\times n_{gc}\times n_y\times n_z$ values and a host pass over
  the ghost rows every step: 3 % of the wall time per step on the Mach 2.5 case (0.63 s against the digital filter's
  0.61 s, one A30 node each, a single pair of runs).

## Mass-flow forcing

`[forcing] type = mass-flow` ([input](./input#forcing-optional-mass-flow-forcing-of-a-periodic-channel)) drives a
periodic channel at a constant mass flow. Once per step a uniform momentum is added along `axis` so that the volume
mean of the momentum is `bulk_momentum`; the total energy gains the change of kinetic energy. Euler only.

The force per unit volume (the added momentum over the step) is written to `<output_basename>-forcing_history.dat`
(header `VARIABLES="it" "time" "f"`, then one row per save) on the conservation-history cadence, in the output units of
`[reference]`. At a statistically steady state its mean times the half height is the wall shear stress. A restart
appends to the file.

## Turbulence diagnostics

### Kinetic-energy budget

`[diagnostics] turbulence_history_save = N` ([input](./input#diagnostics)) writes every $N$ steps the volume integrals
of the kinetic-energy budget of a compressible flow to `<output_basename>-turbulence_history.dat`, to measure how much
the scheme dissipates. It does not change the solution; 0, the default, computes nothing.

$$
K = \int \tfrac12 \rho\,|\mathbf{u}|^2\,dV,\quad
Z = \int \tfrac12 \rho\,|\boldsymbol{\omega}|^2\,dV,\quad
\varepsilon_s = \int \mu\,|\boldsymbol{\omega}|^2\,dV,\quad
\varepsilon_d = \int \tfrac43 \mu\,\theta^2\,dV,\quad
\varepsilon = \int \tau_{ij}\,\frac{\partial u_i}{\partial x_j}\,dV,\quad
p_d = \int p\,\theta\,dV,
$$

with $\theta = \nabla\cdot\mathbf{u}$ and $\tau$, $\mu$ those of the dissipative fluxes. The gradients are 4th-order
central differences of the auxiliary variables, whatever `dissipative_order` is. The integrals are sums, not divided by
the volume. With a subgrid model the file gains a last column, `eps_sgs`.

The exact equation is $dK/dt = p_d - \varepsilon$. What is left of the measured drop of $K$ after the integral of
$\varepsilon - p_d$ is the numerical dissipation of the scheme, plus the truncation error of the integrals. On a periodic
box with constant $\mu$, $\varepsilon = \varepsilon_s + \varepsilon_d$ only in the limit of exact integration.

Each row refreshes the ghosts and the auxiliary variables of the committed state. On a forest of several realms there is
no step-0 row, because the seams are not built yet.

### Wall histories

`[diagnostics] wall_history_save = N` writes `<output_basename>-wall_<face>_history.dat`, one file per `wall-modelled`
face: `it`, `time`, then the wall shear stress along `wall_history_axis` (positive for the drag of a flow along +axis)
and the wall heat flux ($k\,dT/dy$ at the wall, positive when the gas is hotter), each area-averaged over the face cells
in `wall_history_bins` equal bins along the axis. The model is evaluated on the committed state at its sample with the
solvers of the face fluxes, so the history is the stress the solver applies (with `wall_model_filter`, the unfiltered
sample; with `wall_model_pressure_gradient_filter`, the filtered gradient the face takes).

## References

- Ducros F. et al. (1999), Large-eddy simulation of the shock/turbulence interaction, *J. Comput. Phys.* 152, 517–549.
- Duprat C., Balarac G., Métais O., Congedo P. M., Brugière O. (2011), A wall-layer model for large-eddy simulations of
  turbulent flows with/out pressure gradient, *Phys. Fluids* 23, 015101.
- Griffin K. P., Fu L., Moin P. (2023), *J. Fluid Mech.* 970, A36.
- Kawai S., Larsson J. (2012), Wall-modeling in large eddy simulation: length scales, grid resolution, and accuracy,
  *Phys. Fluids* 24, 015105.
- Klein M., Sadiki A., Janicka J. (2003), A digital filter based generation of inflow data for spatially developing
  direct numerical or large eddy simulations, *J. Comput. Phys.* 186, 652–665.
- Lund T. S., Wu X., Squires K. D. (1998), Generation of turbulent inflow data for spatially-developing boundary layer
  simulations, *J. Comput. Phys.* 140, 233–258.
- Nicoud F., Ducros F. (1999), Subgrid-scale stress modelling based on the square of the velocity gradient tensor,
  *Flow Turbul. Combust.* 62, 183–200.
- Nicoud F., Baya Toda H., Cabrit O., Bose S., Lee J. (2011), Using singular values to build a subgrid-scale model for
  large eddy simulations, *Phys. Fluids* 23, 085106.
- Shima N., Kuya Y., Tamaki Y., Kawai S. (2021), Preventing spurious pressure oscillations in split convective form
  discretization for compressible flows, *J. Comput. Phys.* 427, 110060.
- Touber E., Sandham N. D. (2009), Large-eddy simulation of low-frequency unsteadiness in a turbulent shock-induced
  separation bubble, *Theor. Comput. Fluid Dyn.* 23, 79–107.
- Vreman A. W. (2004), An eddy-viscosity subgrid-scale model for turbulent shear flow: algebraic theory and
  applications, *Phys. Fluids* 16, 3670–3681.
- Wang M., Moin P. (2002), Dynamic wall modeling for large-eddy simulation of complex turbulent flows, *Phys. Fluids*
  14, 2043–2051.
- Xie Z.-T., Castro I. P. (2008), Efficient generation of inflow conditions for large eddy simulation of street-scale
  flows, *Flow Turbul. Combust.* 81, 449–470.
