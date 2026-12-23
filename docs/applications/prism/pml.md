# Absorbing layers

Two layers absorb the waves that reach the domain faces: the **perfectly matched layer** (`[PML]`), an auxiliary-equation
PML of four formulations, and the **far-wave layer** (`[fWLayer]`), a relaxation, with the time $\tau$, of the
wave that returns from the face, composed with the field step by SELAH. Each is set face by face and works on top of the face's [boundary condition](./boundary-conditions). The keys are
in the [input reference](./input#pml).

## Perfectly matched layer

### Layer geometry and storage

`[PML] width` is a physical width; on each active face (`x_minus_layer` … `z_plus_layer`) the layer covers the cells
within it. The PML state lives only on the boundary blocks that carry a layer, compacted face by face: each face stores
four split variables, electric first and magnetic second, e.g. on an $x$ face
$(\psi_{E_y}, \psi_{E_z}, \psi_{H_y}, \psi_{H_z})$, over the layer cells of each block.

### Profiles

With $d$ the distance of a cell from the boundary cell and $L$ the largest such distance inside the layer among the blocks of the rank (no MPI reduction: a defect when the layer spans several ranks, [#108](https://github.com/szaghi/adam/issues/108)), the depth
$\xi = \operatorname{clamp}(1 - d/L, 0, 1)$ is 1 at the boundary and 0 at the inner edge of the layer:

| `PML_type` | Damping $\gamma$ | $\alpha$, $\kappa$ | Parameters |
|---|---|---|---|
| `CLASSIC` | $\gamma_{\max}\,\xi^{m}$ | $\alpha = 0$, $\kappa = 1$ | `gamma_max`, `gamma_exponent` ($m$) |
| `CFS` (CPML) | $\gamma_{\max}\,\xi^{2}$ | $\alpha = \alpha_{\min} + (\alpha_{\max}-\alpha_{\min})(1-\xi)^2$, $\kappa = 1 + (\kappa_{\max}-1)\,\xi^2$ | `gamma_max`, `alfa_max`, `alfa_min` (default 0), `k_max` |
| `BERMUDEZ` | $\beta / (W d/L + \epsilon)^{m}$, $\epsilon = 10^{-6}$ | $\alpha = 0$, $\kappa = 1$ | `beta`, `gamma_exponent` |
| `CLASSIC_DIRECT` | $\gamma_{\max}\,\xi^{m}$ | — | `gamma_max`, `gamma_exponent` |

$W$ is the layer width. The Bermúdez profile is the unbounded one, singular at the boundary.

### Auxiliary equations

`CLASSIC`, `CFS` and `BERMUDEZ` are auxiliary-differential-equation (ADE) PMLs. On an $x$ face each split variable obeys

$$\frac{\partial \psi}{\partial t} = \frac{\gamma}{\kappa^2}\,\frac{\partial F}{\partial x} - \Big(\alpha + \frac{\gamma}{\kappa}\Big)\psi,$$

with $F$ the tangential field it is paired with ($D_y/\varepsilon_0$, $D_z/\varepsilon_0$, $B_y/\mu_0$, $B_z/\mu_0$), and the
Maxwell residual of the tangential components in the layer gains the stretched derivative and the split variable:

$$R \leftarrow R + \Big(\frac{1}{\kappa} - 1\Big)\big(\pm\partial_x F'\big) + \psi',$$

$F'$ and $\psi'$ being the partners of the curl term. The split variables advance with the field, in the same SSP
Runge–Kutta stages: each face is a SELAH companion of the field stepper (`prism_pml_stepper_object`), the same scheme
driven through the same stage window, SELAH building the stage states and the update.

**Exact decay** (`[PML] exact_decay = .true.`, default `.false.`). The split variable obeys
$\psi' = g - \lambda\psi$ with $\lambda = \alpha + \gamma/\kappa \ge 0$ constant in time. By default the whole
right-hand side is the stage residual (the explicit Runge–Kutta step of the stiff decay). With the key on, the residual is
the source $g$ alone and SELAH integrates the decay exactly (exponential Euler on the Runge–Kutta-averaged source:
$\psi^{n+1} = e^{-\lambda\Delta t}\psi^n + \varphi_1(-\lambda\Delta t)\,\Delta t\sum_j b_j g_j$, $\varphi_1(z) =
(e^z-1)/z$): exact for a frozen source at any $\lambda\Delta t$, stable for any $\lambda\Delta t$, second order with a varying
source. The decay no longer limits the step on its own, but the coupling to the fields still does inside a stiff layer:
the $C_\gamma$ cap below is kept.

**`CLASSIC_DIRECT` is not an ADE PML.** It skips the auxiliary variables and their Runge–Kutta integration and damps the
tangential components directly, $R \leftarrow R - \gamma\,q$. It exists as a testing instrument.

### Time step

A PML caps the time step at $\Delta t \le C_\gamma/\gamma_{\max}^{\rm eff}$, with $\gamma_{\max}^{\rm eff}$ the largest
damping over the layer cells and `C_gamma` (default 0.1) the safety factor.

### Particles in the layer

Particles cross the PML and are removed at the PEC wall behind it, where the absorbing closure takes them (a grounded
sink); in the layer they deposit their current as in the interior, so the continuity of the charge holds everywhere.
The physics of the layer is of no interest, and its fields are not physical: with `[PML] particle_ballistic = .true.` a
particle whose centre is at least `particle_ballistic_depth` cells inside a layer (along any axis) feels no field, its
acceleration is zero in every Runge–Kutta stage, and it keeps the velocity it crossed that depth with. There is no
velocity jump (no spurious radiation into the interior) and, since it crossed the depth outwards, its normal velocity
stays positive: it cannot come back to the interior and reaches the wall. With the default depth (10 cells) the
footprint of a TSC particle with the esirkepov_Q10 filter (8 cells) is inside the layer, so the interior sees no current
of the ballistic motion. A particle with a small normal velocity takes long to reach the wall.

### Constraints

The PML runs only with `fd_centered`, an SSP Runge–Kutta scheme and no divergence correction; the full list per
backend is in the [hazards](./hazards#pml-constraints).

## Far-wave layer

The far-wave layer damps, in a band of cells along the chosen faces, the part of the wave that travels away from the
face (what the face sends back); the wave that travels toward the face is left unchanged. `[fWLayer] width` is
physical: the cells per face are $C = \min(n, \lceil W/\Delta s\rceil)$. Each pair of tangential components
$(\alpha_D, \beta_B)$, $(\beta_D, \alpha_B)$ of a layer cell keeps the characteristic that
travels toward the face and has the returning one multiplied by $f$,

$$D'_{\alpha} = \frac{1}{2\sqrt{\mu_0}}\Big[s_2(f-1)\,B_{\beta}\sqrt{\varepsilon_0} + (f+1)\,D_{\alpha}\sqrt{\mu_0}\Big],$$

and likewise for the other three, with $s_2 = \pm1$ the face sign. The factor $f$ is evaluated per cell, from the
distance $d$ of the cell from the boundary cell over the layer extent $L$:

$$f = \frac{1}{f_i}\log_{10}\!\Big[r\,(10^{f_i} - 1) + 1\Big], \quad r = \operatorname{clamp}(d/L, 0, 1), \quad
f_i = \begin{cases}\frac{1}{150}(-7C^2 + 255C + 250) & C < 40\\ 25 & C \ge 40\end{cases}$$

so $f = 0$ at the boundary and $f = 1$ (no correction) at the inner edge. $W = 0$ disables the layer. One function
(`compute_fwl_factor`) serves both backends. The removed key `C` (a cell count) is rejected by the removed-keys lint.

**Time: a relaxation flow** ([#134](https://github.com/szaghi/adam/issues/134) D9). The layer relaxes the returning
combination with the time $\tau$ (`[fWLayer] tau`, required with an active layer): its exact flow over a sub-step $h$
multiplies it by $f^{h/\tau}$, so the absorption per unit time is $\ln f/\tau$, independent of $\Delta t$. SELAH composes
the flow with the field step (`additive_splitting`, Lie, the field first: one flow of the whole $\Delta t$ after each
step), so the layer converges at first order in $\Delta t$ at fixed $\tau$
([verification](./verification/absorbing-layers-amr#time-step-dependence-of-the-far-wave-layer)). Until #134 the layer
applied the factor $f$ once per step: an absorption per unit time $\ln f/\Delta t$, with no limit as $\Delta t \to 0$
($f^N \to 0$ in every cell with $f < 1$). $\tau = \Delta t$ is that filter, bit
for bit (an exponent within 8 ulp of 1 is taken as 1). The one application at t0 is a projection of the initial data
with the factor $f$, not a flow; the PML, an auxiliary-equation layer integrated with the field, has no such dependence.
