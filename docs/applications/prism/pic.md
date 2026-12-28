# Particle-in-cell

Under `physical_model = PIC` (or `AdimPIC`) PRISM couples the Maxwell field to charged macro-particles: the particles
deposit their current $\mathbf J$ and charge $\rho$ on the grid, the field is gathered at the particles, and the
particles are pushed by the Lorentz force. The keys are in the [input reference](./input#pic-pic-models-only) (`[PIC]`)
and (`[particle_injection]`).

## Particles

Each particle carries `q_pic(8, n)`: position $(x, y, z)$, velocity $(v_x, v_y, v_z)$, charge $q$ and mass $m$; the
field gathered at it is `pic_fields(6, n)`, $\mathbf D$ and $\mathbf B$.

- **`problem_type = plasma`.** The particles fill `plasma_domain`: the whole domain (`uniform`), a cylinder
  (`cilinder`, note the spelling), a slab or a box. Their number is `nint(plasma_density × volume / particle_weight)` of that region, split
  into neutrals (`neutral_fraction`) and, evenly, ions (H⁺) and electrons. Positions are sampled by
  `space_random_number_generator` (`random` or `layered`), optionally pairing each electron with an ion
  (`space_pairing`); velocities follow, per species, a uniform or a per-axis Maxwellian at the given temperature, or a
  pure drift, plus the drift velocity; `v_av_correction` removes the sampled mean velocity. `random_seed` makes the
  plasma reproducible. With `particle_weight` w (default 1) each particle is a macroparticle of w real ones: charge
  and mass are multiplied by w after the thermal velocities are sampled, so q/m and the push are those of one real
  particle and the deposit gives `plasma_density`; the sampling noise grows as w^(1/2) at fixed density.
- **`problem_type = single_particle`.** One test particle with the given position, charge, mass and velocity; its
  trajectory and fields go to `single_particle_output.dat` at every step.

The particle arrays of every rank hold a fixed number of particles, set at initialization and never reallocated: the
global number, or `particle_capacity_factor` (≥ 1) times the global number over the ranks
([#112](https://github.com/szaghi/adam/issues/112)). A rank that has to hold more stops the run with the factor needed.

## The push

The particles obey the non-relativistic Lorentz equations,

$$\frac{\mathrm d\mathbf x}{\mathrm dt} = \mathbf v, \qquad
\frac{\mathrm d\mathbf v}{\mathrm dt} = \frac{q}{m}\Big(\frac{\mathbf D}{\varepsilon_0} + \mathbf v\times\mathbf B\Big),$$

integrated with the field in the same Runge–Kutta stages (`[PIC] scheme_time = runge_kutta`; any `runge-kutta-ssp-*`):
the particle array is a SELAH companion of the field stepper, the same scheme driven through the same stage window,
SELAH building the particles' stage states and the update, PRISM writing their residual.
`leapfrog` is refused at initialization on both backends. An [external field](./initial-conditions#external-fields), when
present, is added to the gathered field.

The time step is the field step capped by the plasma frequencies: when $\omega_{\max}\Delta t$ of the field step reaches
`[PIC] omega_dt_max` (default 0.05, `> 0`), $\Delta t = \texttt{omega\_dt\_max}/\omega_{\max}$ (or less, the
Runge–Kutta stability bound), with $\omega_{\max}$ the R cutoff
of the previous step, which bounds $\omega_{UH}$, $\omega_{pe}$ and $\Omega_{ce}$
([numerics](./numerics#time-integration)). A particle crossing more than one cell in a step stops the run.

One step, per stage $s$: locate the particles in the grid; deposit $\mathbf J$ (and fold the deposit that spilled into
ghost cells back onto the cells it belongs to, across blocks and ranks); add the coils' current; evaluate the Maxwell
residual; gather $\mathbf D$, $\mathbf B$ at the particles; write the field and particle residuals. After the last stage:
combine the stages, deposit $\mathbf J$ and $\rho$ of the new positions, wrap the particles across periodic faces,
and migrate the particles that left a rank's blocks.

### Where PIC runs

PIC runs on the **fused path** only: one realm, without 2:1 coarse-fine faces, on any number of blocks and ranks. On the
**staged forest path** (multi-realm runs, or a refined grid with 2:1 faces) a PIC model stops at the first step, on both
backends. There the deposit spilled into ghosts cannot be folded back across realm seams and 2:1 faces, the gather is
not coherent across a 2:1 face, and particles do not migrate between realms. The plan to lift this is
[#137](https://github.com/szaghi/adam/issues/137); the charge-conserving current on that path also needs the
block-based conserving deposit ([#111](https://github.com/szaghi/adam/issues/111)).

## Deposition and gather

`particle_weighting_model` (charge), `current_weighting_model` (current) and `field_weighting_model` (gather) choose
the shapes ([input](./input#pic-pic-models-only)):

- **Deposition**: nearest grid point (`NGP`), cloud in cell (`CIC`), triangular shaped cloud (`TSC`), the cubic to
  sextic B-splines, or a Gaussian of width `sigma` cut at `cutoff_sigma` widths.
- **Gather**: interpolations of order 0D to 6D, a Gaussian, or the *coherent* gathers `londrillo`, `totorica`,
  `esirkepov_Q5/Q6/Q8/Q10`, which are the adjoint of the matching charge deposit.

A gather that is the adjoint of the deposit in use cancels the self-force of a particle on itself; PRISM warns when
the chosen gather is not the coherent one of the deposit.

The coils' cells must stay free of plasma: a deposit there stops the run.

### Charge-conserving currents

With `current_weighting_model = conserving` the current is built from the particle trajectories so that the discrete
continuity equation holds,

$$\frac{\rho^{n+1} - \rho^n}{\Delta t} + \sum_s \beta_s\,\nabla_h\cdot\mathbf J_s = 0,$$

with PRISM's own divergence and the stage weights $\beta_s$; the matched solver is `current_conserving_solver`
(`londrillo`, the default; `totorica`, which adapts to any centred FD order; `esirkepov_Q5/Q6/Q8/Q10`, which need
`fdv_order = 6`). It requires `fd_centered`, `runge_kutta` and a scheme whose stage currents exist (SELAH's
`stage_current_admissible`: $a_{k+1,k} \neq 0$, $b_s \neq 0$; every `runge-kutta-ssp-*`). At stage $s$ SELAH gives the
look-ahead state of the particles (the state of stage $s+1$, the step's result at the last stage), PRISM deposits the
current $H$ of the displacement $q^n \to$ that state, and SELAH's stage current
$J_s = (H - \sum_{r<s} a_{s+1,r} J_r)/a_{s+1,s}$ makes the weighted sum of the stage currents conserve the charge at
every stage. **On the CPU backend it runs on one block and one rank only.**

**With periodic faces** (totorica and esirkepov_Q\<N\>; `londrillo` and `esirkepov_tail_cleanup` stop at initialization)
the matched current is built particle by particle on the box its trajectory spans and folded modulo the periodic
length, using its separable form $J_d = Q_d\,P_{e_1}P_{e_2}\,F^E_d$ (1-D factors only), so the current through the
periodic face, the $k = 0$ mode, is kept; the matched charge is built the same way, and the coherent gather applies
$P^{\mathsf T}$ circularly along periodic axes. Without periodic faces the line solves and block deposit run unchanged.

## Particle boundaries

The particle closure of a face is derived from its field kind, with no key of its own (`adam_prism_pic_bc_object`):

- **`periodic`**: a particle beyond the face is located in the ghost halo of the block on that face (the periodic
  ghosts are images of the opposite interior), so deposits fold back and gathers read the images. Its position is
  wrapped by $\pm L$ at the end of the step only, never inside the Runge–Kutta stages (whose positions combine linearly),
  after the end-of-step deposit and before the migration.
- **`PEC`**, with a matched conserving current (totorica, `esirkepov_Q6/Q8/Q10`, B-spline shape, no tail cleanup): a
  wall, whose model is `[PIC] wall_model` (or `wall_model_<face>`, e.g. `wall_model_x_min`), `absorb` by default:
  - `absorb`: a grounded sink. The part of the shape beyond the wall goes to ground (the normal flux through the wall is
    the charge leaving), the filters close as the PEC images of the field ghosts, and the particle is removed at the
    end of the step once its base shape has left the domain (`ngc >= o/2 + 1` for a B-spline of order o).
  - `specular`, `diffuse`, `diffuse_elastic`: a reflection. Within the step the trajectory goes on beyond the wall
    (unfolded); its deposit is the sum of two sinks, the unfolded particle going into the wall and its mirror image
    coming out of it, whose wall fluxes cancel: the charge stays in the domain, continuity and Gauss's law hold to
    round-off as for the sink. The gather of a particle beyond the wall reads the interior fields mirrored with the
    vector parity (D_n odd, D_t even, B_n even, B_t odd). At the end of the step the position is mirrored back and the
    velocity set by the model: `specular` v_n -> -v_n; `diffuse` resampled from the flux-weighted Maxwellian of the
    wall (`wall_temperature` in K, mean `wall_drift_{x,y,z}`; mean re-emitted energy 2 k T_w); `diffuse_elastic` |v|
    kept, direction by the cosine law. The random numbers are counter-based (seed `wall_seed`, particle identifier,
    step): no state, the same on CPU and FNL and for any number of ranks.
- **every other kind**: the legacy closure, with a warning at initialization: a particle leaving the domain stops the
  run, a conserving current whose support reaches the face stops the run, and the standard deposit drops what spills
  into the boundary ghosts.

### Planes in the PML faces

A PEC face with a PML layer whose wall may reflect gets a plane inside the domain: the PML interface moved inwards by
`[PIC] wall_margin` cells. The particles it reflects bounce there, with the same unfolded deposit and mirrored gather as
at a PEC wall (the fold is per particle, so reflected and passing particles share the cells); the filters stay open at
the plane (the fields there have no images), so continuity and Gauss's law hold to round-off. The outer PEC behind the
layer absorbs the particles that go through it. `wall_selector` chooses which particles a wall reflects: per face
(`wall_model[_<face>]`), per class of species (`wall_model_{electrons,ions,neutrals}`), or by a potential barrier
(`wall_barrier[_<face>]`, V: a particle whose normal kinetic energy is below q × barrier is reflected with
`wall_model_reflect`). The fate of a particle is decided once its shape comes within reach of a wall, before its
deposit touches it, and kept in the wall marker of its state until it moves away again.

With `wall_barrier_model = coulomb` the barrier is that of an isolated plasma in open space (cf. Li et al. 2019,
Iannarelli et al. 2026, who lump the plasma into a capacitor at infinity). The particles that have left are taken to be at
infinity; when a particle comes to decide its fate, the potential of all the others is summed at its position,
φ = Σ qₙ/(4πε₀|x − xₙ|), and it is reflected if ½mv² + qφ < 0, v its whole velocity (a magnetic nozzle turns the
perpendicular energy into parallel). The barrier grows as the electrons leave, so the loss limits itself, and it follows
the shape of the charge: it differs from face to face and along a face. The sum uses no mesh and no field; pairs closer than
a cell are softened over a cell. Its cost is the particles deciding at the step times the particles of a rank.
Limits: the potential is that of the instant of the decision, without the charge that has just left; a particle that would
come back along a closed field line is lost.

### Removal at the planes

EXPERIMENTAL. With `[PIC] wall_absorb = plane` a particle that a PEC face with a CFS layer absorbs is removed when it
crosses the plane of the face, before it enters the layer, and the field of its charge is taken away at once: the static
equilibrium of the CFS scheme with the removed charge, D_c = −h ∇φ with Σ_d h_d (D_d)ᵀ h_d D_d φ = ρ_removed (h =
α/(κα+γ), 1 out of the layers), is subtracted from D, and its part c D(D_c) from the auxiliary variables fed by D (c =
γ/(κ(κα+γ))). The leading h_d makes it the stretched divergence, the one the layers conserve: D_c is then Coulomb's field
in the interior, where the plain divergence would leave a uniform field behind at every removal. The interior Gauss law holds after the removal, and no charge ever moves inside the layer, where the CFS
does not damp a static field. The problem is separable: the operators of the three axes and their eigenvectors are built
once, and each step with removals is a direct solve, distributed in slabs of whole planes (all-to-all transpositions),
the dense transforms as matrix products (cuBLAS on the NVIDIA FNL modes) and the derivatives applied as band operators;
its cost does not depend on the number of particles removed.

The magnetic field of the removed particles goes with it (`wall_removal_magnetic`, default on): B −= μ₀ Σ_d h_d D_d × A,
A the potential of their charge density times velocity, exact at first order in v/c. It takes no more solves when one
particle leaves in the step, one for two particles, two for three, and three (one per component of A) for any larger
number. The auxiliary variables fed by B are left alone: they decay into the static D already taken away, and without
them a spurious charge would stay in the layers. Without this part the field left by a particle is a transient that
leaves through the layers: for one particle in a box of 40 cells and a 24-cell layer, max |D| in the interior just after
the exit goes from 47 % to 1.6 % of its initial value at 0.33 c, and from 0.8 % to 0.3 % at 0.05 c; about 150 steps later
the two are the same.

The removal needs `[PML] alfa_min` > 0 (with α = 0 in the outer cell
the problem is singular), a uniform grid and one realm; a particle on or beyond an absorbing plane at t0 stops the run.

### Static start of the layers

The plain t0 solve gives the free-space field of the charge and leaves the auxiliary variables of the layers at zero. That
is not a static state of the layers: they relax to their own equilibrium in the first few hundred steps, and a nearly
uniform field, proportional to the dipole of the initial charge, is left in the interior. With `[PIC] pml_static_t0`
(default on) the field of the charge is that equilibrium from the start, the D_c of the
[removal at the planes](#removal-at-the-planes) with the whole charge in place of the removed one: D += D_c, and c D(D_c)
in the auxiliary variables fed by D. A D assigned by the initial conditions is kept, and the charge field is added to it.
The interior Gauss law holds as after the plain solve.

One charge at rest in a box of 40 cells and a 24-cell layer: after 900 steps max |D(t) − D(0)| is 0.44 % of the initial
maximum with the plain solve and round-off with the static start.

A moving charge needs more: its field changes in time, and the layers answer to it with the stretching at a small frequency
s, h(s) = h + s h', h' = γ/(κα+γ)². With `magnetic_field_elliptic_initialization` (default on) the start is completed at first
order in the rate of change (first order in v/c), J the current at t0 and ∂ρ/∂t = −∇ₕ·J:

- the magnetic field of the current is that of the stretched scheme, B = μ₀ ∇ₕ×A with −∇ₕ²A = J, instead of the plain solve, and
  the auxiliary variables fed by B start at c D(B). At a PEC face the component of A normal to it is even, the others odd;
- D gets D₁ = −h' ∇χ − h ∇φ₁, with −∇ₕ²χ = ∂ρ/∂t and −∇ₕ²φ₁ = Σ_d (h'_d D_d h_d D_d + h_d D_d h'_d D_d) χ, and the
  auxiliary variables fed by D get c D(D₁) − h' D(∂D/∂t). D₁ lives in the layers: the interior field does not change at t0.

The two go together. The auxiliary variables of B alone would put a spurious charge in the layers, because
∇ₕ·(D + ψ_B/(α+γ/κ)) − ρ is constant in time, and its uniform field would never decay. It takes five more solves, once.

One electron leaving the same box at 0.8 c: 900 steps after the start max |D| in the interior is 0.26 % of the initial maximum
when only the charge starts in equilibrium, 0.0075 % with the start above.

It needs `[PML] alfa_min` > 0 in CFS layers, a uniform grid, one realm, the `fd_centered` operators, PEC or periodic faces
and the `grounded` closure; elsewhere the plain solve is kept and the log says why.

## The fields at t0

`[PIC] initialization = coherent` (the only value) builds the initial field from the initial particles: their charge is
deposited and, with `electric_field_elliptic_initialization` (default on), the electric field of that charge is solved
for, so $\nabla_h\cdot\mathbf D = \rho$ to round-off at t0; with `magnetic_field_elliptic_initialization` (default on)
the magnetic field of the initial current is added ([numerics](./numerics#t0-elliptic-solves)). With the conserving
current the initial current is the instantaneous one of the particles, the $\Delta t \to 0$ limit of the Esirkepov
chord $\mathbf x \mp \Delta t\,\mathbf v/2$: the first order of the decomposition in $\Delta t\,\mathbf v$, with the exact
derivative of the shape, through the same matched filters or line solves as the evolution. A finite chord across a point
where the shape's second derivative jumps (a cell face for the TSC) is off the instantaneous current by $O(\Delta t)$, an
error the t0 magnetic solve spreads over the whole field: a particle gyrating from a face converged at first order in
$\Delta t$ (`pic-t0-current`). Shapes without a derivative (NGP, the filtered B-splines of a non-matched solver) keep
the finite chord. Between PEC walls
along one axis, with the others periodic, `elliptic_initialization_closure = isolated` gives the mean fields of the
plasma in open space along that axis instead of zero (between grounded walls the dipole of the particle positions and
the first moment of the current shift the whole field off open space by a uniform amount). The charge in the null
space of the operator (a net charge without a Dirichlet face, or a checkerboard) cannot be reached by the solve: it is
measured and warned, and a checkerboard under a matched deposit stops the run as a deposit error.

## Particle identifier and snapshots

Every macroparticle carries an identifier, the ninth row of `q_pic` (x, y, z, vx, vy, vz, charge, mass, identifier):
its index in the injected set, assigned at injection before the distribution over the ranks, so unique over the ranks
and independent of their number. It has no time derivative and travels with the particle through the Runge–Kutta stages,
the ordering by cell, the migration between ranks, the removal at an absorbing face and the restart (the restart `.pbd`
holds the nine rows; a restart written with eight is refused).

With `[PIC] snapshot_save = N > 0` every N-th step writes a light snapshot of the active particles of each rank,
`<basename>-particles-<it>-proc<rank>.ppd`: a 40-byte header (`PPD1`, version, rank, count, stride, iteration, time,
non-dimensional flag) and, per particle, the identifier (int64), the species (int8: 1 positive charge, 2 negative,
3 neutral), the position and the velocity (float32): 33 bytes per particle. `[PIC] snapshot_stride = k` keeps one
particle every k by identifier. `scripts/read_ppd.py` reads a frame over all the ranks, sorted by identifier
(`read_frame`), and follows given identifiers over the frames (`track_ids`). The FNL backend copies only the particles
from the device for a snapshot.

## Charge conservation diagnostic

With `[PIC] charge_conservation_save = N > 0` every N-th step writes `<basename>-charge_conservation_history.dat`
([#111](https://github.com/szaghi/adam/issues/111)); the default 0 writes no history and skips the stage div(J), which
costs a ghost exchange per Runge–Kutta stage. The file holds the total particle and deposited charge and their
difference, the continuity residual $\max\lvert(\rho^{n+1}-\rho^n)/\Delta t + \sum_s\beta_s\nabla_h\cdot\mathbf J_s\rvert$
in the L1, L2 and L∞ norms, the net and absolute charge change, and the Gauss residual
$\nabla_h\cdot\mathbf D - \rho$ in the three norms. With the conserving current the continuity residual is at
round-off; with the other deposits it measures their charge error.
