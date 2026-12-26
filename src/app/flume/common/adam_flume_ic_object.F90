!< ADAM, FLUME initial conditions class definition.
module adam_flume_ic_object
!< ADAM, FLUME initial conditions class definition.
!<
!< Accepted `[initial_conditions].(type)`:
!<
!< * `uniform`: the state of region 1 everywhere, density and pressure perturbed by the signed relative amplitude `s`,
!<   `rho (1 + s h1)`, `p (1 + s h2)`, with `h1, h2` in [-1, 1) hashed from the block Morton code and the cell indexes:
!<   the same on every rank decomposition and on every backend (no random generator state);
!< * `isentropic-vortex`: the free stream of region 1 plus an isentropic vortex of axis z centred at `(x0, y0)`, of
!<   radius `radius` and velocity strength `strength` (Shu 1998, ICASE 97-65, section 5.1, written for any free stream); optional
!<   `shock_x`: past it the Rankine-Hugoniot state of a stationary shock, region 1 upstream and supersonic:
!<   `du = -strength/(2 pi) (y-y0)/radius exp((1-r^2)/2)`, `dv = strength/(2 pi) (x-x0)/radius exp((1-r^2)/2)`,
!<   `d(p/rho) = -(gamma-1)/gamma strength^2/(8 pi^2) exp(1-r^2)`, isentropic, `r = |x-x0| / radius`; an exact steady
!<   solution convected by the free stream;
!< * `supersonic-vortex`: the steady isentropic flow between two concentric circles of axis z centred at `(x0, y0)`
!<   (Aftosmis, Gaitonde, Tavares 1994, AIAA J. 33(5); the annulus of issue #178 0.1), counter-clockwise, irrotational:
!<   with the inner radius `r_inner` (`r_i`), its Mach number `mach` (`M_i`) and region 1's density and pressure as the
!<   inner-wall state (`rho_i`, `p_i`; region 1's velocity is unused), `s = r_i / r`,
!<   `rho = rho_i [1 + (gamma-1)/2 M_i^2 (1 - s^2)]^(1/(gamma-1))`, `p = p_i (rho / rho_i)^gamma`, the tangential
!<   speed `M_i c_i s` (`c_i^2 = gamma p_i / rho_i`); `r` is clamped to `r_i` below it (the inner solid), where the
!<   bracket would vanish towards the axis. An exact solution for walls at any two radii that keep the bracket positive;
!<   the walls are immersed solids (an inner circle and an outer `inside = fluid` circle);
!< * `riemann-problem`: piecewise-constant axis-aligned regions, a cell belongs to a region iff `emin < center <= emax`
!<   on every axis. A cell covered by no region is fatal: leaving it at zero density would divide by zero downstream;
!< * `glm-pulse` (MHD only, the GLM d'Alembert test, issue #41, MV-3): the state of region 1 plus a Gaussian pulse in the
!<   magnetic field along `pulse_axis` (x, y or z), `B_axis += pulse_amplitude exp(-((s - pulse_center) / pulse_width)^2)`,
!<   `s` the cell coordinate along the axis; pressure and velocity unchanged (`psi` zero);
!< * `divb-peak` (MHD only, the Dedner et al. 2002 peak in `B_x`, issue #41, MV-10): the state of region 1 plus
!<   `B_x += peak_amplitude (1 - (s / peak_radius)^2)^2` for `s < peak_radius`, `s` the distance in the x-y plane from
!<   `(peak_x0, peak_y0)` (Dedner: `peak_amplitude = 1 / sqrt(4 pi)`, `peak_radius = 1/8`); a non-zero initial div(B);
!< * `mhd-linear-wave` (MHD only, issue #41, MV-5; Stone et al. 2008, section 8.2): the state `q0` of region 1 (global
!<   frame) plus `wave_amplitude R sin(2 pi (x cos a + y sin a) / wavelength)`, `a = wave_angle` (degrees, in the x-y
!<   plane), `R` the right eigenvector of the right-going `wave` (`fast`, `alfven`, `slow` or `entropy`) of the
!<   conservative system at `q0` in the frame of the wave normal (the library Roe-Balsara core, `mhd_eigenvectors`),
!<   rotated back to x, y, z; after one period `wavelength / |u_n + c|` the exact solution is the initial state;
!< * `mhd-cpaw` (MHD only, issue #41, MV-6; Toth 2000, J. Comput. Phys. 161): the circularly polarised Alfven wave, an exact
!<   nonlinear solution of any amplitude. Density and pressure of region 1 (whose velocity and field must be zero), the
!<   field `b_par n + wave_amplitude (sin(phi) t1 + h cos(phi) t2)` and the velocity `-sign(b_par) B_perp / sqrt(rho)`,
!<   `phi = 2 pi (x cos a + y sin a) / wavelength`, `a = wave_angle` (degrees), `n = (cos a, sin a, 0)`,
!<   `t1 = (-sin a, cos a, 0)`, `t2 = z`, `h = +1` (`polarisation = right`) or `-1` (`left`, the mirror image under
!<   `z -> -z`); `|B_perp|` is uniform, so the total pressure is too, and the wave travels along `+n` unchanged at
!<   `|b_par| / sqrt(rho)`: after one period `wavelength sqrt(rho) / |b_par|` the exact solution is the initial state;
!< * `mhd-vortex` (MHD only, issue #41, MV-7; Balsara 2004, ApJS 151): the free stream of region 1 (`bx = by = 0`,
!<   fatal otherwise) plus a magnetised vortex of axis z centred at `(x0, y0)`, of radius `radius`:
!<   `dv = kappa/(2 pi) e (-(y-y0), x-x0) / radius`, `dB = mu/(2 pi) e (-(y-y0), x-x0) / radius`,
!<   `dp = (mu^2 (1-r^2) - rho kappa^2) / (8 pi^2) e^2`, `e = exp((1-r^2)/2)`, `r = |x-x0| / radius`, density uniform:
!<   the radial balance `dp/dr = rho v^2/r - B^2/r - d(B^2/2)/dr` (rationalised units) holds exactly, so the vortex is a
!<   steady solution convected by the free stream, with a divergence-free field;
!< * `orszag-tang` (MHD only, issue #41, MV-12; Stone et al. 2008, section 8.4): the Orszag-Tang vortex on the unit
!<   period, keyless and with no region sections: `rho = 25/(36 pi)`, `p = 5/(12 pi)`, `u = -sin(2 pi y)`,
!<   `v = sin(2 pi x)`, `bx = -sin(2 pi y) / sqrt(4 pi)`, `by = sin(4 pi x) / sqrt(4 pi)`, `w = bz = 0` (divergence-free
!<   pointwise, symmetric under the 180 degrees rotation about `(1/2, 1/2)`). Evaluated as odd functions of
!<   `s = 2 x - 1`, `t = 2 y - 1` (`u = sin(pi t)`, `v = -sin(pi s)`, `by = sin(2 pi s) / sqrt(4 pi)`): on cell centres that
!<   are exact binary fractions the rotated cell has exactly `-s, -t`, so the initial state is bitwise symmetric;
!< * `mhd-rotor` (MHD only, issue #41, MV-13; Balsara and Spicer 1999, Toth 2000 first rotor): the ambient state of
!<   region 1 plus a dense disc centred at `(x0, y0)` in rigid rotation: for `r < r0` density `rho_in` and velocity
!<   `v0 (-(y-y0), x-x0) / r0` (speed `v0` at `r0`); for `r0 <= r < r1` the linear taper `f = (r1 - r) / (r1 - r0)`,
!<   density `rho + (rho_in - rho) f`, velocity `f v0 (-(y-y0), x-x0) / r`; pressure and field of region 1 everywhere;
!<   the velocities add to the ambient one;
!< * `field-loop` (MHD only, issue #41, MV-9; Gardiner and Stone 2005, Mignone and Tzeferacos 2010 section 4.4.1): the
!<   state of region 1 plus the field of the vector potential `A_z = loop_amplitude (loop_radius - r)` for
!<   `r < loop_radius`, `r = |x - (x0, y0)|` in the x-y plane: `dB = loop_amplitude (-(y-y0), x-x0) / r` inside the loop,
!<   zero outside (divergence-free pointwise, discontinuous at `r = loop_radius`); with a uniform `w` the discrete
!<   div(B) feeds `B_z` (`d B_z / dt = w div(B)`);
!< * `rotated-riemann` (issue #41, MV-8; Toth 2000, J. Comput. Phys. 161, section 6.3.2): a one-dimensional Riemann problem
!<   rotated in the x-y plane, periodic along its normal. The normal is `(normal_x, normal_y)`, the coordinate
!<   `s = normal_x x + normal_y y` (unnormalised), and with `f = modulo(s - interface_1, period)`,
!<   `d = interface_2 - interface_1` and `w = interface_2_width` a cell is in region 2 iff `0 < f <= d`, in the linear
!<   ramp of the primitive variables from region 2 to region 1 iff `d < f <= d + w` (at `f = d + w` region 1), in
!<   region 1 otherwise: a jump at `interface_1`, and at `interface_2` a jump (`w = 0`) or a ramp. On a periodic line
!<   the velocity jump of a shock tube must be undone somewhere: a second jump is the mirror problem, an expansion that
!<   may approach vacuum (for Ryu-Jones 1a: density ~2e-4, Alfven speed ~100); the ramp spreads it. The region states
!<   are given in the frame of the normal (`u, v` = normal and tangential velocity, `bx, by` = normal and tangential
!<   field, `w, bz` along z) and rotated to x, y. With integer normal components on a square periodic domain of side
!<   `period`, the state is periodic in x and in y (Toth's shifted-periodic strip is not needed).
!<
!< * `channel` (issue #119, T3.1; euler): a plane channel between y = +-`ch_h`, `ch_rho`, bulk velocity `ch_ub`, wall Mach `ch_mach`, `ch_lx`, `ch_lz`, perturbation `ch_pert`.
!< * `boundary-layer` (issue #119, T3.7; euler): the mean profile of a table (the format of the digital-filter inflow, `adam_flume_inflow_df_object`)
!<   over a wall at y = `bl_wall` (default 0), flow along +x: `bl_profile`, `bl_delta`, free stream `bl_rho`, `bl_u`, `bl_p`; uniform along x and z.
!< * `taylor-green` (issue #119, T0.2; euler, euler-de): the compressible Taylor-Green vortex of DeBonis (2013), `tg_density`
!<   (rho_0), `tg_velocity` (V_0), `tg_mach` (M_0), `tg_length` (L, default 1), no regions:
!<   `u = V_0 sin(x/L) cos(y/L) cos(z/L)`, `v = -V_0 cos(x/L) sin(y/L) cos(z/L)`, `w = 0`,
!<   `p = p_0 + rho_0 V_0^2 / 16 (cos(2x/L) + cos(2y/L)) (cos(2z/L) + 2)`, `p_0 = rho_0 V_0^2 / (gamma M_0^2)`, at uniform
!<   temperature, `rho = rho_0 p / p_0`. The box is `[0, 2 pi L]^3`, periodic; the initial condition does not check it.
!<
!< * `isotropic-turbulence` (issue #119, T0.5; euler, euler-de): the decaying compressible isotropic turbulence of Johnsen et
!<   al. (2010), `hit_density` (rho_0), `hit_urms` (u_rms), `hit_mach` (M_t = sqrt(3) u_rms / c_0), `hit_k0` (k_0), `hit_seed`
!<   (default 1), no regions: uniform density and pressure, `p_0 = rho_0 c_0^2 / gamma`, and a solenoidal velocity
!<   `u = sum 2 Re(a_k exp(i k.x))` over the integer wavevectors of a half space with `|k| <= 3 k_0`, of random phases
!<   (Rogallo 1981), each shell `s = nint(|k|)` holding `E(s) = 16 sqrt(2/pi) u_rms^2 / k_0 (s/k_0)^4 exp(-2 (s/k_0)^2)`, the sum
!<   rescaled so that the mean of `|u|^2` is exactly `3 u_rms^2`. The sequence depends on the seed alone (MINSTD, its own
!<   state), so the field is the same on any rank count, block layout and resolution. The box is `[0, 2 pi]^3`, periodic;
!<   the initial condition does not check it, nor that `3 k_0` is below the Nyquist wavenumber of the grid.
!<
!< * `shu-osher` (Euler only, issue #47, RV-3; Shu & Osher 1989, J. Comput. Phys. 83, example 8): a shock running into
!<   a density wave along `axis` (x, y or z), coordinate `s`: the state of region 1 for `s <= interface`, else the
!<   state of region 2 with density `r + rho_amplitude sin(rho_wavenumber s)` (the classic problem: region 1
!<   `3.857143, 2.629369, 10.33333`, region 2 `1, 0, 1`, interface -4, amplitude 0.2, wavenumber 5 on [-5, 5], t = 1.8).
!<   The regions take no extent keys;
!<
!< * `linear` (verification, issue #65 P0): every conservative variable linear in space, `q = q_1 (1 + g . x)` with `q_1`
!<   the state of region 1 and the relative gradient `g = (gradient_x, gradient_y, gradient_z)`. The same-level copy, the
!<   2:1 restriction (mean of the fine cells) and the tricubic coarse->fine fill reproduce it exactly, so the ghost cells
!<   of a step-0 checkpoint can be checked against it (`verification/ghosts/ghost_probe.py`). The state is admissible
!<   only while `1 + g . x > 0` over the domain; the probe runs no step.
!<
!< * `polynomial` (verification, issue #68 D1): `q = q_1 (1 + sum_d g_d x_d^n)`, `n = degree` (an integer >= 1; n = 1 is
!<   `linear`). Per-direction degree n: exact under the same-level copy and the boundary conditions (copies of cells),
!<   under the 2:1 restriction when it is exact on degree n (`lagrange6`: n <= 5; the mean: n = 1) and under the
!<   coarse->fine fill likewise (`tricubic`: n <= 3, `quintic`: n <= 5), so `ghost_probe.py` checks the high-order
!<   seam operators in situ. Not available under a non-dimensional reference.
!<
!< The primitive keys of a region follow the physical model: `r, u, v, w, p` (Euler), plus `bx, by, bz` (MHD; `psi` is
!< zero). `isentropic-vortex` is Euler only (issue #41, section 3.7).
!< * `isothermal-atmosphere`, `polytropic-atmosphere` (issue #73, M7-G0): the hydrostatic equilibrium of the constant
!<   gravity `g` of `[gravity]` (required), with the state of region 1 at the origin (its velocity and field uniform):
!<   isothermal, `rho = rho_1 exp(g . x / T_1)`, `p = rho T_1`, `T_1 = p_1 / rho_1`; polytropic, `p = p_1 (rho /
!<   rho_1)^G` with `G = polytropic_gamma > 1`, `rho = rho_1 (1 + (G - 1) / G rho_1 / p_1 g . x)^(1 / (G - 1))`, fatal
!<   where the bracket is not positive (the atmosphere's top lies inside the domain). Point values at the cell centres.
!< * `rayleigh-taylor` (issue #73, M7-G3, GV-4): two isothermal layers under the constant gravity `g` of `[gravity]`
!<   (required, along one axis), cold and dense over hot and light, joined by a tanh temperature at the height
!<   `rt_height` (h = -g . x / |g|): `T = a + b tanh((h - h_0) / rt_width)`, `a = (T_l + T_h) / 2`, `b = (T_h - T_l) / 2`,
!<   `T_l = p_1 / rho_1` (region 1, the light layer), `T_h = T_l / rt_density_ratio`; hydrostatic,
!<   `p = p_1 exp(-|g| int_{h_0}^h dh / T)` in closed form (`p(h_0) = p_1`), `rho = p / T`, at rest with region 1's
!<   field. Seeded with a solenoidal single mode, `v_h = A cos(k x_t) f(h)` along -g and `u_t = -A / k sin(k x_t) f'(h)`
!<   along x_t (the first axis other than g's), `A = rt_amplitude`, `k = 2 pi / rt_wavelength`,
!<   `f = exp(-((h - h_0) / rt_seed_width)^2)`: divergence-free, so the seed starts no sound waves. Every layer is
!<   stably stratified, so the interface is the only instability; the linear growth rate is
!<   `verification/gravity/rt_oracle.py`.
!< * `polytrope` (issue #81, M8-P4, SV-7/SV-8; Euler, `[gravity].(self_gravity)` required): an n = 1 polytrope star of
!<   radius `star_radius` (a) and central density `star_density` (rho_c), centred at (`star_x0`, `star_y0`, `star_z0`)
!<   (default the origin), in a light atmosphere set by region 1: inside, `rho = rho_1 + rho_s`, `p = p_1 + f K rho_s^2`,
!<   `rho_s = rho_c sin(k r) / (k r)` (k = pi / a), `K = 2 G a^2 / pi` (the star alone is then in equilibrium:
!<   Lane-Emden n = 1) and `f = star_pressure_factor` (default 1; f < 1 collapses it); outside, the atmosphere is
!<   isothermal at `T = p_1 / rho_1` and hydrostatic in the star's field, `rho = rho_1 exp(G M / T (1/r - 1/a))`,
!<   `p = rho T`, `M = 4 rho_c a^3 / pi` (a uniform atmosphere would fall onto the star and thin at its surface, which
!<   only the positivity limiter survives); region 1's velocity. Density and pressure are continuous at the surface.
!< * `singular-isothermal-sphere` (issue #94, M12-P4, SI si11; Euler, `[gravity].(self_gravity)` required): the singular
!<   isothermal sphere at rest centred at (`sis_x0`, `sis_y0`, `sis_z0`) (default the origin), `rho = A a^2 / (4 pi G r^2)`
!<   (the cell mean), `p = rho a^2`, `a^2 = p_1 / rho_1` (region 1's temperature: only the ratio is used), region 1's
!<   velocity, `A = sis_overdensity` (default 2, > 0): A = 2 is the hydrostatic sphere of Shu (1977), whose inside-out
!<   collapse accretes at `0.975 a^3 / G`; A > 2 collapses everywhere at `m_0(A) a^3 / G` (Shu's A-family; A = 29.3 is
!<   the run of Federrath et al. 2010, section 3.4). Fatal at a cell centre on the centre (place it on a cell corner).
!<   With `[eos] type = isothermal` (issue #100, P4) `a^2 = c0^2`, the gas's own sound speed.
!< * `bonnor-ebert` (issue #100, P4; `[eos] type = isothermal` and `[gravity].(self_gravity)` required): the isothermal
!<   Lane-Emden sphere at rest centred at (`be_x0`, `be_y0`, `be_z0`) (default the origin), `rho = rho_c exp(-psi(xi))`,
!<   `xi = r / r_0`, `r_0 = c0 / sqrt(4 pi G rho_c)`, `rho_c = be_density` (> 0), `psi'' + 2 psi' / xi = exp(-psi)`,
!<   `psi(0) = psi'(0) = 0` (RK4 on `xi` steps of 1e-3, read by cubic Hermite interpolation), region 1's velocity. It
!<   fills the domain: closed walls confine it, and the sphere inscribed in the box is a Bonnor-Ebert sphere of its
!<   `xi`, stable below 6.45 (Bonnor 1956, Ebert 1955). `be_overdensity` (default 1, > 0) multiplies the density
!<   everywhere (above 1 the sphere is no equilibrium and collapses: a supercritical sphere left exactly in equilibrium
!<   may as well expand).
!< * `boss-bodenheimer` (issue #100, P4; `[eos]` isothermal or barotropic, `[gravity].(self_gravity)` required): the
!<   rotating cloud of Boss & Bodenheimer (1979) as set by Burkert & Bodenheimer (1993): a sphere of radius `bb_radius`
!<   centred at (`bb_x0`, `bb_y0`, `bb_z0`) (default the origin), `rho = bb_density (1 + bb_amplitude cos(2 phi))`
!<   (`bb_amplitude` default 0.1, phi the azimuth about z), in solid-body rotation about z at `bb_omega`; outside,
!<   region 1's density and velocity (the light ambient medium). The density and velocity only: the pressure is the
!<   gas's own P(rho).

! ADAM classes, libraries, parameters
use :: adam_field_object,         only : field_object
! ADAM singleton objects
use :: adam_ini_library, only : ini_check, ini_count_sections, ini_error, ini_get
use :: adam_mpih_global,          only : mpih
! FLUME modules
use :: adam_flume_eos_tables_library, only : barotropic_c2, eos_tables_exponents, eos_tables_k, eos_tables_segments
use :: adam_flume_euler_library,  only : primitive_to_conservative
use :: adam_flume_mhd_library,    only : mhd_conservative_to_auxiliary, mhd_eigenvectors, mhd_primitive_to_conservative
use :: adam_flume_mhd_baro_library, only : baro_mhd_conservative_to_auxiliary=>mhd_conservative_to_auxiliary, &
                                         baro_mhd_eigenvectors=>mhd_eigenvectors
use :: adam_flume_mhd_iso_library, only : iso_mhd_conservative_to_auxiliary=>mhd_conservative_to_auxiliary, &
                                        iso_mhd_eigenvectors=>mhd_eigenvectors,                          &
                                        iso_mhd_primitive_to_conservative=>mhd_primitive_to_conservative
use :: adam_flume_parameters,     only : has_entropy, is_hydrodynamic, has_inert_energy,                                  &
                                        IQ_BX, IQ_BY, IQ_R, IQ_RE, IQ_RU, IQ_RV, IQ_RW, IQ_S,                          &
                                        MODEL_EULER, MODEL_EULER_PS, MODEL_EULER_DE_PS, NS_MAX, &
                                        MODEL_EULER_DE, MODEL_EULER_ISO, MODEL_EULER_BARO, MODEL_MHD, &
                                        MODEL_MHD_EGLM, MODEL_MHD_GLM, MODEL_MHD_ISO, MODEL_MHD_GLM_ISO, MODEL_MHD_BARO, &
                                        MODEL_MHD_GLM_BARO, &
                                        NV_AUX_MHD, &
                                        NV_EULER, NV_MHD
use :: adam_flume_physics_object, only : flume_physics_object, primitive_state_to_conservative
use :: adam_flume_planetary_library, only : build_polar_jet_table, build_sponge_chebyshev, eval_polar_jet_point, &
                                            PLANETARY_SPONGE_DEG, PLANETARY_SPONGE_NCOEF, planetary_metric_point,&
                                            planetary_sponge_point, planetary_topo_point, POLAR_JET_NQ,          &
                                            PRESET_CUSTOM, PRESET_NORTH_HEX, PRESET_ROSTAMI_N, PRESET_SOUTH_60S, &
                                            PRESET_SOUTH_74S, SATURN_PERIOD_HEX_S, snyder_conformal_factor,      &
                                            snyder_meridional_curvature, snyder_stereographic_radius
use :: adam_flume_planetary_object,  only : flume_planetary_object
use :: adam_flume_inflow_df_object, only : load_profile, profile_mean
! third party modules
use :: finer,                     only : file_ini
use :: penf,                      only : I4P, I8P, R8P, str

implicit none
private
public :: flume_ic_object

character(len=18), parameter :: INI_SECTION_NAME="initial_conditions"   !< INI section name.
character(len=7),  parameter :: IC_UNIFORM_STR="uniform"                 !< Uniform state.
character(len=17), parameter :: IC_ISENTROPIC_VORTEX_STR="isentropic-vortex" !< Isentropic vortex in a free stream.
character(len=15), parameter :: IC_RIEMANN_PROBLEM_STR="riemann-problem" !< Piecewise-constant regions.
character(len=17), parameter :: IC_SUPERSONIC_VORTEX_STR="supersonic-vortex" !< Supersonic vortex between two circles (#178).
character(len=9),  parameter :: IC_GLM_PULSE_STR="glm-pulse"             !< Gaussian pulse in B along an axis (MHD).
character(len=15), parameter :: PULSE_KEY(3)=['pulse_center   ', &
                                              'pulse_width    ', &
                                              'pulse_amplitude']         !< GLM pulse keys.
character(len=9),  parameter :: IC_DIVB_PEAK_STR="divb-peak"             !< Dedner peak in B_x (MHD).
character(len=14), parameter :: PEAK_KEY(4)=['peak_x0       ', &
                                             'peak_y0       ', &
                                             'peak_radius   ', &
                                             'peak_amplitude']           !< div(B) peak keys.
character(len=15), parameter :: IC_MHD_LINEAR_WAVE_STR="mhd-linear-wave" !< MHD linear wave (MHD).
character(len=14), parameter :: WAVE_KEY(3)=['wave_angle    ', &
                                             'wave_amplitude', &
                                             'wavelength    ']           !< Linear wave and CPAW keys.
character(len=8),  parameter :: IC_MHD_CPAW_STR="mhd-cpaw"               !< Circularly polarised Alfven wave (MHD).
character(len=10), parameter :: IC_MHD_VORTEX_STR="mhd-vortex"           !< Magnetised vortex in a free stream (MHD).
character(len=11), parameter :: IC_ORSZAG_TANG_STR="orszag-tang"         !< Orszag-Tang vortex (MHD).
character(len=9),  parameter :: IC_MHD_ROTOR_STR="mhd-rotor"             !< MHD rotor (MHD).
character(len=10), parameter :: IC_FIELD_LOOP_STR="field-loop"           !< Advected field loop (MHD).
character(len=14), parameter :: LOOP_KEY(4)=['x0            ', 'y0            ', &
                                             'loop_radius   ', 'loop_amplitude'] !< Field loop keys.
character(len=15), parameter :: IC_ROTATED_RIEMANN_STR="rotated-riemann" !< Rotated periodic Riemann problem.
character(len=7),  parameter :: IC_CHANNEL_STR="channel"                 !< Plane channel, parabolic with a perturbation (issue #119, T3.1).
character(len=14), parameter :: IC_BOUNDARY_LAYER_STR="boundary-layer"   !< Mean profile of a boundary layer (issue #119, T3.7).
character(len=8),  parameter :: BL_KEY(4)=['bl_delta', 'bl_rho  ', 'bl_u    ', 'bl_p    '] !< Boundary-layer keys.
character(len=12), parameter :: IC_TAYLOR_GREEN_STR="taylor-green"      !< Compressible Taylor-Green vortex (issue #119).
character(len=7),  parameter :: CHANNEL_KEY(7)=['ch_rho ', 'ch_ub  ', 'ch_mach', 'ch_h   ', 'ch_lx  ', 'ch_lz  ', 'ch_pert'] !< Channel keys.
character(len=11), parameter :: TG_KEY(3)=['tg_density ', 'tg_velocity', 'tg_mach    '] !< Taylor-Green required keys.
character(len=20), parameter :: IC_ISOTROPIC_TURB_STR="isotropic-turbulence" !< Decaying isotropic turbulence (issue #119).
character(len=11), parameter :: HIT_KEY(4)=['hit_density', 'hit_urms   ', 'hit_mach   ', 'hit_k0     '] !< Its required keys.
character(len=9),  parameter :: IC_SHU_OSHER_STR="shu-osher"             !< Shock-density wave interaction (Euler).
character(len=6),  parameter :: IC_LINEAR_STR="linear"                   !< Linear field (verification of ghost fills).
character(len=10), parameter :: IC_POLYNOMIAL_STR="polynomial"           !< Polynomial field (verification, #68 D1).
character(len=9),  parameter :: IC_SINE_WAVE_STR="sine-wave"             !< Small sine wave on a uniform state (issue #65).
character(len=5),  parameter :: SINE_MODE_SHEAR="shear"                  !< Sine wave: transverse velocity (shear) wave.
character(len=8),  parameter :: SINE_MODE_ACOUSTIC="acoustic"            !< Sine wave: right-running acoustic wave.
character(len=8),  parameter :: SINE_MODE_MAGNETIC="magnetic"            !< Sine wave: transverse field (MHD).
character(len=7),  parameter :: SINE_MODE_ENTROPY="entropy"              !< Sine wave: density (entropy) wave.
character(len=5),  parameter :: SINE_MODE_JEANS="jeans"                  !< Sine wave: Jeans mode (self-gravity, #81).
character(len=15), parameter :: ATM_PULSE_KEY(5)=['pulse_amplitude', 'pulse_x        ', 'pulse_y        ', &
                                                  'pulse_z        ', 'pulse_width    '] !< Atmosphere pulse keys.
character(len=7),  parameter :: IC_COUETTE_STR="couette"                 !< Exact compressible Couette flow (issue #65).
character(len=16), parameter :: COUETTE_KEY(4)=['wall_y0         ', 'height          ', &
                                                'wall_velocity   ', 'wall_temperature'] !< Couette keys.
character(len=12), parameter :: IC_BECKER_STR="becker-shock"             !< Becker's exact viscous shock (issue #65).
character(len=21), parameter :: IC_ISOTHERMAL_ATM_STR="isothermal-atmosphere" !< Isothermal atmosphere (issue #73).
character(len=21), parameter :: IC_POLYTROPIC_ATM_STR="polytropic-atmosphere" !< Polytropic atmosphere (issue #73).
character(len=15), parameter :: IC_RAYLEIGH_TAYLOR_STR="rayleigh-taylor" !< Two isothermal layers, heavy over light (#73).
character(len=9),  parameter :: IC_POLYTROPE_STR="polytrope"             !< n = 1 polytrope star, self-gravity (#81).
character(len=26), parameter :: IC_SIS_STR="singular-isothermal-sphere" !< Singular isothermal sphere, self-gravity (#94).
character(len=15), parameter :: SIS_KEY(4)=['sis_x0         ', 'sis_y0         ', 'sis_z0         ', &
                                            'sis_overdensity'] !< Singular isothermal sphere keys.
character(len=12), parameter :: IC_BE_STR="bonnor-ebert"                 !< Isothermal Lane-Emden sphere, self-gravity (#100).
character(len=14), parameter :: BE_KEY(5)=['be_x0         ', 'be_y0         ', 'be_z0         ', 'be_density    ', &
                                           'be_overdensity'] !< Bonnor-Ebert keys.
real(R8P),         parameter :: BE_DXI=1.e-3_R8P                         !< Bonnor-Ebert: Lane-Emden table step in xi.
character(len=16), parameter :: IC_BB_STR="boss-bodenheimer"             !< Rotating cloud, m = 2 perturbation (#100).
character(len=12), parameter :: IC_LAKE_AT_REST_STR="lake-at-rest"       !< Shallow-water lake at rest h + h_B = eta_0 (#186).
character(len=9),  parameter :: IC_POLAR_JET_STR="polar-jet"             !< 1.5-layer cyclogeostrophic polar jet (#186, 1.3).
character(len=12), parameter :: BB_KEY(7)=['bb_radius   ', 'bb_density  ', 'bb_omega    ', 'bb_amplitude', &
                                           'bb_x0       ', 'bb_y0       ', 'bb_z0       '] !< Boss-Bodenheimer keys.
character(len=20), parameter :: STAR_KEY(6)=['star_radius         ', 'star_density        ', &
                                             'star_x0             ', 'star_y0             ', &
                                             'star_z0             ', 'star_pressure_factor'] !< Polytrope keys.
character(len=16), parameter :: RT_KEY(6)=['rt_height       ', 'rt_width        ', 'rt_density_ratio', &
                                           'rt_wavelength   ', 'rt_amplitude    ', 'rt_seed_width   '] !< RT keys.
character(len=8),  parameter :: BECKER_KEY(2)=['mach    ', 'shock_x0']  !< Becker shock keys.
character(len=10), parameter :: LINEAR_KEY(3)=['gradient_x', 'gradient_y', 'gradient_z'] !< Linear field gradient keys.
character(len=14), parameter :: SHU_OSHER_KEY(3)=['interface     ', 'rho_amplitude ', &
                                                  'rho_wavenumber']      !< Shu-Osher keys.
character(len=17), parameter :: ROTATED_KEY(6)=['normal_x         ', 'normal_y         ', &
                                                'interface_1      ', 'interface_2      ', &
                                                'period           ', 'interface_2_width'] !< Rotated Riemann keys.
character(len=6),  parameter :: ROTOR_KEY(6)=['x0    ', 'y0    ', &
                                              'r0    ', 'r1    ', &
                                              'rho_in', 'v0    ']       !< MHD rotor keys.
character(len=6),  parameter :: MHD_VORTEX_KEY(5)=['x0    ', 'y0    ', &
                                                   'radius', 'kappa ', &
                                                   'mu    ']             !< Magnetised vortex keys.
character(len=8),  parameter :: VORTEX_KEY(4)=['x0      ', 'y0      ', &
                                               'radius  ', 'strength']   !< Vortex keys.
character(len=7),  parameter :: SVORTEX_KEY(4)=['x0     ', 'y0     ', &
                                                'r_inner', 'mach   ']    !< Supersonic vortex keys.
real(R8P),         parameter :: PI=acos(-1._R8P)                        !< Pi greek.
character(len=2),  parameter :: PRIM_KEY(8)=['r ', 'u ', 'v ', 'w ', &
                                             'p ', 'bx', 'by', 'bz']    !< Region primitive state keys (MHD: all 8).
character(len=6),  parameter :: EXTENT_KEY(6)=['emin_x', 'emin_y', &
                                               'emin_z', 'emax_x', &
                                               'emax_y', 'emax_z']       !< Region extents keys.

type :: flume_ic_object
   !< FLUME initial conditions class definition.
   integer(I4P)              :: amr_iterations=0_I4P !< AMR iterations performed while imposing the initial conditions.
   character(:), allocatable :: ic_type              !< Initial conditions type.
   integer(I4P)              :: regions_number=0_I4P !< Regions number.
   integer(I4P)              :: model=0_I4P          !< Physical model id.
   integer(I4P)              :: nprim=0_I4P          !< Primitive keys number of a region: 5 (Euler) or 8 (MHD).
   real(R8P),    allocatable :: q_region(:,:)        !< Conservative state of each region [nv, regions_number].
   real(R8P),    allocatable :: scalars(:,:)         !< Passive scalars of each region [NS_MAX, regions_number] (#92).
   integer(I4P)              :: passive_scalars=0_I4P !< Passive scalars in use (issue #92).
   integer(I4P)              :: iq_scalar1=0_I4P     !< Slot of the first passive scalar.
   real(R8P),    allocatable :: emin(:,:)            !< Minimum corner of each region [3, regions_number].
   real(R8P),    allocatable :: emax(:,:)            !< Maximum corner of each region [3, regions_number].
   real(R8P)                 :: gamma=0._R8P         !< Specific heats ratio.
   real(R8P)                 :: eos_arg=0._R8P       !< EOS parameter of the barotropic models (issue #100): c0^2 or
                                                    !< the table id (physics%eos_arg).
   real(R8P)                 :: prim_1(8)=0._R8P     !< Primitive state of region 1, the free stream (first nprim used).
   real(R8P)                 :: s=0._R8P             !< Uniform: relative amplitude of the seeded perturbation.
   real(R8P)                 :: channel(7)=0._R8P    !< Channel: density, bulk velocity, wall Mach number, half height, Lx, Lz, perturbation.
   real(R8P)                 :: bl(5)=0._R8P         !< Boundary layer: delta, free-stream density, speed, pressure, wall position.
   real(R8P), allocatable    :: bl_prof(:,:)         !< Boundary layer: profile table [7, rows].
   real(R8P)                 :: tg(4)=0._R8P         !< Taylor-Green: density, velocity, Mach number, length.
   real(R8P)                 :: hit(4)=0._R8P        !< Isotropic turbulence: density, u_rms, turbulent Mach number, k_0.
   integer(I4P)              :: hit_seed=1_I4P       !< Isotropic turbulence: seed of the random phases.
   real(R8P)                 :: vortex(4)=0._R8P     !< Isentropic vortex: x0, y0, radius, strength.
   real(R8P)                 :: vortex_sep=0._R8P    !< Isentropic vortex: half-separation `d0` of a co-rotating pair (#186, 2.1).
   real(R8P)                 :: svortex(4)=0._R8P    !< Supersonic vortex: x0, y0, inner radius, inner Mach number.
   logical                   :: has_shock=.false.    !< Isentropic vortex: a stationary shock at `shock_x` (issue #119, T2.7).
   real(R8P)                 :: shock_x=0._R8P       !< Isentropic vortex: position of the stationary shock.
   integer(I4P)              :: pulse_axis=0_I4P     !< GLM pulse: axis, 1=x, 2=y, 3=z.
   real(R8P)                 :: pulse(3)=0._R8P      !< GLM pulse: center, width, amplitude.
   real(R8P)                 :: peak(4)=0._R8P       !< div(B) peak: x0, y0, radius, amplitude.
   character(:), allocatable :: wave                 !< Linear wave family: fast, alfven, slow, entropy.
   real(R8P)                 :: wave_par(3)=0._R8P   !< Linear wave, CPAW: angle (degrees), amplitude, wavelength.
   real(R8P)                 :: wave_env(2)=0._R8P   !< Sine wave: Gaussian envelope width (0: none) and centre along n (issue #121).
   real(R8P)                 :: wave_r(NV_MHD)=0._R8P !< Linear wave: right eigenvector, global frame.
   real(R8P)                 :: b_par=0._R8P         !< CPAW: field along the wave normal.
   real(R8P)                 :: polarisation=0._R8P  !< CPAW: +1 right, -1 left.
   real(R8P)                 :: mvortex(5)=0._R8P    !< Magnetised vortex: x0, y0, radius, kappa, mu.
   real(R8P)                 :: rotor(6)=0._R8P      !< MHD rotor: x0, y0, r0, r1, rho_in, v0.
   real(R8P)                 :: loop(4)=0._R8P       !< Field loop: x0, y0, radius, amplitude.
   real(R8P)                 :: rotated(6)=0._R8P    !< Rotated Riemann: normal x, y, interface 1, 2, period, width 2.
   real(R8P)                 :: prim_2(8)=0._R8P     !< Primitive state of region 2 (global frame, first nprim used).
   integer(I4P)              :: shu_osher_axis=0_I4P !< Shu-Osher: axis, 1=x, 2=y, 3=z.
   real(R8P)                 :: shu_osher(3)=0._R8P  !< Shu-Osher: interface, density amplitude, density wavenumber.
   real(R8P)                 :: gradient(3)=0._R8P   !< Linear: relative gradient g, q = q_1 (1 + g . x).
   integer(I4P)              :: degree=1_I4P         !< Polynomial: degree n, q = q_1 (1 + sum_d g_d x_d^n).
   character(:), allocatable :: sine_mode            !< Sine wave: shear, acoustic, entropy, magnetic or jeans.
   real(R8P)                 :: four_pi_g=0._R8P     !< Sine wave, jeans: 4 pi G of the self-gravity.
   real(R8P)                 :: couette(4)=0._R8P    !< Couette: fixed wall y, height, moving wall velocity, T_wall.
   real(R8P)                 :: couette_heat=0._R8P  !< Couette: mu U^2 / (k H), the temperature rise scale.
   real(R8P)                 :: R=0._R8P             !< Gas constant.
   real(R8P)                 :: becker(2)=0._R8P     !< Becker shock: upstream Mach number, shock position.
   real(R8P)                 :: becker_mu=0._R8P     !< Becker shock: viscosity.
   real(R8P)                 :: cp=0._R8P            !< Specific heat at constant pressure.
   real(R8P)                 :: g(3)=0._R8P          !< Atmospheres: gravity.
   real(R8P)                 :: polytropic_gamma=0._R8P !< Polytropic atmosphere: exponent G of p ~ rho^G.
   real(R8P)                 :: atm_pulse(5)=0._R8P  !< Atmospheres: pressure pulse amplitude (relative), centre, width.
   real(R8P)                 :: atm_pulse_rho=0._R8P !< Atmospheres: optional isobaric density pulse amplitude (#186, 3.1).
   real(R8P)                 :: atm_pulse_wz=0._R8P  !< Atmospheres: optional vertical Gaussian width `pulse_width_z` (#186, 3.1).
   real(R8P)                 :: atm_pulse_w=0._R8P   !< Atmospheres: optional vertical velocity pulse amplitude `pulse_w_amplitude` (#186, 3.3).
   real(R8P)                 :: atm_pulse_kz=0._R8P  !< Atmospheres: optional vertical carrier wavenumber `pulse_kz` (#186, 3.3).
   real(R8P)                 :: rt(6)=0._R8P         !< Rayleigh-Taylor: height, width, density ratio, wavelength,
                                                     !< seed amplitude, seed width.
   integer(I4P)              :: rt_axis=0_I4P        !< Rayleigh-Taylor: axis of the gravity.
   integer(I4P)              :: rt_t1=0_I4P          !< Rayleigh-Taylor: axis of the seeded mode.
   real(R8P)                 :: star(6)=0._R8P       !< Polytrope: radius, central density, centre, pressure factor.
   real(R8P)                 :: star_k=0._R8P        !< Polytrope: K of p = K rho^2 in equilibrium, 2 G a^2 / pi.
   real(R8P)                 :: star_gm=0._R8P       !< Polytrope: G M of the star, 4 G rho_c a^3 / pi.
   real(R8P)                 :: sis(5)=0._R8P        !< Singular isothermal sphere: centre, overdensity A, G.
   real(R8P)                 :: be(6)=0._R8P         !< Bonnor-Ebert sphere: centre, central density, overdensity,
                                                     !< r_0 (#100).
   real(R8P)                 :: bb(7)=0._R8P         !< Boss-Bodenheimer cloud: radius, density, omega, amplitude,
                                                     !< centre (#100).
   type(flume_planetary_object) :: planetary         !< Planetary frame & basal topography copy (#186).
   real(R8P)                 :: lake_pulse(4)=0._R8P !< Lake-at-rest Gaussian surface pulse: amplitude, x, y, width (#186).
   character(:), allocatable :: jet_preset           !< Polar-jet preset name (#186, 1.3).
   logical                   :: pj_is_3d=.false.     !< True on 3-D ideal-gas stratified thermal-wind `polar-jet` (#186, G3).
   real(R8P)                 :: jet_h0=0._R8P        !< Polar-jet reference thickness `H_0` (or geopotential anchor in 3-D).
   real(R8P)                 :: jet_p_base=0._R8P    !< 3-D polar-jet reference pressure `p(r_ref, z_min)` (#186, G3).
   real(R8P)                 :: jet_t0=0._R8P        !< 3-D polar-jet reference temperature `T_0` (#186, G3).
   real(R8P)                 :: jet_z_min=0._R8P     !< 3-D polar-jet reference altitude `z_min` (#186, G3).
   real(R8P)                 :: jet_shear_height=0._R8P !< 3-D polar-jet baroclinic decay height `H_shear` (`0`: barotropic).
   real(R8P)                 :: jet_u0=0._R8P        !< Polar-jet peak eastward velocity.
   real(R8P)                 :: jet_lat_deg=78._R8P  !< Polar-jet center `|phi_pg|` [deg] (or radius on `f-plane`).
   real(R8P)                 :: jet_fwhm_m=1._R8P    !< Polar-jet meridional FWHM.
   logical                   :: init_pv_tracer=.true.!< Initialize `s1 = (f + zeta) / H` when `passive_scalars >= 1`.
   integer(I4P)              :: pert_m=0_I4P         !< Azimuthal perturbation wavenumber (`0`: unperturbed).
   integer(I4P)              :: pert_m_max=0_I4P     !< Upper wavenumber of broad-spectrum seed (`0`: single `pert_m`, #186 G2).
   real(R8P)                 :: pert_amp=0._R8P      !< Azimuthal perturbation velocity amplitude.
   real(R8P)                 :: pj_rmax=1._R8P       !< Radial extent of `polar-jet` 1-D balance table.
   real(R8P)                 :: pj_inv_rmax2=1._R8P  !< `1 / pj_rmax^2` for `f-plane` or conformal evaluation.
   real(R8P)                 :: pj_r_pert=1._R8P     !< Perturbation center stereographic radius.
   real(R8P)                 :: pj_m_pert=1._R8P     !< Map factor `m_map(pj_r_pert)`.
   real(R8P)                 :: pj_w_pert=1._R8P     !< Perturbation radial width in stereographic chart units.
   real(R8P)                 :: pj_h(POLAR_JET_NQ)=0._R8P       !< Balanced thickness `H(r_i)`.
   real(R8P)                 :: pj_dh_dr(POLAR_JET_NQ)=0._R8P   !< Radial derivative `dH/dr(r_i)`.
   real(R8P)                 :: pj_vth(POLAR_JET_NQ)=0._R8P     !< Azimuthal velocity `v_theta(r_i)`.
   real(R8P)                 :: pj_dvth_dr(POLAR_JET_NQ)=0._R8P !< Radial derivative `dv_theta/dr(r_i)`.
   real(R8P)                 :: pj_absvort(POLAR_JET_NQ)=0._R8P !< Background absolute vorticity `f_cor + zeta_rel`.
   contains
      ! public methods
      procedure, pass(self) :: description            !< Return pretty-printed object description.
      procedure, pass(self) :: initialize             !< Initialize initial conditions.
      procedure, pass(self) :: load_from_file         !< Load config from file.
      procedure, pass(self) :: set_initial_conditions !< Set initial conditions on the blocks interior.
      procedure, pass(self) :: set_equilibrium        !< Set the hydrostatic equilibrium on the blocks interior.
      procedure, pass(self) :: set_polar_jet_3d_teq   !< Populate 3-D axisymmetric thermal-wind `T_eq(r, z)` (#186, 4.1).
      procedure, pass(self) :: build_planetary_sponge !< Build outer axisymmetric sponge Chebyshev tables (#186, G1).
      procedure, pass(self) :: is_barotropic_safe     !< True if the IC type builds its density without gamma (#100).
      procedure, pass(self) :: atmosphere_state       !< Primitive state of the atmosphere at a point (#73, #186 2.2).
      ! private methods
      procedure, pass(self), private :: load_polar_jet_from_file!< Load `polar-jet` config and build 1-D balance table.
      procedure, pass(self), private :: set_polar_jet_3d_column !< Populate one 3-D thermal-wind-balanced `(i, j)` column.
      procedure, pass(self), private :: set_isotropic_turbulence!< Set the isotropic turbulence field (#119).
endtype flume_ic_object

contains
   ! public methods
   pure function is_barotropic_safe(self) result(safe)
   !< Return true if the IC type is defined for a barotropic gas (issue #100): its density, velocity and scalars are
   !< inputs or gamma-free formulas, and the pressure, which the barotropic gas ignores, enters nothing else. Refused:
   !< the isentropic vortex (rho from the adiabat, ^(1/(gamma-1))); the atmospheres and the polytrope (gamma-law
   !< equilibria); the dissipation ICs with their module; the MHD vortex (a pressure-balanced equilibrium) and the
   !< Orszag-Tang vortex (its density `gamma^2 / (4 pi)` presumes `gamma = 5/3`). The MHD ICs whose density, velocity and
   !< field are inputs or gamma-free formulas are accepted with the barotropic MHD models (P5); the linear wave takes
   !< their eigenvectors. The isothermal spheres (P4), singular and Bonnor-Ebert, are defined for the isothermal gas
   !< only.
   class(flume_ic_object), intent(in) :: self !< Initial conditions.
   logical                            :: safe !< IC type defined for a barotropic gas.

   safe = any(self%ic_type == [character(15) :: IC_UNIFORM_STR, IC_RIEMANN_PROBLEM_STR, IC_ROTATED_RIEMANN_STR, &
                                                IC_SINE_WAVE_STR, IC_LINEAR_STR, IC_POLYNOMIAL_STR, IC_SHU_OSHER_STR])
   if (self%model == MODEL_EULER_ISO) safe = safe .or. self%ic_type == IC_SIS_STR .or. self%ic_type == IC_BE_STR
   if (self%model == MODEL_EULER_BARO) safe = safe .or. self%ic_type == IC_ISENTROPIC_VORTEX_STR
   safe = safe .or. self%ic_type == IC_BB_STR .or. self%ic_type == IC_LAKE_AT_REST_STR .or. &
          self%ic_type == IC_POLAR_JET_STR
   if (.not.is_hydrodynamic(self%model)) &
      safe = safe .or. any(self%ic_type == [character(15) :: IC_GLM_PULSE_STR, IC_DIVB_PEAK_STR, IC_MHD_LINEAR_WAVE_STR, &
                                                             IC_MHD_CPAW_STR, IC_MHD_ROTOR_STR, IC_FIELD_LOOP_STR])
   endfunction is_barotropic_safe

   function description(self) result(desc)
   !< Return a pretty-formatted object description.
   class(flume_ic_object), intent(in) :: self             !< Initial conditions.
   character(len=:), allocatable      :: desc             !< Description.
   character(len=1), parameter        :: NL=new_line('a') !< New line character.

   desc =       mpih%myrankstr//'Initial conditions main data'//NL
   desc = desc//mpih%myrankstr//'  type:           '//self%ic_type//NL
   desc = desc//mpih%myrankstr//'  amr_iterations: '//trim(str(self%amr_iterations))//NL
   desc = desc//mpih%myrankstr//'  regions_number: '//trim(str(self%regions_number))
   if (self%ic_type == IC_UNIFORM_STR) &
   desc = desc//NL//mpih%myrankstr//'  s:              '//trim(str(self%s))
   if (self%ic_type == IC_ISOTROPIC_TURB_STR) &
   desc = desc//NL//mpih%myrankstr//'  isotropic-turbulence: '//trim(str(self%hit))//', seed '//trim(str(self%hit_seed))
   if (self%ic_type == IC_TAYLOR_GREEN_STR) &
   desc = desc//NL//mpih%myrankstr//'  taylor-green:   '//trim(str(self%tg))
   if (self%ic_type == IC_ISENTROPIC_VORTEX_STR) then
      desc = desc//NL//mpih%myrankstr//'  vortex:         '//trim(str(self%vortex))
      if (self%vortex_sep > 0._R8P) desc = desc//', sep '//trim(str(self%vortex_sep))
   endif
   if (self%ic_type == IC_SUPERSONIC_VORTEX_STR) &
   desc = desc//NL//mpih%myrankstr//'  supersonic vortex: '//trim(str(self%svortex))
   if (self%ic_type == IC_GLM_PULSE_STR) &
   desc = desc//NL//mpih%myrankstr//'  pulse:          axis '//trim(str(self%pulse_axis))//', '//trim(str(self%pulse))
   if (self%ic_type == IC_DIVB_PEAK_STR) &
   desc = desc//NL//mpih%myrankstr//'  peak:           '//trim(str(self%peak))
   if (self%ic_type == IC_MHD_LINEAR_WAVE_STR) &
   desc = desc//NL//mpih%myrankstr//'  wave:           '//self%wave//', '//trim(str(self%wave_par))
   if (self%ic_type == IC_MHD_CPAW_STR) &
   desc = desc//NL//mpih%myrankstr//'  cpaw:           b_par '//trim(str(self%b_par))//', polarisation '// &
                                    trim(str(self%polarisation))//', '//trim(str(self%wave_par))
   if (self%ic_type == IC_MHD_VORTEX_STR) &
   desc = desc//NL//mpih%myrankstr//'  mhd vortex:     '//trim(str(self%mvortex))
   if (self%ic_type == IC_MHD_ROTOR_STR) &
   desc = desc//NL//mpih%myrankstr//'  rotor:          '//trim(str(self%rotor))
   if (self%ic_type == IC_FIELD_LOOP_STR) &
   desc = desc//NL//mpih%myrankstr//'  field loop:     '//trim(str(self%loop))
   if (self%ic_type == IC_ROTATED_RIEMANN_STR) &
   desc = desc//NL//mpih%myrankstr//'  rotated:        '//trim(str(self%rotated))
   if (self%ic_type == IC_SHU_OSHER_STR) &
   desc = desc//NL//mpih%myrankstr//'  shu-osher:      axis '//trim(str(self%shu_osher_axis))//', '// &
                                    trim(str(self%shu_osher))
   if (self%ic_type == IC_LINEAR_STR .or. self%ic_type == IC_POLYNOMIAL_STR) &
   desc = desc//NL//mpih%myrankstr//'  gradient:       '//trim(str(self%gradient))//', degree '//trim(str(self%degree))
   if (self%ic_type == IC_BECKER_STR) &
   desc = desc//NL//mpih%myrankstr//'  becker shock:   '//trim(str(self%becker))
   if (self%ic_type == IC_COUETTE_STR) &
   desc = desc//NL//mpih%myrankstr//'  couette:        '//trim(str(self%couette))
   if (self%ic_type == IC_SINE_WAVE_STR) &
   desc = desc//NL//mpih%myrankstr//'  sine wave:      '//self%sine_mode//', '//trim(str(self%wave_par))
   if (self%ic_type == IC_SINE_WAVE_STR .and. self%wave_env(1) > 0._R8P) &
   desc = desc//NL//mpih%myrankstr//'  envelope:       width '//trim(str(self%wave_env(1)))//', centre '//trim(str(self%wave_env(2)))
   if (self%ic_type == IC_ISOTHERMAL_ATM_STR .or. self%ic_type == IC_POLYTROPIC_ATM_STR) &
   desc = desc//NL//mpih%myrankstr//'  atmosphere:     g '//trim(str(self%g))//', polytropic_gamma '// &
                                    trim(str(self%polytropic_gamma))//', pulse '//trim(str(self%atm_pulse))// &
                                    ', pulse_rho '//trim(str(self%atm_pulse_rho))//', wz '//trim(str(self%atm_pulse_wz))
   if (self%ic_type == IC_RAYLEIGH_TAYLOR_STR) &
   desc = desc//NL//mpih%myrankstr//'  rayleigh-taylor: g '//trim(str(self%g))//', height, width, ratio, '// &
                                    'wavelength, amplitude, seed width '//trim(str(self%rt))
   if (self%ic_type == IC_POLYTROPE_STR) &
   desc = desc//NL//mpih%myrankstr//'  polytrope:      radius, central density, centre, pressure factor '// &
                                    trim(str(self%star))//', K '//trim(str(self%star_k))
   if (self%ic_type == IC_SIS_STR) &
   desc = desc//NL//mpih%myrankstr//'  singular isothermal sphere: centre, overdensity, G '//trim(str(self%sis))
   if (self%ic_type == IC_BE_STR) &
   desc = desc//NL//mpih%myrankstr//'  bonnor-ebert:   centre, central density, overdensity, r_0 '//trim(str(self%be))
   if (self%ic_type == IC_BB_STR) &
   desc = desc//NL//mpih%myrankstr//'  boss-bodenheimer: radius, density, omega, amplitude, centre '//trim(str(self%bb))
   if (self%ic_type == IC_LAKE_AT_REST_STR) &
   desc = desc//NL//mpih%myrankstr//'  lake-at-rest:   pulse amplitude, x, y, width '//trim(str(self%lake_pulse))
   if (self%ic_type == IC_POLAR_JET_STR) then
      if (self%pj_is_3d) then
         desc = desc//NL//mpih%myrankstr//'  polar-jet (3D): preset '//self%jet_preset//', p_base '//           &
                          trim(str(self%jet_p_base))//', T0 '//trim(str(self%jet_t0))//', z_min '//              &
                          trim(str(self%jet_z_min))//', H_shear '//trim(str(self%jet_shear_height))//', U0 '//  &
                          trim(str(self%jet_u0))//', lat '//trim(str(self%jet_lat_deg))//', pert m='//          &
                          trim(str(self%pert_m))//' amp='//trim(str(self%pert_amp))
      else
         desc = desc//NL//mpih%myrankstr//'  polar-jet:      preset '//self%jet_preset//', H0 '//               &
                          trim(str(self%jet_h0))//', U0 '//trim(str(self%jet_u0))//', lat '//                   &
                          trim(str(self%jet_lat_deg))//', pert m='//trim(str(self%pert_m))//' amp='//           &
                          trim(str(self%pert_amp))
      endif
   endif
   endfunction description

   subroutine initialize(self, file_parameters, physics, length_ref, velocity_ref)
   !< Initialize initial conditions.
   class(flume_ic_object),     intent(inout)        :: self            !< Initial conditions.
   type(file_ini),             intent(in)           :: file_parameters !< Simulation parameters ini file handler.
   type(flume_physics_object), intent(in)           :: physics         !< Physics (for the regions state conversion).
   real(R8P),                  intent(in), optional :: length_ref      !< `[reference] length` (`1` when absent).
   real(R8P),                  intent(in), optional :: velocity_ref    !< `[reference] velocity` (`1` when absent).

   print '(A)', mpih%myrankstr//'flume_ic_object%initialize start'
   call self%load_from_file(file_parameters=file_parameters, physics=physics, length_ref=length_ref, velocity_ref=velocity_ref)
   print '(A)', self%description()
   print '(A)', mpih%myrankstr//'flume_ic_object%initialize finish'
   endsubroutine initialize

   subroutine load_from_file(self, file_parameters, physics, length_ref, velocity_ref)
   !< Load config from file; every key used by the selected type is required and an unknown type is fatal.
   class(flume_ic_object),     intent(inout)        :: self            !< Initial conditions.
   type(file_ini),             intent(in)           :: file_parameters !< Simulation parameters ini file handler.
   type(flume_physics_object), intent(in)           :: physics         !< Physics (for the regions state conversion).
   real(R8P),                  intent(in), optional :: length_ref      !< `[reference] length` (`1` when absent).
   real(R8P),                  intent(in), optional :: velocity_ref    !< `[reference] velocity` (`1` when absent).
   character(999)                            :: buff            !< Option value buffer.
   integer(I4P)                              :: ios             !< Status of the conversion of a value.
   character(:), allocatable                 :: sname           !< Region section name.
   real(R8P)                                 :: prim(8)         !< Region primitive state (first nprim used).
   real(R8P)                                 :: extent(6)       !< Region extents.
   integer(I4P)                              :: error           !< Error status.
   integer(I4P)                              :: r, k            !< Counters.

   self%gamma     = physics%gamma
   self%eos_arg   = physics%eos_arg
   self%R         = physics%R
   self%cp        = physics%cp
   self%model     = physics%model
   self%planetary = physics%planetary
   select case(self%model)
   case(MODEL_EULER, MODEL_EULER_DE, MODEL_EULER_PS, MODEL_EULER_DE_PS, MODEL_EULER_ISO, MODEL_EULER_BARO)
      self%nprim = 5_I4P
   case(MODEL_MHD, MODEL_MHD_GLM, MODEL_MHD_EGLM, MODEL_MHD_ISO, MODEL_MHD_GLM_ISO, MODEL_MHD_BARO, MODEL_MHD_GLM_BARO)
      self%nprim = 8_I4P
   case default
      call mpih%error_stop(msg=': no initial conditions for physical model "'//physics%physical_model//'"')
   endselect
   prim = 0._R8P

   call ini_get(file_parameters, INI_SECTION_NAME, 'amr_iterations', self%amr_iterations)
   self%amr_iterations = max(0_I4P, self%amr_iterations)
   call ini_get(file_parameters, INI_SECTION_NAME, 'type', buff)
   self%ic_type = trim(adjustl(buff))
   call ini_check()
   select case(self%ic_type)
   case(IC_UNIFORM_STR)
      self%regions_number = 1_I4P
      call ini_get(file_parameters, INI_SECTION_NAME, 's', self%s)
      call ini_check()
   case(IC_CHANNEL_STR)
      if (self%model /= MODEL_EULER) call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_CHANNEL_STR//' requires [physics].(physical_model) = euler')
      self%regions_number = 0_I4P
      do k=1, 7
         call ini_get(file_parameters, INI_SECTION_NAME, trim(CHANNEL_KEY(k)), self%channel(k))
         call ini_check()
         if (k < 7 .and. .not.(self%channel(k) > 0._R8P)) &
            call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].('//trim(CHANNEL_KEY(k))//') must be positive')
      enddo
   case(IC_BOUNDARY_LAYER_STR)
      if (self%model /= MODEL_EULER) call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_BOUNDARY_LAYER_STR//' requires [physics].(physical_model) = euler')
      self%regions_number = 0_I4P
      do k=1, 4
         buff = trim(BL_KEY(k))
         call ini_get(file_parameters, INI_SECTION_NAME, trim(buff), self%bl(k))
         call ini_check()
         if (.not.(self%bl(k) > 0._R8P)) call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].('//trim(buff)//') must be positive')
      enddo
      call ini_get(file_parameters, INI_SECTION_NAME, 'bl_wall', self%bl(5), default=0._R8P)
      call ini_get(file_parameters, INI_SECTION_NAME, 'bl_profile', buff)
      call ini_check()
      call load_profile(filename=trim(adjustl(buff)), prof=self%bl_prof)
   case(IC_TAYLOR_GREEN_STR)
      if (self%model /= MODEL_EULER .and. self%model /= MODEL_EULER_DE) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_TAYLOR_GREEN_STR//' requires '// &
                                  '[physics].(physical_model) = euler or euler-de')
      self%regions_number = 0_I4P
      do k=1, 3
         call ini_get(file_parameters, INI_SECTION_NAME, trim(TG_KEY(k)), self%tg(k))
         call ini_check()
         if (.not.(self%tg(k) > 0._R8P)) &
            call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].('//trim(TG_KEY(k))//') must be positive')
      enddo
      self%tg(4) = 1._R8P
      call ini_get(file_parameters, INI_SECTION_NAME, 'tg_length', self%tg(4), default=1._R8P)
      call ini_check()
      if (.not.(self%tg(4) > 0._R8P)) call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(tg_length) must be positive')
   case(IC_ISOTROPIC_TURB_STR)
      if (self%model /= MODEL_EULER .and. self%model /= MODEL_EULER_DE) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_ISOTROPIC_TURB_STR//' requires '// &
                                  '[physics].(physical_model) = euler or euler-de')
      self%regions_number = 0_I4P
      do k=1, 4
         call ini_get(file_parameters, INI_SECTION_NAME, trim(HIT_KEY(k)), self%hit(k))
         call ini_check()
         if (.not.(self%hit(k) > 0._R8P)) &
            call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].('//trim(HIT_KEY(k))//') must be positive')
      enddo
      self%hit_seed = 1_I4P
      call ini_get(file_parameters, INI_SECTION_NAME, 'hit_seed', self%hit_seed, default=1_I4P)
      call ini_check()
      if (self%hit_seed <= 0_I4P) call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(hit_seed) must be positive')
   case(IC_ISENTROPIC_VORTEX_STR)
      if (.not.is_hydrodynamic(self%model)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_ISENTROPIC_VORTEX_STR//' requires '// &
                                  '[physics].(physical_model) = euler or euler-de')
      if (self%model == MODEL_EULER_BARO) then
         if (eos_tables_segments(nint(self%eos_arg, I4P)) /= 1_I4P .or. &
             abs(eos_tables_exponents(1,nint(self%eos_arg, I4P)) - 2._R8P) > 1.e-12_R8P) &
            call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_ISENTROPIC_VORTEX_STR// &
                                     ' with [eos].(type)=barotropic requires exponents = 2 (issue #186, 2.1)')
      endif
      self%regions_number = 1_I4P
      do k=1, 4
         call ini_get(file_parameters, INI_SECTION_NAME, trim(VORTEX_KEY(k)), self%vortex(k))
         call ini_check()
      enddo
      if (self%vortex(3) <= 0._R8P) call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(radius) must be positive')
      call ini_get(file_parameters, INI_SECTION_NAME, 'vortex_separation', self%vortex_sep, default=0._R8P)
      call ini_check()
      if (self%vortex_sep < 0._R8P) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(vortex_separation) must be non-negative')
      ! issue #119, T2.7: optional, a stationary shock normal to x; region 1 is its supersonic upstream state, the vortex meant to lie in it
      call file_parameters%get(section_name=INI_SECTION_NAME, option_name='shock_x', val=buff, error=error)
      self%has_shock = error == 0
      if (self%has_shock) then
         if (has_inert_energy(self%model)) &
            call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(shock_x) requires an ideal-gas equation of state')
         ios = verify(trim(adjustl(buff)), '0123456789+-.eEdD')
         if (ios == 0) read(buff, *, iostat=ios) self%shock_x
         if (ios /= 0) call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(shock_x) is not a number')
      endif
   case(IC_SUPERSONIC_VORTEX_STR)
      if (.not.is_hydrodynamic(self%model)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_SUPERSONIC_VORTEX_STR//' requires '// &
                                  '[physics].(physical_model) = euler or euler-de')
      self%regions_number = 1_I4P
      do k=1, 4
         call ini_get(file_parameters, INI_SECTION_NAME, trim(SVORTEX_KEY(k)), self%svortex(k))
      enddo
      call ini_check()
      if (.not.(self%svortex(3) > 0._R8P .and. self%svortex(4) > 0._R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(r_inner, mach) must be positive')
   case(IC_GLM_PULSE_STR)
      if (is_hydrodynamic(self%model)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_GLM_PULSE_STR//' requires '// &
                                  '[physics].(physical_model) = mhd-ideal')
      self%regions_number = 1_I4P
      call ini_get(file_parameters, INI_SECTION_NAME, 'pulse_axis', buff)
      call ini_check()
      select case(trim(adjustl(buff)))
      case('x')
         self%pulse_axis = 1_I4P
      case('y')
         self%pulse_axis = 2_I4P
      case('z')
         self%pulse_axis = 3_I4P
      case default
         call mpih%error_stop(msg=': unknown ['//INI_SECTION_NAME//'].(pulse_axis) "'//trim(adjustl(buff))// &
                                  '"; expected one of x, y, z')
      endselect
      do k=1, 3
         call ini_get(file_parameters, INI_SECTION_NAME, trim(PULSE_KEY(k)), self%pulse(k))
         call ini_check()
      enddo
      if (self%pulse(2) <= 0._R8P) call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(pulse_width) must be positive')
   case(IC_DIVB_PEAK_STR)
      if (is_hydrodynamic(self%model)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_DIVB_PEAK_STR//' requires '// &
                                  '[physics].(physical_model) = mhd-ideal')
      self%regions_number = 1_I4P
      do k=1, 4
         call ini_get(file_parameters, INI_SECTION_NAME, trim(PEAK_KEY(k)), self%peak(k))
         call ini_check()
      enddo
      if (self%peak(3) <= 0._R8P) call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(peak_radius) must be positive')
   case(IC_MHD_LINEAR_WAVE_STR)
      if (is_hydrodynamic(self%model)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_MHD_LINEAR_WAVE_STR//' requires '// &
                                  '[physics].(physical_model) = mhd-ideal')
      self%regions_number = 1_I4P
      call ini_get(file_parameters, INI_SECTION_NAME, 'wave', buff)
      self%wave = trim(adjustl(buff))
      call ini_check()
      select case(self%wave)
      case('fast', 'alfven', 'slow', 'entropy')
      case default
         call mpih%error_stop(msg=': unknown ['//INI_SECTION_NAME//'].(wave) "'//self%wave// &
                                  '"; expected one of fast, alfven, slow, entropy')
      endselect
      if (has_inert_energy(self%model) .and. self%wave == 'entropy') &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(wave) = entropy: a barotropic gas has no entropy mode '// &
                                  '(issue #100, P5); expected one of fast, alfven, slow')
      do k=1, 3
         call ini_get(file_parameters, INI_SECTION_NAME, trim(WAVE_KEY(k)), self%wave_par(k))
         call ini_check()
      enddo
      if (self%wave_par(3) <= 0._R8P) call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(wavelength) must be positive')
   case(IC_MHD_CPAW_STR)
      if (is_hydrodynamic(self%model)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_MHD_CPAW_STR//' requires '// &
                                  '[physics].(physical_model) = mhd-ideal')
      self%regions_number = 1_I4P
      call ini_get(file_parameters, INI_SECTION_NAME, 'polarisation', buff)
      call ini_check()
      select case(trim(adjustl(buff)))
      case('right')
         self%polarisation =  1._R8P
      case('left')
         self%polarisation = -1._R8P
      case default
         call mpih%error_stop(msg=': unknown ['//INI_SECTION_NAME//'].(polarisation) "'//trim(adjustl(buff))// &
                                  '"; expected one of right, left')
      endselect
      do k=1, 3
         call ini_get(file_parameters, INI_SECTION_NAME, trim(WAVE_KEY(k)), self%wave_par(k))
         call ini_check()
      enddo
      if (self%wave_par(3) <= 0._R8P) call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(wavelength) must be positive')
      call ini_get(file_parameters, INI_SECTION_NAME, 'b_par', self%b_par)
      call ini_check()
      if (self%b_par == 0._R8P) call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(b_par) must be non-zero')
   case(IC_MHD_VORTEX_STR)
      if (is_hydrodynamic(self%model)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_MHD_VORTEX_STR//' requires '// &
                                  '[physics].(physical_model) = mhd-ideal')
      self%regions_number = 1_I4P
      do k=1, 5
         call ini_get(file_parameters, INI_SECTION_NAME, trim(MHD_VORTEX_KEY(k)), self%mvortex(k))
         call ini_check()
      enddo
      if (self%mvortex(3) <= 0._R8P) call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(radius) must be positive')
   case(IC_ORSZAG_TANG_STR)
      if (is_hydrodynamic(self%model)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_ORSZAG_TANG_STR//' requires '// &
                                  '[physics].(physical_model) = mhd-ideal')
      self%regions_number = 0_I4P
   case(IC_MHD_ROTOR_STR)
      if (is_hydrodynamic(self%model)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_MHD_ROTOR_STR//' requires '// &
                                  '[physics].(physical_model) = mhd-ideal')
      self%regions_number = 1_I4P
      do k=1, 6
         call ini_get(file_parameters, INI_SECTION_NAME, trim(ROTOR_KEY(k)), self%rotor(k))
         call ini_check()
      enddo
      if (self%rotor(3) <= 0._R8P .or. self%rotor(4) <= self%rotor(3)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'] needs 0 < r0 < r1')
      if (self%rotor(5) <= 0._R8P) call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(rho_in) must be positive')
   case(IC_FIELD_LOOP_STR)
      if (is_hydrodynamic(self%model)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_FIELD_LOOP_STR//' requires '// &
                                  '[physics].(physical_model) = mhd-ideal')
      self%regions_number = 1_I4P
      do k=1, 4
         call ini_get(file_parameters, INI_SECTION_NAME, trim(LOOP_KEY(k)), self%loop(k))
         call ini_check()
      enddo
      if (self%loop(3) <= 0._R8P) call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(loop_radius) must be positive')
   case(IC_ROTATED_RIEMANN_STR)
      self%regions_number = 2_I4P
      do k=1, 6
         call ini_get(file_parameters, INI_SECTION_NAME, trim(ROTATED_KEY(k)), self%rotated(k))
         call ini_check()
      enddo
      if (self%rotated(1) == 0._R8P .and. self%rotated(2) == 0._R8P) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(normal_x, normal_y) must not both be 0')
      if (self%rotated(5) <= 0._R8P) call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(period) must be positive')
      if (self%rotated(4) <= self%rotated(3) .or. self%rotated(6) < 0._R8P .or. &
          self%rotated(4) + self%rotated(6) >= self%rotated(3) + self%rotated(5)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'] needs interface_1 < interface_2, interface_2_width >= 0 '// &
                                  'and interface_2 + interface_2_width < interface_1 + period')
   case(IC_SHU_OSHER_STR)
      if (.not.is_hydrodynamic(self%model)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_SHU_OSHER_STR//' requires '// &
                                  '[physics].(physical_model) = euler or euler-de')
      self%regions_number = 2_I4P
      call ini_get(file_parameters, INI_SECTION_NAME, 'axis', buff)
      call ini_check()
      select case(trim(adjustl(buff)))
      case('x')
         self%shu_osher_axis = 1_I4P
      case('y')
         self%shu_osher_axis = 2_I4P
      case('z')
         self%shu_osher_axis = 3_I4P
      case default
         call mpih%error_stop(msg=': unknown ['//INI_SECTION_NAME//'].(axis) "'//trim(adjustl(buff))// &
                                  '"; expected one of x, y, z')
      endselect
      do k=1, 3
         call ini_get(file_parameters, INI_SECTION_NAME, trim(SHU_OSHER_KEY(k)), self%shu_osher(k))
         call ini_check()
      enddo
   case(IC_LINEAR_STR, IC_POLYNOMIAL_STR)
      self%regions_number = 1_I4P
      do k=1, 3
         call ini_get(file_parameters, INI_SECTION_NAME, trim(LINEAR_KEY(k)), self%gradient(k))
         call ini_check()
      enddo
      self%degree = 1_I4P
      if (self%ic_type == IC_POLYNOMIAL_STR) then
         call ini_get(file_parameters, INI_SECTION_NAME, 'degree', self%degree)
         call ini_check()
         if (self%degree < 1_I4P) call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(degree) must be >= 1')
      endif
   case(IC_BECKER_STR)
      if (.not.is_hydrodynamic(self%model)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_BECKER_STR//' requires '// &
                                  '[physics].(physical_model) = euler or euler-de')
      if (.not.(physics%dissipation%mu > 0._R8P) .or. physics%dissipation%viscosity_law /= 'constant' .or. &
          abs(physics%dissipation%k - physics%dissipation%mu * physics%cp / 0.75_R8P) >                   &
          1.e-12_R8P * physics%dissipation%k)                                                             &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_BECKER_STR//' is exact only with a '// &
                                  'constant viscosity and [physics].(prandtl) = 0.75')
      self%regions_number = 1_I4P
      do k=1, 2
         call ini_get(file_parameters, INI_SECTION_NAME, trim(BECKER_KEY(k)), self%becker(k))
         call ini_check()
      enddo
      if (.not.(self%becker(1) > 1._R8P)) call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(mach) must exceed 1')
      self%becker_mu = physics%dissipation%mu
   case(IC_COUETTE_STR)
      if (.not.is_hydrodynamic(self%model)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_COUETTE_STR//' requires '// &
                                  '[physics].(physical_model) = euler or euler-de')
      if (.not.(physics%dissipation%mu > 0._R8P .and. physics%dissipation%k > 0._R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_COUETTE_STR//' needs a viscosity and a '// &
                                  'conductivity in [physics]')
      if (physics%dissipation%viscosity_law /= 'constant') &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_COUETTE_STR//' is exact only with '// &
                                  '[physics].(viscosity_law) = constant')
      self%regions_number = 1_I4P
      do k=1, 4
         call ini_get(file_parameters, INI_SECTION_NAME, trim(COUETTE_KEY(k)), self%couette(k))
         call ini_check()
      enddo
      if (.not.(self%couette(2) > 0._R8P .and. self%couette(4) > 0._R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(height, wall_temperature) must be positive')
      self%couette_heat = physics%dissipation%mu * self%couette(3)**2 / (physics%dissipation%k * self%couette(2))
   case(IC_SINE_WAVE_STR)
      self%regions_number = 1_I4P
      call ini_get(file_parameters, INI_SECTION_NAME, 'wave_mode', buff)
      self%sine_mode = trim(adjustl(buff))
      call ini_check()
      select case(self%sine_mode)
      case(SINE_MODE_SHEAR, SINE_MODE_ACOUSTIC, SINE_MODE_ENTROPY)
      case(SINE_MODE_JEANS)
         if (.not.physics%gravity%self_gravity) &
            call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(wave_mode)='//SINE_MODE_JEANS//' requires '// &
                                     '[gravity].(self_gravity) = .true.')
         self%four_pi_g = physics%gravity%four_pi_g
      case(SINE_MODE_MAGNETIC)
         if (is_hydrodynamic(self%model)) &
            call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(wave_mode)='//SINE_MODE_MAGNETIC//' requires '// &
                                     '[physics].(physical_model) = mhd-ideal')
      case default
         call mpih%error_stop(msg=': unknown ['//INI_SECTION_NAME//'].(wave_mode) "'//self%sine_mode// &
                                  '"; expected one of '//SINE_MODE_SHEAR//', '//SINE_MODE_ACOUSTIC//', '// &
                                  SINE_MODE_ENTROPY//', '//SINE_MODE_MAGNETIC//', '//SINE_MODE_JEANS)
      endselect
      do k=1, 3
         call ini_get(file_parameters, INI_SECTION_NAME, trim(WAVE_KEY(k)), self%wave_par(k))
         call ini_check()
      enddo
      if (.not.(self%wave_par(3) > 0._R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(wavelength) must be positive')
      ! a wave packet (issue #121, S2): the wave times exp(-((n . x - centre) / width)^2), optional
      call ini_get(file_parameters, INI_SECTION_NAME, 'wave_envelope_width', self%wave_env(1), default=0._R8P)
      call ini_check()
      if (self%wave_env(1) < 0._R8P) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(wave_envelope_width) must not be negative')
      if (self%wave_env(1) > 0._R8P .and. self%sine_mode == SINE_MODE_JEANS) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(wave_envelope_width) is refused with wave_mode = '//SINE_MODE_JEANS)
      call ini_get(file_parameters, INI_SECTION_NAME, 'wave_envelope_center', self%wave_env(2), default=0._R8P)
      call ini_check()
   case(IC_ISOTHERMAL_ATM_STR, IC_POLYTROPIC_ATM_STR)
      if (.not.physics%gravity%is_active) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//self%ic_type//' needs [gravity]')
      self%regions_number = 1_I4P
      self%g = physics%gravity%g
      if (self%ic_type == IC_POLYTROPIC_ATM_STR) then
         call ini_get(file_parameters, INI_SECTION_NAME, 'polytropic_gamma', self%polytropic_gamma)
         call ini_check()
         if (.not.(self%polytropic_gamma > 1._R8P)) &
            call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(polytropic_gamma) must be > 1 (1 is the '// &
                                     IC_ISOTHERMAL_ATM_STR//')')
      endif
      ! optional relative pressure pulse p (1 + A exp(-|x - x_0|^2 / w^2)) and isobaric density/thermal pulse
      ! rho (1 + A_rho exp(-((x-x0)^2+(y-y0)^2)/w^2 - (z-z0)^2/w_z^2)) on the atmosphere (issue #73 M7-G2b, #186 3.1)
      self%atm_pulse = 0._R8P
      do k=1, 5
         call ini_get(file_parameters, INI_SECTION_NAME, trim(ATM_PULSE_KEY(k)), self%atm_pulse(k), default=0._R8P)
         call ini_check()
      enddo
      call ini_get(file_parameters, INI_SECTION_NAME, 'pulse_rho_amplitude', self%atm_pulse_rho, default=0._R8P)
      call ini_check()
      call ini_get(file_parameters, INI_SECTION_NAME, 'pulse_width_z', self%atm_pulse_wz, default=self%atm_pulse(5))
      call ini_check()
      call ini_get(file_parameters, INI_SECTION_NAME, 'pulse_w_amplitude', self%atm_pulse_w, default=0._R8P)
      call ini_check()
      call ini_get(file_parameters, INI_SECTION_NAME, 'pulse_kz', self%atm_pulse_kz, default=0._R8P)
      call ini_check()
      if ((self%atm_pulse(1) /= 0._R8P .or. self%atm_pulse_rho /= 0._R8P .or. self%atm_pulse_w /= 0._R8P) .and. &
          .not.(self%atm_pulse(5) > 0._R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(pulse_*_amplitude) needs a positive pulse_width')
      if ((self%atm_pulse(1) /= 0._R8P .or. self%atm_pulse_rho /= 0._R8P .or. self%atm_pulse_w /= 0._R8P) .and. &
          .not.(self%atm_pulse_wz > 0._R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(pulse_width_z) must be positive')
      if (self%atm_pulse_rho <= -1._R8P) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(pulse_rho_amplitude) must exceed -1')
   case(IC_RAYLEIGH_TAYLOR_STR)
      if (.not.physics%gravity%is_active) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//self%ic_type//' needs [gravity]')
      self%regions_number = 1_I4P
      self%g = physics%gravity%g
      if (count(self%g /= 0._R8P) /= 1) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//self%ic_type//' needs the gravity along '// &
                                  'one axis')
      self%rt_axis = maxloc(abs(self%g), dim=1)
      self%rt_t1 = merge(2_I4P, 1_I4P, self%rt_axis == 1_I4P)
      do k=1, 6
         call ini_get(file_parameters, INI_SECTION_NAME, trim(RT_KEY(k)), self%rt(k))
         call ini_check()
      enddo
      if (.not.(self%rt(2) > 0._R8P .and. self%rt(3) > 0._R8P .and. self%rt(4) > 0._R8P .and. self%rt(6) > 0._R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(rt_width, rt_density_ratio, rt_wavelength, '// &
                                  'rt_seed_width) must be positive')
   case(IC_POLYTROPE_STR)
      if (.not.physics%gravity%self_gravity) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_POLYTROPE_STR//' needs '// &
                                  '[gravity].(self_gravity) = .true.')
      if (.not.is_hydrodynamic(self%model)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_POLYTROPE_STR//' is an Euler state '// &
                                  '([physics].(physical_model) = euler or euler-de)')
      self%regions_number = 1_I4P
      self%star = [0._R8P, 0._R8P, 0._R8P, 0._R8P, 0._R8P, 1._R8P]
      do k=1, 6
         call file_parameters%get(section_name=INI_SECTION_NAME, option_name=trim(STAR_KEY(k)), val=self%star(k), &
                                  error=error)
         if (error > 0 .and. k <= 2) &
            call ini_error(msg='failed to load ['//INI_SECTION_NAME//'].('//trim(STAR_KEY(k))//')')
         if (error > 0 .and. k == 6) self%star(6) = 1._R8P
         if (error > 0 .and. k > 2 .and. k < 6) self%star(k) = 0._R8P
      enddo
      call ini_check()
      if (.not.(self%star(1) > 0._R8P .and. self%star(2) > 0._R8P .and. self%star(6) > 0._R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(star_radius, star_density, star_pressure_factor) '// &
                                  'must be positive')
      self%star_k = 2._R8P * physics%gravity%grav_const * self%star(1)**2 / PI
      self%star_gm = 4._R8P * physics%gravity%grav_const * self%star(2) * self%star(1)**3 / PI
   case(IC_SIS_STR)
      if (.not.physics%gravity%self_gravity) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_SIS_STR//' needs '// &
                                  '[gravity].(self_gravity) = .true.')
      if (.not.is_hydrodynamic(self%model)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_SIS_STR//' is an Euler state '// &
                                  '([physics].(physical_model) = euler or euler-de)')
      self%regions_number = 1_I4P
      do k=1, 4
         call ini_get(file_parameters, INI_SECTION_NAME, trim(SIS_KEY(k)), self%sis(k), default=merge(2._R8P, 0._R8P, k == 4))
         call ini_check()
      enddo
      if (.not.(self%sis(4) > 0._R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(sis_overdensity) must be positive')
      self%sis(5) = physics%gravity%grav_const
   case(IC_BE_STR)
      if (.not.physics%gravity%self_gravity) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_BE_STR//' needs '// &
                                  '[gravity].(self_gravity) = .true.')
      if (self%model /= MODEL_EULER_ISO) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_BE_STR//' needs [eos].(type) = '// &
                                  'isothermal (issue #100)')
      self%regions_number = 1_I4P
      do k=1, 5
         call file_parameters%get(section_name=INI_SECTION_NAME, option_name=trim(BE_KEY(k)), val=self%be(k), &
                                  error=error)
         if (error > 0 .and. k == 4) &
            call ini_error(msg='failed to load ['//INI_SECTION_NAME//'].('//trim(BE_KEY(k))//')')
         if (error > 0) self%be(k) = merge(1._R8P, 0._R8P, k == 5)
      enddo
      call ini_check()
      if (.not.(self%be(4) > 0._R8P .and. self%be(5) > 0._R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(be_density, be_overdensity) must be positive')
      self%be(6) = sqrt(physics%eos_arg / (physics%gravity%four_pi_g * self%be(4)))
   case(IC_BB_STR)
      if (.not.physics%gravity%self_gravity) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_BB_STR//' needs '// &
                                  '[gravity].(self_gravity) = .true.')
      if (.not.has_inert_energy(self%model)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_BB_STR//' needs [eos].(type) = '// &
                                  'isothermal or barotropic (issue #100)')
      self%regions_number = 1_I4P
      do k=1, 7
         call file_parameters%get(section_name=INI_SECTION_NAME, option_name=trim(BB_KEY(k)), val=self%bb(k), &
                                  error=error)
         if (error > 0 .and. k <= 3) &
            call ini_error(msg='failed to load ['//INI_SECTION_NAME//'].('//trim(BB_KEY(k))//')')
         if (error > 0) self%bb(k) = merge(0.1_R8P, 0._R8P, k == 4)
      enddo
      call ini_check()
      if (.not.(self%bb(1) > 0._R8P .and. self%bb(2) > 0._R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(bb_radius, bb_density) must be positive')
   case(IC_LAKE_AT_REST_STR)
      if (self%model /= MODEL_EULER_BARO .or. .not.physics%planetary%is_active .or. &
          .not.(physics%planetary%g_reduced > 0._R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_LAKE_AT_REST_STR//' requires '// &
                                  '[eos].(type) = barotropic (exponents = 2) and an active [planetary] section (issue #186)')
      self%regions_number = 1_I4P
      call ini_get(file_parameters, INI_SECTION_NAME, 'lake_pulse_amplitude', self%lake_pulse(1), default=0._R8P)
      call ini_get(file_parameters, INI_SECTION_NAME, 'lake_pulse_x',         self%lake_pulse(2), default=0._R8P)
      call ini_get(file_parameters, INI_SECTION_NAME, 'lake_pulse_y',         self%lake_pulse(3), default=0._R8P)
      call ini_get(file_parameters, INI_SECTION_NAME, 'lake_pulse_width',     self%lake_pulse(4), default=1._R8P)
      call ini_check()
      if (self%lake_pulse(1) /= 0._R8P .and. .not.(self%lake_pulse(4) > 0._R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(lake_pulse_width) must be positive')
   case(IC_POLAR_JET_STR)
      self%pj_is_3d = (self%model == MODEL_EULER .or. self%model == MODEL_EULER_PS)
      if (self%pj_is_3d) then
         if (.not.physics%planetary%is_active .or. .not.physics%gravity%is_active .or. &
             .not.(physics%gravity%g(3) < 0._R8P) .or. physics%gravity%g(1) /= 0._R8P .or. &
             physics%gravity%g(2) /= 0._R8P) &
            call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_POLAR_JET_STR// &
                                     ' on ideal-gas Euler requires active [planetary] and [gravity] with g_z < 0, g_x = g_y = 0')
         self%g = physics%gravity%g
      elseif (self%model /= MODEL_EULER_BARO .or. .not.physics%planetary%is_active .or. &
              .not.(physics%planetary%g_reduced > 0._R8P)) then
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_POLAR_JET_STR//' requires '// &
                                  'either [eos].(type) = barotropic (exponents = 2) or ideal-gas Euler with [gravity] '// &
                                  'and an active [planetary] section (issue #186)')
      endif
      self%regions_number = 0_I4P
      call self%load_polar_jet_from_file(file_parameters=file_parameters, length_ref=length_ref, velocity_ref=velocity_ref)
   case(IC_RIEMANN_PROBLEM_STR)
      call ini_get(file_parameters, INI_SECTION_NAME, 'regions_number', self%regions_number, &
                   default=ini_count_sections(file_parameters, INI_SECTION_NAME//'_region_'))
      call ini_check()
      if (self%regions_number < 1_I4P) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(regions_number) must be positive')
   case default
      call mpih%error_stop(msg=': unknown ['//INI_SECTION_NAME//'].(type) "'//self%ic_type//'"; expected one of '// &
                               IC_UNIFORM_STR//', '//IC_ISENTROPIC_VORTEX_STR//', '//IC_SUPERSONIC_VORTEX_STR//', '// &
                               IC_RIEMANN_PROBLEM_STR//', '// &
                               IC_GLM_PULSE_STR//', '//IC_DIVB_PEAK_STR//', '//IC_MHD_LINEAR_WAVE_STR//', '// &
                               IC_MHD_CPAW_STR//', '//IC_MHD_VORTEX_STR//', '//IC_ORSZAG_TANG_STR//', '// &
                               IC_MHD_ROTOR_STR//', '//IC_FIELD_LOOP_STR//', '//IC_ROTATED_RIEMANN_STR//', '// &
                               IC_CHANNEL_STR//', '//IC_BOUNDARY_LAYER_STR//', '//IC_TAYLOR_GREEN_STR//', '//IC_ISOTROPIC_TURB_STR//', '//IC_SHU_OSHER_STR//', '//IC_LINEAR_STR//', '//IC_POLYNOMIAL_STR//', '// &
                               IC_SINE_WAVE_STR//', '// &
                               IC_COUETTE_STR//', '//IC_BECKER_STR//', '//IC_ISOTHERMAL_ATM_STR//', '// &
                               IC_POLYTROPIC_ATM_STR//', '//IC_RAYLEIGH_TAYLOR_STR//', '//IC_POLYTROPE_STR//', '// &
                               IC_SIS_STR//', '//IC_BE_STR//', '//IC_BB_STR//', '//IC_LAKE_AT_REST_STR//', '// &
                               IC_POLAR_JET_STR)
   endselect

   if (allocated(self%q_region)) deallocate(self%q_region)
   if (allocated(self%scalars)) deallocate(self%scalars)
   if (allocated(self%emin)) deallocate(self%emin)
   if (allocated(self%emax)) deallocate(self%emax)
   self%passive_scalars = physics%passive_scalars
   self%iq_scalar1 = physics%iq_scalar1
   allocate(self%scalars(NS_MAX,self%regions_number))
   self%scalars = 0._R8P
   allocate(self%q_region(physics%nv,self%regions_number), self%emin(3,self%regions_number), &
            self%emax(3,self%regions_number))
   self%emin = -huge(1._R8P)
   self%emax =  huge(1._R8P)
   do r=1, self%regions_number
      sname = INI_SECTION_NAME//'_region_'//trim(str(r, .true.))
      do k=1, self%nprim
         call file_parameters%get(section_name=sname, option_name=trim(PRIM_KEY(k)), val=prim(k), error=error)
         ! a barotropic gas has no pressure input (P = P(rho), issue #100): `p` optional, ignored
         if (error > 0 .and. k == 5_I4P .and. has_inert_energy(self%model)) then
            prim(k) = 0._R8P
            cycle
         endif
         if (error > 0) call ini_error(msg='failed to load ['//sname//'].('//trim(PRIM_KEY(k))//')')
      enddo
      call ini_check()
      if (self%ic_type == IC_ROTATED_RIEMANN_STR) call rotate_to_global(normal=self%rotated(1:2), nprim=self%nprim, prim=prim)
      call primitive_state_to_conservative(model=self%model, gamma=physics%gamma, prim=prim, q=self%q_region(:,r))
      ! passive scalars (issue #92): the specific values s1 .. sN, optional, 0 when absent
      do k=1, self%passive_scalars
         call ini_get(file_parameters, sname, 's'//trim(str(k, .true.)), self%scalars(k,r), default=0._R8P)
         call ini_check()
      enddo
      if (r == 1_I4P) self%prim_1 = prim
      if (r == 2_I4P) self%prim_2 = prim
      if (r == 1_I4P .and. self%ic_type == IC_MHD_LINEAR_WAVE_STR) then
         if (has_inert_energy(self%model)) then ! issue #100, P5: the eigenvectors of Kim et al. (1999)
            call linear_wave_eigenvector_inert(model=self%model, eos_arg=physics%eos_arg, prim=prim, wave=self%wave, &
                                               angle=self%wave_par(1), r_global=self%wave_r)
         else
            call linear_wave_eigenvector(gamma=physics%gamma, R=physics%R, prim=prim, wave=self%wave, &
                                         angle=self%wave_par(1), r_global=self%wave_r)
         endif
      endif
      if (self%ic_type == IC_RIEMANN_PROBLEM_STR) then
         do k=1, 6
            call ini_get(file_parameters, sname, EXTENT_KEY(k), extent(k))
            call ini_check()
         enddo
         self%emin(:,r) = extent(1:3)
         self%emax(:,r) = extent(4:6)
      endif
   enddo
   if (self%ic_type == IC_SHU_OSHER_STR) then
      if (self%prim_2(1) - abs(self%shu_osher(2)) <= 0._R8P) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(rho_amplitude) must be smaller than the density of '// &
                                  '['//INI_SECTION_NAME//'_region_2]')
   endif
   if (self%ic_type == IC_MHD_CPAW_STR) then
      if (any(self%prim_1(2:4) /= 0._R8P) .or. any(self%prim_1(6:8) /= 0._R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_MHD_CPAW_STR//' builds the velocity and '// &
                                  'the field from b_par and wave_amplitude: ['//INI_SECTION_NAME//'_region_1].(u, v, w, '// &
                                  'bx, by, bz) must be 0')
   endif
   if (self%ic_type == IC_MHD_VORTEX_STR) then
      if (any(self%prim_1(6:7) /= 0._R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_MHD_VORTEX_STR//' is an equilibrium only '// &
                                  'without an in-plane free-stream field: ['//INI_SECTION_NAME//'_region_1].(bx, by) must '// &
                                  'be 0')
   endif
   endsubroutine load_from_file

   subroutine set_equilibrium(self, field, q)
   !< Set the hydrostatic equilibrium of the well-balanced mode on the blocks interior (issue #73, M7-G2b): the
   !< atmosphere of the initial conditions at rest (zero velocity, region 1's field, no pulse or seed); the ghost cells
   !< are filled by the residual's ghost update. Fatal if the initial conditions are not an atmosphere.
   class(flume_ic_object), intent(in)    :: self       !< Initial conditions.
   type(field_object),     intent(in)    :: field      !< Field (realm component, threaded in).
   real(R8P),              intent(inout) :: q(1:,           &
                                              1-field%ngc:, &
                                              1-field%ngc:, &
                                              1-field%ngc:, &
                                              1:)        !< Conservative variables.
   real(R8P)                             :: prim(8)    !< Primitive state of one cell.
   real(R8P)                             :: hb, hbx, hby !< Basal elevation and gradient.
   integer(I4P)                          :: b, i, j, k !< Counters.

   if (self%ic_type == IC_LAKE_AT_REST_STR) then
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  call planetary_topo_point(x=field%x_cell(i,b), y=field%y_cell(j,b), x0=self%planetary%x0,          &
                                            y0=self%planetary%y0, inv_rmax2=self%planetary%inv_rmax2,                &
                                            topo_amp=self%planetary%topo_amplitude,                                  &
                                            topo_rad=self%planetary%topo_radius, topo_wid=self%planetary%topo_width, &
                                            has_deep_cheb=self%planetary%has_deep_cheb, chb=self%planetary%chb,      &
                                            cdhb=self%planetary%cdhb, hb=hb, hbx=hbx, hby=hby)
                  prim    = 0._R8P
                  prim(1) = self%prim_1(1) - hb
                  if (.not.(prim(1) > 0._R8P)) &
                     call mpih%error_stop(msg=': [initial_conditions].(type)=lake-at-rest has non-positive thickness '// &
                                              'r_1 - h_B <= 0 (increase region 1 r or reduce topo_amplitude)')
                  call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
                  if (self%passive_scalars > 0_I4P) &
                     q(self%iq_scalar1:self%iq_scalar1+self%passive_scalars-1,i,j,k,b) = &
                        q(IQ_R,i,j,k,b) * self%scalars(1:self%passive_scalars,1)
               enddo
            enddo
         enddo
      enddo
      return
   endif
   if (self%ic_type /= IC_ISOTHERMAL_ATM_STR .and. self%ic_type /= IC_POLYTROPIC_ATM_STR .and. &
       self%ic_type /= IC_RAYLEIGH_TAYLOR_STR .and. .not.(self%ic_type == IC_POLAR_JET_STR .and. self%pj_is_3d)) &
      call mpih%error_stop(msg=': [gravity].(equilibrium) = atmosphere needs ['//INI_SECTION_NAME//'].(type) = '// &
                               IC_ISOTHERMAL_ATM_STR//', '//IC_POLYTROPIC_ATM_STR//', '//IC_RAYLEIGH_TAYLOR_STR// &
                               ' or 3-D '//IC_POLAR_JET_STR)
   do b=1, field%blocks_number
      do k=1, field%nk
         do j=1, field%nj
            do i=1, field%ni
               call self%atmosphere_state(center=[field%x_cell(i,b), field%y_cell(j,b), field%z_cell(k,b)], prim=prim)
               call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
            enddo
         enddo
      enddo
   enddo
   endsubroutine set_equilibrium

   subroutine set_initial_conditions(self, field, q)
   !< Set initial conditions on the blocks interior; ghost cells are filled by the following ghost update.
   class(flume_ic_object), intent(in)    :: self          !< Initial conditions.
   type(field_object),     intent(in)    :: field         !< Field (realm component, threaded in).
   real(R8P),              intent(inout) :: q(1:,           &
                                              1-field%ngc:, &
                                              1-field%ngc:, &
                                              1-field%ngc:, &
                                              1:)           !< Conservative variables.
   real(R8P)                             :: center(3)     !< Cell center.
   real(R8P)                             :: h(2)          !< Seeded perturbations, in [-1, 1), or the Rayleigh-Taylor
                                                          !< seed's cos and sin terms.
   real(R8P)                             :: prim(8)       !< Perturbed primitive state of one cell.
   real(R8P)                             :: ub, tb, rb(4) !< Boundary layer: mean speed, temperature, stresses (issue #119).
   real(R8P)                             :: post_shock(5) !< Isentropic vortex: Rankine-Hugoniot state past the shock.
   real(R8P)                             :: s_            !< Pulse axis coordinate, scaled peak distance, phase, or
                                                          !< height above the Rayleigh-Taylor interface.
   real(R8P)                             :: ca, sa        !< cos, sin of the CPAW normal angle.
   real(R8P)                             :: jk, jw2       !< Jeans wave: wavenumber, w^2 of the dispersion relation.
   real(R8P), allocatable                :: le(:,:)       !< Bonnor-Ebert: Lane-Emden table, psi and psi' [2, 0:n].
   real(R8P)                             :: a2            !< Sine wave: speed of sound squared of the region-1 state.
   real(R8P)                             :: bt(2)         !< CPAW transverse field, t1 and t2 components.
   logical                               :: is_set        !< Flag: cell covered by a region.
   integer(I4P)                          :: b, i, j, k, r !< Counters.

   select case(self%ic_type)
   case(IC_LAKE_AT_REST_STR)
      ! shallow-water lake-at-rest h(x,y) = eta_0 - h_B(x,y) (+ optional surface pulse, issue #186, 1.2)
      block
         real(R8P) :: hb, hbx, hby, dh
         do b=1, field%blocks_number
            do k=1, field%nk
               do j=1, field%nj
                  do i=1, field%ni
                     call planetary_topo_point(x=field%x_cell(i,b), y=field%y_cell(j,b), x0=self%planetary%x0,          &
                                               y0=self%planetary%y0, inv_rmax2=self%planetary%inv_rmax2,                &
                                               topo_amp=self%planetary%topo_amplitude,                                  &
                                               topo_rad=self%planetary%topo_radius, topo_wid=self%planetary%topo_width, &
                                               has_deep_cheb=self%planetary%has_deep_cheb, chb=self%planetary%chb,      &
                                               cdhb=self%planetary%cdhb, hb=hb, hbx=hbx, hby=hby)
                     dh = 0._R8P
                     if (self%lake_pulse(1) /= 0._R8P) then
                        dh = self%lake_pulse(1) * exp(-((field%x_cell(i,b) - self%lake_pulse(2))**2 + &
                                                        (field%y_cell(j,b) - self%lake_pulse(3))**2) / &
                                                      (self%lake_pulse(4)**2))
                     endif
                     prim    = self%prim_1
                     prim(1) = self%prim_1(1) - hb + dh
                     if (.not.(prim(1) > 0._R8P)) &
                        call mpih%error_stop(msg=': [initial_conditions].(type)=lake-at-rest has non-positive '// &
                                                 'initial thickness r_1 - h_B + pulse <= 0')
                     call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
                  enddo
               enddo
            enddo
         enddo
      endblock
   case(IC_POLAR_JET_STR)
      ! 1.5-layer nonlinear cyclogeostrophic polar jet (`M0`) or 3-D baroclinic thermal-wind polar jet (`M1`, #186 G3)
      if (self%pj_is_3d) then
         do b=1, field%blocks_number
            do j=1, field%nj
               do i=1, field%ni
                  call self%set_polar_jet_3d_column(x=field%x_cell(i,b), y=field%y_cell(j,b), nk=field%nk,           &
                                                    z_col=field%z_cell(1:field%nk,b),                                &
                                                    q_col=q(:,i,j,1:field%nk,b))
               enddo
            enddo
         enddo
      else
         block
            real(R8P) :: hj, uj, vj, hqj, r_sp_arg, dx_c, dy_c, r2_c, ru_sp, rv_sp
            r_sp_arg = merge(self%planetary%sponge_radius, 0._R8P, self%planetary%has_sponge)
            do b=1, field%blocks_number
               do k=1, field%nk
                  do j=1, field%nj
                     do i=1, field%ni
                        dx_c = field%x_cell(i,b) - self%planetary%x0
                        dy_c = field%y_cell(j,b) - self%planetary%y0
                        r2_c = dx_c * dx_c + dy_c * dy_c
                        if (self%planetary%has_sponge .and. r2_c >= self%planetary%sp_r_in2) then
                           call planetary_sponge_point(x=field%x_cell(i,b), y=field%y_cell(j,b), x0=self%planetary%x0, &
                                                       y0=self%planetary%y0, r_in2=self%planetary%sp_r_in2,            &
                                                       inv_span2=self%planetary%sp_inv_span2,                          &
                                                       ch_sp=self%planetary%ch_sp, com_sp=self%planetary%com_sp,       &
                                                       chq_sp=self%planetary%chq_sp, h_eq=hj, ru_eq=ru_sp,             &
                                                       rv_eq=rv_sp, hq_eq=hqj)
                           prim    = 0._R8P
                           prim(1) = hj
                           prim(2) = ru_sp / hj
                           prim(3) = rv_sp / hj
                           call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
                           q(IQ_RU,i,j,k,b) = ru_sp
                           q(IQ_RV,i,j,k,b) = rv_sp
                           if (self%passive_scalars > 0_I4P .and. self%init_pv_tracer) q(self%iq_scalar1,i,j,k,b) = hqj
                        else
                           call eval_polar_jet_point(x=field%x_cell(i,b), y=field%y_cell(j,b), x0=self%planetary%x0,        &
                                                     y0=self%planetary%y0, r_max=self%pj_rmax, inv_rmax2=self%pj_inv_rmax2, &
                                                     is_conformal=self%planetary%is_conformal, cm=self%planetary%cm,        &
                                                     cdm=self%planetary%cdm, cs=self%planetary%cs, h_tab=self%pj_h,         &
                                                     dh_dr_tab=self%pj_dh_dr, vth_tab=self%pj_vth,                          &
                                                     dvth_dr_tab=self%pj_dvth_dr, absvort_tab=self%pj_absvort,              &
                                                     pert_m=self%pert_m, pert_amp=self%pert_amp, r_pert=self%pj_r_pert,     &
                                                     m_pert=self%pj_m_pert, w_pert=self%pj_w_pert, h_out=hj, u_out=uj,      &
                                                     v_out=vj, hq_out=hqj, r_sponge=r_sp_arg, pert_m_max=self%pert_m_max)
                           prim    = 0._R8P
                           prim(1) = hj
                           prim(2) = uj
                           prim(3) = vj
                           call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
                           if (self%passive_scalars > 0_I4P .and. self%init_pv_tracer) q(self%iq_scalar1,i,j,k,b) = hqj
                        endif
                     enddo
                  enddo
               enddo
            enddo
         endblock
      endif
   case(IC_ISOTHERMAL_ATM_STR, IC_POLYTROPIC_ATM_STR)
      ! hydrostatic equilibrium of the constant gravity, region 1 at the origin (issue #73, M7-G0), with the region's
      ! velocity and field, and optional pressure / isobaric density-thermal Gaussian pulse (M7-G2b, #186 3.1)
      block
         real(R8P) :: g_env
         do b=1, field%blocks_number
            do k=1, field%nk
               do j=1, field%nj
                  do i=1, field%ni
                     center = [field%x_cell(i,b), field%y_cell(j,b), field%z_cell(k,b)]
                     call self%atmosphere_state(center=center, prim=prim)
                     prim(2:4) = self%prim_1(2:4)
                     if (self%atm_pulse(1) /= 0._R8P .or. self%atm_pulse_rho /= 0._R8P .or. self%atm_pulse_w /= 0._R8P) then
                        if (self%atm_pulse_wz == self%atm_pulse(5)) then
                           g_env = exp(-sum((center - self%atm_pulse(2:4))**2) / self%atm_pulse(5)**2)
                        else
                           g_env = exp(-((center(1) - self%atm_pulse(2))**2 + (center(2) - self%atm_pulse(3))**2) / &
                                       self%atm_pulse(5)**2 - ((center(3) - self%atm_pulse(4))**2) / self%atm_pulse_wz**2)
                        endif
                        if (self%atm_pulse_kz /= 0._R8P) g_env = g_env * cos(self%atm_pulse_kz * (center(3) - self%atm_pulse(4)))
                        if (self%atm_pulse_rho /= 0._R8P) prim(1) = prim(1) * (1._R8P + self%atm_pulse_rho * g_env)
                        if (self%atm_pulse_w   /= 0._R8P) prim(4) = prim(4) + self%atm_pulse_w * g_env
                        if (self%atm_pulse(1)  /= 0._R8P) prim(5) = prim(5) * (1._R8P + self%atm_pulse(1)  * g_env)
                     endif
                     call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
                  enddo
               enddo
            enddo
         enddo
      endblock
   case(IC_RAYLEIGH_TAYLOR_STR)
      ! two isothermal layers at rest (issue #73, M7-G3) and the solenoidal single-mode seed: v_h = A cos(k x_t) f(h)
      ! along -g, u_t = -A / k sin(k x_t) f'(h), f = exp(-((h - h_0) / w)^2), so d u_t / d x_t + d v_h / d h = 0
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  center = [field%x_cell(i,b), field%y_cell(j,b), field%z_cell(k,b)]
                  call self%atmosphere_state(center=center, prim=prim)
                  s_ = -dot_product(self%g, center) / abs(self%g(self%rt_axis)) - self%rt(1) ! height above the interface
                  h = [cos(2._R8P * PI * center(self%rt_t1) / self%rt(4)), &
                       sin(2._R8P * PI * center(self%rt_t1) / self%rt(4))] * self%rt(5) * exp(-(s_ / self%rt(6))**2)
                  prim(1+self%rt_axis) = -sign(1._R8P, self%g(self%rt_axis)) * h(1)
                  prim(1+self%rt_t1) = h(2) * self%rt(4) / PI * s_ / self%rt(6)**2 ! -A/k sin f', f' = -2 s f / w^2
                  call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(IC_POLYTROPE_STR)
      ! the n = 1 polytrope star in region 1's atmosphere (issue #81, M8-P4): inside rho = rho_1 + rho_s, p = p_1 + f K
      ! rho_s^2, rho_s = rho_c sin(k r) / (k r) (k = pi / a); outside the isothermal atmosphere hydrostatic in the star's
      ! field; rho and p continuous at the surface, region 1's velocity. f = 1 is the equilibrium of the star alone
      ! (K = 2 G a^2 / pi), f < 1 collapses it.
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  center = [field%x_cell(i,b), field%y_cell(j,b), field%z_cell(k,b)]
                  s_ = PI / self%star(1) * norm2(center - self%star(3:5)) ! k r
                  h(1) = 0._R8P                                           ! rho_s
                  if (s_ < PI) then
                     h(1) = self%star(2)
                     if (s_ > 0._R8P) h(1) = self%star(2) * sin(s_) / s_
                  endif
                  prim = self%prim_1
                  if (s_ < PI) then
                     prim(1) = self%prim_1(1) + h(1)
                     prim(5) = self%prim_1(5) + self%star(6) * self%star_k * h(1)**2
                  else ! the isothermal atmosphere, hydrostatic in the field of the star's mass M = 4 rho_c a^3 / pi
                     prim(1) = self%prim_1(1) * exp(self%star_gm * self%prim_1(1) / self%prim_1(5) * &
                                                    (PI / (self%star(1) * s_) - 1._R8P / self%star(1)))
                     prim(5) = prim(1) * self%prim_1(5) / self%prim_1(1)
                  endif
                  call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(IC_SIS_STR)
      ! the singular isothermal sphere (issue #94, M12-P4): rho = A a^2 / (4 pi G r^2), p = rho a^2, a^2 = p_1 / rho_1
      ! (c0^2 for the isothermal gas, issue #100)
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  center = [field%x_cell(i,b), field%y_cell(j,b), field%z_cell(k,b)]
                  if (.not.(norm2(center - self%sis(1:3)) > 0._R8P)) &
                     call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type) = '//IC_SIS_STR//': a cell centre on '// &
                                              'the centre of the sphere (place it on a cell corner)')
                  ! the cell mean of 1 / r^2, not its centre value: a sampled 1 / r^2 misses the mass of the singular
                  ! core (2 % of the 32^3 box), the gravity falls short of the pressure and the sphere expands
                  s_ = inverse_square_mean(lo=center - 0.5_R8P * field%dxyz(:,b), hi=center + 0.5_R8P * field%dxyz(:,b), &
                                           c=self%sis(1:3))
                  prim = self%prim_1
                  if (self%model == MODEL_EULER_ISO) then ! a^2 = c0^2 (issue #100, P4); the pressure is not an input
                     prim(1) = self%sis(4) * self%eos_arg / (4._R8P * PI * self%sis(5)) * s_
                  else
                     prim(1) = self%sis(4) * self%prim_1(5) / self%prim_1(1) / (4._R8P * PI * self%sis(5)) * s_
                     prim(5) = prim(1) * self%prim_1(5) / self%prim_1(1)
                  endif
                  call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(IC_BE_STR)
      ! the isothermal Lane-Emden sphere (issue #100, P4): rho = rho_c exp(-psi(r / r_0)), psi tabulated to the farthest
      ! cell centre of this rank (every rank integrates the same steps from 0, so the shared nodes agree)
      s_ = 0._R8P
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  center = [field%x_cell(i,b), field%y_cell(j,b), field%z_cell(k,b)]
                  s_ = max(s_, norm2(center - self%be(1:3)) / self%be(6))
               enddo
            enddo
         enddo
      enddo
      le = lane_emden_isothermal_table(xi_max=s_, dxi=BE_DXI)
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  center = [field%x_cell(i,b), field%y_cell(j,b), field%z_cell(k,b)]
                  prim = self%prim_1
                  prim(1) = self%be(5) * self%be(4) * exp(-lane_emden_isothermal_psi(tab=le, dxi=BE_DXI, &
                                                                         xi=norm2(center - self%be(1:3)) / self%be(6)))
                  call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(IC_BB_STR)
      ! the Boss-Bodenheimer cloud (issue #100, P4): inside rho_0 (1 + A cos(2 phi)), the rotation omega e_z x (x - x_0)
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  center = [field%x_cell(i,b), field%y_cell(j,b), field%z_cell(k,b)] - self%bb(5:7)
                  prim = self%prim_1
                  if (norm2(center) < self%bb(1)) then
                     prim(1) = self%bb(2) * (1._R8P + self%bb(4) * cos(2._R8P * atan2(center(2), center(1))))
                     prim(2:4) = self%bb(3) * [-center(2), center(1), 0._R8P]
                  endif
                  call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(IC_BECKER_STR)
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  call becker_shock(gamma=self%gamma, R=self%R, cp=self%cp, mu=self%becker_mu, prim1=self%prim_1, &
                                    mach=self%becker(1), x0=self%becker(2), x=field%x_cell(i,b), q=q(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(IC_COUETTE_STR)
      ! the exact steady compressible Couette flow with constant mu, k (issue #65, VV-3): fixed isothermal wall at
      ! y0, adiabatic wall at y0 + H moving at U along x; uniform p, u = U s / H, T = T_w + mu U^2 / (k H) (s - s^2 / 2H)
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  s_   = field%y_cell(j,b) - self%couette(1)
                  prim = self%prim_1
                  prim(2:4) = [self%couette(3) * s_ / self%couette(2), 0._R8P, 0._R8P]
                  prim(1)   = self%prim_1(5) / (self%R * (self%couette(4) + self%couette_heat * &
                                                          (s_ - s_**2 / (2._R8P * self%couette(2)))))
                  call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(IC_SINE_WAVE_STR)
      ! point values at the cell centres, s = A sin(2 pi n . x / wavelength) on the region-1 state, n = (cos, sin) of
      ! wave_angle in the x-y plane: shear, the velocity gains s t, t = (-sin, cos); acoustic (right-running, linear),
      ! rho (1 + s), u + a s n, p (1 + gamma s); entropy, rho (1 + s) (u and p uniform: advected exactly, and under a
      ! constant gravity it falls freely, issue #73); magnetic (MHD), the field gains s t; jeans (self-gravity, issue
      ! #81), the acoustic wave of the dispersion relation w^2 = c^2 k^2 - 4 pi G rho: rho (1 + s), p (1 + gamma s), and
      ! for w^2 >= 0 the right-running velocity (w / k) s n, for w^2 < 0 the growing mode's (sigma / k) A cos(.) n
      ca = cos(self%wave_par(1) * PI / 180._R8P)
      sa = sin(self%wave_par(1) * PI / 180._R8P)
      jk = 2._R8P * PI / self%wave_par(3)
      ! the speed of sound squared: gamma p / rho, or dP/drho of a barotropic gas, whose pressure is not an input (#100):
      ! c0^2 (isothermal), the table's at the background density
      a2 = self%gamma * self%prim_1(5) / self%prim_1(1)
      if (self%model == MODEL_EULER_ISO) a2 = self%eos_arg
      if (self%model == MODEL_EULER_BARO) a2 = barotropic_c2(id=nint(self%eos_arg, I4P), rho=self%prim_1(1))
      jw2 = a2 * jk**2 - self%four_pi_g * self%prim_1(1)
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  s_   = self%wave_par(2) * sin(2._R8P * PI * (field%x_cell(i,b) * ca + field%y_cell(j,b) * sa) / &
                                                self%wave_par(3))
                  if (self%wave_env(1) > 0._R8P) s_ = s_ * exp(-((field%x_cell(i,b) * ca + field%y_cell(j,b) * sa - &
                                                                  self%wave_env(2)) / self%wave_env(1))**2)
                  prim = self%prim_1
                  if (self%sine_mode == SINE_MODE_SHEAR) then
                     prim(2:3) = prim(2:3) + s_ * [-sa, ca]
                  elseif (self%sine_mode == SINE_MODE_MAGNETIC) then
                     prim(6:7) = prim(6:7) + s_ * [-sa, ca]
                  elseif (self%sine_mode == SINE_MODE_ENTROPY) then
                     prim(1)   = self%prim_1(1) * (1._R8P + s_)
                  elseif (self%sine_mode == SINE_MODE_JEANS) then
                     prim(1)   = self%prim_1(1) * (1._R8P + s_)
                     prim(5)   = self%prim_1(5) * (1._R8P + self%gamma * s_)
                     if (jw2 >= 0._R8P) then
                        prim(2:3) = prim(2:3) + sqrt(jw2) / jk * s_ * [ca, sa]
                     else
                        prim(2:3) = prim(2:3) + sqrt(-jw2) / jk * self%wave_par(2) *                          &
                                    cos(2._R8P * PI * (field%x_cell(i,b) * ca + field%y_cell(j,b) * sa) /  &
                                        self%wave_par(3)) * [ca, sa]
                     endif
                  else
                     prim(1)   = self%prim_1(1) * (1._R8P + s_)
                     prim(2:3) = prim(2:3) + sqrt(a2) * s_ * [ca, sa]
                     prim(5)   = self%prim_1(5) * (1._R8P + self%gamma * s_)
                  endif
                  call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(IC_LINEAR_STR)
      ! every conservative variable linear in space, exact under copy, restriction and tricubic fill (verification)
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  center = [field%x_cell(i,b), field%y_cell(j,b), field%z_cell(k,b)]
                  q(:,i,j,k,b) = self%q_region(:,1) * (1._R8P + dot_product(self%gradient, center))
               enddo
            enddo
         enddo
      enddo
   case(IC_POLYNOMIAL_STR)
      ! every conservative variable of per-direction degree n, exact under copy and the high-order seam operators
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  center = [field%x_cell(i,b), field%y_cell(j,b), field%z_cell(k,b)]
                  q(:,i,j,k,b) = self%q_region(:,1) * (1._R8P + sum(self%gradient * center**self%degree))
               enddo
            enddo
         enddo
      enddo
   case(IC_UNIFORM_STR)
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  call hash_cell(code=field%code(b), i=i, j=j, k=k, h=h)
                  prim    = self%prim_1
                  prim(1) = self%prim_1(1) * (1._R8P + self%s * h(1))
                  prim(5) = self%prim_1(5) * (1._R8P + self%s * h(2))
                  call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(IC_CHANNEL_STR)
      prim = 0._R8P
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  call channel_state(gamma=self%gamma, ch=self%channel, x=field%x_cell(i,b), y=field%y_cell(j,b), &
                                     z=field%z_cell(k,b), prim=prim(1:5))
                  call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(IC_BOUNDARY_LAYER_STR)
      prim = 0._R8P
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               call profile_mean(prof=self%bl_prof, eta=max(field%y_cell(j,b) - self%bl(5), 0._R8P) / self%bl(1), u=ub, t=tb, r=rb)
               prim(1:5) = [self%bl(2) / tb, self%bl(3) * ub, 0._R8P, 0._R8P, self%bl(4)]
               do i=1, field%ni
                  call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(IC_TAYLOR_GREEN_STR)
      prim = 0._R8P
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  call taylor_green(gamma=self%gamma, tg=self%tg, x=field%x_cell(i,b), y=field%y_cell(j,b), &
                                    z=field%z_cell(k,b), prim=prim(1:5))
                  call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(IC_ISOTROPIC_TURB_STR)
      call self%set_isotropic_turbulence(field=field, q=q)
   case(IC_ISENTROPIC_VORTEX_STR)
      if (self%has_shock) then
         s_ = self%prim_1(2)**2 * self%prim_1(1) / (self%gamma * self%prim_1(5)) ! the upstream Mach number squared
         if (.not.(s_ > 1._R8P .and. self%prim_1(2) > 0._R8P)) call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(shock_x) needs a supersonic u > 0 in region 1')
         post_shock = self%prim_1(1:5)
         post_shock(1) = self%prim_1(1) * (self%gamma + 1._R8P) * s_ / ((self%gamma - 1._R8P) * s_ + 2._R8P)
         post_shock(2) = self%prim_1(2) * self%prim_1(1) / post_shock(1)
         post_shock(5) = self%prim_1(5) * (1._R8P + 2._R8P * self%gamma / (self%gamma + 1._R8P) * (s_ - 1._R8P))
      endif
      if (self%model == MODEL_EULER_BARO) then
         a2 = eos_tables_k(1, nint(self%eos_arg, I4P))
         do b=1, field%blocks_number
            do k=1, field%nk
               do j=1, field%nj
                  do i=1, field%ni
                     q(:,i,j,k,b) = 0._R8P
                     call rsw_vortex(k_rsw=a2, prim=self%prim_1(1:5), vortex=self%vortex, sep=self%vortex_sep, &
                                     x=field%x_cell(i,b), y=field%y_cell(j,b), q=q(1:NV_EULER,i,j,k,b))
                     if (.not.(q(IQ_R,i,j,k,b) > 0._R8P)) &
                        call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(type)=isentropic-vortex has '// &
                                                 'non-positive thickness h <= 0 (reduce strength or increase sound_speed)')
                  enddo
               enddo
            enddo
         enddo
      else
         do b=1, field%blocks_number
            do k=1, field%nk
               do j=1, field%nj
                  do i=1, field%ni
                     q(:,i,j,k,b) = 0._R8P
                     if (self%vortex_sep > 0._R8P) then
                        call isentropic_vortex_pair(gamma=self%gamma, prim=self%prim_1(1:5), vortex=self%vortex,     &
                                                    sep=self%vortex_sep, x=field%x_cell(i,b), y=field%y_cell(j,b),   &
                                                    q=q(1:NV_EULER,i,j,k,b))
                     else
                        call isentropic_vortex(gamma=self%gamma, prim=self%prim_1(1:5), vortex=self%vortex,          &
                                               x=field%x_cell(i,b), y=field%y_cell(j,b), q=q(1:NV_EULER,i,j,k,b))
                     endif
                     if (self%has_shock) then
                        if (field%x_cell(i,b) > self%shock_x) &
                           call primitive_to_conservative(gamma=self%gamma, r=post_shock(1), u=post_shock(2), &
                                                          v=post_shock(3), w=post_shock(4), p=post_shock(5),  &
                                                          q=q(1:NV_EULER,i,j,k,b))
                     endif
                  enddo
               enddo
            enddo
         enddo
      endif
   case(IC_SUPERSONIC_VORTEX_STR)
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  call supersonic_vortex(gamma=self%gamma, prim=self%prim_1, svortex=self%svortex, x=field%x_cell(i,b), &
                                         y=field%y_cell(j,b), q=q(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(IC_GLM_PULSE_STR)
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  center = [field%x_cell(i,b), field%y_cell(j,b), field%z_cell(k,b)]
                  s_     = center(self%pulse_axis)
                  prim   = self%prim_1
                  prim(5+self%pulse_axis) = prim(5+self%pulse_axis) + &
                                            self%pulse(3) * exp(-((s_ - self%pulse(1)) / self%pulse(2))**2)
                  call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(IC_MHD_LINEAR_WAVE_STR)
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  s_ = sin(2._R8P * PI * (field%x_cell(i,b) * cos(self%wave_par(1) * PI / 180._R8P) + &
                                          field%y_cell(j,b) * sin(self%wave_par(1) * PI / 180._R8P)) / self%wave_par(3))
                  q(:,i,j,k,b) = self%q_region(:,1)
                  q(1:NV_MHD,i,j,k,b) = q(1:NV_MHD,i,j,k,b) + self%wave_par(2) * s_ * self%wave_r
               enddo
            enddo
         enddo
      enddo
   case(IC_MHD_CPAW_STR)
      ca = cos(self%wave_par(1) * PI / 180._R8P)
      sa = sin(self%wave_par(1) * PI / 180._R8P)
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  s_   = 2._R8P * PI * (field%x_cell(i,b) * ca + field%y_cell(j,b) * sa) / self%wave_par(3)
                  bt   = self%wave_par(2) * [sin(s_), self%polarisation * cos(s_)]
                  prim = self%prim_1
                  prim(2:4) = -sign(1._R8P, self%b_par) / sqrt(self%prim_1(1)) * [-sa * bt(1), ca * bt(1), bt(2)]
                  prim(6:8) = [ca * self%b_par - sa * bt(1), sa * self%b_par + ca * bt(1), bt(2)]
                  call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(IC_MHD_VORTEX_STR)
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  call mhd_vortex(prim0=self%prim_1, mvortex=self%mvortex, x=field%x_cell(i,b), y=field%y_cell(j,b), &
                                  prim=prim)
                  call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(IC_ORSZAG_TANG_STR)
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  prim(1) = 25._R8P / (36._R8P * PI)
                  prim(2) =  sin(PI * (2._R8P * field%y_cell(j,b) - 1._R8P))
                  prim(3) = -sin(PI * (2._R8P * field%x_cell(i,b) - 1._R8P))
                  prim(4) = 0._R8P
                  prim(5) = 5._R8P / (12._R8P * PI)
                  prim(6) = prim(2) / sqrt(4._R8P * PI)
                  prim(7) = sin(2._R8P * PI * (2._R8P * field%x_cell(i,b) - 1._R8P)) / sqrt(4._R8P * PI)
                  prim(8) = 0._R8P
                  call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(IC_MHD_ROTOR_STR)
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  call mhd_rotor(prim0=self%prim_1, rotor=self%rotor, x=field%x_cell(i,b), y=field%y_cell(j,b), &
                                 prim=prim)
                  call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(IC_FIELD_LOOP_STR)
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  prim = self%prim_1
                  center(1:2) = [field%x_cell(i,b) - self%loop(1), field%y_cell(j,b) - self%loop(2)]
                  s_ = sqrt(center(1) * center(1) + center(2) * center(2))
                  if (s_ > 0._R8P .and. s_ < self%loop(3)) then
                     prim(6) = prim(6) - self%loop(4) * center(2) / s_
                     prim(7) = prim(7) + self%loop(4) * center(1) / s_
                  endif
                  call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(IC_DIVB_PEAK_STR)
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  s_   = sqrt((field%x_cell(i,b) - self%peak(1))**2 + (field%y_cell(j,b) - self%peak(2))**2) / self%peak(3)
                  prim = self%prim_1
                  if (s_ < 1._R8P) prim(6) = prim(6) + self%peak(4) * (1._R8P - s_ * s_)**2
                  call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
               enddo
            enddo
         enddo
      enddo
   case(IC_ROTATED_RIEMANN_STR)
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  s_ = modulo(self%rotated(1) * field%x_cell(i,b) + self%rotated(2) * field%y_cell(j,b) - self%rotated(3), &
                              self%rotated(5)) - (self%rotated(4) - self%rotated(3))
                  if (s_ > -(self%rotated(4) - self%rotated(3)) .and. s_ <= 0._R8P) then
                     q(:,i,j,k,b) = self%q_region(:,2)
                  elseif (s_ > 0._R8P .and. s_ < self%rotated(6)) then
                     prim = self%prim_2 + (self%prim_1 - self%prim_2) * (s_ / self%rotated(6))
                     call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
                  else
                     q(:,i,j,k,b) = self%q_region(:,1)
                  endif
               enddo
            enddo
         enddo
      enddo
   case(IC_SHU_OSHER_STR)
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  center = [field%x_cell(i,b), field%y_cell(j,b), field%z_cell(k,b)]
                  s_     = center(self%shu_osher_axis)
                  if (s_ <= self%shu_osher(1)) then
                     q(:,i,j,k,b) = self%q_region(:,1)
                  else
                     prim    = self%prim_2
                     prim(1) = self%prim_2(1) + self%shu_osher(2) * sin(self%shu_osher(3) * s_)
                     call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
                  endif
               enddo
            enddo
         enddo
      enddo
   case(IC_RIEMANN_PROBLEM_STR)
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  center = [field%x_cell(i,b), field%y_cell(j,b), field%z_cell(k,b)]
                  is_set = .false.
                  do r=1, self%regions_number
                     if (all(center > self%emin(:,r)) .and. all(center <= self%emax(:,r))) then
                        q(:,i,j,k,b) = self%q_region(:,r)
                        is_set = .true.
                        exit
                     endif
                  enddo
                  if (.not.is_set) &
                     call mpih%error_stop(msg=': cell center ('//trim(str(center(1)))//', '//trim(str(center(2)))// &
                                              ', '//trim(str(center(3)))//') is covered by no ['//INI_SECTION_NAME// &
                                              '_region_*]')
               enddo
            enddo
         enddo
      enddo
   endselect
   ! dual energy (issue #91): the advected entropy of every interior cell from the state just set, rho s = p rho^(1-gamma),
   ! whatever the path that set it (a region state, a closed-form solution built on the Euler variables)
   if (has_entropy(self%model)) then
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  q(IQ_S,i,j,k,b) = (self%gamma - 1._R8P) * (q(IQ_RE,i,j,k,b) - 0.5_R8P * (q(IQ_RU,i,j,k,b)**2 + &
                                    q(IQ_RV,i,j,k,b)**2 + q(IQ_RW,i,j,k,b)**2) / q(IQ_R,i,j,k,b)) * &
                                    q(IQ_R,i,j,k,b)**(1._R8P - self%gamma)
               enddo
            enddo
         enddo
      enddo
   endif
   ! passive scalars (issue #92): rho s_k of every interior cell from the specific values of the first region whose box
   ! holds the cell centre (the riemann-problem rule; a region without a box holds every cell: region 1 for the
   ! closed-form solutions); the unused scalar slots stay zero
   if (self%passive_scalars > 0_I4P .and. self%regions_number > 0_I4P) then
      do b=1, field%blocks_number
         do k=1, field%nk
            do j=1, field%nj
               do i=1, field%ni
                  center = [field%x_cell(i,b), field%y_cell(j,b), field%z_cell(k,b)]
                  do r=1, self%regions_number
                     if (all(center > self%emin(:,r)) .and. all(center <= self%emax(:,r))) exit
                  enddo
                  r = min(r, self%regions_number)
                  q(self%iq_scalar1:self%iq_scalar1+self%passive_scalars-1,i,j,k,b) = &
                     q(IQ_R,i,j,k,b) * self%scalars(1:self%passive_scalars,r)
               enddo
            enddo
         enddo
      enddo
   endif
   endsubroutine set_initial_conditions

   ! private procedures
   pure subroutine hash_cell(code, i, j, k, h)
   !< Return two pseudo-random numbers in [-1, 1) that depend only on the block Morton code and the cell indexes.
   !<
   !< Integer mixing with no integer overflow, so the same bits on every compiler; the cell key never depends on the rank
   !< that owns the block. The key is chained (mix the code, then fold in i, j, k one at a time and mix again), so keys
   !< whose bits overlap, such as small codes and small indexes, do not collide. Xorshift alone is linear over GF(2), which
   !< would make the numbers an affine function of the key bits (exactly equidistributed, spatially structured): each mix
   !< also multiplies by an odd constant modulo 2^52 (xorshift* idea, Vigna 2016), in 26-bit limbs to stay in range.
   integer(I8P), intent(in)  :: code             !< Block Morton code.
   integer(I4P), intent(in)  :: i, j, k          !< Cell indexes.
   real(R8P),    intent(out) :: h(2)             !< Pseudo-random numbers in [-1, 1).
   integer(I8P), parameter   :: MASK=2_I8P**52-1 !< Mask of the 52 low bits.
   integer(I8P)              :: x                !< Hash state.
   integer(I4P)              :: n                !< Counter.

   x = mix(code)
   x = mix(ieor(x, int(i, I8P)))
   x = mix(ieor(x, int(j, I8P)))
   x = mix(ieor(x, int(k, I8P)))
   do n=1, 2
      x = mix(x)
      h(n) = 2._R8P * real(iand(x, MASK), R8P) / real(MASK + 1_I8P, R8P) - 1._R8P
   enddo
   contains
      pure function mix(x_in) result(x_out)
      !< Three xorshift64 steps (13, 7, 17), a multiplication by an odd constant modulo 2^52, a final xorshift of the
      !< high bits onto the low ones; the zero state is mapped to a non-zero one.
      integer(I8P), intent(in) :: x_in                 !< State.
      integer(I8P)             :: x_out                !< Mixed state.
      integer(I8P), parameter  :: M26=2_I8P**26-1      !< Mask of the 26 low bits.
      integer(I8P), parameter  :: C=39083855_I8P       !< Odd multiplier, < 2^26 (so each limb product is < 2^52).
      integer(I4P)             :: m                    !< Counter.

      x_out = x_in
      if (x_out == 0_I8P) x_out = 88172645463325252_I8P
      do m=1, 3
         x_out = ieor(x_out, ishft(x_out, 13))
         x_out = ieor(x_out, ishft(x_out, -7))
         x_out = ieor(x_out, ishft(x_out, 17))
      enddo
      x_out = iand(x_out, MASK)
      x_out = iand(iand(x_out, M26) * C + ishft(iand(ishft(x_out, -26) * C, M26), 26), MASK)
      x_out = ieor(x_out, ishft(x_out, -29))
      endfunction mix
   endsubroutine hash_cell

   pure subroutine linear_wave_eigenvector(gamma, R, prim, wave, angle, r_global)
   !< Return the right eigenvector of the right-going `wave` of the conservative MHD system at the primitive state
   !< `prim` (global frame), for the wave normal at `angle` degrees in the x-y plane: the state is rotated into the frame
   !< of the normal, `R` is the column of `mhd_eigenvectors` (x direction of that frame; waves ordered
   !< `u_n - c_f, u_n - c_a, u_n - c_s, u_n, u_n + c_s, u_n + c_a, u_n + c_f, B_n`), and its momentum and field are
   !< rotated back to x, y, z.
   real(R8P),    intent(in)  :: gamma            !< Specific heats ratio.
   real(R8P),    intent(in)  :: R                !< Gas constant.
   real(R8P),    intent(in)  :: prim(8)          !< Primitive state, global frame (r, u, v, w, p, bx, by, bz).
   character(*), intent(in)  :: wave             !< Wave family: fast, alfven, slow, entropy.
   real(R8P),    intent(in)  :: angle            !< Wave normal angle in the x-y plane (degrees).
   real(R8P),    intent(out) :: r_global(NV_MHD) !< Right eigenvector, global frame.
   real(R8P)                 :: c, s             !< cos, sin of the angle.
   real(R8P)                 :: q(NV_MHD)        !< Conservative state, wave frame.
   real(R8P)                 :: qa(NV_AUX_MHD)   !< Auxiliary state, wave frame.
   real(R8P)                 :: el(NV_MHD,NV_MHD) !< Left eigenvectors.
   real(R8P)                 :: er(NV_MHD,NV_MHD) !< Right eigenvectors.
   integer(I4P)              :: k                !< Wave index.

   c = cos(angle * PI / 180._R8P)
   s = sin(angle * PI / 180._R8P)
   call mhd_primitive_to_conservative(gamma=gamma, r=prim(1), u=c * prim(2) + s * prim(3), v=-s * prim(2) + c * prim(3), &
                                      w=prim(4), p=prim(5), bx=c * prim(6) + s * prim(7), by=-s * prim(6) + c * prim(7),  &
                                      bz=prim(8), q=q)
   call mhd_conservative_to_auxiliary(gamma=gamma, R=R, q=q, qa=qa)
   call mhd_eigenvectors(gamma=gamma, d=1_I4P, qa=qa, el=el, er=er)
   select case(wave)
   case('fast')
      k = 7_I4P
   case('alfven')
      k = 6_I4P
   case('slow')
      k = 5_I4P
   case default ! entropy
      k = 4_I4P
   endselect
   r_global    = er(:,k)
   r_global(IQ_RU) = c * er(IQ_RU,k) - s * er(IQ_RV,k)
   r_global(IQ_RV) = s * er(IQ_RU,k) + c * er(IQ_RV,k)
   r_global(IQ_BX) = c * er(IQ_BX,k) - s * er(IQ_BY,k)
   r_global(IQ_BY) = s * er(IQ_BX,k) + c * er(IQ_BY,k)
   endsubroutine linear_wave_eigenvector

   subroutine linear_wave_eigenvector_inert(model, eos_arg, prim, wave, angle, r_global)
   !< Return the right eigenvector of the right-going `wave` of a barotropic MHD model (issue #100, P5), as
   !< `linear_wave_eigenvector`: the column of the isothermal or barotropic `mhd_eigenvectors` (Kim et al. 1999; waves
   !< ordered `u_n - c_f, u_n - c_a, u_n - c_s, u_n + c_s, u_n + c_a, u_n + c_f`, then the inert slot and `B_n`), its
   !< momentum and field rotated back to x, y, z. There is no entropy mode (refused by the loader).
   integer(I4P), intent(in)  :: model             !< Physical model id.
   real(R8P),    intent(in)  :: eos_arg           !< EOS parameter: c0^2, or the barotropic table id.
   real(R8P),    intent(in)  :: prim(8)           !< Primitive state, global frame (r, u, v, w, p, bx, by, bz).
   character(*), intent(in)  :: wave              !< Wave family: fast, alfven, slow.
   real(R8P),    intent(in)  :: angle             !< Wave normal angle in the x-y plane (degrees).
   real(R8P),    intent(out) :: r_global(NV_MHD)  !< Right eigenvector, global frame.
   real(R8P)                 :: c, s              !< cos, sin of the angle.
   real(R8P)                 :: q(NV_MHD)         !< Conservative state, wave frame.
   real(R8P)                 :: qa(NV_AUX_MHD)    !< Auxiliary state, wave frame.
   real(R8P)                 :: el(NV_MHD,NV_MHD) !< Left eigenvectors.
   real(R8P)                 :: er(NV_MHD,NV_MHD) !< Right eigenvectors.
   integer(I4P)              :: k                 !< Wave index.

   c = cos(angle * PI / 180._R8P)
   s = sin(angle * PI / 180._R8P)
   call iso_mhd_primitive_to_conservative(gamma=eos_arg, r=prim(1), u=c * prim(2) + s * prim(3),                  &
                                          v=-s * prim(2) + c * prim(3), w=prim(4), p=prim(5),                     &
                                          bx=c * prim(6) + s * prim(7), by=-s * prim(6) + c * prim(7), bz=prim(8), q=q)
   if (model == MODEL_MHD_ISO .or. model == MODEL_MHD_GLM_ISO) then
      call iso_mhd_conservative_to_auxiliary(gamma=eos_arg, R=1._R8P, q=q, qa=qa)
      call iso_mhd_eigenvectors(gamma=eos_arg, d=1_I4P, qa=qa, el=el, er=er)
   else
      call baro_mhd_conservative_to_auxiliary(gamma=eos_arg, R=1._R8P, q=q, qa=qa)
      call baro_mhd_eigenvectors(gamma=eos_arg, d=1_I4P, qa=qa, el=el, er=er)
   endif
   select case(wave)
   case('fast')
      k = 6_I4P
   case('alfven')
      k = 5_I4P
   case default ! slow
      k = 4_I4P
   endselect
   r_global    = er(:,k)
   r_global(IQ_RU) = c * er(IQ_RU,k) - s * er(IQ_RV,k)
   r_global(IQ_RV) = s * er(IQ_RU,k) + c * er(IQ_RV,k)
   r_global(IQ_BX) = c * er(IQ_BX,k) - s * er(IQ_BY,k)
   r_global(IQ_BY) = s * er(IQ_BX,k) + c * er(IQ_BY,k)
   endsubroutine linear_wave_eigenvector_inert

   pure subroutine mhd_vortex(prim0, mvortex, x, y, prim)
   !< Return the primitive state of the magnetised vortex at `(x, y)` (formulas in the module documentation).
   real(R8P), intent(in)  :: prim0(8)   !< Free stream primitive state (r, u, v, w, p, bx, by, bz), bx = by = 0.
   real(R8P), intent(in)  :: mvortex(5) !< Vortex x0, y0, radius, kappa, mu.
   real(R8P), intent(in)  :: x, y       !< Point coordinates.
   real(R8P), intent(out) :: prim(8)    !< Primitive state.
   real(R8P)              :: dx, dy     !< Scaled distances from the vortex centre.
   real(R8P)              :: rr         !< Scaled squared distance.
   real(R8P)              :: e          !< Gaussian factor, exp((1 - r^2) / 2).

   dx = (x - mvortex(1)) / mvortex(3)
   dy = (y - mvortex(2)) / mvortex(3)
   rr = dx * dx + dy * dy
   e  = exp(0.5_R8P * (1._R8P - rr))
   prim    = prim0
   prim(2) = prim0(2) - mvortex(4) / (2._R8P * PI) * dy * e
   prim(3) = prim0(3) + mvortex(4) / (2._R8P * PI) * dx * e
   prim(5) = prim0(5) + (mvortex(5)**2 * (1._R8P - rr) - prim0(1) * mvortex(4)**2) / (8._R8P * PI**2) * e * e
   prim(6) = -mvortex(5) / (2._R8P * PI) * dy * e
   prim(7) =  mvortex(5) / (2._R8P * PI) * dx * e
   endsubroutine mhd_vortex

   pure subroutine mhd_rotor(prim0, rotor, x, y, prim)
   !< Return the primitive state of the MHD rotor at `(x, y)` (formulas in the module documentation).
   real(R8P), intent(in)  :: prim0(8)  !< Ambient primitive state (r, u, v, w, p, bx, by, bz).
   real(R8P), intent(in)  :: rotor(6)  !< Rotor x0, y0, r0, r1, rho_in, v0.
   real(R8P), intent(in)  :: x, y      !< Point coordinates.
   real(R8P), intent(out) :: prim(8)   !< Primitive state.
   real(R8P)              :: dx, dy, r !< Distances from the rotor centre.
   real(R8P)              :: f         !< Taper factor.

   dx = x - rotor(1)
   dy = y - rotor(2)
   r  = sqrt(dx * dx + dy * dy)
   prim = prim0
   if (r < rotor(3)) then
      prim(1) = rotor(5)
      prim(2) = prim0(2) - rotor(6) * dy / rotor(3)
      prim(3) = prim0(3) + rotor(6) * dx / rotor(3)
   elseif (r < rotor(4)) then
      f = (rotor(4) - r) / (rotor(4) - rotor(3))
      prim(1) = prim0(1) + (rotor(5) - prim0(1)) * f
      prim(2) = prim0(2) - f * rotor(6) * dy / r
      prim(3) = prim0(3) + f * rotor(6) * dx / r
   endif
   endsubroutine mhd_rotor

   subroutine atmosphere_state(self, center, prim)
   !< Primitive state of the atmosphere at rest at the point `center` (issue #73): isothermal,
   !< `rho = rho_1 exp(g . x / T_1)`, `p = rho T_1`; polytropic, `rho = rho_1 s^(1/(G-1))`, `p = p_1 s^(G/(G-1))`,
   !< `s = 1 + (G - 1) / G rho_1 / p_1 g . x`; Rayleigh-Taylor, the two layers of the module header, with
   !< `int_0^z dz / (a + b tanh z) = (a z - b ln(a cosh z + b sinh z) + b ln a) / (a^2 - b^2)`; zero velocity, region 1's
   !< field. Fatal where the polytrope has no mass.
   class(flume_ic_object), intent(in)  :: self      !< Initial conditions.
   real(R8P),              intent(in)  :: center(3) !< Point.
   real(R8P),              intent(out) :: prim(8)   !< Primitive state (first nprim used).
   real(R8P)                           :: s_        !< Polytropic profile variable.
   real(R8P)                           :: a, b      !< Rayleigh-Taylor: mean and half jump of the temperature.
   real(R8P)                           :: z, sz     !< Rayleigh-Taylor: scaled height above the interface, its sign.
   real(R8P)                           :: lnc       !< Rayleigh-Taylor: ln(a cosh z + b sinh z).

   prim = self%prim_1
   prim(2:4) = 0._R8P
   if (self%ic_type == IC_POLAR_JET_STR .and. self%pj_is_3d) then
      prim    = 0._R8P
      prim(5) = self%jet_p_base * exp(self%g(3) * (center(3) - self%jet_z_min) / (self%R * self%jet_t0))
      prim(1) = prim(5) / (self%R * self%jet_t0)
   elseif (self%ic_type == IC_ISOTHERMAL_ATM_STR) then
      prim(1) = self%prim_1(1) * exp(dot_product(self%g, center) * self%prim_1(1) / self%prim_1(5))
      prim(5) = prim(1) * self%prim_1(5) / self%prim_1(1)
   elseif (self%ic_type == IC_RAYLEIGH_TAYLOR_STR) then
      a = 0.5_R8P * self%prim_1(5) / self%prim_1(1) * (1._R8P + 1._R8P / self%rt(3))
      b = 0.5_R8P * self%prim_1(5) / self%prim_1(1) * (1._R8P / self%rt(3) - 1._R8P)
      z = (-dot_product(self%g, center) / abs(self%g(self%rt_axis)) - self%rt(1)) / self%rt(2)
      sz = sign(1._R8P, z)
      lnc = abs(z) + log(0.5_R8P * (a + b * sz) + 0.5_R8P * (a - b * sz) * exp(-2._R8P * abs(z))) ! stable for large |z|
      prim(5) = self%prim_1(5) * exp(-abs(self%g(self%rt_axis)) * self%rt(2) * (a * z - b * lnc + b * log(a)) / &
                                     (a * a - b * b))
      prim(1) = prim(5) / (a + b * tanh(z))
   else
      s_ = 1._R8P + (self%polytropic_gamma - 1._R8P) / self%polytropic_gamma * self%prim_1(1) / &
           self%prim_1(5) * dot_product(self%g, center)
      if (.not.(s_ > 0._R8P)) &
         call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'] '//IC_POLYTROPIC_ATM_STR//' has no '// &
                                  'mass at ('//trim(str(center))//'): the top of the atmosphere '// &
                                  'lies inside the domain')
      prim(1) = self%prim_1(1) * s_**(1._R8P / (self%polytropic_gamma - 1._R8P))
      prim(5) = self%prim_1(5) * s_**(self%polytropic_gamma / (self%polytropic_gamma - 1._R8P))
   endif
   endsubroutine atmosphere_state

   pure function lane_emden_isothermal_table(xi_max, dxi) result(tab)
   !< Tabulate the isothermal Lane-Emden function (issue #100, P4, the Bonnor-Ebert sphere): `psi'' + 2 psi' / xi =
   !< exp(-psi)`, `psi(0) = psi'(0) = 0`, at the nodes `xi_n = n dxi` up to `xi_max` and one beyond: the first node from
   !< the series `psi = xi^2/6 - xi^4/120 + xi^6/1890` (the equation is singular at 0), the rest by classical RK4.
   real(R8P), intent(in)  :: xi_max      !< Largest xi to cover.
   real(R8P), intent(in)  :: dxi         !< Node spacing.
   real(R8P), allocatable :: tab(:,:)    !< psi and psi' at the nodes [2, 0:n].
   real(R8P)              :: y(2), k1(2), k2(2), k3(2), k4(2), x !< RK4 state, stages, abscissa.
   integer(I4P)           :: n, m        !< Nodes number, counter.

   n = max(2_I4P, ceiling(xi_max / dxi, I4P) + 1_I4P)
   allocate(tab(2,0:n))
   tab(:,0) = 0._R8P
   tab(:,1) = [dxi**2 / 6._R8P - dxi**4 / 120._R8P + dxi**6 / 1890._R8P, &
               dxi / 3._R8P - dxi**3 / 30._R8P + dxi**5 / 315._R8P]
   do m=1, n - 1
      x = m * dxi
      y = tab(:,m)
      k1 = rhs(x, y)
      k2 = rhs(x + 0.5_R8P * dxi, y + 0.5_R8P * dxi * k1)
      k3 = rhs(x + 0.5_R8P * dxi, y + 0.5_R8P * dxi * k2)
      k4 = rhs(x + dxi, y + dxi * k3)
      tab(:,m+1) = y + dxi / 6._R8P * (k1 + 2._R8P * k2 + 2._R8P * k3 + k4)
   enddo
   contains
      pure function rhs(x, y) result(f)
      !< Right-hand side of the first-order system, `(psi', exp(-psi) - 2 psi' / xi)`.
      real(R8P), intent(in) :: x, y(2) !< Abscissa, state.
      real(R8P)             :: f(2)    !< Derivatives.

      f = [y(2), exp(-y(1)) - 2._R8P * y(2) / x]
      endfunction rhs
   endfunction lane_emden_isothermal_table

   pure function lane_emden_isothermal_psi(tab, dxi, xi) result(psi)
   !< Return `psi(xi)` from the Lane-Emden table by cubic Hermite interpolation of its nodes (values and slopes).
   real(R8P), intent(in) :: tab(1:,0:) !< psi and psi' at the nodes [2, 0:n].
   real(R8P), intent(in) :: dxi        !< Node spacing.
   real(R8P), intent(in) :: xi         !< Abscissa, within the table.
   real(R8P)             :: psi        !< Interpolated psi.
   real(R8P)             :: s          !< Local coordinate in [0, 1].
   integer(I4P)          :: m          !< Left node.

   m = min(int(xi / dxi, I4P), ubound(tab, dim=2) - 1_I4P)
   s = xi / dxi - m
   psi = (2._R8P * s**3 - 3._R8P * s**2 + 1._R8P) * tab(1,m) + (s**3 - 2._R8P * s**2 + s) * dxi * tab(2,m) + &
         (-2._R8P * s**3 + 3._R8P * s**2) * tab(1,m+1) + (s**3 - s**2) * dxi * tab(2,m+1)
   endfunction lane_emden_isothermal_psi

   pure function inverse_square_mean(lo, hi, c) result(mean)
   !< Mean of `1 / |x - c|^2` over the box `[lo, hi]` (issue #94, the singular isothermal sphere): by the divergence
   !< theorem, `div((x - c) / |x - c|^2) = 1 / |x - c|^2` in 3D, the volume integral is the flux of `(x - c) / |x - c|^2`
   !< through the six faces, `int d / (d^2 + u^2 + v^2) du dv` on a face at distance `d` from `c`: smooth unless the face
   !< passes through `c`, where it vanishes (`d = 0`). 8 x 8 Gauss-Legendre points per face.
   real(R8P), intent(in) :: lo(3), hi(3) !< Box corners.
   real(R8P), intent(in) :: c(3)         !< Singular point.
   real(R8P)             :: mean         !< Mean of 1 / r^2 over the box.
   real(R8P), parameter  :: GX(8)=[-0.9602898564975363_R8P, -0.7966664774136267_R8P, -0.5255324099163290_R8P, &
                                   -0.1834346424956498_R8P,  0.1834346424956498_R8P,  0.5255324099163290_R8P, &
                                    0.7966664774136267_R8P,  0.9602898564975363_R8P] !< Gauss-Legendre nodes on [-1, 1].
   real(R8P), parameter  :: GW(8)=[ 0.1012285362903763_R8P,  0.2223810344533745_R8P,  0.3137066458778873_R8P, &
                                    0.3626837833783620_R8P,  0.3626837833783620_R8P,  0.3137066458778873_R8P, &
                                    0.2223810344533745_R8P,  0.1012285362903763_R8P] !< Gauss-Legendre weights.
   real(R8P)             :: d, u, v      !< Signed face distance, face coordinates.
   integer(I4P)          :: n, t1, t2, side, p, q !< Normal axis, tangential axes, face side, nodes.

   mean = 0._R8P
   do n=1, 3
      t1 = mod(n, 3) + 1
      t2 = mod(n + 1, 3) + 1
      do side=1, 2
         d = merge(hi(n) - c(n), c(n) - lo(n), side == 2) ! (x - c) . n_out on the face
         if (d == 0._R8P) cycle
         do q=1, 8
            v = 0.5_R8P * (lo(t2) + hi(t2)) + 0.5_R8P * (hi(t2) - lo(t2)) * GX(q) - c(t2)
            do p=1, 8
               u = 0.5_R8P * (lo(t1) + hi(t1)) + 0.5_R8P * (hi(t1) - lo(t1)) * GX(p) - c(t1)
               mean = mean + GW(p) * GW(q) * 0.25_R8P * (hi(t1) - lo(t1)) * (hi(t2) - lo(t2)) * d / (d**2 + u**2 + v**2)
            enddo
         enddo
      enddo
   enddo
   mean = mean / product(hi - lo)
   endfunction inverse_square_mean

   pure subroutine rotate_to_global(normal, nprim, prim)
   !< Rotate the velocity and (MHD) the field of a primitive state from the frame of `normal` (normal, tangential, z) to
   !< x, y, z: `v = v_n n + v_t t`, `n = normal / |normal|`, `t = (-n_y, n_x)`.
   real(R8P),    intent(in)    :: normal(2) !< Normal, (x, y), not normalised.
   integer(I4P), intent(in)    :: nprim     !< Primitive keys number: 5 (Euler) or 8 (MHD).
   real(R8P),    intent(inout) :: prim(8)   !< Primitive state (r, u, v, w, p, bx, by, bz).
   real(R8P)                   :: n(2)      !< Unit normal.
   real(R8P)                   :: a, b      !< Normal and tangential components.

   n = normal / sqrt(normal(1) * normal(1) + normal(2) * normal(2))
   a = prim(2)
   b = prim(3)
   prim(2) = a * n(1) - b * n(2)
   prim(3) = a * n(2) + b * n(1)
   if (nprim == 8_I4P) then
      a = prim(6)
      b = prim(7)
      prim(6) = a * n(1) - b * n(2)
      prim(7) = a * n(2) + b * n(1)
   endif
   endsubroutine rotate_to_global

   subroutine set_isotropic_turbulence(self, field, q)
   !< Set the isotropic turbulence field (formulas in the module header): every block sums the modes on its own cells, the
   !< exponentials tabulated per axis.
   class(flume_ic_object), intent(in)    :: self                 !< The initial conditions.
   type(field_object),     intent(in)    :: field                !< Field (cell centres).
   real(R8P),              intent(inout) :: q(1:,1-field%ngc:,1-field%ngc:,1-field%ngc:,1:) !< Conservative variables.
   integer(I4P), allocatable             :: mode_k(:,:)          !< Wavevectors of the modes.
   complex(R8P), allocatable             :: mode_a(:,:)          !< Complex amplitudes of the modes.
   complex(R8P), allocatable             :: ex(:,:), ey(:,:), ez(:,:) !< exp(i k x) per axis, (cell, k).
   real(R8P),    allocatable             :: u(:,:,:,:)           !< Velocity of a block.
   real(R8P)                             :: prim(size(q,dim=1))  !< Primitive state of a cell.
   real(R8P)                             :: p0                   !< Uniform pressure.
   complex(R8P)                          :: phase                !< exp(i k.x) without its x factor.
   integer(I4P)                          :: kmax                 !< Largest wavenumber.
   integer(I4P)                          :: b, i, j, k, m, d, w  !< Counters.

   kmax = floor(3._R8P * self%hit(4))
   call isotropic_turbulence_modes(hit=self%hit, seed=self%hit_seed, kmax=kmax, mode_k=mode_k, mode_a=mode_a)
   p0 = self%hit(1) * (sqrt(3._R8P) * self%hit(2) / self%hit(3))**2 / self%gamma
   allocate(ex(field%ni,0:kmax), ey(field%nj,-kmax:kmax), ez(field%nk,-kmax:kmax), u(3,field%ni,field%nj,field%nk))
   prim = 0._R8P
   prim(1) = self%hit(1)
   prim(5) = p0
   do b=1, field%blocks_number
      do w=0, kmax
         do i=1, field%ni
            ex(i,w) = exp(cmplx(0._R8P, real(w, R8P) * field%x_cell(i,b), R8P))
         enddo
      enddo
      do w=-kmax, kmax
         do j=1, field%nj
            ey(j,w) = exp(cmplx(0._R8P, real(w, R8P) * field%y_cell(j,b), R8P))
         enddo
         do k=1, field%nk
            ez(k,w) = exp(cmplx(0._R8P, real(w, R8P) * field%z_cell(k,b), R8P))
         enddo
      enddo
      u = 0._R8P
      do m=1, size(mode_k, dim=2)
         do k=1, field%nk
            do j=1, field%nj
               phase = ey(j,mode_k(2,m)) * ez(k,mode_k(3,m))
               do i=1, field%ni
                  do d=1, 3
                     u(d,i,j,k) = u(d,i,j,k) + 2._R8P * real(mode_a(d,m) * phase * ex(i,mode_k(1,m)), R8P)
                  enddo
               enddo
            enddo
         enddo
      enddo
      do k=1, field%nk
         do j=1, field%nj
            do i=1, field%ni
               prim(2:4) = u(:,i,j,k)
               call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q(:,i,j,k,b))
            enddo
         enddo
      enddo
   enddo
   endsubroutine set_isotropic_turbulence

   subroutine isotropic_turbulence_modes(hit, seed, kmax, mode_k, mode_a)
   !< Return the modes of the isotropic turbulence field (formulas in the module header): the half space `kx > 0`, or `kx = 0`
   !< and `ky > 0`, or `kx = ky = 0` and `kz > 0`, swept in one order on every rank.
   real(R8P),    intent(in)               :: hit(4)        !< Density, u_rms, turbulent Mach number, k_0.
   integer(I4P), intent(in)               :: seed          !< Seed of the phases.
   integer(I4P), intent(in)               :: kmax          !< Largest wavenumber.
   integer(I4P), intent(out), allocatable :: mode_k(:,:)   !< Wavevectors, (3, mode).
   complex(R8P), intent(out), allocatable :: mode_a(:,:)   !< Complex amplitudes, (3, mode).
   real(R8P), parameter                   :: TWO_PI = 8._R8P * atan(1._R8P) !< 2 pi.
   integer(I8P)                           :: state         !< State of the generator.
   integer(I4P), allocatable              :: shell_count(:)!< Modes per shell.
   real(R8P)                              :: e1(3), e2(3)  !< Unit vectors normal to the wavevector.
   real(R8P)                              :: rk(3)         !< Wavevector.
   real(R8P)                              :: amp           !< Modulus of a mode.
   real(R8P)                              :: x             !< Shell over k_0.
   real(R8P)                              :: th1, th2, phi !< Random angles.
   real(R8P)                              :: total         !< Sum of the mode energies.
   integer(I4P)                           :: pass          !< 1: count, 2: fill.
   integer(I4P)                           :: m, s, kx, ky, kz !< Counters.

   allocate(shell_count(0:2*kmax)) ; shell_count = 0_I4P
   do pass=1, 2
      m = 0_I4P
      state = int(seed, I8P)
      do kx=0, kmax
         do ky=-kmax, kmax
            do kz=-kmax, kmax
               if (kx == 0_I4P .and. (ky < 0_I4P .or. (ky == 0_I4P .and. kz <= 0_I4P))) cycle
               if (kx*kx + ky*ky + kz*kz > kmax*kmax) cycle
               m = m + 1_I4P
               rk = real([kx, ky, kz], R8P)
               s = nint(norm2(rk))
               if (pass == 1_I4P) then
                  shell_count(s) = shell_count(s) + 1_I4P
                  cycle
               endif
               ! the first axis is the one most normal to k, so that the cross product does not degenerate
               e1 = 0._R8P
               e1(minloc(abs(rk), dim=1)) = 1._R8P
               e1 = cross(rk, e1)
               e1 = e1 / norm2(e1)
               e2 = cross(rk, e1) / norm2(rk)
               th1 = TWO_PI * next_uniform(state)
               th2 = TWO_PI * next_uniform(state)
               phi = TWO_PI * next_uniform(state)
               x = real(s, R8P) / hit(4)
               amp = sqrt(16._R8P * sqrt(4._R8P / TWO_PI) * hit(2)**2 / hit(4) * x**4 * exp(-2._R8P * x**2) &
                          / real(shell_count(s), R8P))
               mode_a(:,m) = amp * (exp(cmplx(0._R8P, th1, R8P)) * cos(phi) * e1 + exp(cmplx(0._R8P, th2, R8P)) * sin(phi) * e2)
               mode_k(:,m) = [kx, ky, kz]
            enddo
         enddo
      enddo
      if (pass == 1_I4P) allocate(mode_k(3,m), mode_a(3,m))
   enddo
   ! the mean of |u|^2 / 2 is the sum of |a_k|^2 over the half space
   total = sum(real(mode_a * conjg(mode_a), R8P))
   mode_a = mode_a * sqrt(1.5_R8P * hit(2)**2 / total)

   contains
      pure function cross(a, b) result(c)
      !< Cross product.
      real(R8P), intent(in) :: a(3), b(3) !< Operands.
      real(R8P)             :: c(3)       !< Product.

      c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
      endfunction cross

      function next_uniform(r) result(v)
      !< MINSTD (Park & Miller 1993): the next value in (0, 1), portable, no overflow in 64 bits.
      integer(I8P), intent(inout) :: r !< State.
      real(R8P)                   :: v !< Value.

      r = mod(48271_I8P * r, 2147483647_I8P)
      v = real(r, R8P) / 2147483647._R8P
      endfunction next_uniform
   endsubroutine isotropic_turbulence_modes

   pure subroutine channel_state(gamma, ch, x, y, z, prim)
   !< Return the primitive state (r, u, v, w, p) of a plane channel between y = +-h: uniform density and pressure, the laminar profile `3/2 U (1 - eta^2)`, and a
   !< perturbation of amplitude `ch_pert U` of a deterministic pattern, vanishing at the walls (2 waves along x, 6 along z), so identical on any rank count.
   real(R8P), intent(in)  :: gamma   !< Specific heats ratio.
   real(R8P), intent(in)  :: ch(7)   !< Density, bulk velocity, wall Mach number, half height, Lx, Lz, perturbation.
   real(R8P), intent(in)  :: x, y, z !< Cell centre.
   real(R8P), intent(out) :: prim(5) !< Primitive state.
   real(R8P)              :: eta     !< Wall distance variable.
   real(R8P)              :: a       !< Perturbation shape.
   real(R8P)              :: kx, kz  !< Wavenumbers.

   eta = y / ch(4)
   kx = 4._R8P * PI / ch(5) ; kz = 12._R8P * PI / ch(6)
   a = ch(7) * ch(2) * (1._R8P - eta * eta)
   prim(1) = ch(1)
   prim(2) = 1.5_R8P * ch(2) * (1._R8P - eta * eta) + a * sin(kz * z) * sin(kx * x)
   prim(3) = a * cos(kx * x) * cos(kz * z)
   prim(4) = a * cos(kz * z) * sin(kx * x)
   prim(5) = ch(1) * ch(2)**2 / (gamma * ch(3)**2)
   endsubroutine channel_state

   pure subroutine taylor_green(gamma, tg, x, y, z, prim)
   !< Return the primitive state (r, u, v, w, p) of the compressible Taylor-Green vortex at `(x, y, z)` (formulas in the
   !< module header).
   real(R8P), intent(in)  :: gamma      !< Specific heats ratio.
   real(R8P), intent(in)  :: tg(4)      !< Density, velocity, Mach number, length.
   real(R8P), intent(in)  :: x, y, z    !< Cell centre.
   real(R8P), intent(out) :: prim(5)    !< Primitive state.
   real(R8P)              :: p0         !< Mean pressure.
   real(R8P)              :: sx, sy, sz !< Scaled coordinates.

   sx = x / tg(4) ; sy = y / tg(4) ; sz = z / tg(4)
   p0 = tg(1) * tg(2)**2 / (gamma * tg(3)**2)
   prim(5) = p0 + tg(1) * tg(2)**2 / 16._R8P * (cos(2._R8P * sx) + cos(2._R8P * sy)) * (cos(2._R8P * sz) + 2._R8P)
   prim(1) = tg(1) * prim(5) / p0
   prim(2) =  tg(2) * sin(sx) * cos(sy) * cos(sz)
   prim(3) = -tg(2) * cos(sx) * sin(sy) * cos(sz)
   prim(4) = 0._R8P
   endsubroutine taylor_green

   pure subroutine isentropic_vortex(gamma, prim, vortex, x, y, q)
   !< Return the conservative state of the isentropic vortex at `(x, y)` (formulas in the module documentation).
   real(R8P), intent(in)  :: gamma       !< Specific heats ratio.
   real(R8P), intent(in)  :: prim(5)     !< Free stream primitive state (r, u, v, w, p).
   real(R8P), intent(in)  :: vortex(4)   !< Vortex x0, y0, radius, strength.
   real(R8P), intent(in)  :: x, y        !< Point coordinates.
   real(R8P), intent(out) :: q(NV_EULER) !< Conservative variables.
   real(R8P)              :: dx, dy      !< Scaled distances from the vortex centre.
   real(R8P)              :: e           !< Gaussian factor, exp((1 - r^2) / 2).
   real(R8P)              :: T, T0       !< p / rho, perturbed and free stream.
   real(R8P)              :: rho         !< Density.

   dx = (x - vortex(1)) / vortex(3)
   dy = (y - vortex(2)) / vortex(3)
   e  = exp(0.5_R8P * (1._R8P - dx * dx - dy * dy))
   T0 = prim(5) / prim(1)
   T  = T0 - (gamma - 1._R8P) / gamma * vortex(4)**2 / (8._R8P * PI**2) * e * e
   rho = prim(1) * (T / T0)**(1._R8P / (gamma - 1._R8P))
   call primitive_to_conservative(gamma=gamma, r=rho, u=prim(2) - vortex(4) / (2._R8P * PI) * dy * e, &
                                  v=prim(3) + vortex(4) / (2._R8P * PI) * dx * e, w=prim(4), p=rho * T, q=q)
   endsubroutine isentropic_vortex

   pure subroutine isentropic_vortex_pair(gamma, prim, vortex, sep, x, y, q)
   !< Return the conservative state of a symmetric co-rotating pair of isentropic vortices at `(x0 +- sep, y0)` (#186, 2.1).
   real(R8P), intent(in)  :: gamma       !< Specific heats ratio.
   real(R8P), intent(in)  :: prim(5)     !< Free stream primitive state (r, u, v, w, p).
   real(R8P), intent(in)  :: vortex(4)   !< Vortex x0, y0, radius, strength.
   real(R8P), intent(in)  :: sep         !< Half-separation `d0 > 0` along x.
   real(R8P), intent(in)  :: x, y        !< Point coordinates.
   real(R8P), intent(out) :: q(NV_EULER) !< Conservative variables.
   real(R8P)              :: dxm, dxp, dy, em, ep, T, T0, rho

   dxm = ((x - vortex(1)) + sep) / vortex(3)
   dxp = ((x - vortex(1)) - sep) / vortex(3)
   dy  = (y - vortex(2)) / vortex(3)
   em  = exp(0.5_R8P * (1._R8P - dxm * dxm - dy * dy))
   ep  = exp(0.5_R8P * (1._R8P - dxp * dxp - dy * dy))
   T0  = prim(5) / prim(1)
   T   = T0 - (gamma - 1._R8P) / gamma * vortex(4)**2 / (8._R8P * PI**2) * (em * em + ep * ep)
   rho = prim(1) * (T / T0)**(1._R8P / (gamma - 1._R8P))
   call primitive_to_conservative(gamma=gamma, r=rho, u=prim(2) - vortex(4) / (2._R8P * PI) * dy * (em + ep),         &
                                  v=prim(3) + vortex(4) / (2._R8P * PI) * (dxm * em + dxp * ep), w=prim(4), p=rho * T,&
                                  q=q)
   endsubroutine isentropic_vortex_pair

   pure subroutine rsw_vortex(k_rsw, prim, vortex, sep, x, y, q)
   !< Return the shallow-water conservative state `(h, h u, h v, h w, 0)` of a single exact steady Gaussian vortex
   !< (`sep = 0`, exact `P(h) = k_rsw h^2` radial balance `dh/dr = v_theta^2 / (2 k_rsw r)`) or a symmetric
   !< co-rotating merging pair at `(x0 +- sep, y0)` (`sep > 0`) (issue #186, 2.1).
   real(R8P), intent(in)  :: k_rsw       !< Barotropic factor `K_1 = g' / 2 = c0^2 / H_0`.
   real(R8P), intent(in)  :: prim(5)     !< Free stream primitive state (`h_0, u_0, v_0, w_0, _`).
   real(R8P), intent(in)  :: vortex(4)   !< Vortex `x0, y0, radius, strength`.
   real(R8P), intent(in)  :: sep         !< Half-separation `d0 >= 0` along x.
   real(R8P), intent(in)  :: x, y        !< Point coordinates.
   real(R8P), intent(out) :: q(NV_EULER) !< Conservative variables (`q(5) = 0`).
   real(R8P)              :: dx, dxm, dxp, dy, e, em, ep, h, u, v

   dy = (y - vortex(2)) / vortex(3)
   if (sep > 0._R8P) then
      dxm = ((x - vortex(1)) + sep) / vortex(3)
      dxp = ((x - vortex(1)) - sep) / vortex(3)
      em  = exp(0.5_R8P * (1._R8P - dxm * dxm - dy * dy))
      ep  = exp(0.5_R8P * (1._R8P - dxp * dxp - dy * dy))
      h   = prim(1) - vortex(4)**2 / (16._R8P * PI**2 * k_rsw) * (em * em + ep * ep)
      u   = prim(2) - vortex(4) / (2._R8P * PI) * dy * (em + ep)
      v   = prim(3) + vortex(4) / (2._R8P * PI) * (dxm * em + dxp * ep)
   else
      dx = (x - vortex(1)) / vortex(3)
      e  = exp(0.5_R8P * (1._R8P - dx * dx - dy * dy))
      h  = prim(1) - vortex(4)**2 / (16._R8P * PI**2 * k_rsw) * (e * e)
      u  = prim(2) - vortex(4) / (2._R8P * PI) * dy * e
      v  = prim(3) + vortex(4) / (2._R8P * PI) * dx * e
   endif
   q(1) = h
   q(2) = h * u
   q(3) = h * v
   q(4) = h * prim(4)
   q(5) = 0._R8P
   endsubroutine rsw_vortex

   pure subroutine supersonic_vortex(gamma, prim, svortex, x, y, q)
   !< Return the conservative state of the supersonic vortex at `(x, y)` (formulas in the module documentation).
   real(R8P), intent(in)  :: gamma       !< Specific heats ratio.
   real(R8P), intent(in)  :: prim(5)     !< Inner-wall primitive state (r, u, v, w, p); u, v, w unused.
   real(R8P), intent(in)  :: svortex(4)  !< Vortex x0, y0, inner radius, inner Mach number.
   real(R8P), intent(in)  :: x, y        !< Point coordinates.
   real(R8P), intent(out) :: q(NV_EULER) !< Conservative variables.
   real(R8P)              :: dx, dy, r   !< Distances from the axis.
   real(R8P)              :: s           !< r_i / r.
   real(R8P)              :: rho, speed  !< Density, tangential speed.

   dx = x - svortex(1)
   dy = y - svortex(2)
   r  = max(sqrt(dx * dx + dy * dy), svortex(3))
   s  = svortex(3) / r
   rho = prim(1) * (1._R8P + 0.5_R8P * (gamma - 1._R8P) * svortex(4)**2 * (1._R8P - s * s))**(1._R8P / (gamma - 1._R8P))
   speed = svortex(4) * sqrt(gamma * prim(5) / prim(1)) * s
   call primitive_to_conservative(gamma=gamma, r=rho, u=-speed * dy / r, v=speed * dx / r, w=prim(4), &
                                  p=prim(5) * (rho / prim(1))**gamma, q=q)
   endsubroutine supersonic_vortex

   subroutine becker_shock(gamma, R, cp, mu, prim1, mach, x0, x, q)
   !< Set Becker's exact viscous shock (Becker 1922, Z. Phys. 8, 321): steady 1-D Navier-Stokes along x, constant mu,
   !< Prandtl number 3/4 (the total enthalpy `H = cp T + u^2 / 2` is then uniform), upstream state `prim1` moving at
   !< `u1 = mach a1` towards +x, shock centred at `x0` (where `u = (u1 + u2) / 2`). With `m = rho1 u1`, the momentum
   !< integral is `4/3 mu u u' = m (gamma+1) / (2 gamma) (u - u1) (u - u2)`, whose solution is the implicit
   !< `K (x - x0) = F(u) - F((u1 + u2) / 2)`, `F(u) = A ln(u1 - u) + B ln(u - u2)`, `K = 3 m (gamma+1) / (8 gamma mu)`,
   !< `A = u1 / (u1 - u2)`, `B = -u2 / (u1 - u2)`; `F` decreases monotonically, so bisection finds `u`.
   real(R8P), intent(in)  :: gamma, R, cp  !< Specific heats ratio, gas constant, cp.
   real(R8P), intent(in)  :: mu            !< Viscosity.
   real(R8P), intent(in)  :: prim1(8)      !< Upstream primitive state (rho, p used; velocity from the Mach number).
   real(R8P), intent(in)  :: mach          !< Upstream Mach number.
   real(R8P), intent(in)  :: x0            !< Shock position.
   real(R8P), intent(in)  :: x             !< Abscissa.
   real(R8P), intent(out) :: q(:)          !< Conservative variables.
   real(R8P)              :: u1, u2, m, K  !< Velocities, mass flux, rate.
   real(R8P)              :: H             !< Total enthalpy.
   real(R8P)              :: rhs           !< K (x - x0) + F(um).
   real(R8P)              :: lo, hi, u     !< Bisection bracket and midpoint.
   real(R8P)              :: prim(8)       !< Primitive state.
   integer(I4P)           :: it            !< Counter.

   u1 = mach * sqrt(gamma * prim1(5) / prim1(1))
   u2 = u1 * ((gamma - 1._R8P) * mach**2 + 2._R8P) / ((gamma + 1._R8P) * mach**2)
   m  = prim1(1) * u1
   K  = 3._R8P * m * (gamma + 1._R8P) / (8._R8P * gamma * mu)
   H  = cp * prim1(5) / (prim1(1) * R) + 0.5_R8P * u1**2
   rhs = K * (x - x0) + F(0.5_R8P * (u1 + u2))
   lo = u2 ; hi = u1
   do it=1, 200
      u = 0.5_R8P * (lo + hi)
      if (u <= lo .or. u >= hi) exit
      if (F(u) > rhs) then
         lo = u
      else
         hi = u
      endif
   enddo
   prim    = prim1
   prim(1) = m / u
   prim(2) = u
   prim(5) = prim(1) * R * (H - 0.5_R8P * u**2) / cp
   call primitive_state_to_conservative(model=MODEL_EULER, gamma=gamma, prim=prim, q=q)
   contains
      pure function F(v) result(fv)
      !< Return `A ln(u1 - v) + B ln(v - u2)`.
      real(R8P), intent(in) :: v  !< Velocity.
      real(R8P)             :: fv !< Value.

      fv = (u1 * log(u1 - v) - u2 * log(v - u2)) / (u1 - u2)
      endfunction F
   endsubroutine becker_shock

   subroutine load_polar_jet_from_file(self, file_parameters, length_ref, velocity_ref)
   !< Load `[initial_conditions] type = polar-jet` options via `ini_get` and build the 4,097-node balance table (#186, 1.3).
   !< Uses procedure-level variables and `ini_get` throughout so nvfortran 26.x never hits `block` + `class(*)` descriptor bugs.
   class(flume_ic_object), intent(inout)        :: self            !< Initial conditions.
   type(file_ini),         intent(in)           :: file_parameters !< Simulation parameters ini file handler.
   real(R8P),              intent(in), optional :: length_ref      !< `[reference] length` (`1` when absent).
   real(R8P),              intent(in), optional :: velocity_ref    !< `[reference] velocity` (`1` when absent).
   real(R8P), parameter :: UNSET = -0.5_R8P * huge(1._R8P)
   character(999)       :: preset_buf
   real(R8P)            :: l_ref, u_ref, t_ref, def_u0, def_lat, def_fwhm_m, def_npv_u0, def_alpha, def_beta, def_decay_m
   real(R8P)            :: def_core_m, def_wind_per, href_ell, href_lat, fwhm_m_in, fwhm_deg, npv_u0, npv_alpha, npv_beta
   real(R8P)            :: npv_decay_m, dec_m_in, npv_core_m, npv_fwhm_deg, wind_per, delta_om_wind, pert_lat
   real(R8P)            :: pert_w_m, pert_w_deg, h_min_chk, phi_p, rm_p, r_jet_c, m_jet_c, c_gw_loc, l_def_loc
   real(R8P)            :: g_red_tab, dom_deep_tab, u_deep_tab
   logical              :: is_rost, inc_pv, has_fwhm_m, has_fwhm_deg, has_dec_m, has_npv_deg, has_wper, has_pw_m, has_pw_deg

   l_ref = 1._R8P ; if (present(length_ref))   l_ref = length_ref
   u_ref = 1._R8P ; if (present(velocity_ref)) u_ref = velocity_ref
   t_ref = l_ref / u_ref

   preset_buf = ''
   call ini_get(file_parameters, INI_SECTION_NAME, 'jet_preset', preset_buf, default=PRESET_CUSTOM)
   call ini_check()
   self%jet_preset = trim(adjustl(preset_buf))

   is_rost      = .false.
   def_u0       = 0._R8P
   def_lat      = 78._R8P
   def_fwhm_m   = 2275000._R8P / l_ref
   def_npv_u0   = 0._R8P
   def_alpha    = 0.45_R8P
   def_beta     = 1.25_R8P
   def_decay_m  = 2900000._R8P / l_ref
   def_core_m   = 600000._R8P / l_ref
   def_wind_per = 0._R8P

   select case(self%jet_preset)
   case(PRESET_NORTH_HEX)
      if (.not.self%planetary%is_conformal .or. self%planetary%hemisphere /= 'north') &
         call mpih%error_stop(msg=': [initial_conditions].(jet_preset)='//PRESET_NORTH_HEX// &
                                  ' requires [planetary] metric = conformal, hemisphere = north')
      def_u0       = 104._R8P / u_ref
      def_lat      = 78.33_R8P
      def_fwhm_m   = 2275000._R8P / l_ref
      def_npv_u0   = 141.5_R8P / u_ref
      def_alpha    = 0.45_R8P
      def_beta     = 1.25_R8P
      def_decay_m  = 2900000._R8P / l_ref
      def_wind_per = SATURN_PERIOD_HEX_S / t_ref
   case(PRESET_SOUTH_74S)
      if (.not.self%planetary%is_conformal .or. self%planetary%hemisphere /= 'south') &
         call mpih%error_stop(msg=': [initial_conditions].(jet_preset)='//PRESET_SOUTH_74S// &
                                  ' requires [planetary] metric = conformal, hemisphere = south')
      def_u0       = 88._R8P / u_ref
      def_lat      = 73.85_R8P
      def_fwhm_m   = 2700000._R8P / l_ref
      def_npv_u0   = 157.5_R8P / u_ref
      def_alpha    = 0.50_R8P
      def_beta     = 1.25_R8P
      def_decay_m  = 3500000._R8P / l_ref
      def_wind_per = SATURN_PERIOD_HEX_S / t_ref
   case(PRESET_SOUTH_60S)
      if (.not.self%planetary%is_conformal .or. self%planetary%hemisphere /= 'south') &
         call mpih%error_stop(msg=': [initial_conditions].(jet_preset)='//PRESET_SOUTH_60S// &
                                  ' requires [planetary] metric = conformal, hemisphere = south')
      def_u0       = 116._R8P / u_ref
      def_lat      = 60.50_R8P
      def_fwhm_m   = 3100000._R8P / l_ref
      def_npv_u0   = 0._R8P
      def_alpha    = 0.50_R8P
      def_beta     = 1.25_R8P
      def_decay_m  = 3500000._R8P / l_ref
      def_wind_per = SATURN_PERIOD_HEX_S / t_ref
   case(PRESET_ROSTAMI_N)
      if (self%pj_is_3d) &
         call mpih%error_stop(msg=': [initial_conditions].(jet_preset)='//PRESET_ROSTAMI_N// &
                                  ' is defined for shallow-water barotropic models only')
      if (self%planetary%is_conformal) &
         call mpih%error_stop(msg=': [initial_conditions].(jet_preset)='//PRESET_ROSTAMI_N// &
                                  ' requires [planetary] metric = f-plane')
      is_rost = .true.
   case(PRESET_CUSTOM)
   case default
      call mpih%error_stop(msg=': unknown [initial_conditions].(jet_preset) "'//self%jet_preset// &
                               '"; expected '//PRESET_NORTH_HEX//', '//PRESET_SOUTH_74S//', '//   &
                               PRESET_SOUTH_60S//', '//PRESET_ROSTAMI_N//' or '//PRESET_CUSTOM)
   endselect

   if (self%pj_is_3d) then
      call ini_get(file_parameters, INI_SECTION_NAME, 'jet_p_base',        self%jet_p_base)
      call ini_get(file_parameters, INI_SECTION_NAME, 'jet_t0',            self%jet_t0)
      call ini_get(file_parameters, INI_SECTION_NAME, 'jet_z_min',         self%jet_z_min,        default=0._R8P)
      call ini_get(file_parameters, INI_SECTION_NAME, 'jet_shear_height',  self%jet_shear_height, default=0._R8P)
      call ini_check()
      if (.not.(self%jet_p_base > 0._R8P)) &
         call mpih%error_stop(msg=': [initial_conditions].(jet_p_base) must be positive')
      if (.not.(self%jet_t0 > 0._R8P)) &
         call mpih%error_stop(msg=': [initial_conditions].(jet_t0) must be positive')
      if (self%jet_shear_height < 0._R8P) &
         call mpih%error_stop(msg=': [initial_conditions].(jet_shear_height) must be >= 0')
      self%jet_h0  = 100._R8P * self%R * self%jet_t0
      g_red_tab    = 1._R8P
      dom_deep_tab = 0._R8P
      u_deep_tab   = 0._R8P
   else
      call ini_get(file_parameters, INI_SECTION_NAME, 'jet_h0',            self%jet_h0)
      g_red_tab    = self%planetary%g_reduced
      dom_deep_tab = self%planetary%delta_omega_deep
      u_deep_tab   = self%planetary%deep_jet_velocity
   endif
   call ini_get(file_parameters, INI_SECTION_NAME, 'jet_u0',               self%jet_u0,         default=def_u0)
   call ini_get(file_parameters, INI_SECTION_NAME, 'jet_lat_deg',          self%jet_lat_deg,    default=def_lat)
   call ini_get(file_parameters, INI_SECTION_NAME, 'jet_href_ell',         href_ell,            default=-1._R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'jet_href_lat_deg',     href_lat,            default=-1._R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'include_polar_vortex', inc_pv,              default=.true.)
   call ini_get(file_parameters, INI_SECTION_NAME, 'npv_u0',               npv_u0,              default=def_npv_u0)
   call ini_get(file_parameters, INI_SECTION_NAME, 'npv_alpha',            npv_alpha,           default=def_alpha)
   call ini_get(file_parameters, INI_SECTION_NAME, 'npv_beta',             npv_beta,            default=def_beta)
   call ini_get(file_parameters, INI_SECTION_NAME, 'npv_core_m',           npv_core_m,          default=def_core_m)
   call ini_get(file_parameters, INI_SECTION_NAME, 'pert_m',               self%pert_m,         default=0_I4P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'pert_m_max',           self%pert_m_max,     default=0_I4P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'pert_amp',             self%pert_amp,       default=0._R8P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'pert_lat_deg',         pert_lat,            default=self%jet_lat_deg)
   call ini_get(file_parameters, INI_SECTION_NAME, 'init_pv_tracer',       self%init_pv_tracer, default=.true.)
   call ini_get(file_parameters, INI_SECTION_NAME, 'jet_fwhm_m',           fwhm_m_in,           default=UNSET)
   call ini_get(file_parameters, INI_SECTION_NAME, 'jet_fwhm_deg',         fwhm_deg,            default=UNSET)
   call ini_get(file_parameters, INI_SECTION_NAME, 'npv_decay_m',          dec_m_in,            default=UNSET)
   call ini_get(file_parameters, INI_SECTION_NAME, 'npv_fwhm_deg',         npv_fwhm_deg,        default=UNSET)
   call ini_get(file_parameters, INI_SECTION_NAME, 'jet_wind_period',      wind_per,            default=UNSET)
   call ini_get(file_parameters, INI_SECTION_NAME, 'pert_width_m',         pert_w_m,            default=UNSET)
   call ini_get(file_parameters, INI_SECTION_NAME, 'pert_width_deg',       pert_w_deg,          default=UNSET)
   call ini_check()

   if (.not.(self%jet_h0 > 0._R8P)) &
      call mpih%error_stop(msg=': [initial_conditions].(jet_h0) must be positive')

   has_fwhm_m   = fwhm_m_in    > 0.5_R8P * UNSET
   has_fwhm_deg = fwhm_deg     > 0.5_R8P * UNSET
   if (has_fwhm_m .and. has_fwhm_deg) &
      call mpih%error_stop(msg=': [initial_conditions] takes either jet_fwhm_m or jet_fwhm_deg, not both')
   if (has_fwhm_deg) then
      if (.not.(fwhm_deg > 0._R8P)) &
         call mpih%error_stop(msg=': [initial_conditions].(jet_fwhm_deg) must be positive')
      if (self%planetary%is_conformal) then
         phi_p = abs(self%jet_lat_deg) * PI / 180._R8P
         rm_p  = snyder_meridional_curvature(a=self%planetary%a, b=self%planetary%b, phi_abs=phi_p)
         self%jet_fwhm_m = rm_p * (fwhm_deg * PI / 180._R8P)
      else
         self%jet_fwhm_m = fwhm_deg
      endif
   elseif (has_fwhm_m) then
      self%jet_fwhm_m = fwhm_m_in
   else
      self%jet_fwhm_m = def_fwhm_m
   endif
   if (.not.is_rost .and. .not.(self%jet_fwhm_m > 0._R8P)) &
      call mpih%error_stop(msg=': [initial_conditions].(jet_fwhm_m) must be positive')

   has_dec_m   = dec_m_in     > 0.5_R8P * UNSET
   has_npv_deg = npv_fwhm_deg > 0.5_R8P * UNSET
   if (has_dec_m .and. has_npv_deg) &
      call mpih%error_stop(msg=': [initial_conditions] takes either npv_decay_m or npv_fwhm_deg, not both')
   if (has_npv_deg) then
      if (.not.(npv_fwhm_deg > 0._R8P)) &
         call mpih%error_stop(msg=': [initial_conditions].(npv_fwhm_deg) must be positive')
      if (self%planetary%is_conformal) then
         rm_p = snyder_meridional_curvature(a=self%planetary%a, b=self%planetary%b, phi_abs=0.5_R8P * PI)
         npv_decay_m = rm_p * (npv_fwhm_deg * PI / 180._R8P)
      else
         npv_decay_m = npv_fwhm_deg
      endif
   elseif (has_dec_m) then
      npv_decay_m = dec_m_in
   else
      npv_decay_m = def_decay_m
   endif
   if (inc_pv .and. npv_u0 /= 0._R8P .and. .not.is_rost .and. .not.(npv_decay_m > 0._R8P)) &
      call mpih%error_stop(msg=': [initial_conditions].(npv_decay_m) must be positive when npv_u0 /= 0')

   has_wper = wind_per > 0.5_R8P * UNSET
   if (has_wper) then
      if (.not.(wind_per > 0._R8P)) &
         call mpih%error_stop(msg=': [initial_conditions].(jet_wind_period) must be positive')
      delta_om_wind = (2._R8P * PI / wind_per) - self%planetary%omega_frame
   elseif (def_wind_per > 0._R8P) then
      delta_om_wind = (2._R8P * PI / def_wind_per) - self%planetary%omega_frame
   else
      delta_om_wind = 0._R8P
   endif

   if (self%planetary%is_conformal) then
      self%pj_rmax      = self%planetary%r_max
      self%pj_inv_rmax2 = self%planetary%inv_rmax2
   elseif (is_rost) then
      c_gw_loc  = sqrt(self%planetary%g_reduced * self%jet_h0)
      l_def_loc = c_gw_loc / max(abs(self%planetary%two_omega_sgn), 1.e-30_R8P)
      self%pj_rmax      = max(12._R8P * l_def_loc, 2._R8P * self%planetary%sponge_outer_radius)
      self%pj_inv_rmax2 = 1._R8P / (self%pj_rmax * self%pj_rmax)
   else
      self%pj_rmax      = max(4._R8P * (abs(self%jet_lat_deg) + self%jet_fwhm_m), &
                              2._R8P * self%planetary%sponge_outer_radius, 1._R8P)
      self%pj_inv_rmax2 = 1._R8P / (self%pj_rmax * self%pj_rmax)
   endif

   call build_polar_jet_table(is_rostami=is_rost, a=self%planetary%a, b=self%planetary%b, r_max=self%pj_rmax,    &
                              hemisphere_sign=self%planetary%hemisphere_sign,                                    &
                              two_omega_sgn=self%planetary%two_omega_sgn,                                        &
                              is_conformal=self%planetary%is_conformal, g_reduced=g_red_tab,                     &
                              delta_omega_wind=delta_om_wind, delta_omega_deep=dom_deep_tab,                     &
                              u_deep_gauss=u_deep_tab,                                                           &
                              deep_lat_deg=self%planetary%deep_jet_lat_deg,                                      &
                              deep_fwhm_deg=self%planetary%deep_jet_fwhm_deg, h0=self%jet_h0, href_ell=href_ell, &
                              href_lat_deg=href_lat, jet_u0=self%jet_u0, jet_lat_deg=self%jet_lat_deg,           &
                              jet_fwhm_m=self%jet_fwhm_m, include_pv=inc_pv, npv_u0=npv_u0, npv_alpha=npv_alpha, &
                              npv_beta=npv_beta, npv_decay_m=npv_decay_m, npv_core_m=max(0._R8P, npv_core_m),    &
                              r_jet_out=r_jet_c, m_jet_out=m_jet_c, h_tab=self%pj_h, dh_dr_tab=self%pj_dh_dr,    &
                              vth_tab=self%pj_vth, dvth_dr_tab=self%pj_dvth_dr, absvort_tab=self%pj_absvort,     &
                              h_min_out=h_min_chk)
   if (is_rost) self%jet_u0 = 0.08_R8P * sqrt(self%planetary%g_reduced * self%jet_h0)
   if (.not.(h_min_chk > 0.02_R8P * self%jet_h0)) &
      call mpih%error_stop(msg=': [initial_conditions].(type)=polar-jet outcropped (min H = '// &
                               trim(str(h_min_chk))//'); increase jet_h0 / sound_speed or reduce shear')

   if (self%pert_m < 0_I4P) &
      call mpih%error_stop(msg=': [initial_conditions].(pert_m) must be >= 0')
   if (self%pert_m_max < 0_I4P .or. self%pert_m_max > 64_I4P .or. &
       (self%pert_m_max > 0_I4P .and. self%pert_m_max < max(1_I4P, self%pert_m))) &
      call mpih%error_stop(msg=': [initial_conditions].(pert_m_max) must be 0 or in [max(1, pert_m), 64]')
   if (self%planetary%is_conformal .and. .not.is_rost) then
      phi_p          = abs(pert_lat) * PI / 180._R8P
      self%pj_r_pert = snyder_stereographic_radius(a=self%planetary%a, b=self%planetary%b, phi_abs=phi_p)
      self%pj_m_pert = snyder_conformal_factor(a=self%planetary%a, b=self%planetary%b, phi_abs=phi_p)
   else
      self%pj_r_pert = merge(r_jet_c, pert_lat, is_rost)
      self%pj_m_pert = 1._R8P
   endif

   has_pw_m   = pert_w_m   > 0.5_R8P * UNSET
   has_pw_deg = pert_w_deg > 0.5_R8P * UNSET
   if (has_pw_m .and. has_pw_deg) &
      call mpih%error_stop(msg=': [initial_conditions] takes either pert_width_m or pert_width_deg, not both')
   if (has_pw_deg) then
      if (.not.(pert_w_deg > 0._R8P)) &
         call mpih%error_stop(msg=': [initial_conditions].(pert_width_deg) must be positive')
      if (self%planetary%is_conformal) then
         phi_p = abs(pert_lat) * PI / 180._R8P
         rm_p  = snyder_meridional_curvature(a=self%planetary%a, b=self%planetary%b, phi_abs=phi_p)
         self%pj_w_pert = self%pj_m_pert * rm_p * (pert_w_deg * PI / 180._R8P)
      else
         self%pj_w_pert = pert_w_deg
      endif
   elseif (has_pw_m) then
      if (.not.(pert_w_m > 0._R8P)) &
         call mpih%error_stop(msg=': [initial_conditions].(pert_width_m) must be positive')
      self%pj_w_pert = self%pj_m_pert * pert_w_m
   elseif (is_rost) then
      self%pj_w_pert = 0.6_R8P * (sqrt(self%planetary%g_reduced * self%jet_h0) / &
                                  max(abs(self%planetary%two_omega_sgn), 1.e-30_R8P))
   else
      self%pj_w_pert = self%pj_m_pert * (0.6_R8P * self%jet_fwhm_m)
   endif
   endsubroutine load_polar_jet_from_file

   subroutine build_planetary_sponge(self, domain_emin, domain_emax, planetary)
   !< Populate degree-32 Chebyshev equilibrium tables `(ch_sp, com_sp, chq_sp)` on `[R_sponge^2, R_sp_max^2]` (#186, G1).
   class(flume_ic_object),       intent(inout) :: self           !< Initial conditions.
   real(R8P),                    intent(in)    :: domain_emin(3) !< Domain minimum corner.
   real(R8P),                    intent(in)    :: domain_emax(3) !< Domain maximum corner.
   type(flume_planetary_object), intent(inout) :: planetary      !< Realm `[planetary]` object.
   real(R8P)                                   :: h_nodes(PLANETARY_SPONGE_NCOEF)
   real(R8P)                                   :: om_nodes(PLANETARY_SPONGE_NCOEF)
   real(R8P)                                   :: hq_nodes(PLANETARY_SPONGE_NCOEF)
   real(R8P)                                   :: dx_max, dy_max, r_max2, u_j, r2_j, r_j, hj, uj, vj, hqj, hb, hbx, hby
   integer(I4P)                                :: j

   if (.not.planetary%has_sponge) return
   dx_max = max(abs(domain_emin(1) - planetary%x0), abs(domain_emax(1) - planetary%x0))
   dy_max = max(abs(domain_emin(2) - planetary%y0), abs(domain_emax(2) - planetary%y0))
   r_max2 = max(1.15_R8P * (dx_max * dx_max + dy_max * dy_max), 1.10_R8P * planetary%sp_r_out2)
   if (planetary%sponge_outer_radius >= min(dx_max, dy_max)) &
      call mpih%error_stop(msg=': [planetary].(sponge_outer_radius) must be inscribed inside the x-y domain box')
   if (self%ic_type == IC_POLAR_JET_STR .and. sqrt(r_max2) > self%pj_rmax) &
      call mpih%error_stop(msg=': [planetary] sponge corner radius exceeds polar-jet chart r_max '// &
                               '(decrease [planetary].(min_latitude_deg) or domain box size)')

   do j=0, PLANETARY_SPONGE_DEG
      u_j  = cos(PI * real(j, R8P) / real(PLANETARY_SPONGE_DEG, R8P))
      r2_j = planetary%sp_r_in2 + 0.5_R8P * (u_j + 1._R8P) * (r_max2 - planetary%sp_r_in2)
      r_j  = sqrt(max(r2_j, 0._R8P))
      select case(self%ic_type)
      case(IC_POLAR_JET_STR)
         call eval_polar_jet_point(x=planetary%x0 + r_j, y=planetary%y0, x0=planetary%x0, y0=planetary%y0,          &
                                   r_max=self%pj_rmax, inv_rmax2=self%pj_inv_rmax2,                                 &
                                   is_conformal=planetary%is_conformal, cm=planetary%cm, cdm=planetary%cdm,         &
                                   cs=planetary%cs, h_tab=self%pj_h, dh_dr_tab=self%pj_dh_dr, vth_tab=self%pj_vth,  &
                                   dvth_dr_tab=self%pj_dvth_dr, absvort_tab=self%pj_absvort, pert_m=0_I4P,          &
                                   pert_amp=0._R8P, r_pert=self%pj_r_pert, m_pert=self%pj_m_pert,                   &
                                   w_pert=self%pj_w_pert, h_out=hj, u_out=uj, v_out=vj, hq_out=hqj)
         h_nodes(j+1)  = hj
         om_nodes(j+1) = vj / max(r_j, 1.e-30_R8P)
         hq_nodes(j+1) = merge(hqj, 0._R8P, self%passive_scalars > 0_I4P .and. self%init_pv_tracer)
      case(IC_LAKE_AT_REST_STR)
         call planetary_topo_point(x=planetary%x0 + r_j, y=planetary%y0, x0=planetary%x0, y0=planetary%y0,          &
                                   inv_rmax2=planetary%inv_rmax2, topo_amp=planetary%topo_amplitude,                &
                                   topo_rad=planetary%topo_radius, topo_wid=planetary%topo_width,                   &
                                   has_deep_cheb=planetary%has_deep_cheb, chb=planetary%chb, cdhb=planetary%cdhb,   &
                                   hb=hb, hbx=hbx, hby=hby)
         h_nodes(j+1)  = self%prim_1(1) - hb
         om_nodes(j+1) = 0._R8P
         hq_nodes(j+1) = 0._R8P
         if (self%passive_scalars > 0_I4P) hq_nodes(j+1) = h_nodes(j+1) * self%scalars(1,1)
      case(IC_UNIFORM_STR)
         if (self%prim_1(2) /= 0._R8P .or. self%prim_1(3) /= 0._R8P) &
            call mpih%error_stop(msg=': [planetary] sponge with [initial_conditions].(type)=uniform requires u = v = 0')
         h_nodes(j+1)  = self%prim_1(1)
         om_nodes(j+1) = 0._R8P
         hq_nodes(j+1) = 0._R8P
         if (self%passive_scalars > 0_I4P) hq_nodes(j+1) = h_nodes(j+1) * self%scalars(1,1)
      case default
         call mpih%error_stop(msg=': [planetary] sponge requires [initial_conditions].(type) = polar-jet, '// &
                                  'lake-at-rest or uniform (u = v = 0)')
      endselect
   enddo

   call build_sponge_chebyshev(h_nodes=h_nodes, om_nodes=om_nodes, hq_nodes=hq_nodes, &
                               ch_sp=planetary%ch_sp, com_sp=planetary%com_sp, chq_sp=planetary%chq_sp)
   planetary%sp_inv_span2 = 1._R8P / (r_max2 - planetary%sp_r_in2)
   if (self%ic_type == IC_POLAR_JET_STR) then
      planetary%sp_iq_s1 = merge(self%iq_scalar1, 0_I4P, self%passive_scalars > 0_I4P .and. self%init_pv_tracer)
   else
      planetary%sp_iq_s1 = merge(self%iq_scalar1, 0_I4P, self%passive_scalars > 0_I4P)
   endif
   self%planetary = planetary
   endsubroutine build_planetary_sponge

   subroutine set_polar_jet_3d_teq(self, field, transposed, t_eq)
   !< Populate `t_eq` (`[nk, ni, nj, nb]` when `transposed == .false.`, `[cap_nb, ni, nj, nk]` when `.true.`) with the
   !< unperturbed axisymmetric (`pert_amp = 0`) 3-D thermal-wind equilibrium temperature `T_eq(r, z)` (#186, 4.1).
   class(flume_ic_object), intent(in)    :: self              !< Initial conditions.
   type(field_object),     intent(in)    :: field             !< Realm field object.
   logical,                intent(in)    :: transposed        !< True for FNL `(b, i, j, k)`, false for CPU `(k, i, j, b)`.
   real(R8P),              intent(inout) :: t_eq(1:,1:,1:,1:) !< Equilibrium temperature array.
   real(R8P)                             :: h0_c, u0_c, v0_c, hq0_c, phi_jet, rt0, gz, zeta, db_dz
   real(R8P)                             :: p_1d(field%nk), p_3d(field%nk), b_fac(field%nk), dp_disc, rho_k, tk
   integer(I4P)                          :: b, j, i, k, nk

   if (self%ic_type /= IC_POLAR_JET_STR .or. .not.self%pj_is_3d) return
   nk  = field%nk
   rt0 = self%R * self%jet_t0
   gz  = self%g(3)
   do b = 1, field%blocks_number
      do j = 1, field%nj
         do i = 1, field%ni
            call eval_polar_jet_point(x=field%x_cell(i,b), y=field%y_cell(j,b), x0=self%planetary%x0,                &
                                      y0=self%planetary%y0, r_max=self%pj_rmax, inv_rmax2=self%pj_inv_rmax2,         &
                                      is_conformal=self%planetary%is_conformal, cm=self%planetary%cm,                &
                                      cdm=self%planetary%cdm, cs=self%planetary%cs, h_tab=self%pj_h,                 &
                                      dh_dr_tab=self%pj_dh_dr, vth_tab=self%pj_vth, dvth_dr_tab=self%pj_dvth_dr,     &
                                      absvort_tab=self%pj_absvort, pert_m=0_I4P, pert_amp=0._R8P,                    &
                                      r_pert=self%pj_r_pert, m_pert=self%pj_m_pert, w_pert=self%pj_w_pert,           &
                                      h_out=h0_c, u_out=u0_c, v_out=v0_c, hq_out=hq0_c)
            phi_jet = h0_c - self%jet_h0
            do k = 1, nk
               if (self%jet_shear_height > 0._R8P) then
                  zeta     = (field%z_cell(k,b) - self%jet_z_min) / self%jet_shear_height
                  b_fac(k) = 1._R8P / (1._R8P + zeta * zeta)
               else
                  b_fac(k) = 1._R8P
               endif
               p_1d(k) = self%jet_p_base * exp(gz * (field%z_cell(k,b) - self%jet_z_min) / rt0)
               p_3d(k) = self%jet_p_base * exp((gz * (field%z_cell(k,b) - self%jet_z_min) + b_fac(k) * phi_jet) / rt0)
            enddo
            do k = 1, nk
               if (nk >= 2_I4P) then
                  if (k == 1_I4P) then
                     dp_disc = (p_3d(2) - p_3d(1)) / (p_1d(2) - p_1d(1))
                  elseif (k == nk) then
                     dp_disc = (p_3d(nk) - p_3d(nk-1)) / (p_1d(nk) - p_1d(nk-1))
                  else
                     dp_disc = (p_3d(k+1) - p_3d(k-1)) / (p_1d(k+1) - p_1d(k-1))
                  endif
                  rho_k = (p_1d(k) / rt0) * dp_disc
               else
                  db_dz = 0._R8P
                  if (self%jet_shear_height > 0._R8P) then
                     zeta  = (field%z_cell(1,b) - self%jet_z_min) / self%jet_shear_height
                     db_dz = -2._R8P * zeta / (self%jet_shear_height * ((1._R8P + zeta * zeta)**2))
                  endif
                  rho_k = (p_3d(1) / rt0) * (1._R8P + (db_dz / gz) * phi_jet)
               endif
               tk = p_3d(k) / (rho_k * self%R)
               if (transposed) then
                  t_eq(b, i, j, k) = tk
               else
                  t_eq(k, i, j, b) = tk
               endif
            enddo
         enddo
      enddo
   enddo
   endsubroutine set_polar_jet_3d_teq

   subroutine set_polar_jet_3d_column(self, x, y, nk, z_col, q_col)
   !< Populate one 3-D stratified column `(i, j, 1..nk)` of `type = polar-jet` on ideal-gas Euler (#186, G3):
   !< discrete HEVI vertical hydrostatic balance `ri_z == 0` over the 1-D reference atmosphere `p_ref(z), rho_ref(z)`
   !< paired with exact oblate conformal cyclogeostrophic / thermal-wind horizontal momentum balance at every altitude.
   class(flume_ic_object), intent(in)    :: self           !< Initial conditions.
   real(R8P),              intent(in)    :: x, y           !< Column `(x, y)` center.
   integer(I4P),           intent(in)    :: nk             !< Number of vertical cells in the column.
   real(R8P),              intent(in)    :: z_col(1:)      !< Vertical cell centers `z_col(1..nk)`.
   real(R8P),              intent(inout) :: q_col(1:,1:)   !< Column conservative state `q_col(1..nv, 1..nk)`.
   real(R8P)                             :: h0_c, u0_c, v0_c, hq0_c, hp_c, up_c, vp_c, hqp_c, du_c, dv_c
   real(R8P)                             :: phi_jet, rt0, gz, dx, dy, r, mc, mxc, myc, fc, kappa, vth0
   real(R8P)                             :: p_3d(nk), p_1d(nk), b_fac(nk), db_dz, dp_disc, rho_eq_k, rho_k
   real(R8P)                             :: eta_k, ro0, disc, v_scale, prim(8), theta_k, r_over_cp, zeta
   integer(I4P)                          :: k

   call eval_polar_jet_point(x=x, y=y, x0=self%planetary%x0, y0=self%planetary%y0, r_max=self%pj_rmax,            &
                             inv_rmax2=self%pj_inv_rmax2, is_conformal=self%planetary%is_conformal,               &
                             cm=self%planetary%cm, cdm=self%planetary%cdm, cs=self%planetary%cs,                  &
                             h_tab=self%pj_h, dh_dr_tab=self%pj_dh_dr, vth_tab=self%pj_vth,                       &
                             dvth_dr_tab=self%pj_dvth_dr, absvort_tab=self%pj_absvort, pert_m=0_I4P,              &
                             pert_amp=0._R8P, r_pert=self%pj_r_pert, m_pert=self%pj_m_pert,                       &
                             w_pert=self%pj_w_pert, h_out=h0_c, u_out=u0_c, v_out=v0_c, hq_out=hq0_c)
   du_c = 0._R8P ; dv_c = 0._R8P
   if ((self%pert_m >= 1_I4P .or. self%pert_m_max >= 1_I4P) .and. self%pert_amp /= 0._R8P) then
      call eval_polar_jet_point(x=x, y=y, x0=self%planetary%x0, y0=self%planetary%y0, r_max=self%pj_rmax,         &
                                inv_rmax2=self%pj_inv_rmax2, is_conformal=self%planetary%is_conformal,            &
                                cm=self%planetary%cm, cdm=self%planetary%cdm, cs=self%planetary%cs,               &
                                h_tab=self%pj_h, dh_dr_tab=self%pj_dh_dr, vth_tab=self%pj_vth,                    &
                                dvth_dr_tab=self%pj_dvth_dr, absvort_tab=self%pj_absvort, pert_m=self%pert_m,     &
                                pert_amp=self%pert_amp, r_pert=self%pj_r_pert, m_pert=self%pj_m_pert,             &
                                w_pert=self%pj_w_pert, h_out=hp_c, u_out=up_c, v_out=vp_c, hq_out=hqp_c,          &
                                pert_m_max=self%pert_m_max)
      du_c = up_c - u0_c
      dv_c = vp_c - v0_c
   endif

   phi_jet   = h0_c - self%jet_h0
   rt0       = self%R * self%jet_t0
   gz        = self%g(3)
   r_over_cp = (self%gamma - 1._R8P) / self%gamma
   dx        = x - self%planetary%x0
   dy        = y - self%planetary%y0
   r         = sqrt(dx * dx + dy * dy)
   call planetary_metric_point(x=x, y=y, x0=self%planetary%x0, y0=self%planetary%y0,                              &
                               inv_rmax2=self%planetary%inv_rmax2, two_omega_sgn=self%planetary%two_omega_sgn,    &
                               is_conformal=self%planetary%is_conformal, cm=self%planetary%cm,                    &
                               cdm=self%planetary%cdm, cs=self%planetary%cs, m_map=mc, mx=mxc, my=myc, f_cor=fc)
   if (r > 1.e-14_R8P * max(self%pj_rmax, 1._R8P)) then
      kappa = (mc - (dx * mxc + dy * myc)) / r
      vth0  = (-dy * u0_c + dx * v0_c) / r
   else
      kappa = 0._R8P
      vth0  = 0._R8P
   endif

   do k=1, nk
      if (self%jet_shear_height > 0._R8P) then
         zeta     = (z_col(k) - self%jet_z_min) / self%jet_shear_height
         b_fac(k) = 1._R8P / (1._R8P + zeta * zeta)
      else
         b_fac(k) = 1._R8P
      endif
      p_1d(k) = self%jet_p_base * exp(gz * (z_col(k) - self%jet_z_min) / rt0)
      p_3d(k) = self%jet_p_base * exp((gz * (z_col(k) - self%jet_z_min) + b_fac(k) * phi_jet) / rt0)
   enddo

   do k=1, nk
      rho_eq_k = p_1d(k) / rt0
      if (nk >= 2_I4P) then
         if (k == 1_I4P) then
            dp_disc = (p_3d(2) - p_3d(1)) / (p_1d(2) - p_1d(1))
         elseif (k == nk) then
            dp_disc = (p_3d(nk) - p_3d(nk-1)) / (p_1d(nk) - p_1d(nk-1))
         else
            dp_disc = (p_3d(k+1) - p_3d(k-1)) / (p_1d(k+1) - p_1d(k-1))
         endif
         rho_k = rho_eq_k * dp_disc
      else
         db_dz = 0._R8P
         if (self%jet_shear_height > 0._R8P) then
            zeta  = (z_col(1) - self%jet_z_min) / self%jet_shear_height
            db_dz = -2._R8P * zeta / (self%jet_shear_height * ((1._R8P + zeta * zeta)**2))
         endif
         rho_k = (p_3d(1) / rt0) * (1._R8P + (db_dz / gz) * phi_jet)
      endif
      if (.not.(rho_k > 0.05_R8P * (p_3d(k) / rt0))) &
         call mpih%error_stop(msg=': 3-D [initial_conditions].(type)=polar-jet inverted density '// &
                                  '(increase jet_shear_height or jet_t0)')

      eta_k = (p_3d(k) * b_fac(k)) / (rho_k * rt0)
      if (r > 1.e-14_R8P * max(self%pj_rmax, 1._R8P) .and. abs(fc) > 1.e-30_R8P) then
         ro0  = (kappa * vth0) / fc
         disc = 1._R8P + 4._R8P * eta_k * ro0 * (1._R8P + ro0)
         if (.not.(disc > 0._R8P)) &
            call mpih%error_stop(msg=': 3-D [initial_conditions].(type)=polar-jet cyclogeostrophic loss of balance')
         v_scale = (2._R8P * eta_k * (1._R8P + ro0)) / (1._R8P + sqrt(disc))
      else
         v_scale = sqrt(max(eta_k, 0._R8P))
      endif

      prim    = 0._R8P
      prim(1) = rho_k
      prim(2) = v_scale * u0_c + sqrt(b_fac(k)) * du_c
      prim(3) = v_scale * v0_c + sqrt(b_fac(k)) * dv_c
      prim(4) = 0._R8P
      prim(5) = p_3d(k)
      q_col(:,k) = 0._R8P
      call primitive_state_to_conservative(model=self%model, gamma=self%gamma, prim=prim, q=q_col(:,k))
      if (self%passive_scalars > 0_I4P .and. self%init_pv_tracer) then
         theta_k = (p_3d(k) / (rho_k * self%R)) * ((self%jet_p_base / p_3d(k))**r_over_cp)
         q_col(self%iq_scalar1,k) = rho_k * theta_k
      endif
   enddo
   endsubroutine set_polar_jet_3d_column
endmodule adam_flume_ic_object
