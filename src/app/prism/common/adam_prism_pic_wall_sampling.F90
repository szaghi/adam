!< ADAM, PRISM PIC wall sampling: counter-based random numbers and the velocity distributions of the reflecting walls.
module adam_prism_pic_wall_sampling
!< ADAM, PRISM PIC wall sampling: counter-based random numbers and the velocity distributions of the reflecting walls.
!<
!< Random numbers: a counter-based generator (no state), u = hash(seed, particle identifier, step, k), k = 1, 2, ... for
!< the successive draws of one particle in one step. The same particle at the same step gets the same numbers whatever the
!< ranks, the particle order or the backend, so the diffuse walls stay bitwise reproducible (CPU = FNL, np 1 = np 2) and
!< nothing goes into the restart. The hash is the 32-bit finalizer of MurmurHash3 (fmix32) applied round by round to the
!< words of the counter, computed in 64-bit integers on 32-bit values (multiplications split in 16-bit halves: no integer
!< overflow, which Fortran leaves undefined); two hashes give the 53 bits of a double in (0, 1].
!<
!< Velocity distributions (particle_outflow plan, phase R; the physics of injection_distribution_functions.F90 of the
!< user, in the PRISM conventions: temperature in K, sigma = sqrt(K_B T / m) per component, Box-Muller):
!<+ thermal wall (diffuse): the flux-weighted Maxwellian of the wall, f ~ v_n exp(-|v - u|^2 / (2 sigma^2)), v_n > 0
!<  inward: tangential components Gaussian (Box-Muller pair, mean the tangential drift), normal component with density
!<  ~ v exp(-(v - u_n)^2 / (2 sigma^2)), v > 0: exact inverse sigma sqrt(-2 ln u) (Rayleigh) for u_n = 0, rejection from a
!<  uniform proposal on [0, u_n + 8 sigma] otherwise (scalar_part_vel flag 2, bounded number of tries);
!<+ elastic wall (diffuse_elastic): |v| kept, direction by the cosine law about the inward normal, cos(theta) = sqrt(u1),
!<  phi = 2 pi u2.

! third party modules
use :: penf, only : I4P, I8P, R8P

implicit none
private
public :: wall_uniform
public :: wall_thermal_velocity
public :: wall_elastic_velocity
public :: WALL_REJECTION_TRIES

integer(I8P), parameter :: MASK32 = 4294967295_I8P             !< 2**32 - 1.
integer(I8P), parameter :: MASK16 = 65535_I8P                  !< 2**16 - 1.
integer(I8P), parameter :: GOLDEN = 2654435769_I8P             !< 0x9e3779b9, the round increment.
integer(I8P), parameter :: C1 = 2246822507_I8P                 !< 0x85ebca6b (fmix32).
integer(I8P), parameter :: C2 = 3266489909_I8P                 !< 0xc2b2ae35 (fmix32).
real(R8P),    parameter :: TWO_PI = 6.283185307179586476925286766559_R8P !< 2 pi.
integer(I4P), parameter :: WALL_REJECTION_TRIES = 1000_I4P     !< Tries of the rejection sampling of a drifting flux.

contains
   pure function mul32(a, c) result(p)
   !< (a c) mod 2**32 for 32-bit a and c, without overflow: a split in 16-bit halves.
   !$acc routine seq
   !$omp declare target
   integer(I8P), intent(in) :: a, c !< 32-bit operands.
   integer(I8P)             :: p    !< Product modulo 2**32.

   p = iand(iand(a, MASK16)*c + ishft(iand(iand(ishft(a, -16), MASK16)*c, MASK16), 16), MASK32)
   endfunction mul32

   pure function fmix32(h0) result(h)
   !< The 32-bit finalizer of MurmurHash3 (an invertible avalanche mix of a 32-bit word).
   !$acc routine seq
   !$omp declare target
   integer(I8P), intent(in) :: h0 !< 32-bit word.
   integer(I8P)             :: h  !< Mixed word.

   h = iand(h0, MASK32)
   h = ieor(h, ishft(h, -16))
   h = mul32(h, C1)
   h = ieor(h, ishft(h, -13))
   h = mul32(h, C2)
   h = ieor(h, ishft(h, -16))
   endfunction fmix32

   pure function hash_counter(seed, id, step, k) result(h)
   !< 32-bit hash of the counter (seed, id, step, k): one fmix32 round per 32-bit word, each word xored in and offset by
   !< the golden increment (fmix32 maps 0 to 0).
   !$acc routine seq
   !$omp declare target
   integer(I8P), intent(in) :: seed, id, step, k !< Counter words (id up to 2**53, the others 32-bit).
   integer(I8P)             :: h                 !< Hash.

   h = fmix32(iand(seed + GOLDEN, MASK32))
   h = fmix32(iand(ieor(h, iand(id, MASK32)) + GOLDEN, MASK32))
   h = fmix32(iand(ieor(h, iand(ishft(id, -32), MASK32)) + GOLDEN, MASK32))
   h = fmix32(iand(ieor(h, iand(step, MASK32)) + GOLDEN, MASK32))
   h = fmix32(iand(ieor(h, iand(k, MASK32)) + GOLDEN, MASK32))
   endfunction hash_counter

   pure function wall_uniform(seed, id, step, k) result(u)
   !< Uniform double in (0, 1] of the counter (seed, id, step, k): 53 bits from two hashes (k and k with the top bit set).
   !$acc routine seq
   !$omp declare target
   integer(I4P), intent(in) :: seed !< Seed.
   integer(I8P), intent(in) :: id   !< Particle identifier.
   integer(I4P), intent(in) :: step !< Time step.
   integer(I4P), intent(in) :: k    !< Draw of the particle in the step (1, 2, ...).
   real(R8P)                :: u    !< Uniform in (0, 1].
   integer(I8P)             :: h1, h2, m

   h1 = hash_counter(int(seed, I8P), id, int(step, I8P), int(k, I8P))
   h2 = hash_counter(int(seed, I8P), id, int(step, I8P), ior(int(k, I8P), 2147483648_I8P))
   m = ior(ishft(h1, 21), ishft(h2, -11))          ! 53 bits: 0 .. 2**53 - 1
   u = (real(m, R8P) + 1._R8P) * 1.1102230246251565404236316680908203125e-16_R8P ! (m + 1) / 2**53
   endfunction wall_uniform

   pure subroutine wall_thermal_velocity(seed, id, step, k0, sigma, drift_n, drift_t1, drift_t2, v_n, v_t1, v_t2, ierr)
   !< Velocity re-emitted by a thermal wall in its frame (normal component inward, > 0): the flux-weighted Maxwellian of
   !< deviation sigma per component and mean (drift_n >= 0, drift_t1, drift_t2). Draws k0, k0 + 1, ... ierr = 1 if the
   !< rejection of a drifting normal flux did not accept within WALL_REJECTION_TRIES (v_n is then the last proposal).
   !$acc routine seq
   !$omp declare target
   integer(I4P), intent(in)  :: seed, step, k0        !< Seed, step, first draw.
   integer(I8P), intent(in)  :: id                    !< Particle identifier.
   real(R8P),    intent(in)  :: sigma                 !< Thermal speed sqrt(K_B T / m).
   real(R8P),    intent(in)  :: drift_n               !< Mean normal velocity (inward, >= 0).
   real(R8P),    intent(in)  :: drift_t1, drift_t2    !< Mean tangential velocities.
   real(R8P),    intent(out) :: v_n, v_t1, v_t2       !< Velocity components (v_n > 0 inward).
   integer(I4P), intent(out) :: ierr                  !< Error flag.
   real(R8P)                 :: r, phi, vmax, vstar, fmax, f
   integer(I4P)              :: t

   ierr = 0_I4P
   r = sigma*sqrt(-2._R8P*log(wall_uniform(seed, id, step, k0)))
   phi = TWO_PI*wall_uniform(seed, id, step, k0+1_I4P)
   v_t1 = drift_t1 + r*cos(phi)
   v_t2 = drift_t2 + r*sin(phi)
   if (drift_n <= 0._R8P) then
      v_n = sigma*sqrt(-2._R8P*log(wall_uniform(seed, id, step, k0+2_I4P)))
      return
   endif
   ! drifting flux: density v exp(-(v - u)^2/(2 sigma^2)) on v > 0, maximum at v* = (u + sqrt(u^2 + 4 sigma^2))/2
   vmax = drift_n + 8._R8P*sigma
   vstar = 0.5_R8P*(drift_n + sqrt(drift_n**2 + 4._R8P*sigma**2))
   fmax = vstar*exp(-(vstar - drift_n)**2/(2._R8P*sigma**2))
   v_n = 0._R8P
   do t=0, WALL_REJECTION_TRIES-1
      v_n = vmax*wall_uniform(seed, id, step, k0+2_I4P+2_I4P*t)
      f = v_n*exp(-(v_n - drift_n)**2/(2._R8P*sigma**2))
      if (f >= fmax*wall_uniform(seed, id, step, k0+3_I4P+2_I4P*t)) return
   enddo
   ierr = 1_I4P
   endsubroutine wall_thermal_velocity

   pure subroutine wall_elastic_velocity(seed, id, step, k0, speed, v_n, v_t1, v_t2)
   !< Velocity re-emitted by an elastic diffuse wall in its frame: modulus speed, direction by the cosine law about the
   !< inward normal (v_n > 0). Draws k0, k0 + 1.
   !$acc routine seq
   !$omp declare target
   integer(I4P), intent(in)  :: seed, step, k0  !< Seed, step, first draw.
   integer(I8P), intent(in)  :: id              !< Particle identifier.
   real(R8P),    intent(in)  :: speed           !< Speed kept.
   real(R8P),    intent(out) :: v_n, v_t1, v_t2 !< Velocity components (v_n >= 0 inward).
   real(R8P)                 :: c, s, phi

   c = sqrt(wall_uniform(seed, id, step, k0))
   s = sqrt(max(0._R8P, 1._R8P - c*c))
   phi = TWO_PI*wall_uniform(seed, id, step, k0+1_I4P)
   v_n = speed*c
   v_t1 = speed*s*cos(phi)
   v_t2 = speed*s*sin(phi)
   endsubroutine wall_elastic_velocity
endmodule adam_prism_pic_wall_sampling
