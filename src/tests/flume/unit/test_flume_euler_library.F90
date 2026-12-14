!< Unit test V0 of the FLUME Euler library: the face routines (split, back-projection, WENO descaler).
program test_flume_euler_library
!< Unit test V0 of the FLUME Euler library: the face routines (split, back-projection, WENO descaler).
!<
!< **Why this test exists** (issue #35, sections 1.3 and 11). The Euler eigensystem of CHASE is applied transposed and
!< is singular in y/z; NASTO's FNL y-direction eigenvectors are suspect (#36). Both went unnoticed because only 1-D
!< x-direction problems were ever run. FLUME's eigensystem is therefore validated here, in all three directions,
!< before any solver uses it.
!<
!< **What it pins**, on N deterministic random admissible states and each direction d:
!< 1. `L R = I` and 2. the round trip primitive -> conservative -> auxiliary, the premises of the checks below;
!< 3. split + back-projection consistency: a uniform stencil returns the physical flux, for S = 1..S_MAX and for both
!<    characteristic and conservative variables;
!< 4. the WENO descaler `mu` of the split and of the interpolation fields (issue #49, `check_descaler`): on a planar
!<    state (`w = 0`) and a state at rest, every field has a descaler within `MU_RATIO_MAX` of the largest, in every
!<    direction. The out-of-plane shear row touches only `rho` (through `w`) and `rho w`, which vanish: a descaler
!<    built on `|q_v|` is round-off there, and the scale-invariant weights then amplify round-off (MV-7).
!<
!< The eigensystem, the flux, the conversions, the Roe average and the LLF, HLL and HLLC solvers are RUTH's since
!< issue #167 (D4 A'): RUTH's suite checks them (`ruth_test_euler_system`: L R = I, homogeneity, Jacobian, the Roe
!< average of equal states, cyclic invariance; `ruth_test_euler_fluxes`: consistency, the isolated contact,
!< positivity; `ruth_test_adam`: bitwise FLUME's at every width). This test keeps ADAM's own face routines, which
!< call them.

use :: adam_flume_euler_library, only : compute_eigenvectors, compute_face_flux_back_projection,                     &
                                        compute_face_interpolation_fields, compute_face_split_fluxes, compute_flux,   &
                                        conservative_to_auxiliary, primitive_to_conservative
use :: adam_flume_parameters,    only : IA_P, IA_R, IA_U, IA_V, IA_W, NV_AUX, NV_EULER, S_MAX
use :: penf,                     only : I4P, R8P, str

implicit none

integer(I4P), parameter :: N=10000_I4P            !< Random states number.
real(R8P),    parameter :: GAMMA=1.4_R8P          !< Specific heats ratio.
real(R8P),    parameter :: R=287.05_R8P           !< Gas constant.
real(R8P),    parameter :: TOL_EXACT=1.e-12_R8P   !< Tolerance of the exact identities (relative).
real(R8P),    parameter :: MU_RATIO_MAX=1.e8_R8P  !< Largest ratio of two WENO descalers of one face.
integer(I4P), parameter :: NC=4_I4P              !< Checks number.
real(R8P)               :: err(NC)                !< Maximum error of each check.
real(R8P)               :: prim(5)                !< Primitive state (r, u, v, w, p).
real(R8P)               :: q(NV_EULER)            !< Conservative variables.
real(R8P)               :: qa(NV_AUX)             !< Auxiliary variables.
real(R8P)               :: el(NV_EULER,NV_EULER)  !< Left eigenvectors.
real(R8P)               :: er(NV_EULER,NV_EULER)  !< Right eigenvectors.
integer(I4P)            :: seed(64)               !< Random generator seed.
integer(I4P)            :: n_, d, ns              !< Counters, seed size.
logical                 :: test_passed            !< Aggregate pass flag.
character(len=40)       :: check_name(NC)         !< Checks names.

check_name = ['L R = I                                 ', &
              'primitive -> conservative -> auxiliary  ', &
              'uniform stencil split -> physical flux  ', &
              'WENO descaler, planar and static states ']
err = 0._R8P
call random_seed(size=ns)
if (ns > size(seed)) error stop 'random seed larger than expected'
seed = [(20260923_I4P + n_, n_=1, size(seed))]
call random_seed(put=seed(1:ns))
do n_=1, N
   prim(1) = 0.1_R8P + 9.9_R8P * uniform()
   prim(5) = 0.1_R8P + 9.9_R8P * uniform()
   prim(2) = 3._R8P * sqrt(GAMMA * prim(5) / prim(1)) * (2._R8P * uniform() - 1._R8P)
   prim(3) = 3._R8P * sqrt(GAMMA * prim(5) / prim(1)) * (2._R8P * uniform() - 1._R8P)
   prim(4) = 3._R8P * sqrt(GAMMA * prim(5) / prim(1)) * (2._R8P * uniform() - 1._R8P)
   call primitive_to_conservative(gamma=GAMMA, r=prim(1), u=prim(2), v=prim(3), w=prim(4), p=prim(5), q=q)
   call conservative_to_auxiliary(gamma=GAMMA, R=R, q=q, qa=qa)
   err(2) = max(err(2), maxval(abs([qa(IA_R), qa(IA_U), qa(IA_V), qa(IA_W), qa(IA_P)] - prim) / &
                        max(1._R8P, abs(prim))))
   do d=1, 3
      call compute_eigenvectors(gamma=GAMMA, d=d, qa=qa, el=el, er=er)
      err(1) = max(err(1), identity_error(matmul(el, er)))
      call check_split(d=d, q=q, qa=qa, e=err(3))
   enddo
enddo
call check_descaler(e=err(4))

test_passed = .true.
do n_=1, NC
   if ((n_ == 4 .and. err(n_) > MU_RATIO_MAX) .or. (n_ /= 4 .and. err(n_) > TOL_EXACT)) then
      print '(A)', 'FAIL: '//check_name(n_)//' max error '//trim(str(err(n_)))
      test_passed = .false.
   else
      print '(A)', 'PASS: '//check_name(n_)//' max error '//trim(str(err(n_)))
   endif
enddo
if (test_passed) then
   print '(A)', 'TEST PASSED: flume euler library ('//trim(str(N))//' states x 3 directions)'
else
   print '(A)', 'TEST FAILED: flume euler library'
   error stop 1
endif

contains
   function uniform() result(x)
   !< Return a pseudo-random number in [0, 1) from the intrinsic generator (seeded once, deterministic).
   real(R8P) :: x !< Random number.

   call random_number(x)
   endfunction uniform

   function identity_error(m) result(e)
   !< Return `max|m - I|`.
   real(R8P), intent(in) :: m(NV_EULER,NV_EULER)  !< Matrix.
   real(R8P)             :: e                     !< Error.
   real(R8P)             :: id(NV_EULER,NV_EULER) !< Identity.
   integer(I4P)          :: i                     !< Counter.

   id = 0._R8P
   do i=1, NV_EULER
      id(i,i) = 1._R8P
   enddo
   e = maxval(abs(m - id))
   endfunction identity_error





   subroutine check_split(d, q, qa, e)
   !< Check that a uniform stencil, split and back-projected, returns the physical flux (S = 1..S_MAX, both variants).
   integer(I4P), intent(in)    :: d                                  !< Direction.
   real(R8P),    intent(in)    :: q(NV_EULER)                        !< Conservative variables.
   real(R8P),    intent(in)    :: qa(NV_AUX)                         !< Auxiliary variables.
   real(R8P),    intent(inout) :: e                                  !< Maximum error.
   real(R8P)                   :: qs(NV_EULER,1-S_MAX:S_MAX)         !< Stencil conservative variables.
   real(R8P)                   :: qas(NV_AUX,1-S_MAX:S_MAX)          !< Stencil auxiliary variables.
   real(R8P)                   :: fsplit(2,1-S_MAX:S_MAX-1,NV_EULER) !< Split fields.
   real(R8P)                   :: er(NV_EULER,NV_EULER)              !< Right eigenvectors.
   real(R8P)                   :: mu(NV_EULER)                       !< Field magnitudes (WENO descaler).
   real(R8P)                   :: vr(2,NV_EULER)                     !< Reconstructed split fields.
   real(R8P)                   :: flux(NV_EULER)                     !< Face flux.
   real(R8P)                   :: f(NV_EULER)                        !< Physical flux.
   integer(I4P)                :: S, m, variant                      !< Counters.

   do m=1-S_MAX, S_MAX
      qs(:,m)  = q
      qas(:,m) = qa
   enddo
   call compute_flux(d=d, q=q, qa=qa, f=f)
   do variant=1, 2
      do S=1, S_MAX
         call compute_face_split_fluxes(gamma=GAMMA, d=d, S=S, is_characteristic=(variant == 1), with_mu=.true., qs=qs(:,1-S:S), &
                                        qas=qas(:,1-S:S), fsplit=fsplit(:,1-S:S-1,:), er=er, mu=mu)
         vr = fsplit(:,0,:)
         call compute_face_flux_back_projection(is_characteristic=(variant == 1), er=er, vr=vr, flux=flux)
         e = max(e, maxval(abs(flux - f)) / maxval(abs(f)))
      enddo
   enddo
   endsubroutine check_split

   subroutine check_descaler(e)
   !< Check 13: the largest ratio of two WENO descalers of one face, over a planar state and a state at rest, every
   !< direction, split (characteristic, conservative) and interpolation (characteristic) fields.
   real(R8P), intent(inout) :: e                                  !< Largest ratio.
   real(R8P)                :: p(5,2)                             !< Primitive states.
   real(R8P)                :: q(NV_EULER)                        !< Conservative variables.
   real(R8P)                :: qa(NV_AUX)                         !< Auxiliary variables.
   real(R8P)                :: qs(NV_EULER,1-S_MAX:S_MAX)         !< Stencil conservative variables.
   real(R8P)                :: qas(NV_AUX,1-S_MAX:S_MAX)          !< Stencil auxiliary variables.
   real(R8P)                :: fsplit(2,1-S_MAX:S_MAX-1,NV_EULER) !< Split or interpolation fields.
   real(R8P)                :: er(NV_EULER,NV_EULER)              !< Right eigenvectors.
   real(R8P)                :: mu(NV_EULER)                       !< Descalers.
   integer(I4P)             :: d, m, n, variant                   !< Counters.

   p(:,1) = [1._R8P, 1._R8P, 1._R8P, 0._R8P, 1._R8P] ! planar
   p(:,2) = [1._R8P, 0._R8P, 0._R8P, 0._R8P, 1._R8P] ! at rest
   do n=1, 2
      call primitive_to_conservative(gamma=GAMMA, r=p(1,n), u=p(2,n), v=p(3,n), w=p(4,n), p=p(5,n), q=q)
      call conservative_to_auxiliary(gamma=GAMMA, R=R, q=q, qa=qa)
      do m=1-S_MAX, S_MAX
         qs(:,m)  = q
         qas(:,m) = qa
      enddo
      do d=1, 3
         do variant=1, 2
            call compute_face_split_fluxes(gamma=GAMMA, d=d, S=3, is_characteristic=(variant == 1), with_mu=.true., qs=qs(:,-2:3), &
                                           qas=qas(:,-2:3), fsplit=fsplit(:,-2:2,:), er=er, mu=mu)
            e = max(e, maxval(mu) / minval(mu))
         enddo
         call compute_face_interpolation_fields(gamma=GAMMA, d=d, S=3, is_characteristic=.true., with_mu=.true., qs=qs(:,-2:3), &
                                                qas=qas(:,-2:3), fint=fsplit(:,-2:2,:), er=er, mu=mu)
         e = max(e, maxval(mu) / minval(mu))
      enddo
   enddo
   print '(A)', 'descaler of planar and static states: largest ratio '//trim(str(e))
   endsubroutine check_descaler





endprogram test_flume_euler_library
