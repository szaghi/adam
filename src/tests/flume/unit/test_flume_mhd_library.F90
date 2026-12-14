!< Unit test MV-0 of the FLUME MHD library: the face routines ADAM owns (split and back-projection, WENO descaler).
program test_flume_mhd_library
!< Unit test MV-0 of the FLUME MHD library: the face routines ADAM owns (split and back-projection, WENO descaler).
!<
!< **Why this test exists** (issue #41, sections 3.3 and 9, MV-0). The MHD system layer and solvers are RUTH's since
!< issue #167, and RUTH's suite asserts their properties (`ruth_test_mhd_properties`, `ruth_test_mhd_solver_properties`,
!< `ruth_test_mhd_mirror`: `L R = I`, the Jacobian, the GLM block, the degenerate states, the EGLM identities, alpha
!< accuracy, HLLD exactness, positivity, mirror symmetry; szaghi/RUTH#5, moved there by issue #176 step 4.1). What stays
!< ADAM's are the face routines built on them: the characteristic flux splitting with its back-projection and the WENO
!< descaler, pinned here for the three variants (without cleaning, `nv = 8`; GLM, `nv = 9`; EGLM, `nv = 9`) in all three
!< directions.
!<
!< **What it pins**, on N deterministic random admissible states (plasma beta from ~0.01 to ~100) and each direction d:
!< 1. split + back-projection consistency: a uniform stencil returns the physical flux, S = 1..S_MAX, without cleaning
!<    and with GLM, characteristic and conservative;
!< 2. the WENO descaler `mu` of the split (issue #49, `check_descaler`): on a planar state (`w = B_z = 0`), a planar
!<    state without field and a state at rest, every field of every variant has a descaler within `MU_RATIO_MAX` of
!<    the largest, in every direction. The Alfven rows of a planar state touch only `rho w` and `B_z`, which vanish:
!<    a descaler built on `|q_v|` is round-off there, and the scale-invariant weights then amplify round-off (MV-7);
!< 3. the EGLM split (issue #47 EV-1): a uniform stencil split and back-projected returns the EGLM flux, S = 1..S_MAX,
!<    characteristic and conservative.

use :: adam_flume_mhd_library, only : mhd_conservative_to_auxiliary, mhd_eglm_conservative_to_auxiliary,           &
                                      mhd_eglm_face_split_fluxes, mhd_eglm_flux, mhd_face_flux_back_projection,    &
                                      mhd_face_split_fluxes, mhd_flux, mhd_glm_face_flux_back_projection,          &
                                      mhd_glm_face_split_fluxes, mhd_glm_flux, mhd_primitive_to_conservative
use :: adam_flume_parameters,  only : IQ_PSI, IQ_RE, NV_AUX_MHD, NV_MHD, NV_MHD_EGLM, NV_MHD_GLM, S_MAX
use :: penf,                   only : I4P, R8P, str

implicit none

integer(I4P), parameter :: N=5000_I4P           !< Random states number.
integer(I4P), parameter :: NC=3_I4P             !< Checks number.
real(R8P),    parameter :: GAMMA=5._R8P/3._R8P  !< Specific heats ratio.
real(R8P),    parameter :: R=1._R8P             !< Gas constant.
real(R8P),    parameter :: TOL_EXACT=1.e-11_R8P !< Tolerance of the exact identities (relative).
real(R8P),    parameter :: MU_RATIO_MAX=1.e8_R8P !< Largest ratio of two WENO descalers of one face.
real(R8P)               :: err(NC)              !< Maximum error of each check.
real(R8P)               :: prim(8)              !< Primitive state (r, u, v, w, p, bx, by, bz).
real(R8P)               :: psi, ch              !< GLM scalar and cleaning speed.
real(R8P)               :: a                    !< Sound speed.
integer(I4P)            :: seed(64)             !< Random generator seed.
integer(I4P)            :: n_, c, ns            !< Counters, seed size.
logical                 :: test_passed          !< Aggregate pass flag.
character(len=48)       :: check_name(NC)       !< Checks names.

check_name = ['uniform stencil split -> physical flux          ', &
              'WENO descaler of planar and static states       ', &
              'EGLM: uniform stencil split -> physical flux    ']
err = 0._R8P
call random_seed(size=ns)
if (ns > size(seed)) error stop 'random seed larger than expected'
seed = [(20260925_I4P + n_, n_=1, size(seed))]
call random_seed(put=seed(1:ns))
do n_=1, N
   prim(1) = 0.1_R8P + 9.9_R8P * uniform()
   prim(5) = 0.1_R8P + 9.9_R8P * uniform()
   a = sqrt(GAMMA * prim(5) / prim(1))
   do c=2, 4
      prim(c) = 3._R8P * a * (2._R8P * uniform() - 1._R8P)
   enddo
   do c=6, 8
      prim(c) = 10._R8P**(2._R8P * uniform() - 1._R8P) * sqrt(prim(1)) * a * (2._R8P * uniform() - 1._R8P)
   enddo
   psi = 2._R8P * uniform() - 1._R8P
   ch  = 0.5_R8P + 4.5_R8P * uniform()
   call check_split(prim=prim, psi=psi, ch=ch, e=err(1))
   call check_eglm_split(prim=prim, psi=psi, ch=ch, e=err(3))
enddo
call check_descaler(e=err(2))

test_passed = .true.
do c=1, NC
   if ((c == 2 .and. err(c) > MU_RATIO_MAX) .or. (c /= 2 .and. err(c) > TOL_EXACT)) then
      print '(A)', 'FAIL: '//check_name(c)//' max error '//trim(str(err(c)))
      test_passed = .false.
   else
      print '(A)', 'PASS: '//check_name(c)//' max error '//trim(str(err(c)))
   endif
enddo
if (test_passed) then
   print '(A)', 'TEST PASSED: flume mhd library ('//trim(str(N))//' states x 3 directions x 3 variants)'
else
   print '(A)', 'TEST FAILED: flume mhd library'
   error stop 1
endif

contains
   function uniform() result(x)
   !< Return a pseudo-random number in [0, 1) from the intrinsic generator (seeded once, deterministic).
   real(R8P) :: x !< Random number.

   call random_number(x)
   endfunction uniform

   subroutine state(prim, psi, q8, q9, qa)
   !< Return the conservative states of both variants and the auxiliary variables of a primitive state.
   real(R8P), intent(in)  :: prim(8)        !< Primitive state.
   real(R8P), intent(in)  :: psi            !< GLM scalar.
   real(R8P), intent(out) :: q8(NV_MHD)     !< Conservative variables, no cleaning.
   real(R8P), intent(out) :: q9(NV_MHD_GLM) !< Conservative variables, GLM.
   real(R8P), intent(out) :: qa(NV_AUX_MHD) !< Auxiliary variables.

   call mhd_primitive_to_conservative(gamma=GAMMA, r=prim(1), u=prim(2), v=prim(3), w=prim(4), p=prim(5), &
                                      bx=prim(6), by=prim(7), bz=prim(8), q=q8)
   q9(1:NV_MHD) = q8
   q9(IQ_PSI)   = psi
   call mhd_conservative_to_auxiliary(gamma=GAMMA, R=R, q=q8, qa=qa)
   endsubroutine state

   subroutine check_split(prim, psi, ch, e)
   !< Check that a uniform stencil, split and back-projected, returns the physical flux (both variants, S = 1..S_MAX).
   real(R8P), intent(in)    :: prim(8)                                        !< Primitive state.
   real(R8P), intent(in)    :: psi, ch                                        !< GLM scalar and cleaning speed.
   real(R8P), intent(inout) :: e                                              !< Maximum error.
   real(R8P)                :: q8(NV_MHD), q9(NV_MHD_GLM)                     !< Conservative variables.
   real(R8P)                :: qa(NV_AUX_MHD)                                 !< Auxiliary variables.
   real(R8P)                :: qs8(NV_MHD,1-S_MAX:S_MAX)                      !< Stencil, no cleaning.
   real(R8P)                :: qs9(NV_MHD_GLM,1-S_MAX:S_MAX)                  !< Stencil, GLM.
   real(R8P)                :: qas(NV_AUX_MHD,1-S_MAX:S_MAX)                  !< Stencil auxiliary variables.
   real(R8P)                :: fs8(2,1-S_MAX:S_MAX-1,NV_MHD)                  !< Split fields, no cleaning.
   real(R8P)                :: fs9(2,1-S_MAX:S_MAX-1,NV_MHD_GLM)              !< Split fields, GLM.
   real(R8P)                :: er8(NV_MHD,NV_MHD), er9(NV_MHD_GLM,NV_MHD_GLM) !< Right eigenvectors.
   real(R8P)                :: mu8(NV_MHD), mu9(NV_MHD_GLM)                 !< Field magnitudes (WENO descaler).
   real(R8P)                :: fl8(NV_MHD), fl9(NV_MHD_GLM)                   !< Face fluxes.
   real(R8P)                :: f8(NV_MHD), f9(NV_MHD_GLM)                     !< Physical fluxes.
   integer(I4P)             :: d, S, m, variant                               !< Counters.

   call state(prim=prim, psi=psi, q8=q8, q9=q9, qa=qa)
   do m=1-S_MAX, S_MAX
      qs8(:,m) = q8
      qs9(:,m) = q9
      qas(:,m) = qa
   enddo
   do d=1, 3
      call mhd_flux(d=d, q=q8, qa=qa, f=f8)
      call mhd_glm_flux(ch=ch, d=d, q=q9, qa=qa, f=f9)
      do variant=1, 2
         do S=1, S_MAX
            call mhd_face_split_fluxes(gamma=GAMMA, d=d, S=S, is_characteristic=(variant == 1), with_mu=.true., qs=qs8(:,1-S:S), &
                                       qas=qas(:,1-S:S), fsplit=fs8(:,1-S:S-1,:), er=er8, mu=mu8)
            call mhd_face_flux_back_projection(is_characteristic=(variant == 1), er=er8, vr=fs8(:,0,:), flux=fl8)
            call mhd_glm_face_split_fluxes(ch=ch, gamma=GAMMA, d=d, S=S, is_characteristic=(variant == 1), with_mu=.true., &
                                           qs=qs9(:,1-S:S), qas=qas(:,1-S:S), fsplit=fs9(:,1-S:S-1,:), er=er9, mu=mu9)
            call mhd_glm_face_flux_back_projection(is_characteristic=(variant == 1), er=er9, vr=fs9(:,0,:), flux=fl9)
            e = max(e, maxval(abs(fl8 - f8)) / maxval(abs(f8)), maxval(abs(fl9 - f9)) / maxval(abs(f9)))
         enddo
      enddo
   enddo
   endsubroutine check_split

   subroutine check_descaler(e)
   !< Check 2: the largest ratio of two WENO descalers of one face, over planar, field-free and static states, every
   !< direction, both variants (characteristic, conservative), with no cleaning, GLM and EGLM.
   real(R8P), intent(inout) :: e                                       !< Largest ratio.
   real(R8P)                :: p(8,3)                                  !< Primitive states.
   real(R8P)                :: q8(NV_MHD), q9(NV_MHD_GLM)              !< Conservative variables.
   real(R8P)                :: qe(NV_MHD_EGLM)                         !< Conservative variables, EGLM.
   real(R8P)                :: qa(NV_AUX_MHD)                          !< Auxiliary variables.
   real(R8P)                :: qs8(NV_MHD,1-S_MAX:S_MAX)               !< Stencil, no cleaning.
   real(R8P)                :: qs9(NV_MHD_GLM,1-S_MAX:S_MAX)           !< Stencil, GLM.
   real(R8P)                :: qse(NV_MHD_EGLM,1-S_MAX:S_MAX)          !< Stencil, EGLM.
   real(R8P)                :: qas(NV_AUX_MHD,1-S_MAX:S_MAX)           !< Stencil auxiliary variables.
   real(R8P)                :: fs8(2,1-S_MAX:S_MAX-1,NV_MHD)           !< Split fields, no cleaning.
   real(R8P)                :: fs9(2,1-S_MAX:S_MAX-1,NV_MHD_GLM)       !< Split fields, GLM.
   real(R8P)                :: fse(2,1-S_MAX:S_MAX-1,NV_MHD_EGLM)      !< Split fields, EGLM.
   real(R8P)                :: er8(NV_MHD,NV_MHD)                      !< Right eigenvectors, no cleaning.
   real(R8P)                :: er9(NV_MHD_GLM,NV_MHD_GLM)              !< Right eigenvectors, GLM.
   real(R8P)                :: ere(NV_MHD_EGLM,NV_MHD_EGLM)            !< Right eigenvectors, EGLM.
   real(R8P)                :: mu8(NV_MHD), mu9(NV_MHD_GLM)            !< Descalers.
   real(R8P)                :: mue(NV_MHD_EGLM)                        !< Descalers, EGLM.
   integer(I4P)             :: d, m, n, variant                        !< Counters.

   p(:,1) = [1._R8P, 1._R8P, 1._R8P, 0._R8P, 1._R8P, 0.3_R8P, 0.2_R8P, 0._R8P] ! planar
   p(:,2) = [1._R8P, 1._R8P, 1._R8P, 0._R8P, 1._R8P, 0._R8P, 0._R8P, 0._R8P]   ! planar, no field (MV-7 far field)
   p(:,3) = [1._R8P, 0._R8P, 0._R8P, 0._R8P, 1._R8P, 0._R8P, 0._R8P, 0._R8P]   ! at rest, no field
   do n=1, 3
      call state(prim=p(:,n), psi=0._R8P, q8=q8, q9=q9, qa=qa)
      qe = q9
      call mhd_eglm_conservative_to_auxiliary(gamma=GAMMA, R=R, q=qe, qa=qa)
      do m=1-S_MAX, S_MAX
         qs8(:,m) = q8
         qs9(:,m) = q9
         qse(:,m) = qe
         qas(:,m) = qa
      enddo
      do d=1, 3
         do variant=1, 2
            call mhd_face_split_fluxes(gamma=GAMMA, d=d, S=3, is_characteristic=(variant == 1), with_mu=.true., qs=qs8(:,-2:3), &
                                       qas=qas(:,-2:3), fsplit=fs8(:,-2:2,:), er=er8, mu=mu8)
            call mhd_glm_face_split_fluxes(ch=2._R8P, gamma=GAMMA, d=d, S=3, is_characteristic=(variant == 1), with_mu=.true., &
                                           qs=qs9(:,-2:3), qas=qas(:,-2:3), fsplit=fs9(:,-2:2,:), er=er9, mu=mu9)
            call mhd_eglm_face_split_fluxes(ch=2._R8P, gamma=GAMMA, d=d, S=3, is_characteristic=(variant == 1), with_mu=.true., &
                                            qs=qse(:,-2:3), qas=qas(:,-2:3), fsplit=fse(:,-2:2,:), er=ere, mu=mue)
            e = max(e, maxval(mu8) / minval(mu8), maxval(mu9) / minval(mu9), maxval(mue) / minval(mue))
         enddo
      enddo
   enddo
   print '(A)', 'descaler of planar and static states: largest ratio '//trim(str(e))
   endsubroutine check_descaler

   subroutine check_eglm_split(prim, psi, ch, e)
   !< Check 3 (EV-1, issue #47, M3-P4a): the EGLM state (energy with `psi^2 / 2`) as a uniform stencil, split and
   !< back-projected, returns the EGLM flux, all directions, S = 1..S_MAX, characteristic and conservative.
   real(R8P), intent(in)    :: prim(8)                              !< Primitive state.
   real(R8P), intent(in)    :: psi, ch                              !< Cleaning scalar and speed.
   real(R8P), intent(inout) :: e                                    !< Maximum error.
   real(R8P)                :: q8(NV_MHD), q9(NV_MHD_GLM)           !< Conservative variables.
   real(R8P)                :: qe(NV_MHD_EGLM)                      !< Conservative variables, EGLM.
   real(R8P)                :: qa(NV_AUX_MHD), qae(NV_AUX_MHD)      !< Auxiliary variables.
   real(R8P)                :: ere(NV_MHD_EGLM,NV_MHD_EGLM)         !< Right eigenvectors, EGLM.
   real(R8P)                :: mue(NV_MHD_EGLM)                     !< Field magnitudes.
   real(R8P)                :: fe(NV_MHD_EGLM), fl(NV_MHD_EGLM)     !< Fluxes.
   real(R8P)                :: qs(NV_MHD_EGLM,1-S_MAX:S_MAX)        !< Uniform stencil.
   real(R8P)                :: qas(NV_AUX_MHD,1-S_MAX:S_MAX)        !< Stencil auxiliary variables.
   real(R8P)                :: fs(2,1-S_MAX:S_MAX-1,NV_MHD_EGLM)    !< Split fields.
   integer(I4P)             :: d, S, m, variant                     !< Counters.

   call state(prim=prim, psi=psi, q8=q8, q9=q9, qa=qa)
   qe = q9
   qe(IQ_RE) = q9(IQ_RE) + 0.5_R8P * psi**2
   call mhd_eglm_conservative_to_auxiliary(gamma=GAMMA, R=R, q=qe, qa=qae)
   do m=1-S_MAX, S_MAX
      qs(:,m)  = qe
      qas(:,m) = qae
   enddo
   do d=1, 3
      call mhd_eglm_flux(ch=ch, d=d, q=qe, qa=qae, f=fe)
      do variant=1, 2
         do S=1, S_MAX
            call mhd_eglm_face_split_fluxes(ch=ch, gamma=GAMMA, d=d, S=S, is_characteristic=(variant == 1), with_mu=.true., &
                                            qs=qs(:,1-S:S), qas=qas(:,1-S:S), fsplit=fs(:,1-S:S-1,:), er=ere, mu=mue)
            call mhd_glm_face_flux_back_projection(is_characteristic=(variant == 1), er=ere, vr=fs(:,0,:), flux=fl)
            e = max(e, maxval(abs(fl - fe)) / max(1._R8P, maxval(abs(fe))))
         enddo
      enddo
   enddo
   endsubroutine check_eglm_split
endprogram test_flume_mhd_library
