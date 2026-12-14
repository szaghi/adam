!< Unit test of the mirror symmetry, bit for bit, of the FLUME characteristic projection (issue #166).
program test_flume_mirror_projection
!< Unit test of the mirror symmetry, bit for bit, of the FLUME characteristic projection (issue #166).
!<
!< **Why this test exists.** The characteristic reconstruction projects the stencil on the eigenvectors of the face and the
!< reconstructed fields back. The mirror of a face swaps the waves of each pair (`u_n - c` and `u_n + c`); if a projected
!< field, an eigenvector or a back-projected state of the image is not the mirrored one bit for bit, the two faces drift
!< apart by an ulp per step and a switch on them can decide differently (the rotor, #154: 2.8e-10 at the end of the HLLD
!< characteristic run, 0 with primitive variables).
!<
!< **What it pins**, on N random stencils of half-width 3 per model (Euler, isothermal Euler, MHD, GLM, EGLM, isothermal
!< MHD and GLM), under the mirrors of RUTH's `ruth_test_mhd_mirror` (the inversion and the reflection of the face normal,
!< for MHD also with `B -> -B`): with the waves of the image in the mirrored order and each eigenvector's sign as found,
!<   1. `R`: the right eigenvectors are the mirrored ones (count per wave);
!<   2. `w`: the projected fields of every cell are the mirrored ones (count per wave), so the left eigenvectors and the
!<      face average are;
!<   3. `mu`: the descaler of the scale-invariant weights is the mirrored one (count per wave);
!<   4. `states`: `compute_face_states` of the mirrored fields gives the mirrored states (count per variable);
!<   5. `flux`: `compute_face_flux_back_projection` of the mirrored split fields gives the mirrored flux (count per
!<      variable).
!< Default: 2-D states (`w = B_z = 0`), x and y faces. `--3d`: every component non-zero, the three directions.

use :: adam_flume_euler_iso_library,   only : ie_c2a=>conservative_to_auxiliary, ie_fields=>compute_face_interpolation_fields, &
                                              ie_flux=>compute_face_flux_back_projection, ie_p2c=>primitive_to_conservative,   &
                                              ie_states=>compute_face_states
use :: adam_flume_euler_library,       only : eu_c2a=>conservative_to_auxiliary, eu_fields=>compute_face_interpolation_fields, &
                                              eu_flux=>compute_face_flux_back_projection, eu_p2c=>primitive_to_conservative,   &
                                              eu_states=>compute_face_states
use :: adam_flume_mhd_iso_library,     only : im_c2a=>mhd_conservative_to_auxiliary, im_fields=>mhd_face_interpolation_fields, &
                                              im_flux=>mhd_face_flux_back_projection, im_p2c=>mhd_primitive_to_conservative,   &
                                              im_states=>mhd_face_states, ig_fields=>mhd_glm_face_interpolation_fields,        &
                                              ig_flux=>mhd_glm_face_flux_back_projection, ig_states=>mhd_glm_face_states
use :: adam_flume_mhd_library,         only : mhd_conservative_to_auxiliary, mhd_eglm_conservative_to_auxiliary,             &
                                              mhd_face_flux_back_projection, mhd_glm_face_flux_back_projection,              &
                                              mhd_primitive_to_conservative
use :: adam_flume_mhd_riemann_library, only : mhd_eglm_face_interpolation_fields, mhd_eglm_face_states,                      &
                                              mhd_face_interpolation_fields, mhd_face_states,                                &
                                              mhd_glm_face_interpolation_fields, mhd_glm_face_states
use :: adam_flume_parameters,          only : IQ_BX, IQ_PSI, IQ_RE, IQ_RU, NV_AUX, NV_AUX_MHD, NV_EULER, NV_MHD, NV_MHD_GLM, &
                                              S_MAX
use :: penf,                           only : I4P, R8P, str

implicit none

integer(I4P), parameter :: N=20000_I4P         !< Random stencils number.
integer(I4P), parameter :: NM=7_I4P            !< Models number.
integer(I4P), parameter :: NQ=NV_MHD_GLM       !< Largest number of variables.
integer(I4P), parameter :: S=3_I4P             !< Stencil half-width.
real(R8P),    parameter :: GAMMA=5._R8P/3._R8P !< Specific heats ratio.
real(R8P),    parameter :: CH=2._R8P           !< Cleaning speed.
character(len=8)        :: model_name(NM)      !< Models names.
character(len=6)        :: check_name(5)       !< Checks names.
integer(I4P)            :: nvm(NM)             !< Variables number of each model.
integer(I4P)            :: image(NQ,NM)        !< Wave of the image of each wave.
integer(I4P)            :: miss(NQ,5,NM)       !< Mismatches of each wave or variable, check, model.
integer(I4P)            :: seed(64)            !< Random generator seed.
integer(I4P)            :: i, d, m, p, c, nsd  !< Counters, seed size.
logical                 :: is_3d               !< 3-D states.
character(len=16)       :: arg                 !< Command line argument.
real(R8P)               :: x                   !< Random number.

model_name = ['euler   ', 'iso     ', 'mhd     ', 'glm     ', 'eglm    ', 'iso-mhd ', 'iso-glm ']
check_name = ['R     ', 'w     ', 'mu    ', 'states', 'flux  ']
nvm = [NV_EULER, NV_EULER, NV_MHD, NV_MHD_GLM, NV_MHD_GLM, NV_MHD, NV_MHD_GLM]
image(:,1) = [5, 2, 3, 4, 1, 6, 7, 8, 9] ! (u - a, u, u, u, u + a)
image(:,2) = image(:,1)                  ! the inert energy is wave 2
image(:,3) = [7, 6, 5, 4, 3, 2, 1, 8, 9] ! (u -+ c_f, c_a, c_s), u, B_n
image(:,4) = [7, 6, 5, 4, 3, 2, 1, 9, 8] ! and the cleaning pair -+c_h
image(:,5) = image(:,4)
image(:,6) = [6, 5, 4, 3, 2, 1, 7, 8, 9] ! no entropy wave; the inert energy is wave 7, B_n
image(:,7) = [6, 5, 4, 3, 2, 1, 7, 9, 8]
is_3d = .false.
if (command_argument_count() >= 1) then
   call get_command_argument(1, arg)
   if (trim(arg) /= '--3d') error stop 'usage: test_flume_mirror_projection [--3d]'
   is_3d = .true.
endif
call random_seed(size=nsd)
if (nsd > size(seed)) error stop 'random seed larger than expected'
seed = [(20261202_I4P + i, i=1, size(seed))]
call random_seed(put=seed(1:nsd))
miss = 0
do i=1, N
   do m=1, NM
      call random_number(x)
      d = 1 + int(x * merge(3._R8P, 2._R8P, is_3d), I4P)
      call random_number(x)
      p = 1 + int(x * merge(2._R8P, 4._R8P, m <= 2), I4P)
      call check_stencil(m=m, d=d, p=p)
   enddo
enddo
print '(A)', 'mirror mismatches per '//trim(str(N))//' stencils, '//merge('3-D states', '2-D states', is_3d)
do m=1, NM
   do c=1, 5
      print '(A,9I7)', '   '//model_name(m)//check_name(c), miss(1:nvm(m),c,m)
   enddo
enddo
if (all(miss == 0)) then
   print '(A)', 'TEST PASSED: flume mirror projection'
else
   print '(A)', 'TEST FAILED: flume mirror projection, mismatches '//trim(str(sum(miss)))
   error stop 1
endif

contains
   pure subroutine mirror_signs(p, d, sg)
   !< Return the signs of mirror `p` at a face of direction `d` on the conservative state.
   integer(I4P), intent(in)  :: p      !< Mirror.
   integer(I4P), intent(in)  :: d      !< Direction.
   real(R8P),    intent(out) :: sg(NQ) !< Signs.

   sg = 1._R8P
   select case(p)
   case(1, 3) ! inversion
      sg(IQ_RU:IQ_RU+2) = -1._R8P
      sg(IQ_PSI) = -1._R8P
   case(2, 4) ! reflection of the face normal
      sg(IQ_RU+d-1) = -1._R8P
      sg(IQ_BX:IQ_BX+2) = -1._R8P
      sg(IQ_BX+d-1) = 1._R8P
      sg(IQ_PSI) = -1._R8P
   endselect
   if (p >= 3) then ! with B -> -B
      sg(IQ_BX:IQ_BX+2) = -sg(IQ_BX:IQ_BX+2)
      sg(IQ_PSI) = -sg(IQ_PSI)
   endif
   endsubroutine mirror_signs

   subroutine check_stencil(m, d, p)
   !< Compare the projection of a random stencil with the one of its image.
   integer(I4P), intent(in) :: m, d, p               !< Model, direction, mirror.
   real(R8P)                :: qs(NQ,1-S_MAX:S_MAX)  !< Stencil.
   real(R8P)                :: qm(NQ,1-S_MAX:S_MAX)  !< Stencil of the image.
   real(R8P)                :: sg(NQ)                !< Mirror signs.
   real(R8P)                :: w(NQ,1-S_MAX:S_MAX)   !< Projected fields, per cell.
   real(R8P)                :: wm(NQ,1-S_MAX:S_MAX)  !< Projected fields of the image.
   real(R8P)                :: er(NQ,NQ), erm(NQ,NQ) !< Right eigenvectors.
   real(R8P)                :: mu(NQ), mum(NQ)       !< Descalers.
   real(R8P)                :: vr(2,NQ), vrm(2,NQ)   !< Fields at the face.
   real(R8P)                :: qL(NQ), qR(NQ)        !< Face states.
   real(R8P)                :: qLm(NQ), qRm(NQ)      !< Face states of the image.
   real(R8P)                :: f(NQ), fm(NQ)         !< Fluxes.
   real(R8P)                :: sw(NQ)                !< Sign of the image's eigenvector of each wave.
   integer(I4P)             :: nv, k, v, j           !< Counters.

   nv = nvm(m)
   qs = 0._R8P ; qm = 0._R8P
   call mirror_signs(p=p, d=d, sg=sg)
   do j=1-S, S
      call random_state(m=m, q=qs(:,j))
   enddo
   do j=1-S, S
      qm(:,j) = sg * qs(:,1-j)
   enddo
   call project(m=m, d=d, qs=qs, w=w, er=er, mu=mu)
   call project(m=m, d=d, qs=qm, w=wm, er=erm, mu=mum)
   do k=1, nv
      sw(k) = 1._R8P
      do v=1, nv ! the sign of the image's eigenvector, from its first non-zero component
         if (er(v,k) /= 0._R8P) then
            if (sg(v) * er(v,k) * erm(v,image(k,m)) < 0._R8P) sw(k) = -1._R8P
            exit
         endif
      enddo
      if (.not.all(erm(1:nv,image(k,m)) == sw(k) * sg(1:nv) * er(1:nv,k))) miss(k,1,m) = miss(k,1,m) + 1
      if (.not.all(wm(image(k,m),[(1-j, j=1-S, S)]) == sw(k) * w(k,1-S:S))) miss(k,2,m) = miss(k,2,m) + 1
      if (mum(image(k,m)) /= mu(k)) miss(k,3,m) = miss(k,3,m) + 1
      ! fields at the face from the cells of their side, and their exact images
      vr(2,k) = 0.7_R8P * w(k,0) + 0.3_R8P * w(k,-1)
      vr(1,k) = 0.7_R8P * w(k,1) + 0.3_R8P * w(k,2)
   enddo
   ! the image of the eigenvectors is built from `er`, not taken from `erm`, so checks 4 and 5 see the sums only
   do k=1, nv
      vrm(1,image(k,m)) = sw(k) * vr(2,k)
      vrm(2,image(k,m)) = sw(k) * vr(1,k)
      erm(1:nv,image(k,m)) = sw(k) * sg(1:nv) * er(1:nv,k)
   enddo
   call states(m=m, er=er,  vr=vr,  q0=qs(:,0), q1=qs(:,1), qL=qL,  qR=qR)
   call states(m=m, er=erm, vr=vrm, q0=qm(:,0), q1=qm(:,1), qL=qLm, qR=qRm)
   call flux(m=m, er=er,  vr=vr,  f=f)
   call flux(m=m, er=erm, vr=vrm, f=fm)
   do v=1, nv
      if (qRm(v) /= sg(v) * qL(v) .or. qLm(v) /= sg(v) * qR(v)) miss(v,4,m) = miss(v,4,m) + 1
      if (fm(v) /= sg(v) * f(v)) miss(v,5,m) = miss(v,5,m) + 1
   enddo
   endsubroutine check_stencil

   subroutine random_state(m, q)
   !< Return a random admissible conservative state of model `m`, `w = bz = 0` unless `--3d`.
   integer(I4P), intent(in)  :: m      !< Model.
   real(R8P),    intent(out) :: q(NQ)  !< Conservative state.
   real(R8P)                 :: u(9)   !< Random numbers.
   real(R8P)                 :: r, pr  !< Density, pressure.
   real(R8P)                 :: ve(3)  !< Velocity.
   real(R8P)                 :: b(3)   !< Magnetic field.

   call random_number(u)
   r  = 0.5_R8P + u(1)
   pr = 0.5_R8P + u(2)
   ve = 2._R8P * u(3:5) - 1._R8P
   b  = 2._R8P * u(6:8) - 1._R8P
   if (.not.is_3d) then
      ve(3) = 0._R8P
      b(3)  = 0._R8P
   endif
   q = 0._R8P
   select case(m)
   case(1)
      call eu_p2c(gamma=GAMMA, r=r, u=ve(1), v=ve(2), w=ve(3), p=pr, q=q(1:NV_EULER))
   case(2)
      call ie_p2c(gamma=1._R8P, r=r, u=ve(1), v=ve(2), w=ve(3), p=0._R8P, q=q(1:NV_EULER))
   case(3:5)
      call mhd_primitive_to_conservative(gamma=GAMMA, r=r, u=ve(1), v=ve(2), w=ve(3), p=pr, bx=b(1), by=b(2), bz=b(3), &
                                         q=q(1:NV_MHD))
      q(IQ_PSI) = u(9) - 0.5_R8P
      if (m == 5) q(IQ_RE) = q(IQ_RE) + 0.5_R8P * q(IQ_PSI)**2
   case default
      call im_p2c(gamma=1._R8P, r=r, u=ve(1), v=ve(2), w=ve(3), p=0._R8P, bx=b(1), by=b(2), bz=b(3), q=q(1:NV_MHD))
      q(IQ_PSI) = u(9) - 0.5_R8P
   endselect
   endsubroutine random_state

   subroutine project(m, d, qs, w, er, mu)
   !< Project a stencil on the characteristic fields of its face.
   integer(I4P), intent(in)  :: m, d                       !< Model, direction.
   real(R8P),    intent(in)  :: qs(NQ,1-S_MAX:S_MAX)       !< Stencil.
   real(R8P),    intent(out) :: w(NQ,1-S_MAX:S_MAX)        !< Projected fields, per cell.
   real(R8P),    intent(out) :: er(NQ,NQ)                  !< Right eigenvectors.
   real(R8P),    intent(out) :: mu(NQ)                     !< Descaler.
   real(R8P)                 :: qas(NV_AUX_MHD,1-S_MAX:S_MAX) !< Auxiliary variables.
   real(R8P)                 :: f5(2,1-S_MAX:S_MAX-1,NV_EULER) !< Fields, Euler layout.
   real(R8P)                 :: f8(2,1-S_MAX:S_MAX-1,NV_MHD)   !< Fields, MHD layout.
   real(R8P)                 :: f9(2,1-S_MAX:S_MAX-1,NQ)       !< Fields, GLM layout.
   real(R8P)                 :: e5(NV_EULER,NV_EULER)       !< Eigenvectors, Euler layout.
   real(R8P)                 :: e8(NV_MHD,NV_MHD)           !< Eigenvectors, MHD layout.
   real(R8P)                 :: qa5(NV_AUX,1-S_MAX:S_MAX)   !< Auxiliary variables, Euler layout.
   integer(I4P)              :: j                           !< Counter.

   w = 0._R8P ; er = 0._R8P ; mu = 0._R8P ; f5 = 0._R8P ; f8 = 0._R8P ; f9 = 0._R8P ; qas = 0._R8P ; qa5 = 0._R8P
   do j=1-S, S
      select case(m)
      case(1)   ; call eu_c2a(gamma=GAMMA,  R=1._R8P, q=qs(1:NV_EULER,j), qa=qa5(:,j))
      case(2)   ; call ie_c2a(gamma=1._R8P, R=1._R8P, q=qs(1:NV_EULER,j), qa=qa5(:,j))
      case(3:4) ; call mhd_conservative_to_auxiliary(gamma=GAMMA, R=1._R8P, q=qs(1:NV_MHD,j), qa=qas(:,j))
      case(5)   ; call mhd_eglm_conservative_to_auxiliary(gamma=GAMMA, R=1._R8P, q=qs(:,j), qa=qas(:,j))
      case(6:7) ; call im_c2a(gamma=1._R8P, R=1._R8P, q=qs(1:NV_MHD,j), qa=qas(:,j))
      endselect
   enddo
   select case(m)
   case(1:2)
      if (m == 1) then
         call eu_fields(gamma=GAMMA, d=d, S=S, is_characteristic=.true., with_mu=.true., qs=qs(1:NV_EULER,1-S:S), &
                        qas=qa5(:,1-S:S), fint=f5(:,1-S:S-1,:), er=e5, mu=mu(1:NV_EULER))
      else
         call ie_fields(gamma=1._R8P, d=d, S=S, is_characteristic=.true., with_mu=.true., qs=qs(1:NV_EULER,1-S:S), &
                        qas=qa5(:,1-S:S), fint=f5(:,1-S:S-1,:), er=e5, mu=mu(1:NV_EULER))
      endif
      er(1:NV_EULER,1:NV_EULER) = e5
      f9(:,:,1:NV_EULER) = f5
   case(3, 6)
      if (m == 3) then
         call mhd_face_interpolation_fields(gamma=GAMMA, d=d, S=S, is_characteristic=.true., with_mu=.true., &
                                            qs=qs(1:NV_MHD,1-S:S), qas=qas(:,1-S:S), fint=f8(:,1-S:S-1,:), er=e8, mu=mu(1:NV_MHD))
      else
         call im_fields(gamma=1._R8P, d=d, S=S, is_characteristic=.true., with_mu=.true., qs=qs(1:NV_MHD,1-S:S), qas=qas(:,1-S:S), &
                        fint=f8(:,1-S:S-1,:), er=e8, mu=mu(1:NV_MHD))
      endif
      er(1:NV_MHD,1:NV_MHD) = e8
      f9(:,:,1:NV_MHD) = f8
   case(4)
      call mhd_glm_face_interpolation_fields(ch=CH, gamma=GAMMA, d=d, S=S, is_characteristic=.true., with_mu=.true., &
                                             qs=qs(:,1-S:S), qas=qas(:,1-S:S), fint=f9(:,1-S:S-1,:), er=er, mu=mu)
   case(5)
      call mhd_eglm_face_interpolation_fields(gamma=GAMMA, d=d, S=S, is_characteristic=.true., with_mu=.true., qs=qs(:,1-S:S), &
                                              qas=qas(:,1-S:S), fint=f9(:,1-S:S-1,:), er=er, mu=mu)
   case(7)
      call ig_fields(ch=CH, gamma=1._R8P, d=d, S=S, is_characteristic=.true., with_mu=.true., qs=qs(:,1-S:S), qas=qas(:,1-S:S), &
                     fint=f9(:,1-S:S-1,:), er=er, mu=mu)
   endselect
   do j=1-S, S-1
      w(:,j) = f9(2,j,:)
   enddo
   w(:,S) = f9(1,S-1,:)
   endsubroutine project

   subroutine states(m, er, vr, q0, q1, qL, qR)
   !< Back-project the fields at the face to its two states.
   integer(I4P), intent(in)  :: m            !< Model.
   real(R8P),    intent(in)  :: er(NQ,NQ)    !< Right eigenvectors.
   real(R8P),    intent(in)  :: vr(2,NQ)     !< Fields at the face.
   real(R8P),    intent(in)  :: q0(NQ)       !< Cell 0.
   real(R8P),    intent(in)  :: q1(NQ)       !< Cell 1.
   real(R8P),    intent(out) :: qL(NQ)       !< Left state.
   real(R8P),    intent(out) :: qR(NQ)       !< Right state.
   integer(I4P), parameter   :: E=NV_EULER, H=NV_MHD !< Widths.

   qL = 0._R8P ; qR = 0._R8P
   select case(m)
   case(1) ; call eu_states(GAMMA,  .true., er(1:E,1:E), vr(:,1:E), q0(1:E), q1(1:E), qL(1:E), qR(1:E))
   case(2) ; call ie_states(1._R8P, .true., er(1:E,1:E), vr(:,1:E), q0(1:E), q1(1:E), qL(1:E), qR(1:E))
   case(3) ; call mhd_face_states(GAMMA,  .true., er(1:H,1:H), vr(:,1:H), q0(1:H), q1(1:H), qL(1:H), qR(1:H))
   case(4) ; call mhd_glm_face_states(GAMMA, .true., er, vr, q0, q1, qL, qR)
   case(5) ; call mhd_eglm_face_states(GAMMA, .true., er, vr, q0, q1, qL, qR)
   case(6) ; call im_states(1._R8P, .true., er(1:H,1:H), vr(:,1:H), q0(1:H), q1(1:H), qL(1:H), qR(1:H))
   case(7) ; call ig_states(1._R8P, .true., er, vr, q0, q1, qL, qR)
   endselect
   endsubroutine states

   subroutine flux(m, er, vr, f)
   !< Back-project the split fields at the face to its flux.
   integer(I4P), intent(in)  :: m         !< Model.
   real(R8P),    intent(in)  :: er(NQ,NQ) !< Right eigenvectors.
   real(R8P),    intent(in)  :: vr(2,NQ)  !< Split fields at the face.
   real(R8P),    intent(out) :: f(NQ)     !< Flux.
   integer(I4P), parameter   :: E=NV_EULER, H=NV_MHD !< Widths.

   f = 0._R8P
   select case(m)
   case(1)    ; call eu_flux(.true., er(1:E,1:E), vr(:,1:E), f(1:E))
   case(2)    ; call ie_flux(.true., er(1:E,1:E), vr(:,1:E), f(1:E))
   case(3)    ; call mhd_face_flux_back_projection(.true., er(1:H,1:H), vr(:,1:H), f(1:H))
   case(4, 5) ; call mhd_glm_face_flux_back_projection(.true., er, vr, f)
   case(6)    ; call im_flux(.true., er(1:H,1:H), vr(:,1:H), f(1:H))
   case(7)    ; call ig_flux(.true., er, vr, f)
   endselect
   endsubroutine flux
endprogram test_flume_mirror_projection
