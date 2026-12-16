!< FLUME, the solid cells out of the time step and the positivity limiter under the sharp closure (issue #178 3.2).
program test_flume_silw_masks
!< FLUME, the solid cells out of the time step and the positivity limiter under the sharp closure (issue #178 3.2).
!<
!< Decision D5: with `[solids] closure = silw` the solid cells hold the closure's ghost values or, deeper, data no fluid
!< stencil reads, so the time step and the limiter run over the fluid cells only (`ib_phi` of the CPU Euler kernels).
!< One block of 8^3 cells, a uniform flow, the cells with i > 6 solid (phi > 0) and filled with absurd states (a speed
!< of 1e3, then a negative pressure). Checks:
!< - `compute_lambda_max` with the mask equals, bit for bit, the kernel on the same grid with the solid cells holding
!<   the fluid state (the reference over the fluid cells); without the mask it sees the absurd speed;
!< - `compute_positivity_factors` with the mask, the last layer (i = 8, read by solid cells only) at a negative pressure:
!<   factor 1 in every solid cell, no inadmissible backbone counted, and the fluid cells' factors equal, bit for bit,
!<   those without the mask on the same grid with that layer at the fluid state (a cell's factor depends on its own
!<   faces only). Without the mask the kernel reads the negative pressure: the debug build traps its sound speed.
!< Exit status 0 when the checks pass.
use :: adam_flume_cpu_euler_kernels, only : compute_lambda_max, compute_positivity_factors
use :: penf,                         only : I4P, R8P

implicit none

integer(I4P), parameter :: NC = 8_I4P, NGC = 3_I4P, NV = 5_I4P !< Cells per side, ghost cells, variables.
real(R8P),    parameter :: GAMMA = 1.4_R8P, RGAS = 1._R8P     !< Specific heats ratio, gas constant.
real(R8P),    allocatable :: q(:,:,:,:,:), qref(:,:,:,:,:)    !< States: with absurd solid cells, reference.
real(R8P),    allocatable :: q_aux(:,:,:,:,:)                 !< Auxiliary variables (unused by the Euler sources).
real(R8P),    allocatable :: phi(:,:,:,:,:)                   !< Immersed solids' distance: [solid 1, all-solids].
real(R8P),    allocatable :: grav(:,:,:,:)                    !< Gravitational potential (unused).
real(R8P),    allocatable :: gc(:,:,:,:,:)                    !< Gravity correction (zero).
real(R8P),    allocatable :: lam(:,:,:,:,:), lam0(:,:,:,:,:)  !< Factors with and without the mask.
real(R8P),    allocatable :: flx(:,:,:,:,:), fly(:,:,:,:,:), flz(:,:,:,:,:) !< Face fluxes.
real(R8P)                 :: dxyz(3,1)                        !< Space steps.
real(R8P)                 :: qf(NV)                           !< The fluid state.
real(R8P)                 :: l_mask, l_ref, l_all             !< Time-step eigenvalues.
integer(I4P)              :: bad, bad0, nonfinite, nonfinite0 !< Counts.
integer(I4P)              :: failed = 0_I4P                   !< Failed checks.
integer(I4P)              :: i                                !< Counter.

allocate(q(NV,1-NGC:NC+NGC,1-NGC:NC+NGC,1-NGC:NC+NGC,1), q_aux(10,1-NGC:NC+NGC,1-NGC:NC+NGC,1-NGC:NC+NGC,1))
allocate(phi(2,1-NGC:NC+NGC,1-NGC:NC+NGC,1-NGC:NC+NGC,1), grav(1-NGC:NC+NGC,1-NGC:NC+NGC,1-NGC:NC+NGC,1))
allocate(gc(1,1-NGC:NC+NGC,1-NGC:NC+NGC,1-NGC:NC+NGC,1))
allocate(lam(NV,1-NGC:NC+NGC,1-NGC:NC+NGC,1-NGC:NC+NGC,1), lam0(NV,1-NGC:NC+NGC,1-NGC:NC+NGC,1-NGC:NC+NGC,1))
allocate(flx(NV,0:NC,1:NC,1:NC,1), fly(NV,1:NC,0:NC,1:NC,1), flz(NV,1:NC,1:NC,0:NC,1))
dxyz(:,1) = 1._R8P / NC
q_aux = 0._R8P ; grav = 0._R8P ; gc = 0._R8P
! the uniform flow: rho 1, u (0.5, 0.2, -0.1), p 1
qf = [1._R8P, 0.5_R8P, 0.2_R8P, -0.1_R8P, 1._R8P / (GAMMA - 1._R8P) + 0.5_R8P * (0.25_R8P + 0.04_R8P + 0.01_R8P)]
do i=1-NGC, NC+NGC
   q(:,i,:,:,:) = spread(spread(spread(qf, 2, NC+2*NGC), 3, NC+2*NGC), 4, 1)
   phi(:,i,:,:,:) = real(i, R8P) - 6.5_R8P ! solid for i > 6
enddo
qref = q
! the solid cells: a speed of 1e3 (kinetic energy kept below E: pressure positive)
q(2,7:,:,:,:) = 1.e3_R8P
q(5,7:,:,:,:) = 1.e6_R8P

call compute_lambda_max(ni=NC, nj=NC, nk=NC, ngc=NGC, blocks_number=1_I4P, gamma=GAMMA, R=RGAS, dxyz=dxyz, &
                        is_null=[.false., .false., .false.], q=q, lambda_max=l_mask, ib_phi=phi)
call compute_lambda_max(ni=NC, nj=NC, nk=NC, ngc=NGC, blocks_number=1_I4P, gamma=GAMMA, R=RGAS, dxyz=dxyz, &
                        is_null=[.false., .false., .false.], q=qref, lambda_max=l_ref)
call compute_lambda_max(ni=NC, nj=NC, nk=NC, ngc=NGC, blocks_number=1_I4P, gamma=GAMMA, R=RGAS, dxyz=dxyz, &
                        is_null=[.false., .false., .false.], q=q, lambda_max=l_all)
call check(l_mask == l_ref, 'time step with the mask = the fluid-only reference (bit for bit)', l_mask - l_ref)
call check(l_all > 100._R8P * l_ref, 'time step without the mask sees the solid cells', l_all / l_ref)

! the solid cells: i = 7 (next to the fluid) a speed of 10, admissible; i >= 8 a negative pressure, read by solid cells
! only; face fluxes zero (a deterministic, smooth limiter)
q(2,7:,:,:,:) = 10._R8P
q(5,7:,:,:,:) = 100._R8P
q(5,8:,:,:,:) = -1._R8P
qref = q
qref(:,8:,:,:,:) = spread(q(:,1,:,:,:), 2, NC+NGC-7) ! the fluid state where only solid cells read (the unmasked kernel's input)
flx = 0._R8P ; fly = 0._R8P ; flz = 0._R8P
lam = 0._R8P ; lam0 = 0._R8P
call compute_positivity_factors(ni=NC, nj=NC, nk=NC, ngc=NGC, blocks_number=1_I4P, gamma=GAMMA, ch=0._R8P,         &
                                damping=0._R8P, hs=3_I4P, dt=1.e-3_R8P, g=[0._R8P, 0._R8P, 0._R8P], has_phi=.false., &
                                phi=grav, dxyz=dxyz, is_null=[.false., .false., .false.], q=q, q_aux=q_aux,          &
                                flx=flx, fly=fly, flz=flz, gc=gc, lam=lam, bad=bad, nonfinite=nonfinite, ib_phi=phi)
call compute_positivity_factors(ni=NC, nj=NC, nk=NC, ngc=NGC, blocks_number=1_I4P, gamma=GAMMA, ch=0._R8P,         &
                                damping=0._R8P, hs=3_I4P, dt=1.e-3_R8P, g=[0._R8P, 0._R8P, 0._R8P], has_phi=.false., &
                                phi=grav, dxyz=dxyz, is_null=[.false., .false., .false.], q=qref, q_aux=q_aux,       &
                                flx=flx, fly=fly, flz=flz, gc=gc, lam=lam0, bad=bad0, nonfinite=nonfinite0)
call check(all(lam(1,7:NC,1:NC,1:NC,1) == 1._R8P), 'limiter with the mask: factor 1 in every solid cell', &
           minval(lam(1,7:NC,1:NC,1:NC,1)))
call check(bad == 0_I4P .and. nonfinite == 0_I4P, 'limiter with the mask: no inadmissible backbone counted', &
           real(bad, R8P))
call check(all(lam(1,1:6,1:NC,1:NC,1) == lam0(1,1:6,1:NC,1:NC,1)), &
           'limiter: the fluid cells'' factors equal those without the mask (bit for bit)', &
           maxval(abs(lam(1,1:6,1:NC,1:NC,1) - lam0(1,1:6,1:NC,1:NC,1))))

if (failed > 0_I4P) then
   print '(A,I0,A)', 'test_flume_silw_masks: ', failed, ' check(s) failed'
   error stop 1
endif
print '(A)', 'test_flume_silw_masks: all checks passed'

contains
   subroutine check(ok, what, value)
   !< Print one check and count a failure.
   logical,      intent(in) :: ok    !< The check holds.
   character(*), intent(in) :: what  !< What is checked.
   real(R8P),    intent(in) :: value !< The measured value.

   if (ok) then
      print '(A,ES12.4,A)', what//': ', value, ': PASS'
   else
      print '(A,ES12.4,A)', what//': ', value, ': FAIL'
      failed = failed + 1_I4P
   endif
   endsubroutine check
endprogram test_flume_silw_masks
