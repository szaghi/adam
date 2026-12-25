!< Unit and convergence test of SELAH IMEX Runge-Kutta pairs through `stepper_object` (issue #186, Step 3.2).

#include "fundal.H"

module adam_test_stepper_imex_kernels
!< Module-level device/host kernels for `test_stepper_imex` (non-contained per `CLAUDE-gpu.md` privatization rule).
use :: adam_stepper_object, only : LAYOUT_V_FIRST
use :: penf,                only : I4P, R8P
implicit none
private
public :: NI_PDE, NJ_PDE, NK_PDE, NGC_PDE, NB_PDE, BN_PDE
public :: poison_register_vf
public :: step_exp_obs_vf, step_exp_obs_vl
public :: ode_solve_implicit, ode_eval_implicit, ode_eval_explicit
public :: pde_fill_periodic_ghosts, pde_eval_diffusion, pde_eval_advection_up5, pde_solve_periodic_diffusion

integer(I4P), parameter :: NI_PDE = 64_I4P, NJ_PDE = 2_I4P, NK_PDE = 2_I4P, NGC_PDE = 3_I4P
integer(I4P), parameter :: NB_PDE = 2_I4P, BN_PDE = 2_I4P

contains
   subroutine poison_register_vf(ngc, ni, nj, nk, nb, nv, r)
   !< Fill a `LAYOUT_V_FIRST` scratch register with a large sentinel on host or device.
   integer(I4P), intent(in) :: ngc, ni, nj, nk, nb, nv
   real(R8P), pointer       :: r(:,:,:,:,:)
   integer(I4P)             :: b, k, j, i, v

   !$acc parallel loop collapse(5) gang vector deviceptr(r)
   do b = 1, nb
      do k = 1 - ngc, nk + ngc
         do j = 1 - ngc, nj + ngc
            do i = 1 - ngc, ni + ngc
               do v = 1, nv
                  r(v,i,j,k,b) = 1.0e100_R8P
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine poison_register_vf

   subroutine step_exp_obs_vf(ni, nj, nk, bn, nv, u, re)
   !< Evaluate `re = -u` in `LAYOUT_V_FIRST` on host or device.
   integer(I4P), intent(in) :: ni, nj, nk, bn, nv
   real(R8P), pointer       :: u(:,:,:,:,:), re(:,:,:,:,:)
   integer(I4P)             :: b, k, j, i, v

   !$acc parallel loop collapse(5) gang vector deviceptr(u, re)
   do b = 1, bn
      do k = 1, nk
         do j = 1, nj
            do i = 1, ni
               do v = 1, nv
                  re(v,i,j,k,b) = -u(v,i,j,k,b)
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine step_exp_obs_vf

   subroutine step_exp_obs_vl(ni, nj, nk, bn, nv, u, re)
   !< Evaluate `re = -u` in `LAYOUT_V_LAST` on host or device.
   integer(I4P), intent(in) :: ni, nj, nk, bn, nv
   real(R8P), pointer       :: u(:,:,:,:,:), re(:,:,:,:,:)
   integer(I4P)             :: v, k, j, i, b

   !$acc parallel loop collapse(5) gang vector deviceptr(u, re)
   do v = 1, nv
      do k = 1, nk
         do j = 1, nj
            do i = 1, ni
               do b = 1, bn
                  re(b,i,j,k,v) = -u(b,i,j,k,v)
               enddo
            enddo
         enddo
      enddo
   enddo
   endsubroutine step_exp_obs_vl

   subroutine ode_solve_implicit(lay, ni, nj, nk, bn, ai11, ai12, ai21, ai22, tau, u)
   !< Solve 2x2 `(I - tau * A_I) Y = E` in place on `u` (`E` is initial `u`).
   integer(I4P), intent(in) :: lay, ni, nj, nk, bn
   real(R8P),    intent(in) :: ai11, ai12, ai21, ai22, tau
   real(R8P), pointer       :: u(:,:,:,:,:)
   real(R8P)                :: m11, m12, m21, m22, inv_det, e1, e2
   integer(I4P)             :: b, k, j, i

   m11 = 1.0_R8P - tau * ai11
   m12 = -tau * ai12
   m21 = -tau * ai21
   m22 = 1.0_R8P - tau * ai22
   inv_det = 1.0_R8P / (m11 * m22 - m12 * m21)
   if (lay == LAYOUT_V_FIRST) then
      !$acc parallel loop collapse(4) gang vector private(e1, e2) deviceptr(u)
      do b = 1, bn ; do k = 1, nk ; do j = 1, nj ; do i = 1, ni
         e1 = u(1,i,j,k,b)
         e2 = u(2,i,j,k,b)
         u(1,i,j,k,b) = ( m22 * e1 - m12 * e2) * inv_det
         u(2,i,j,k,b) = (-m21 * e1 + m11 * e2) * inv_det
      enddo ; enddo ; enddo ; enddo
   else
      !$acc parallel loop collapse(4) gang vector private(e1, e2) deviceptr(u)
      do k = 1, nk ; do j = 1, nj ; do i = 1, ni ; do b = 1, bn
         e1 = u(b,i,j,k,1)
         e2 = u(b,i,j,k,2)
         u(b,i,j,k,1) = ( m22 * e1 - m12 * e2) * inv_det
         u(b,i,j,k,2) = (-m21 * e1 + m11 * e2) * inv_det
      enddo ; enddo ; enddo ; enddo
   endif
   endsubroutine ode_solve_implicit

   subroutine ode_eval_implicit(lay, ni, nj, nk, bn, ai11, ai12, ai21, ai22, u, ri)
   !< Evaluate `R^I(u) = A_I u` into `ri`.
   integer(I4P), intent(in) :: lay, ni, nj, nk, bn
   real(R8P),    intent(in) :: ai11, ai12, ai21, ai22
   real(R8P), pointer       :: u(:,:,:,:,:), ri(:,:,:,:,:)
   integer(I4P)             :: b, k, j, i

   if (lay == LAYOUT_V_FIRST) then
      !$acc parallel loop collapse(4) gang vector deviceptr(u, ri)
      do b = 1, bn ; do k = 1, nk ; do j = 1, nj ; do i = 1, ni
         ri(1,i,j,k,b) = ai11 * u(1,i,j,k,b) + ai12 * u(2,i,j,k,b)
         ri(2,i,j,k,b) = ai21 * u(1,i,j,k,b) + ai22 * u(2,i,j,k,b)
      enddo ; enddo ; enddo ; enddo
   else
      !$acc parallel loop collapse(4) gang vector deviceptr(u, ri)
      do k = 1, nk ; do j = 1, nj ; do i = 1, ni ; do b = 1, bn
         ri(b,i,j,k,1) = ai11 * u(b,i,j,k,1) + ai12 * u(b,i,j,k,2)
         ri(b,i,j,k,2) = ai21 * u(b,i,j,k,1) + ai22 * u(b,i,j,k,2)
      enddo ; enddo ; enddo ; enddo
   endif
   endsubroutine ode_eval_implicit

   subroutine ode_eval_explicit(lay, ni, nj, nk, bn, a11, a12, a21, a22, u, re)
   !< Evaluate `R^E(u) = A_E u` into `re`.
   integer(I4P), intent(in) :: lay, ni, nj, nk, bn
   real(R8P),    intent(in) :: a11, a12, a21, a22
   real(R8P), pointer       :: u(:,:,:,:,:), re(:,:,:,:,:)
   integer(I4P)             :: b, k, j, i

   if (lay == LAYOUT_V_FIRST) then
      !$acc parallel loop collapse(4) gang vector deviceptr(u, re)
      do b = 1, bn ; do k = 1, nk ; do j = 1, nj ; do i = 1, ni
         re(1,i,j,k,b) = a11 * u(1,i,j,k,b) + a12 * u(2,i,j,k,b)
         re(2,i,j,k,b) = a21 * u(1,i,j,k,b) + a22 * u(2,i,j,k,b)
      enddo ; enddo ; enddo ; enddo
   else
      !$acc parallel loop collapse(4) gang vector deviceptr(u, re)
      do k = 1, nk ; do j = 1, nj ; do i = 1, ni ; do b = 1, bn
         re(b,i,j,k,1) = a11 * u(b,i,j,k,1) + a12 * u(b,i,j,k,2)
         re(b,i,j,k,2) = a21 * u(b,i,j,k,1) + a22 * u(b,i,j,k,2)
      enddo ; enddo ; enddo ; enddo
   endif
   endsubroutine ode_eval_explicit

   subroutine pde_fill_periodic_ghosts(lay, u)
   !< Fill `1..NGC_PDE` periodic `i`-ghost layers of `u` on host or device.
   integer(I4P), intent(in) :: lay
   real(R8P), pointer       :: u(:,:,:,:,:)
   integer(I4P)             :: b, k, j, g

   if (lay == LAYOUT_V_FIRST) then
      !$acc parallel loop collapse(4) gang vector deviceptr(u)
      do b = 1, BN_PDE ; do k = 1, NK_PDE ; do j = 1, NJ_PDE ; do g = 1, NGC_PDE
         u(1, 1_I4P - g, j, k, b) = u(1, NI_PDE + 1_I4P - g, j, k, b)
         u(1, NI_PDE + g, j, k, b) = u(1, g, j, k, b)
      enddo ; enddo ; enddo ; enddo
   else
      !$acc parallel loop collapse(4) gang vector deviceptr(u)
      do k = 1, NK_PDE ; do j = 1, NJ_PDE ; do g = 1, NGC_PDE ; do b = 1, BN_PDE
         u(b, 1_I4P - g, j, k, 1) = u(b, NI_PDE + 1_I4P - g, j, k, 1)
         u(b, NI_PDE + g, j, k, 1) = u(b, g, j, k, 1)
      enddo ; enddo ; enddo ; enddo
   endif
   endsubroutine pde_fill_periodic_ghosts

   subroutine pde_eval_diffusion(lay, dx, nu, u, ri)
   !< Evaluate `R^I(u) = nu * D_xx u` on interior cells (assumes periodic ghosts filled).
   integer(I4P), intent(in) :: lay
   real(R8P),    intent(in) :: dx, nu
   real(R8P), pointer       :: u(:,:,:,:,:), ri(:,:,:,:,:)
   real(R8P)                :: fac
   integer(I4P)             :: b, k, j, i

   fac = nu / (dx * dx)
   if (lay == LAYOUT_V_FIRST) then
      !$acc parallel loop collapse(4) gang vector deviceptr(u, ri)
      do b = 1, BN_PDE ; do k = 1, NK_PDE ; do j = 1, NJ_PDE ; do i = 1, NI_PDE
         ri(1,i,j,k,b) = fac * (u(1,i-1,j,k,b) - 2.0_R8P * u(1,i,j,k,b) + u(1,i+1,j,k,b))
      enddo ; enddo ; enddo ; enddo
   else
      !$acc parallel loop collapse(4) gang vector deviceptr(u, ri)
      do k = 1, NK_PDE ; do j = 1, NJ_PDE ; do i = 1, NI_PDE ; do b = 1, BN_PDE
         ri(b,i,j,k,1) = fac * (u(b,i-1,j,k,1) - 2.0_R8P * u(b,i,j,k,1) + u(b,i+1,j,k,1))
      enddo ; enddo ; enddo ; enddo
   endif
   endsubroutine pde_eval_diffusion

   subroutine pde_eval_advection_up5(lay, dx, a_adv, u, re)
   !< Evaluate `R^E(u) = -a_adv * D_x^up5 u` on interior cells (assumes 3 periodic ghosts filled).
   integer(I4P), intent(in) :: lay
   real(R8P),    intent(in) :: dx, a_adv
   real(R8P), pointer       :: u(:,:,:,:,:), re(:,:,:,:,:)
   real(R8P)                :: fac
   integer(I4P)             :: b, k, j, i

   fac = -a_adv / (60.0_R8P * dx)
   if (lay == LAYOUT_V_FIRST) then
      !$acc parallel loop collapse(4) gang vector deviceptr(u, re)
      do b = 1, BN_PDE ; do k = 1, NK_PDE ; do j = 1, NJ_PDE ; do i = 1, NI_PDE
         re(1,i,j,k,b) = fac * (-2.0_R8P * u(1,i-3,j,k,b) + 15.0_R8P * u(1,i-2,j,k,b) - 60.0_R8P * u(1,i-1,j,k,b) &
                                + 20.0_R8P * u(1,i,j,k,b) + 30.0_R8P * u(1,i+1,j,k,b) - 3.0_R8P * u(1,i+2,j,k,b))
      enddo ; enddo ; enddo ; enddo
   else
      !$acc parallel loop collapse(4) gang vector deviceptr(u, re)
      do k = 1, NK_PDE ; do j = 1, NJ_PDE ; do i = 1, NI_PDE ; do b = 1, BN_PDE
         re(b,i,j,k,1) = fac * (-2.0_R8P * u(b,i-3,j,k,1) + 15.0_R8P * u(b,i-2,j,k,1) - 60.0_R8P * u(b,i-1,j,k,1) &
                                + 20.0_R8P * u(b,i,j,k,1) + 30.0_R8P * u(b,i+1,j,k,1) - 3.0_R8P * u(b,i+2,j,k,1))
      enddo ; enddo ; enddo ; enddo
   endif
   endsubroutine pde_eval_advection_up5

   subroutine pde_solve_periodic_diffusion(lay, dx, nu, tau, u)
   !< Solve cyclic tridiagonal `(I - tau * nu * D_xx) y = e` in place on `u` via Sherman-Morrison + Thomas (`NI_PDE = 64`).
   !< Decomposition: `M = A_0 + u_sm * v_sm^T` with `u_sm = (-d_main, 0, ..., 0, +alpha)^T`,
   !< `v_sm = (1, 0, ..., 0, -alpha / d_main)^T`, `A_0(1, 1) = 2 * d_main`, `A_0(N, N) = d_main + alpha^2 / d_main`.
   integer(I4P), intent(in) :: lay
   real(R8P),    intent(in) :: dx, nu, tau
   real(R8P), pointer       :: u(:,:,:,:,:)
   real(R8P)                :: alpha, d_main, d1, dn, cp(NI_PDE), ysol(NI_PDE), qsol(NI_PDE)
   real(R8P)                :: inv_piv, rhs_i, sh_num, sh_den, sh_fac
   integer(I4P)             :: b, k, j, i

   alpha = -tau * nu / (dx * dx)
   d_main = 1.0_R8P - 2.0_R8P * alpha
   d1 = 2.0_R8P * d_main
   dn = d_main + (alpha * alpha) / d_main

   if (lay == LAYOUT_V_FIRST) then
      !$acc parallel loop collapse(3) gang vector private(cp, ysol, qsol, inv_piv, rhs_i, sh_num, sh_den, sh_fac) &
      !$acc& deviceptr(u)
      do b = 1, BN_PDE ; do k = 1, NK_PDE ; do j = 1, NJ_PDE
         inv_piv = 1.0_R8P / d1
         cp(1) = alpha * inv_piv
         ysol(1) = u(1, 1, j, k, b) * inv_piv
         qsol(1) = -d_main * inv_piv
         do i = 2, NI_PDE - 1_I4P
            inv_piv = 1.0_R8P / (d_main - alpha * cp(i - 1_I4P))
            cp(i) = alpha * inv_piv
            rhs_i = u(1, i, j, k, b)
            ysol(i) = (rhs_i - alpha * ysol(i - 1_I4P)) * inv_piv
            qsol(i) = (-alpha * qsol(i - 1_I4P)) * inv_piv
         enddo
         inv_piv = 1.0_R8P / (dn - alpha * cp(NI_PDE - 1_I4P))
         ysol(NI_PDE) = (u(1, NI_PDE, j, k, b) - alpha * ysol(NI_PDE - 1_I4P)) * inv_piv
         qsol(NI_PDE) = (alpha - alpha * qsol(NI_PDE - 1_I4P)) * inv_piv
         do i = NI_PDE - 1_I4P, 1, -1
            ysol(i) = ysol(i) - cp(i) * ysol(i + 1_I4P)
            qsol(i) = qsol(i) - cp(i) * qsol(i + 1_I4P)
         enddo
         sh_num = ysol(1) - (alpha / d_main) * ysol(NI_PDE)
         sh_den = 1.0_R8P + qsol(1) - (alpha / d_main) * qsol(NI_PDE)
         sh_fac = sh_num / sh_den
         do i = 1, NI_PDE
            u(1, i, j, k, b) = ysol(i) - sh_fac * qsol(i)
         enddo
      enddo ; enddo ; enddo
   else
      !$acc parallel loop collapse(3) gang vector private(cp, ysol, qsol, inv_piv, rhs_i, sh_num, sh_den, sh_fac) &
      !$acc& deviceptr(u)
      do k = 1, NK_PDE ; do j = 1, NJ_PDE ; do b = 1, BN_PDE
         inv_piv = 1.0_R8P / d1
         cp(1) = alpha * inv_piv
         ysol(1) = u(b, 1, j, k, 1) * inv_piv
         qsol(1) = -d_main * inv_piv
         do i = 2, NI_PDE - 1_I4P
            inv_piv = 1.0_R8P / (d_main - alpha * cp(i - 1_I4P))
            cp(i) = alpha * inv_piv
            rhs_i = u(b, i, j, k, 1)
            ysol(i) = (rhs_i - alpha * ysol(i - 1_I4P)) * inv_piv
            qsol(i) = (-alpha * qsol(i - 1_I4P)) * inv_piv
         enddo
         inv_piv = 1.0_R8P / (dn - alpha * cp(NI_PDE - 1_I4P))
         ysol(NI_PDE) = (u(b, NI_PDE, j, k, 1) - alpha * ysol(NI_PDE - 1_I4P)) * inv_piv
         qsol(NI_PDE) = (alpha - alpha * qsol(NI_PDE - 1_I4P)) * inv_piv
         do i = NI_PDE - 1_I4P, 1, -1
            ysol(i) = ysol(i) - cp(i) * ysol(i + 1_I4P)
            qsol(i) = qsol(i) - cp(i) * qsol(i + 1_I4P)
         enddo
         sh_num = ysol(1) - (alpha / d_main) * ysol(NI_PDE)
         sh_den = 1.0_R8P + qsol(1) - (alpha / d_main) * qsol(NI_PDE)
         sh_fac = sh_num / sh_den
         do i = 1, NI_PDE
            u(b, i, j, k, 1) = ysol(i) - sh_fac * qsol(i)
         enddo
      enddo ; enddo ; enddo
   endif
   endsubroutine pde_solve_periodic_diffusion
endmodule adam_test_stepper_imex_kernels

program test_stepper_imex
!< Unit and convergence driver for SELAH IMEX Runge-Kutta steppers (issue #186, Step 3.2).
use :: adam_field_object,              only : field_object
use :: adam_grid_object,               only : grid_object
use :: adam_mpih_global,               only : mpih
use :: adam_stepper_object,            only : stepper_object, stepper_map, stepper_stored_fields,              &
                                              RK_ARS_222, RK_ARS_232, RK_ARS_343, RK_ARS_443,                  &
                                              RK_KC_ARK_3, RK_KC_ARK_4, RK_KC_ARK_5,                           &
                                              RK_1, RK_3, RK_SSP_33, RK_YOSHIDA, LAYOUT_V_FIRST, LAYOUT_V_LAST
use :: adam_test_stepper_imex_kernels, only : NI_PDE, NJ_PDE, NK_PDE, NGC_PDE, NB_PDE, BN_PDE,                 &
                                              poison_register_vf, step_exp_obs_vf, step_exp_obs_vl,            &
                                              ode_solve_implicit, ode_eval_implicit, ode_eval_explicit,        &
                                              pde_fill_periodic_ghosts, pde_eval_diffusion,                    &
                                              pde_eval_advection_up5, pde_solve_periodic_diffusion
use :: fundal,                         only : dev_alloc, dev_free, dev_memcpy_to_device, dev_memcpy_from_device
#if defined DEV_OAC
use :: fundal,                         only : dev_init
#endif
use :: selah,                          only : butcher, butcher_tableau, registers_needed,                      &
                                              FORM_BUTCHER, FORM_IMEX_LOW_STORAGE, R_P
use :: penf,                           only : I4P, R8P

implicit none

integer(I4P), parameter :: NSCHEMES = 7_I4P
character(8), parameter :: NAMES(NSCHEMES) = [character(8) :: RK_ARS_222, RK_ARS_232, RK_ARS_343, RK_ARS_443, &
                                                              RK_KC_ARK_3, RK_KC_ARK_4, RK_KC_ARK_5]
character(16), parameter :: FORMS(NSCHEMES) = [character(16) :: FORM_IMEX_LOW_STORAGE, FORM_IMEX_LOW_STORAGE, &
                                                                FORM_BUTCHER,          FORM_BUTCHER,          &
                                                                FORM_BUTCHER,          FORM_BUTCHER,          &
                                                                FORM_BUTCHER]
integer(I4P), parameter :: FIELDS(NSCHEMES) = [4_I4P, 6_I4P, 10_I4P, 12_I4P, 10_I4P, 14_I4P, 18_I4P]
real(R8P),    parameter :: ORDER_MIN(NSCHEMES) = [1.95_R8P, 1.95_R8P, 2.90_R8P, 2.90_R8P, 2.90_R8P, 3.90_R8P, 4.50_R8P]
integer(I4P), parameter :: NLEVELS = 4_I4P
real(R8P),    parameter :: PI_VAL = acos(-1.0_R8P)

integer(I4P) :: failures, m
character(:), allocatable :: sch, frm

if (R_P /= R8P) error stop 'test_stepper_imex: SELAH must be built with R8P reals'
#if defined DEV_OAC
call dev_init(require_device=.true.)
print '(A)', 'BACKEND: fnl'
#else
print '(A)', 'BACKEND: cpu'
#endif

mpih%myrankstr = ''
failures = 0_I4P

do m = 1, NSCHEMES
   call stepper_map(scheme=NAMES(m), selah_scheme=sch, form=frm)
   call check(sch == trim(NAMES(m)) .and. frm == trim(FORMS(m)), &
              'map '//trim(NAMES(m))//' -> '//sch//', '//frm)
   call check(stepper_stored_fields(NAMES(m)) == FIELDS(m) .and. &
              stepper_stored_fields(NAMES(m)) == registers_needed(trim(NAMES(m)), trim(FORMS(m))), &
              'stored fields of '//trim(NAMES(m)))
   call check_queries(m=m)
enddo
call check_non_imex_predicates()

do m = 1, NSCHEMES
   call check_explicit_limit(scheme=trim(NAMES(m)), tableau=butcher(trim(NAMES(m))), masked=.false.)
   call check_explicit_limit(scheme=trim(NAMES(m)), tableau=butcher(trim(NAMES(m))), masked=.true.)
enddo

do m = 1, NSCHEMES
   call check_stiff_ode_convergence(m=m)
enddo

do m = 1, NSCHEMES
   call check_stiff_pde_convergence(m=m)
enddo

if (failures > 0_I4P) then
   print '(A,I0,A)', 'test_stepper_imex: ', failures, ' check(s) FAILED'
   error stop 1
endif
print '(A)', 'test_stepper_imex: PASSED'

contains
   subroutine check(ok, label)
   !< Record and print a single check result.
   logical,      intent(in) :: ok    !< Pass predicate.
   character(*), intent(in) :: label !< Check description.

   if (ok) then
      print '(A)', '  ok   '//label
   else
      print '(A)', '  FAIL '//label
      failures = failures + 1_I4P
   endif
   endsubroutine check

   pure function active_layout() result(lay)
   !< Return `LAYOUT_V_LAST` on device builds and `LAYOUT_V_FIRST` on CPU builds.
   integer(I4P) :: lay
#if defined DEV_OAC
   lay = LAYOUT_V_LAST
#else
   lay = LAYOUT_V_FIRST
#endif
   endfunction active_layout

   subroutine check_non_imex_predicates()
   !< Ensure existing explicit and splitting steppers report `is_imex() == .false.`.
   character(19), parameter :: EXP_NAMES(4) = [character(19) :: RK_1, RK_3, RK_SSP_33, RK_YOSHIDA]
   type(field_object)       :: field
   type(grid_object)        :: grid
   type(stepper_object)     :: ts
   integer(I4P)             :: j

   field%nv = 3_I4P ; field%nb = 2_I4P ; field%blocks_number = 2_I4P
   grid%ni = 4_I4P ; grid%nj = 4_I4P ; grid%nk = 4_I4P ; grid%ngc = 2_I4P
   do j = 1, 4
      call ts%initialize(field=field, grid=grid, scheme=trim(EXP_NAMES(j)), &
                         partitions=reshape([1_I4P, 1_I4P, 2_I4P, 3_I4P], [2, 2]), layout=active_layout())
      call check((.not.ts%is_imex()) .and. (.not.ts%is_low_storage_imex()), &
                 'non-IMEX flags for '//trim(EXP_NAMES(j)))
      call ts%destroy
   enddo
   endsubroutine check_non_imex_predicates

   subroutine check_queries(m)
   !< Verify IMEX predicates and stage tableau accessors for scheme `m`.
   integer(I4P), intent(in) :: m
   type(field_object)       :: field
   type(grid_object)        :: grid
   type(stepper_object)     :: ts
   type(butcher_tableau)    :: bt
   integer(I4P)             :: k, nbad

   field%nv = 2_I4P ; field%nb = 2_I4P ; field%blocks_number = 2_I4P
   grid%ni = 4_I4P ; grid%nj = 4_I4P ; grid%nk = 4_I4P ; grid%ngc = 2_I4P
   bt = butcher(trim(NAMES(m)))
   call ts%initialize(field=field, grid=grid, scheme=trim(NAMES(m)), layout=active_layout())
   call check(ts%is_imex() .and. &
              (ts%is_low_storage_imex() .eqv. (trim(FORMS(m)) == FORM_IMEX_LOW_STORAGE)) .and. &
              (ts%is_butcher() .eqv. (trim(FORMS(m)) == FORM_BUTCHER)) .and. &
              (.not.ts%is_two_register()) .and. (.not.ts%is_splitting()), &
              'IMEX form flags of '//trim(NAMES(m)))
   nbad = 0_I4P
   if (ts%stages() /= bt%stages) nbad = nbad + 1_I4P
   do k = 1, ts%stages()
      if (ts%state_is_q(k)) nbad = nbad + 1_I4P
      if (ts%stage_weight(k) /= bt%b(k)) nbad = nbad + 1_I4P
      if (ts%stage_weight_implicit(k) /= bt%b_im(k)) nbad = nbad + 1_I4P
      if (ts%stage_time(k) /= bt%c(k)) nbad = nbad + 1_I4P
      if (ts%stage_time_implicit(k) /= bt%c_im(k)) nbad = nbad + 1_I4P
      if (ts%stage_gamma(k) /= bt%a_im(k, k)) nbad = nbad + 1_I4P
      if (bt%a_im(k, k) == 0.0_R8P) then
         if (.not.ts%stage_needs_residual(k)) nbad = nbad + 1_I4P
      else
         if (ts%stage_needs_residual(k)) nbad = nbad + 1_I4P
      endif
      if (.not.ts%stage_needs_explicit_residual(k)) nbad = nbad + 1_I4P
   enddo
   call check(nbad == 0_I4P, 'IMEX stage coefficients and schedule of '//trim(NAMES(m)))
   call ts%destroy
   endsubroutine check_queries

   subroutine check_explicit_limit(scheme, tableau, masked)
   !< Verify `R^I == 0` reproduces the explicit companion tableau and `LAYOUT_V_LAST == LAYOUT_V_FIRST` bitwise.
   character(*),          intent(in) :: scheme
   type(butcher_tableau), intent(in) :: tableau
   logical,               intent(in) :: masked
   integer(I4P), parameter           :: NV = 3_I4P, NI = 4_I4P, NJ = 4_I4P, NK = 4_I4P, NGC = 2_I4P
   integer(I4P), parameter           :: NB = 3_I4P, BN = 2_I4P
   real(R8P),    parameter           :: DT = 0.1_R8P
   type(field_object)                :: field
   type(grid_object)                 :: grid
   type(stepper_object)              :: ts_vf, ts_vl
   real(R8P), allocatable            :: q0_vf(:,:,:,:,:), q1_vf(:,:,:,:,:), q2_vf(:,:,:,:,:), phi_vf(:,:,:,:,:)
   real(R8P), allocatable            :: q0_vl(:,:,:,:,:), q1_vl(:,:,:,:,:), phi_vl(:,:,:,:,:)
   real(R8P), pointer                :: q_d(:,:,:,:,:) => null(), phi_d(:,:,:,:,:) => null()
   real(R8P), pointer                :: sc(:,:,:,:,:) => null()
   real(R8P)                         :: y(tableau%stages), g, err
   integer(I4P)                      :: lb_vf(5), ub_vf(5), lb_vl(5), ub_vl(5)
   integer(I4P)                      :: b, kk, jj, ii, v, j, idx, ierr, nbad, ndiff
   logical                           :: active
   character(:), allocatable         :: label

   label = trim(scheme)//merge(' masked  ', ' unmasked', masked)
   field%nv = NV ; field%nb = NB ; field%blocks_number = BN
   grid%ni = NI ; grid%nj = NJ ; grid%nk = NK ; grid%ngc = NGC
   lb_vf = [1_I4P, 1_I4P-NGC, 1_I4P-NGC, 1_I4P-NGC, 1_I4P]
   ub_vf = [NV, NI+NGC, NJ+NGC, NK+NGC, NB]
   lb_vl = [1_I4P, 1_I4P-NGC, 1_I4P-NGC, 1_I4P-NGC, 1_I4P]
   ub_vl = [NB, NI+NGC, NJ+NGC, NK+NGC, NV]

   allocate(q0_vf(1:NV,1-NGC:NI+NGC,1-NGC:NJ+NGC,1-NGC:NK+NGC,1:NB))
   allocate(q1_vf, mold=q0_vf)
   allocate(q2_vf, mold=q0_vf)
   allocate(phi_vf(1:2,1-NGC:NI+NGC,1-NGC:NJ+NGC,1-NGC:NK+NGC,1:NB))
   allocate(q0_vl(1:NB,1-NGC:NI+NGC,1-NGC:NJ+NGC,1-NGC:NK+NGC,1:NV))
   allocate(q1_vl, mold=q0_vl)
   allocate(phi_vl(1:NB,1-NGC:NI+NGC,1-NGC:NJ+NGC,1-NGC:NK+NGC,1:2))

   do b = 1, NB ; do kk = 1-NGC, NK+NGC ; do jj = 1-NGC, NJ+NGC ; do ii = 1-NGC, NI+NGC
      do v = 1, NV
         q0_vf(v,ii,jj,kk,b) = 1.0_R8P + 0.01_R8P * real(v, R8P) + 0.1_R8P * real(ii, R8P) &
                             - 0.05_R8P * real(jj, R8P) + 0.02_R8P * real(kk, R8P) + 0.3_R8P * real(b, R8P)
         q0_vl(b,ii,jj,kk,v) = q0_vf(v,ii,jj,kk,b)
      enddo
      phi_vf(:,ii,jj,kk,b) = merge(1.0_R8P, -1.0_R8P, masked .and. mod(ii + jj + kk, 2_I4P) == 0_I4P)
      phi_vl(b,ii,jj,kk,:) = phi_vf(:,ii,jj,kk,b)
   enddo ; enddo ; enddo ; enddo

   call dev_alloc(fptr_dev=q_d, lbounds=lb_vf, ubounds=ub_vf, ierr=ierr)
   call dev_alloc(fptr_dev=phi_d, lbounds=[1_I4P,1_I4P-NGC,1_I4P-NGC,1_I4P-NGC,1_I4P], &
                  ubounds=[2_I4P,NI+NGC,NJ+NGC,NK+NGC,NB], ierr=ierr)
   call dev_memcpy_to_device(dst=q_d, src=q0_vf)
   call dev_memcpy_to_device(dst=phi_d, src=phi_vf)
   call ts_vf%initialize(field=field, grid=grid, scheme=scheme, layout=LAYOUT_V_FIRST)
   call advance_exp_limit(ts=ts_vf, field=field, dt=DT, ni=NI, nj=NJ, nk=NK, bn=BN, nv=NV, &
                          lay=LAYOUT_V_FIRST, masked=masked, q=q_d, phi=phi_d)
   call dev_memcpy_from_device(dst=q1_vf, src=q_d)

   call advance_exp_limit(ts=ts_vf, field=field, dt=DT, ni=NI, nj=NJ, nk=NK, bn=BN, nv=NV, &
                          lay=LAYOUT_V_FIRST, masked=masked, q=q_d, phi=phi_d)
   call dev_memcpy_from_device(dst=q2_vf, src=q_d)
   call dev_memcpy_to_device(dst=q_d, src=q1_vf)
   do j = 1, 2
      sc => ts_vf%scratch(j)
      call poison_register_vf(ngc=NGC, ni=NI, nj=NJ, nk=NK, nb=NB, nv=NV, r=sc)
   enddo
   call advance_exp_limit(ts=ts_vf, field=field, dt=DT, ni=NI, nj=NJ, nk=NK, bn=BN, nv=NV, &
                          lay=LAYOUT_V_FIRST, masked=masked, q=q_d, phi=phi_d)
   call ts_vf%destroy
   call dev_free(phi_d)

   do idx = 1, tableau%stages
      y(idx) = 1.0_R8P
      do j = 1, idx - 1_I4P
         y(idx) = y(idx) + DT * tableau%a(idx, j) * (-y(j))
      enddo
   enddo
   g = 1.0_R8P
   do idx = 1, tableau%stages
      g = g + DT * tableau%b(idx) * (-y(idx))
   enddo

   err = 0.0_R8P ; nbad = 0_I4P
   do b = 1, NB ; do kk = 1-NGC, NK+NGC ; do jj = 1-NGC, NJ+NGC ; do ii = 1-NGC, NI+NGC ; do v = 1, NV
      active = b <= BN .and. all([ii, jj, kk] >= 1_I4P) .and. ii <= NI .and. jj <= NJ .and. kk <= NK
      if (active .and. masked) active = phi_vf(2,ii,jj,kk,b) < 0.0_R8P
      if (active) then
         err = max(err, abs(q1_vf(v,ii,jj,kk,b) - g * q0_vf(v,ii,jj,kk,b)) / abs(g * q0_vf(v,ii,jj,kk,b)))
      elseif (q1_vf(v,ii,jj,kk,b) /= q0_vf(v,ii,jj,kk,b)) then
         nbad = nbad + 1_I4P
      endif
   enddo ; enddo ; enddo ; enddo ; enddo

   call dev_memcpy_from_device(dst=q1_vf, src=q_d)
   call dev_free(q_d)
   call check(err <= 8.0_R8P * epsilon(1.0_R8P) .and. nbad == 0_I4P .and. all(q1_vf == q2_vf), &
              label//': explicit limit + scratch invariance')

   call dev_alloc(fptr_dev=q_d, lbounds=lb_vl, ubounds=ub_vl, ierr=ierr)
   call dev_alloc(fptr_dev=phi_d, lbounds=[1_I4P,1_I4P-NGC,1_I4P-NGC,1_I4P-NGC,1_I4P], &
                  ubounds=[NB,NI+NGC,NJ+NGC,NK+NGC,2_I4P], ierr=ierr)
   call dev_memcpy_to_device(dst=q_d, src=q0_vl)
   call dev_memcpy_to_device(dst=phi_d, src=phi_vl)
   call ts_vl%initialize(field=field, grid=grid, scheme=scheme, layout=LAYOUT_V_LAST)
   do j = 1, 2
      call advance_exp_limit(ts=ts_vl, field=field, dt=DT, ni=NI, nj=NJ, nk=NK, bn=BN, nv=NV, &
                             lay=LAYOUT_V_LAST, masked=masked, q=q_d, phi=phi_d)
   enddo
   call dev_memcpy_from_device(dst=q1_vl, src=q_d)
   call ts_vl%destroy
   call dev_free(q_d)
   call dev_free(phi_d)

   ndiff = 0_I4P
   do b = 1, NB ; do kk = 1-NGC, NK+NGC ; do jj = 1-NGC, NJ+NGC ; do ii = 1-NGC, NI+NGC ; do v = 1, NV
      if (q1_vl(b,ii,jj,kk,v) /= q2_vf(v,ii,jj,kk,b)) ndiff = ndiff + 1_I4P
   enddo ; enddo ; enddo ; enddo ; enddo
   call check(ndiff == 0_I4P, label//': LAYOUT_V_LAST == LAYOUT_V_FIRST bitwise')
   endsubroutine check_explicit_limit

   subroutine advance_exp_limit(ts, field, dt, ni, nj, nk, bn, nv, lay, masked, q, phi)
   !< Host orchestrator for one explicit-limit (`R^I == 0`) IMEX step.
   type(stepper_object), intent(inout) :: ts
   type(field_object),   intent(in)    :: field
   real(R8P),            intent(in)    :: dt
   integer(I4P),         intent(in)    :: ni, nj, nk, bn, nv, lay
   logical,              intent(in)    :: masked
   real(R8P), pointer                  :: q(:,:,:,:,:), phi(:,:,:,:,:)
   real(R8P), pointer                  :: u(:,:,:,:,:), re(:,:,:,:,:)
   integer(I4P)                        :: kst

   if (masked) then
      call ts%begin_step(field=field, q=q, phi=phi)
   else
      call ts%begin_step(field=field, q=q)
   endif
   do kst = 1, ts%stages()
      if (masked) then
         call ts%begin_stage(k=kst, field=field, dt=dt, q=q, phi=phi)
      else
         call ts%begin_stage(k=kst, field=field, dt=dt, q=q)
      endif
      if (ts%stage_needs_residual(kst)) call ts%zero_rhs_implicit(field=field)
      if (ts%stage_needs_explicit_residual(kst)) then
         u => ts%stage_state()
         re => ts%rhs_register()
         if (lay == LAYOUT_V_FIRST) then
            call step_exp_obs_vf(ni=ni, nj=nj, nk=nk, bn=bn, nv=nv, u=u, re=re)
         else
            call step_exp_obs_vl(ni=ni, nj=nj, nk=nk, bn=bn, nv=nv, u=u, re=re)
         endif
      endif
      if (masked) then
         call ts%end_stage(k=kst, field=field, dt=dt, q=q, phi=phi)
      else
         call ts%end_stage(k=kst, field=field, dt=dt, q=q)
      endif
   enddo
   if (masked) then
      call ts%finish_step(field=field, dt=dt, q=q, phi=phi)
   else
      call ts%finish_step(field=field, dt=dt, q=q)
   endif
   endsubroutine advance_exp_limit

   subroutine check_stiff_ode_convergence(m)
   !< Verify design temporal order on a coupled 2x2 stiff-split ODE (`lambda_fast = -401.3`, `|lambda_fast| dt <= 16.05`).
   !< Basis `Q = [[1, 1], [1/2, -1]]` with `Lambda_E = diag(-0.7, -1.3)` and `Lambda_I = diag(-1.8, -400.0)`: both `R^E`
   !< and `R^I` act non-trivially on the slow mode `q_1 = (1, 1/2)^T` while the stiff mode `q_2 = (1, -1)^T` (`10^-13`
   !< perturbation) exceeds the explicit RK stability limit by >5x at `nsteps = 10` (`|lambda_I,2| dt = 16`).
   integer(I4P), intent(in) :: m
   integer(I4P), parameter  :: NV = 2_I4P, NI = 4_I4P, NJ = 4_I4P, NK = 4_I4P, NGC = 2_I4P, NB = 2_I4P, BN = 2_I4P
   real(R8P),    parameter  :: LE1 = -0.7_R8P, LE2 = -1.3_R8P, LI1 = -1.8_R8P, LI2 = -400.0_R8P
   real(R8P),    parameter  :: T_END = 0.40_R8P, EPS_FAST = 1.0e-13_R8P
   integer(I4P), parameter  :: STEPS_LIST(NLEVELS) = [10_I4P, 20_I4P, 40_I4P, 80_I4P]
   type(field_object)       :: field
   type(grid_object)        :: grid
   type(stepper_object)     :: ts
   real(R8P), allocatable   :: q0_h(:,:,:,:,:), q_ex(:,:,:,:,:), q_h(:,:,:,:,:)
   real(R8P), pointer       :: q_d(:,:,:,:,:) => null()
   real(R8P), pointer       :: u(:,:,:,:,:), re(:,:,:,:,:), ri(:,:,:,:,:)
   real(R8P)                :: inv_qdet, a11, a12, a21, a22, ai11, ai12, ai21, ai22
   real(R8P)                :: fac_slow, fac_fast, dt, gam, tau, errs(NLEVELS), p_obs, scale_cell
   integer(I4P)             :: lay, lb(5), ub(5), lev, nsteps, step_idx, kst, ierr, b, k, j, i
   logical                  :: has_nan

   ! Q = [[1, 1], [0.5, -1]], det(Q) = -1.5, Q^-1 = (1/1.5) * [[1, 1], [0.5, -1]]
   inv_qdet = 1.0_R8P / 1.5_R8P
   a11  = inv_qdet * (LE1 + 0.5_R8P * LE2)
   a12  = inv_qdet * (LE1 - LE2)
   a21  = inv_qdet * (0.5_R8P * LE1 - 0.5_R8P * LE2)
   a22  = inv_qdet * (0.5_R8P * LE1 + LE2)
   ai11 = inv_qdet * (LI1 + 0.5_R8P * LI2)
   ai12 = inv_qdet * (LI1 - LI2)
   ai21 = inv_qdet * (0.5_R8P * LI1 - 0.5_R8P * LI2)
   ai22 = inv_qdet * (0.5_R8P * LI1 + LI2)
   fac_slow = exp((LE1 + LI1) * T_END)
   fac_fast = exp((LE2 + LI2) * T_END)

   lay = active_layout()
   field%nv = NV ; field%nb = NB ; field%blocks_number = BN
   grid%ni = NI ; grid%nj = NJ ; grid%nk = NK ; grid%ngc = NGC
   lb = [1_I4P, 1_I4P-NGC, 1_I4P-NGC, 1_I4P-NGC, 1_I4P]
   if (lay == LAYOUT_V_FIRST) then
      ub = [NV, NI+NGC, NJ+NGC, NK+NGC, NB]
   else
      ub = [NB, NI+NGC, NJ+NGC, NK+NGC, NV]
   endif
   allocate(q0_h(lb(1):ub(1),lb(2):ub(2),lb(3):ub(3),lb(4):ub(4),lb(5):ub(5)))
   allocate(q_ex, mold=q0_h)
   allocate(q_h, mold=q0_h)
   q0_h = 0.0_R8P ; q_ex = 0.0_R8P
   do b = 1, BN ; do k = 1, NK ; do j = 1, NJ ; do i = 1, NI
      scale_cell = 1.0_R8P + 0.05_R8P * real(i, R8P) + 0.03_R8P * real(j, R8P) &
                 + 0.02_R8P * real(k, R8P) + 0.1_R8P * real(b, R8P)
      if (lay == LAYOUT_V_FIRST) then
         q0_h(1,i,j,k,b) = scale_cell * (1.0_R8P + EPS_FAST)
         q0_h(2,i,j,k,b) = scale_cell * (0.5_R8P - EPS_FAST)
         q_ex(1,i,j,k,b) = scale_cell * (fac_slow + EPS_FAST * fac_fast)
         q_ex(2,i,j,k,b) = scale_cell * (0.5_R8P * fac_slow - EPS_FAST * fac_fast)
      else
         q0_h(b,i,j,k,1) = scale_cell * (1.0_R8P + EPS_FAST)
         q0_h(b,i,j,k,2) = scale_cell * (0.5_R8P - EPS_FAST)
         q_ex(b,i,j,k,1) = scale_cell * (fac_slow + EPS_FAST * fac_fast)
         q_ex(b,i,j,k,2) = scale_cell * (0.5_R8P * fac_slow - EPS_FAST * fac_fast)
      endif
   enddo ; enddo ; enddo ; enddo

   call dev_alloc(fptr_dev=q_d, lbounds=lb, ubounds=ub, ierr=ierr)
   call ts%initialize(field=field, grid=grid, scheme=trim(NAMES(m)), layout=lay)
   has_nan = .false.

   do lev = 1, NLEVELS
      nsteps = STEPS_LIST(lev)
      dt = T_END / real(nsteps, R8P)
      call dev_memcpy_to_device(dst=q_d, src=q0_h)
      do step_idx = 1, nsteps
         call ts%begin_step(field=field, q=q_d)
         do kst = 1, ts%stages()
            call ts%begin_stage(k=kst, field=field, dt=dt, q=q_d)
            u => ts%stage_state()
            gam = ts%stage_gamma(kst)
            if (gam > 0.0_R8P) then
               tau = gam * dt
               call ode_solve_implicit(lay=lay, ni=NI, nj=NJ, nk=NK, bn=BN, &
                                       ai11=ai11, ai12=ai12, ai21=ai21, ai22=ai22, tau=tau, u=u)
            endif
            if (ts%stage_needs_residual(kst)) then
               ri => ts%rhs_implicit_register()
               call ode_eval_implicit(lay=lay, ni=NI, nj=NJ, nk=NK, bn=BN, &
                                      ai11=ai11, ai12=ai12, ai21=ai21, ai22=ai22, u=u, ri=ri)
            endif
            if (ts%stage_needs_explicit_residual(kst)) then
               re => ts%rhs_register()
               call ode_eval_explicit(lay=lay, ni=NI, nj=NJ, nk=NK, bn=BN, a11=a11, a12=a12, a21=a21, a22=a22, &
                                      u=u, re=re)
            endif
            call ts%end_stage(k=kst, field=field, dt=dt, q=q_d)
         enddo
         call ts%finish_step(field=field, dt=dt, q=q_d)
      enddo
      call dev_memcpy_from_device(dst=q_h, src=q_d)
      if (any(q_h /= q_h)) has_nan = .true.
      errs(lev) = maxval(abs(q_h - q_ex)) / maxval(abs(q_ex))
   enddo

   call ts%destroy
   call dev_free(q_d)

   p_obs = best_pair_order(errs=errs)
   print '(A,A,4(A,ES12.5),A,F7.4)', 'ODE_CONV ', trim(NAMES(m)), &
      ' e1=', errs(1), ' e2=', errs(2), ' e3=', errs(3), ' e4=', errs(4), ' p_obs=', p_obs
   call check((.not.has_nan) .and. p_obs >= ORDER_MIN(m), &
              'stiff ODE order '//trim(NAMES(m))//' p_obs >= target')
   endsubroutine check_stiff_ode_convergence

   subroutine check_stiff_pde_convergence(m)
   !< Verify temporal order on 1-D periodic advection-diffusion PDE (`CFL_adv <= 0.41`, stiff `CFL_nu` up to `8.30`).
   integer(I4P), intent(in) :: m
   real(R8P),    parameter  :: A_ADV = 1.0_R8P, NU_DIFF = 2.0_R8P, T_END = 0.20_R8P
   integer(I4P), parameter  :: STEPS_LIST(NLEVELS) = [5_I4P, 10_I4P, 20_I4P, 40_I4P]
   type(field_object)       :: field
   type(grid_object)        :: grid
   type(stepper_object)     :: ts
   real(R8P), allocatable   :: q0_h(:,:,:,:,:), q_ex(:,:,:,:,:), q_h(:,:,:,:,:)
   real(R8P), pointer       :: q_d(:,:,:,:,:) => null()
   real(R8P), pointer       :: u(:,:,:,:,:), re(:,:,:,:,:), ri(:,:,:,:,:)
   real(R8P)                :: dx, x_i, dt, gam, tau, errs(NLEVELS), p_obs, scale_b
   real(R8P)                :: re_adv, im_adv, lam_diff, decay, shift
   integer(I4P)             :: lay, lb(5), ub(5), lev, nsteps, step_idx, kst, ierr, b, k, j, i
   logical                  :: has_nan

   dx = 2.0_R8P * PI_VAL / real(NI_PDE, R8P)
   re_adv = -A_ADV * (-2.0_R8P * cos(3.0_R8P * dx) + 15.0_R8P * cos(2.0_R8P * dx) - 60.0_R8P * cos(dx) &
                      + 20.0_R8P + 30.0_R8P * cos(dx) - 3.0_R8P * cos(2.0_R8P * dx)) / (60.0_R8P * dx)
   im_adv = -A_ADV * ( 2.0_R8P * sin(3.0_R8P * dx) - 15.0_R8P * sin(2.0_R8P * dx) + 60.0_R8P * sin(dx) &
                      + 30.0_R8P * sin(dx) - 3.0_R8P * sin(2.0_R8P * dx)) / (60.0_R8P * dx)
   lam_diff = -NU_DIFF * 2.0_R8P * (1.0_R8P - cos(dx)) / (dx * dx)
   decay = exp((re_adv + lam_diff) * T_END)
   shift = im_adv * T_END

   lay = active_layout()
   field%nv = 1_I4P ; field%nb = NB_PDE ; field%blocks_number = BN_PDE
   grid%ni = NI_PDE ; grid%nj = NJ_PDE ; grid%nk = NK_PDE ; grid%ngc = NGC_PDE
   lb = [1_I4P, 1_I4P-NGC_PDE, 1_I4P-NGC_PDE, 1_I4P-NGC_PDE, 1_I4P]
   if (lay == LAYOUT_V_FIRST) then
      ub = [1_I4P, NI_PDE+NGC_PDE, NJ_PDE+NGC_PDE, NK_PDE+NGC_PDE, NB_PDE]
   else
      ub = [NB_PDE, NI_PDE+NGC_PDE, NJ_PDE+NGC_PDE, NK_PDE+NGC_PDE, 1_I4P]
   endif
   allocate(q0_h(lb(1):ub(1),lb(2):ub(2),lb(3):ub(3),lb(4):ub(4),lb(5):ub(5)))
   allocate(q_ex, mold=q0_h)
   allocate(q_h, mold=q0_h)
   q0_h = 0.0_R8P ; q_ex = 0.0_R8P
   do b = 1, BN_PDE ; do k = 1, NK_PDE ; do j = 1, NJ_PDE ; do i = 1, NI_PDE
      x_i = (real(i, R8P) - 0.5_R8P) * dx
      scale_b = 1.0_R8P + 0.2_R8P * real(b - 1_I4P, R8P) + 0.05_R8P * real(j + k, R8P)
      if (lay == LAYOUT_V_FIRST) then
         q0_h(1,i,j,k,b) = scale_b * sin(x_i)
         q_ex(1,i,j,k,b) = scale_b * decay * sin(x_i + shift)
      else
         q0_h(b,i,j,k,1) = scale_b * sin(x_i)
         q_ex(b,i,j,k,1) = scale_b * decay * sin(x_i + shift)
      endif
   enddo ; enddo ; enddo ; enddo

   call dev_alloc(fptr_dev=q_d, lbounds=lb, ubounds=ub, ierr=ierr)
   call ts%initialize(field=field, grid=grid, scheme=trim(NAMES(m)), layout=lay)
   has_nan = .false.

   do lev = 1, NLEVELS
      nsteps = STEPS_LIST(lev)
      dt = T_END / real(nsteps, R8P)
      call dev_memcpy_to_device(dst=q_d, src=q0_h)
      do step_idx = 1, nsteps
         call ts%begin_step(field=field, q=q_d)
         do kst = 1, ts%stages()
            call ts%begin_stage(k=kst, field=field, dt=dt, q=q_d)
            u => ts%stage_state()
            gam = ts%stage_gamma(kst)
            if (gam > 0.0_R8P) then
               tau = gam * dt
               call pde_solve_periodic_diffusion(lay=lay, dx=dx, nu=NU_DIFF, tau=tau, u=u)
            endif
            call pde_fill_periodic_ghosts(lay=lay, u=u)
            if (ts%stage_needs_residual(kst)) then
               ri => ts%rhs_implicit_register()
               call pde_eval_diffusion(lay=lay, dx=dx, nu=NU_DIFF, u=u, ri=ri)
            endif
            if (ts%stage_needs_explicit_residual(kst)) then
               re => ts%rhs_register()
               call pde_eval_advection_up5(lay=lay, dx=dx, a_adv=A_ADV, u=u, re=re)
            endif
            call ts%end_stage(k=kst, field=field, dt=dt, q=q_d)
         enddo
         call ts%finish_step(field=field, dt=dt, q=q_d)
      enddo
      call dev_memcpy_from_device(dst=q_h, src=q_d)
      if (any(q_h /= q_h)) has_nan = .true.
      if (lay == LAYOUT_V_FIRST) then
         errs(lev) = maxval(abs(q_h(1,1:NI_PDE,1:NJ_PDE,1:NK_PDE,1:BN_PDE) - &
                                q_ex(1,1:NI_PDE,1:NJ_PDE,1:NK_PDE,1:BN_PDE))) / &
                     maxval(abs(q_ex(1,1:NI_PDE,1:NJ_PDE,1:NK_PDE,1:BN_PDE)))
      else
         errs(lev) = maxval(abs(q_h(1:BN_PDE,1:NI_PDE,1:NJ_PDE,1:NK_PDE,1) - &
                                q_ex(1:BN_PDE,1:NI_PDE,1:NJ_PDE,1:NK_PDE,1))) / &
                     maxval(abs(q_ex(1:BN_PDE,1:NI_PDE,1:NJ_PDE,1:NK_PDE,1)))
      endif
   enddo

   call ts%destroy
   call dev_free(q_d)

   p_obs = best_pair_order(errs=errs)
   print '(A,A,4(A,ES12.5),A,F7.4)', 'PDE_CONV ', trim(NAMES(m)), &
      ' e1=', errs(1), ' e2=', errs(2), ' e3=', errs(3), ' e4=', errs(4), ' p_obs=', p_obs
   call check((.not.has_nan) .and. p_obs >= ORDER_MIN(m), &
              'stiff 1-D advection-diffusion PDE order '//trim(NAMES(m))//' p_obs >= target')
   endsubroutine check_stiff_pde_convergence

   pure function best_pair_order(errs) result(p_best)
   !< Compute observed asymptotic order before machine round-off saturation (`err > 1e-12`).
   real(R8P), intent(in) :: errs(NLEVELS)
   real(R8P)             :: p_best, p_pair
   integer(I4P)          :: l

   p_best = 0.0_R8P
   do l = 1, NLEVELS - 1_I4P
      if (errs(l + 1_I4P) > 1.0e-12_R8P .and. errs(l) > 0.0_R8P) then
         p_pair = log(errs(l) / errs(l + 1_I4P)) / log(2.0_R8P)
         p_best = p_pair
      endif
   enddo
   if (p_best == 0.0_R8P .and. errs(2) > 0.0_R8P) p_best = log(errs(1) / errs(2)) / log(2.0_R8P)
   endfunction best_pair_order

endprogram test_stepper_imex
