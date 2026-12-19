!< FLUME, the conservative wall fluxes of the sharp immersed-boundary closure, CPU (issue #178 3.6, D4 -> B, E1).
module adam_flume_cpu_silw_kernels
!< FLUME, the conservative wall fluxes of the sharp immersed-boundary closure, CPU (issue #178 3.6, D4 -> B, E1).
!<
!< Under `[solids] closure = silw` the fluid cells' fluxes on the faces they share with solid cells come from the
!< closure's ghost values: high order, but the staircase of those faces lets mass and energy through a wall that is
!< impermeable (a sink of 1.4 % of the stream through 2R on the Mach 3 cylinder, #178 R-4 night). Ding, Shu and Zhang
!< (2020, J. Comput. Phys. 415:109516, sections 2.1 and 2.3; llm-wiki high-order-capturing-schemes, ding-2020) restore
!< the budget by correcting fluxes next to the boundary: at a reflecting wall the mass and energy fluxes, never the
!< momentum (the wall's pressure force is physical), the defect spread over the faces in proportion to their flux
!< magnitudes. Here, per stage and per body b, over the wall faces f (a fluid and a solid cell; owned by the block of
!< the fluid cell; sigma_f = +1 when the fluid cell is the lower one, so sigma_f F_f A_f is the outflow), for the mass
!< and the energy components separately:
!<    R_b = sum_f sigma_f F_f A_f,   S_b = sum_f |F_f| A_f,   F_f <- F_f - sigma_f |F_f| R_b / S_b:
!< the corrected net is R_b - R_b = 0, so the fluid cells' totals change only through the box faces (exactly, to
!< round-off, at every stage and therefore over every SSP step). The caller applies it before the positivity limiter
!< (after it, scaling a face's mass and energy fluxes apart emptied wall cells of the Mach 3 cylinder's impulsive
!< start), and only to bodies not cut by a non-periodic domain face (an open staircase). A one-sided variant (the
!< larger of outflow and inflow scaled down to the smaller, every flux keeping its sign) made the supersonic vortex of
!< the annulus go non-finite after 150 steps at N 64: always the same faces shrunk. Unlike the paper the
!< conserved total is the staircase one, the sum over the fluid cells of q V (the one the flux difference updates), not
!< a cut-cell quadrature. `silw_wall_budget` returns the sums of one rank; the caller reduces them over the ranks and
!< calls `silw_close_wall_fluxes` with the totals. Solid: some phi(s) > 0 (the convention of `adam_ib_object`).
use :: penf, only : I4P, R8P

implicit none
private
public :: silw_wall_budget
public :: silw_close_wall_fluxes
public :: silw_domain_outflow
public :: SILW_BUDGET_VARS

integer(I4P), parameter :: SILW_BUDGET_VARS(2) = [1_I4P, 5_I4P] !< Corrected components: mass, total energy (Euler).

contains
   pure subroutine wall_face(solids, phi_l, phi_r, body, sigma)
   !< The body and the outflow sign of the face between a lower cell (phi_l) and an upper one (phi_r): body 0 unless
   !< exactly one of the two is solid; sigma +1 when the fluid cell is the lower one.
   integer(I4P), intent(in)  :: solids                !< Number of solids.
   real(R8P),    intent(in)  :: phi_l(1:), phi_r(1:) !< Distance functions of the two cells.
   integer(I4P), intent(out) :: body                  !< Body of the solid cell, 0 when not a wall face.
   real(R8P),    intent(out) :: sigma                 !< Outflow sign.
   logical                   :: sl, sr                !< Solid cells.
   integer(I4P)              :: s                     !< Counter.

   sl = any(phi_l(1:solids) > 0._R8P) ; sr = any(phi_r(1:solids) > 0._R8P)
   body = 0_I4P ; sigma = 0._R8P
   if (sl .eqv. sr) return
   do s=1, solids
      if (sr) then
         if (phi_r(s) > 0._R8P) then
            body = s ; sigma = 1._R8P ; return
         endif
      else
         if (phi_l(s) > 0._R8P) then
            body = s ; sigma = -1._R8P ; return
         endif
      endif
   enddo
   endsubroutine wall_face

   pure function face_area(d, is_null, dxyz) result(a)
   !< The area of a face normal to direction d: the product of the other active spacings.
   integer(I4P), intent(in) :: d          !< Direction.
   logical,      intent(in) :: is_null(3) !< Null axes.
   real(R8P),    intent(in) :: dxyz(3)    !< Spacings.
   real(R8P)                :: a          !< Area.
   integer(I4P)             :: e          !< Counter.

   a = 1._R8P
   do e=1, 3
      if (e /= d .and. .not.is_null(e)) a = a * dxyz(e)
   enddo
   endfunction face_area

   pure subroutine add_face(f, sigma, a, sums)
   !< Add a wall face's outflow (R) and magnitude (S), mass and energy, to its body's sums.
   real(R8P), intent(in)    :: f(1:)    !< Face flux.
   real(R8P), intent(in)    :: sigma, a !< Outflow sign, area.
   real(R8P), intent(inout) :: sums(4)  !< [R mass, S mass, R energy, S energy].
   integer(I4P)             :: m        !< Counter.

   do m=1, 2
      sums(2*m-1) = sums(2*m-1) + sigma * f(SILW_BUDGET_VARS(m)) * a
      sums(2*m)   = sums(2*m)   + abs(f(SILW_BUDGET_VARS(m))) * a
   enddo
   endsubroutine add_face

   pure subroutine close_face(f, sigma, sums)
   !< Correct a wall face's mass and energy fluxes by -sigma |F| R / S.
   real(R8P), intent(inout) :: f(1:)   !< Face flux.
   real(R8P), intent(in)    :: sigma   !< Outflow sign.
   real(R8P), intent(in)    :: sums(4) !< The body's totals [R mass, S mass, R energy, S energy].
   integer(I4P)             :: m       !< Counter.

   do m=1, 2
      if (sums(2*m) > 0._R8P) f(SILW_BUDGET_VARS(m)) = f(SILW_BUDGET_VARS(m)) - &
                                                         sigma * abs(f(SILW_BUDGET_VARS(m))) * sums(2*m-1) / sums(2*m)
   enddo
   endsubroutine close_face

   pure subroutine silw_wall_budget(ni, nj, nk, ngc, blocks_number, solids, is_null, dxyz, phi, flx, fly, flz, sums)
   !< The wall budget of one rank: sums(:, s) the net outflow R and the magnitude S of mass, then of energy, through
   !< solid s's wall faces (see the module header).
   integer(I4P), intent(in)  :: ni, nj, nk, ngc                  !< Cells per direction, ghost cells.
   integer(I4P), intent(in)  :: blocks_number                    !< Blocks.
   integer(I4P), intent(in)  :: solids                           !< Number of solids.
   logical,      intent(in)  :: is_null(3)                       !< Null axes.
   real(R8P),    intent(in)  :: dxyz(1:,1:)                      !< Spacings of the blocks.
   real(R8P),    intent(in)  :: phi(1:,1-ngc:,1-ngc:,1-ngc:,1:)  !< Distance functions (solids + 1 slots).
   real(R8P),    intent(in)  :: flx(1:,0:,1:,1:,1:)              !< X-face fluxes.
   real(R8P),    intent(in)  :: fly(1:,1:,0:,1:,1:)              !< Y-face fluxes.
   real(R8P),    intent(in)  :: flz(1:,1:,1:,0:,1:)              !< Z-face fluxes.
   real(R8P),    intent(out) :: sums(1:,1:)                      !< Sums [R mass, S mass, R energy, S energy; solid].
   real(R8P)                 :: sigma, a                         !< Outflow sign, area.
   integer(I4P)              :: b, i, j, k, body                 !< Counters, body.

   sums = 0._R8P
   do b=1, blocks_number
      if (.not.is_null(1)) then
         a = face_area(1_I4P, is_null, dxyz(:,b))
         do k=1, nk
            do j=1, nj
               do i=0, ni
                  call wall_face(solids, phi(:,i,j,k,b), phi(:,i+1,j,k,b), body, sigma)
                  if (body == 0_I4P) cycle
                  if (.not.owned(i, ni, sigma)) cycle
                  call add_face(flx(:,i,j,k,b), sigma, a, sums(:,body))
               enddo
            enddo
         enddo
      endif
      if (.not.is_null(2)) then
         a = face_area(2_I4P, is_null, dxyz(:,b))
         do k=1, nk
            do j=0, nj
               do i=1, ni
                  call wall_face(solids, phi(:,i,j,k,b), phi(:,i,j+1,k,b), body, sigma)
                  if (body == 0_I4P) cycle
                  if (.not.owned(j, nj, sigma)) cycle
                  call add_face(fly(:,i,j,k,b), sigma, a, sums(:,body))
               enddo
            enddo
         enddo
      endif
      if (.not.is_null(3)) then
         a = face_area(3_I4P, is_null, dxyz(:,b))
         do k=0, nk
            do j=1, nj
               do i=1, ni
                  call wall_face(solids, phi(:,i,j,k,b), phi(:,i,j,k+1,b), body, sigma)
                  if (body == 0_I4P) cycle
                  if (.not.owned(k, nk, sigma)) cycle
                  call add_face(flz(:,i,j,k,b), sigma, a, sums(:,body))
               enddo
            enddo
         enddo
      endif
   enddo
   endsubroutine silw_wall_budget

   pure subroutine silw_close_wall_fluxes(ni, nj, nk, ngc, blocks_number, solids, is_null, phi, sums, flx, fly, flz)
   !< Correct the mass and energy fluxes of the wall faces with the bodies' totals over every rank (see the module
   !< header): afterwards the net outflow through each body's wall faces is zero, to round-off.
   integer(I4P), intent(in)    :: ni, nj, nk, ngc                  !< Cells per direction, ghost cells.
   integer(I4P), intent(in)    :: blocks_number                    !< Blocks.
   integer(I4P), intent(in)    :: solids                           !< Number of solids.
   logical,      intent(in)    :: is_null(3)                       !< Null axes.
   real(R8P),    intent(in)    :: phi(1:,1-ngc:,1-ngc:,1-ngc:,1:)  !< Distance functions (solids + 1 slots).
   real(R8P),    intent(in)    :: sums(1:,1:)                      !< Totals [R mass, S mass, R energy, S energy; solid].
   real(R8P),    intent(inout) :: flx(1:,0:,1:,1:,1:)              !< X-face fluxes.
   real(R8P),    intent(inout) :: fly(1:,1:,0:,1:,1:)              !< Y-face fluxes.
   real(R8P),    intent(inout) :: flz(1:,1:,1:,0:,1:)              !< Z-face fluxes.
   real(R8P)                   :: sigma                            !< Outflow sign.
   integer(I4P)                :: b, i, j, k, body                 !< Counters, body.

   do b=1, blocks_number
      if (.not.is_null(1)) then
         do k=1, nk
            do j=1, nj
               do i=0, ni
                  call wall_face(solids, phi(:,i,j,k,b), phi(:,i+1,j,k,b), body, sigma)
                  if (body == 0_I4P) cycle
                  if (.not.owned(i, ni, sigma)) cycle
                  call close_face(flx(:,i,j,k,b), sigma, sums(:,body))
               enddo
            enddo
         enddo
      endif
      if (.not.is_null(2)) then
         do k=1, nk
            do j=0, nj
               do i=1, ni
                  call wall_face(solids, phi(:,i,j,k,b), phi(:,i,j+1,k,b), body, sigma)
                  if (body == 0_I4P) cycle
                  if (.not.owned(j, nj, sigma)) cycle
                  call close_face(fly(:,i,j,k,b), sigma, sums(:,body))
               enddo
            enddo
         enddo
      endif
      if (.not.is_null(3)) then
         do k=0, nk
            do j=1, nj
               do i=1, ni
                  call wall_face(solids, phi(:,i,j,k,b), phi(:,i,j,k+1,b), body, sigma)
                  if (body == 0_I4P) cycle
                  if (.not.owned(k, nk, sigma)) cycle
                  call close_face(flz(:,i,j,k,b), sigma, sums(:,body))
               enddo
            enddo
         enddo
      endif
   enddo
   endsubroutine silw_close_wall_fluxes

   pure subroutine silw_domain_outflow(ni, nj, nk, ngc, blocks_number, ns, is_null, dxyz, on_min, on_max, phi, flx, fly, &
                                       flz, outflow)
   !< The net mass outflow of one rank through the non-periodic domain faces next to fluid cells (issue #178 5.1, the
   !< budget defect D_h): `on_min(d, b)`, `on_max(d, b)` flag the faces of block b on the domain's low and high face of
   !< axis d; the fluid cells are those with phi(ns) <= 0 (ns the all-solids slot).
   integer(I4P), intent(in)  :: ni, nj, nk, ngc                  !< Cells per direction, ghost cells.
   integer(I4P), intent(in)  :: blocks_number                    !< Blocks.
   integer(I4P), intent(in)  :: ns                               !< All-solids slot of phi.
   logical,      intent(in)  :: is_null(3)                       !< Null axes.
   real(R8P),    intent(in)  :: dxyz(1:,1:)                      !< Spacings of the blocks.
   logical,      intent(in)  :: on_min(1:,1:), on_max(1:,1:)     !< Block faces on the domain faces [3, blocks].
   real(R8P),    intent(in)  :: phi(1:,1-ngc:,1-ngc:,1-ngc:,1:)  !< Distance functions.
   real(R8P),    intent(in)  :: flx(1:,0:,1:,1:,1:)              !< X-face fluxes.
   real(R8P),    intent(in)  :: fly(1:,1:,0:,1:,1:)              !< Y-face fluxes.
   real(R8P),    intent(in)  :: flz(1:,1:,1:,0:,1:)              !< Z-face fluxes.
   real(R8P),    intent(out) :: outflow                          !< Net mass outflow (per unit time).
   real(R8P)                 :: a                                !< Face area.
   integer(I4P)              :: b, i, j, k                       !< Counters.

   outflow = 0._R8P
   do b=1, blocks_number
      if (.not.is_null(1)) then
         a = face_area(1_I4P, is_null, dxyz(:,b))
         do k=1, nk
            do j=1, nj
               if (on_min(1,b) .and. phi(ns,1,j,k,b) <= 0._R8P) outflow = outflow - flx(1,0,j,k,b) * a
               if (on_max(1,b) .and. phi(ns,ni,j,k,b) <= 0._R8P) outflow = outflow + flx(1,ni,j,k,b) * a
            enddo
         enddo
      endif
      if (.not.is_null(2)) then
         a = face_area(2_I4P, is_null, dxyz(:,b))
         do k=1, nk
            do i=1, ni
               if (on_min(2,b) .and. phi(ns,i,1,k,b) <= 0._R8P) outflow = outflow - fly(1,i,0,k,b) * a
               if (on_max(2,b) .and. phi(ns,i,nj,k,b) <= 0._R8P) outflow = outflow + fly(1,i,nj,k,b) * a
            enddo
         enddo
      endif
      if (.not.is_null(3)) then
         a = face_area(3_I4P, is_null, dxyz(:,b))
         do j=1, nj
            do i=1, ni
               if (on_min(3,b) .and. phi(ns,i,j,1,b) <= 0._R8P) outflow = outflow - flz(1,i,j,0,b) * a
               if (on_max(3,b) .and. phi(ns,i,j,nk,b) <= 0._R8P) outflow = outflow + flz(1,i,j,nk,b) * a
            enddo
         enddo
      endif
   enddo
   endsubroutine silw_domain_outflow

   pure function owned(l, n, sigma) result(yes)
   !< The block owns face l (between cells l and l+1 of 1..n) when its fluid cell is interior: the lower cell l >= 1
   !< (sigma +1) or the upper cell l + 1 <= n (sigma -1). A face on a block face is then counted once, by the block of
   !< its fluid cell (the other block holds the solid cell, whose update the closure overwrites).
   integer(I4P), intent(in) :: l, n  !< Face index, cells.
   real(R8P),    intent(in) :: sigma !< Outflow sign.
   logical                  :: yes   !< Owned.

   if (sigma > 0._R8P) then
      yes = l >= 1_I4P
   else
      yes = l + 1_I4P <= n
   endif
   endfunction owned
endmodule adam_flume_cpu_silw_kernels
