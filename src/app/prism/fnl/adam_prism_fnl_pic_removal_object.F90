!< PRISM FNL: the removal of the particles at the planes in front of the PML faces (outflow phase R1s, experimental).
!<
!< The device part (count on the device, removal through the host, correction of the fields on the blocks); the separable
!< solve is prism_pic_removal_slab_object, shared with the CPU backend. Per step with removals:
!<+ the particles beyond a plane are counted on the device; only then they go through the host (pic%remove_at_planes,
!<  the fates included) and back, as remove_absorbed_dev;
!<+ the removed charge is the end-of-step charge minus that of the particles left (deposited again by the caller);
!<+ it is solved in slabs (the slab object), and D and the auxiliary fields fed by D are corrected on the blocks.
!< Timings (MPI_WTIME after device synchronization) are accumulated for the report.
#include "fundal.H"

module adam_prism_fnl_pic_removal_object

use :: adam_common_library
use :: adam_fnl_library
use :: adam_prism_common_library
use :: adam_prism_fnl_pic_object
use :: adam_prism_fnl_pml_object
use :: adam_prism_pic_removal_slab_object, only : prism_pic_removal_slab_object
use :: fundal
use :: mpi
use :: penf

implicit none
private
public :: prism_fnl_pic_removal_object

type, extends(prism_pic_removal_slab_object) :: prism_fnl_pic_removal_object
   !< Removal at the PML planes on the device.
   contains
      procedure, pass(self) :: count_candidates
      procedure, pass(self) :: save_charge
      procedure, pass(self) :: remove_particles
      procedure, pass(self) :: solve_and_correct
endtype prism_fnl_pic_removal_object

contains
   function count_candidates(self, pic_fnl, pic) result(candidates)
   !< Particles on or beyond the plane of a face with a plane (all ranks): a superset of the removed ones (the fates are
   !< read on the host), zero on the steps without removals, so the particles stay on the device then.
   class(prism_fnl_pic_removal_object), intent(in) :: self
   type(prism_fnl_pic_object),          intent(in) :: pic_fnl
   type(prism_pic_object),              intent(in) :: pic
   integer(I4P)                                    :: candidates
   real(R8P), pointer :: q_pic_gpu(:,:)
   real(R8P)          :: wl1, wl2, wl3, wh1, wh2, wh3
   logical            :: pl1, pl2, pl3, ph1, ph2, ph3
   integer(I4P)       :: p, np, local

   local = 0_I4P
   np = pic_fnl%particle_number
   if (np > 0_I4P) then
      q_pic_gpu => pic_fnl%q_pic_gpu
      pl1 = pic%bc%has_plane(1) ; ph1 = pic%bc%has_plane(2) ; pl2 = pic%bc%has_plane(3)
      ph2 = pic%bc%has_plane(4) ; pl3 = pic%bc%has_plane(5) ; ph3 = pic%bc%has_plane(6)
      wl1 = pic%bc%wall_x(1) ; wh1 = pic%bc%wall_x(2) ; wl2 = pic%bc%wall_x(3)
      wh2 = pic%bc%wall_x(4) ; wl3 = pic%bc%wall_x(5) ; wh3 = pic%bc%wall_x(6)
      !$acc parallel loop independent DEVICEVAR(q_pic_gpu) firstprivate(wl1,wl2,wl3,wh1,wh2,wh3,pl1,pl2,pl3,ph1,ph2,ph3) &
      !$acc& reduction(+:local)
      !$omp OMPLOOP DEVICEPTR(q_pic_gpu) firstprivate(wl1,wl2,wl3,wh1,wh2,wh3,pl1,pl2,pl3,ph1,ph2,ph3) reduction(+:local)
      do p=1, np
         if ((pl1 .and. q_pic_gpu(p,1) <= wl1) .or. (ph1 .and. q_pic_gpu(p,1) >= wh1) .or. &
             (pl2 .and. q_pic_gpu(p,2) <= wl2) .or. (ph2 .and. q_pic_gpu(p,2) >= wh2) .or. &
             (pl3 .and. q_pic_gpu(p,3) <= wl3) .or. (ph3 .and. q_pic_gpu(p,3) >= wh3)) local = local + 1_I4P
      enddo
   endif
   call MPI_ALLREDUCE(local, candidates, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   endfunction count_candidates

   subroutine save_charge(self, q_gpu, ngc, nv, ni, nj, nk)
   !< Keep the end-of-step charge (interior cells) before the removal.
   class(prism_fnl_pic_removal_object), intent(inout) :: self
   integer(I4P), intent(in) :: ngc, nv, ni, nj, nk
   real(R8P),    intent(in) :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P), pointer :: rho_old(:,:,:,:)
   integer(I4P)       :: b, i, j, k, nb

   rho_old => self%rho_old ; nb = size(rho_old, 1)
   !$acc parallel loop gang vector collapse(4) independent DEVICEVAR(q_gpu, rho_old)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu, rho_old)
   do k=1, nk
      do j=1, nj
         do i=1, ni
            do b=1, nb
               rho_old(b,i,j,k) = q_gpu(b,i,j,k,nv)
            enddo
         enddo
      enddo
   enddo
   endsubroutine save_charge

   subroutine remove_particles(self, pic_fnl, pic, q_pic, field_fnl, field, grid, removed_all)
   !< The particles removed at the planes (host predicate, fates included), through the host and back (as
   !< remove_absorbed_dev); the caller deposits the charge again.
   class(prism_fnl_pic_removal_object), intent(inout)         :: self
   type(prism_fnl_pic_object),          intent(inout)         :: pic_fnl
   type(prism_pic_object),              intent(inout)         :: pic
   real(R8P),                           intent(inout), target :: q_pic(1:,1:)
   type(field_fnl_object),              intent(in)            :: field_fnl
   type(field_object),                  intent(in)            :: field
   type(grid_object),                   intent(in)            :: grid
   integer(I4P),                        intent(out)           :: removed_all
   integer(I4P)                                               :: removed

   removed = 0_I4P
   if (pic_fnl%particle_number > 0_I4P) then
      call pic_fnl%copy_q_pic_gpu_cpu(q_pic=q_pic)
      pic%particle_number = pic_fnl%particle_number
      call pic%remove_at_planes(q_pic=q_pic, removed=removed)
      if (removed > 0_I4P) then
         call dev_memcpy_to_device(bb=pic_fnl%db2_q_pic, tb=pic_fnl%hb2_q_pic, dst=pic_fnl%q_pic_gpu, src=q_pic, &
                                   buf=pic_fnl%buf_q_pic_R8P)
         pic_fnl%particle_number = pic%particle_number
      endif
   endif
   call MPI_ALLREDUCE(removed, removed_all, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   if (removed_all > 0_I4P) &
      call pic_fnl%particle_cartesian_grid_index_dev(field_fnl=field_fnl, field=field, grid=grid, q_pic_gpu=pic_fnl%q_pic_gpu)
   self%removed = self%removed + removed_all
   endsubroutine remove_particles

   subroutine solve_and_correct(self, q_gpu, ngc, nv, ni, nj, nk, pml_fnl, inv_eps_scale, t_solve, gauss_rho)
   !< The removed charge (rho_old - q(nv)) solved in slabs (see the module header), D -= D_c (D_c,d = -h_d D_d phi) and the
   !< auxiliary fields fed by D of every face += c D_n(h_t D_t phi) (their static part removed).
   class(prism_fnl_pic_removal_object), intent(inout) :: self
   integer(I4P), intent(in)    :: ngc, nv, ni, nj, nk
   real(R8P),    intent(inout) :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   type(prism_fnl_pml_object), intent(in) :: pml_fnl
   real(R8P),    intent(in)    :: inv_eps_scale
   real(R8P),    intent(out)   :: t_solve   !< Seconds of the solve (exchanges, transforms, derivatives).
   real(R8P),    intent(out)   :: gauss_rho !< max|rho_removed| (all ranks).
   real(R8P), pointer :: rho_old(:,:,:,:), bo(:,:,:,:,:), h1(:), h2(:), h3(:)
   integer(I4P), pointer :: off(:,:)
   integer(I4P) :: b, i, j, k, nb
   real(R8P)    :: rmax, rloc

   rho_old => self%rho_old ; bo => self%bo ; off => self%off
   h1 => self%h1 ; h2 => self%h2 ; h3 => self%h3
   nb = size(rho_old, 1)
   ! the removed charge on the blocks
   rloc = 0._R8P
   !$acc parallel loop gang vector collapse(4) independent DEVICEVAR(q_gpu, rho_old) reduction(max:rloc)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu, rho_old) reduction(max:rloc)
   do k=1, nk
      do j=1, nj
         do i=1, ni
            do b=1, nb
               rho_old(b,i,j,k) = rho_old(b,i,j,k) - q_gpu(b,i,j,k,nv)
               rloc = max(rloc, abs(rho_old(b,i,j,k)))
            enddo
         enddo
      enddo
   enddo
   call MPI_ALLREDUCE(rloc, rmax, 1, MPI_REAL8, MPI_MAX, MPI_COMM_WORLD, mpih%error)
   gauss_rho = rmax
   call self%solve(t_solve=t_solve)
   ! D -= D_c
   !$acc parallel loop gang vector collapse(4) independent DEVICEVAR(q_gpu, bo, h1, h2, h3, off)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu, bo, h1, h2, h3, off)
   do k=1, nk
      do j=1, nj
         do i=1, ni
            do b=1, nb
               q_gpu(b,i,j,k,VAR_DX) = q_gpu(b,i,j,k,VAR_DX) + h1(off(b,1)+i) * bo(b,i,j,k,1)
               q_gpu(b,i,j,k,VAR_DY) = q_gpu(b,i,j,k,VAR_DY) + h2(off(b,2)+j) * bo(b,i,j,k,2)
               q_gpu(b,i,j,k,VAR_DZ) = q_gpu(b,i,j,k,VAR_DZ) + h3(off(b,3)+k) * bo(b,i,j,k,3)
            enddo
         enddo
      enddo
   enddo
   ! the auxiliary fields fed by D: x faces q_face(1) <- D_x(DY), (2) <- D_x(DZ); y: D_y(DX), D_y(DZ); z: D_z(DX), D_z(DY)
   if (associated(pml_fnl%q_pml_x_m_gpu)) call face_x(pml_fnl%q_pml_x_m_gpu, pml_fnl%blocks_x_m_gpu, pml_fnl%start_x_m_gpu, &
                                                      pml_fnl%cells_x_m_gpu, off)
   if (associated(pml_fnl%q_pml_x_p_gpu)) call face_x(pml_fnl%q_pml_x_p_gpu, pml_fnl%blocks_x_p_gpu, pml_fnl%start_x_p_gpu, &
                                                      pml_fnl%cells_x_p_gpu, off)
   if (associated(pml_fnl%q_pml_y_m_gpu)) call face_y(pml_fnl%q_pml_y_m_gpu, pml_fnl%blocks_y_m_gpu, pml_fnl%start_y_m_gpu, &
                                                      pml_fnl%cells_y_m_gpu, off)
   if (associated(pml_fnl%q_pml_y_p_gpu)) call face_y(pml_fnl%q_pml_y_p_gpu, pml_fnl%blocks_y_p_gpu, pml_fnl%start_y_p_gpu, &
                                                      pml_fnl%cells_y_p_gpu, off)
   if (associated(pml_fnl%q_pml_z_m_gpu)) call face_z(pml_fnl%q_pml_z_m_gpu, pml_fnl%blocks_z_m_gpu, pml_fnl%start_z_m_gpu, &
                                                      pml_fnl%cells_z_m_gpu, off)
   if (associated(pml_fnl%q_pml_z_p_gpu)) call face_z(pml_fnl%q_pml_z_p_gpu, pml_fnl%blocks_z_p_gpu, pml_fnl%start_z_p_gpu, &
                                                      pml_fnl%cells_z_p_gpu, off)
   contains
      subroutine face_x(qf, blocks, start, cells, off)
      real(R8P),    intent(inout) :: qf(:,:,:,:,:)   ! [lid, li, j, k, var]
      integer(I4P), intent(in)    :: blocks(:), start(:), cells(:), off(:,:)
      real(R8P), pointer :: c1(:), h2(:), h3(:), bo(:,:,:,:,:)
      integer(I4P) :: lid, li, j, k, b, il, ig, jg, kg
      c1 => self%c1 ; h2 => self%h2 ; h3 => self%h3 ; bo => self%bo
      !$acc parallel loop gang vector collapse(4) independent DEVICEVAR(qf, blocks, start, cells, c1, h2, h3, bo, off) &
      !$acc& firstprivate(inv_eps_scale) private(b, il, ig, jg, kg)
      !$omp OMPLOOP collapse(4) DEVICEPTR(qf, blocks, start, cells, c1, h2, h3, bo, off) firstprivate(inv_eps_scale) &
      !$omp& private(b, il, ig, jg, kg)
      do k=1, nk
         do j=1, nj
            do li=1, ubound(qf, dim=2)
               do lid=1, size(blocks)
                  if (li <= cells(lid)) then
                     b = blocks(lid) ; il = start(lid) + li - 1_I4P
                     ig = off(b,1) + il ; jg = off(b,2) + j ; kg = off(b,3) + k
                     qf(lid,li,j,k,1) = qf(lid,li,j,k,1) + c1(ig) * h2(jg) * bo(b,il,j,k,4) * inv_eps_scale
                     qf(lid,li,j,k,2) = qf(lid,li,j,k,2) + c1(ig) * h3(kg) * bo(b,il,j,k,5) * inv_eps_scale
                  endif
               enddo
            enddo
         enddo
      enddo
      endsubroutine face_x

      subroutine face_y(qf, blocks, start, cells, off)
      real(R8P),    intent(inout) :: qf(:,:,:,:,:)   ! [lid, i, lj, k, var]
      integer(I4P), intent(in)    :: blocks(:), start(:), cells(:), off(:,:)
      real(R8P), pointer :: c2(:), h1(:), h3(:), bo(:,:,:,:,:)
      integer(I4P) :: lid, lj, i, k, b, jl, ig, jg, kg
      c2 => self%c2 ; h1 => self%h1 ; h3 => self%h3 ; bo => self%bo
      !$acc parallel loop gang vector collapse(4) independent DEVICEVAR(qf, blocks, start, cells, c2, h1, h3, bo, off) &
      !$acc& firstprivate(inv_eps_scale) private(b, jl, ig, jg, kg)
      !$omp OMPLOOP collapse(4) DEVICEPTR(qf, blocks, start, cells, c2, h1, h3, bo, off) firstprivate(inv_eps_scale) &
      !$omp& private(b, jl, ig, jg, kg)
      do k=1, nk
         do lj=1, ubound(qf, dim=3)
            do i=1, ni
               do lid=1, size(blocks)
                  if (lj <= cells(lid)) then
                     b = blocks(lid) ; jl = start(lid) + lj - 1_I4P
                     ig = off(b,1) + i ; jg = off(b,2) + jl ; kg = off(b,3) + k
                     qf(lid,i,lj,k,1) = qf(lid,i,lj,k,1) + c2(jg) * h1(ig) * bo(b,i,jl,k,4) * inv_eps_scale
                     qf(lid,i,lj,k,2) = qf(lid,i,lj,k,2) + c2(jg) * h3(kg) * bo(b,i,jl,k,6) * inv_eps_scale
                  endif
               enddo
            enddo
         enddo
      enddo
      endsubroutine face_y

      subroutine face_z(qf, blocks, start, cells, off)
      real(R8P),    intent(inout) :: qf(:,:,:,:,:)   ! [lid, i, j, lk, var]
      integer(I4P), intent(in)    :: blocks(:), start(:), cells(:), off(:,:)
      real(R8P), pointer :: c3(:), h1(:), h2(:), bo(:,:,:,:,:)
      integer(I4P) :: lid, lk, i, j, b, kl, ig, jg, kg
      c3 => self%c3 ; h1 => self%h1 ; h2 => self%h2 ; bo => self%bo
      !$acc parallel loop gang vector collapse(4) independent DEVICEVAR(qf, blocks, start, cells, c3, h1, h2, bo, off) &
      !$acc& firstprivate(inv_eps_scale) private(b, kl, ig, jg, kg)
      !$omp OMPLOOP collapse(4) DEVICEPTR(qf, blocks, start, cells, c3, h1, h2, bo, off) firstprivate(inv_eps_scale) &
      !$omp& private(b, kl, ig, jg, kg)
      do lk=1, ubound(qf, dim=4)
         do j=1, nj
            do i=1, ni
               do lid=1, size(blocks)
                  if (lk <= cells(lid)) then
                     b = blocks(lid) ; kl = start(lid) + lk - 1_I4P
                     ig = off(b,1) + i ; jg = off(b,2) + j ; kg = off(b,3) + kl
                     qf(lid,i,j,lk,1) = qf(lid,i,j,lk,1) + c3(kg) * h1(ig) * bo(b,i,j,kl,5) * inv_eps_scale
                     qf(lid,i,j,lk,2) = qf(lid,i,j,lk,2) + c3(kg) * h2(jg) * bo(b,i,j,kl,6) * inv_eps_scale
                  endif
               enddo
            enddo
         enddo
      enddo
      endsubroutine face_z
   endsubroutine solve_and_correct
endmodule adam_prism_fnl_pic_removal_object
