!< PRISM FNL: the removal of the particles at the planes in front of the PML faces (outflow phase R1s, experimental).
!<
!< The device part (removal of the particles, correction of the fields on the blocks); the separable
!< solve is prism_pic_removal_slab_object, shared with the CPU backend. Per step with removals:
!<+ the particles absorbed at the planes are counted on the device, their fates included; only their indexes and charges
!<  go to the host (ascending order, the compaction of the CPU backend), the particles are moved on the device;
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
use :: adam_prism_pic_bc_object, only : wall_fold_mask
use :: adam_prism_pic_removal_slab_object, only : prism_pic_removal_slab_object
use :: fundal
use :: mpi
use :: penf

implicit none
private
public :: prism_fnl_pic_removal_object

type, extends(prism_pic_removal_slab_object) :: prism_fnl_pic_removal_object
   !< Removal at the PML planes on the device.
   integer(I4P), pointer, contiguous :: index_gpu(:) => null()  !< Indexes of the removed particles, then the moves.
   real(R8P),    pointer, contiguous :: charge_gpu(:) => null() !< Charges of the removed particles.
   real(R8P),    pointer             :: q_rem_gpu(:,:) => null()  !< Magnetic part: the removed particles [capacity, variable].
   integer(I4P), pointer             :: nl_rem_gpu(:,:) => null() !< Magnetic part: their particle-cell map.
   real(R8P),    pointer             :: rho_keep(:,:,:,:) => null() !< Magnetic part: the charge slot, ghosts included.
   integer(I4P)                      :: capacity_rem = 0_I4P    !< Particles the two arrays hold.
   integer(I4P)                      :: capacity = 0_I4P        !< Removed particles the two arrays hold.
   integer(I4P)                      :: removing = 0_I4P        !< Particles of this rank removed in this step.
   contains
      procedure, pass(self) :: count_removed
      procedure, pass(self) :: save_charge
      procedure, pass(self) :: remove_particles
      procedure, pass(self) :: solve_and_correct
      procedure, pass(self) :: static_start
      procedure, pass(self) :: moving_start    !< t0: the current's field and the first order in v/c of the layers.
      procedure, pass(self) :: stash_removed
      procedure, pass(self) :: swap_charge_slot
      procedure, pass(self) :: weigh_velocity
      procedure, pass(self) :: correct_magnetic
      procedure, pass(self) :: weigh_single
      procedure, pass(self) :: removed_velocities
endtype prism_fnl_pic_removal_object

contains
   function count_removed(self, pic_fnl, pic) result(removed_all)
   !< Particles absorbed at the planes of the PML faces (all ranks): prism_pic_bc_object%removed_at_plane on the device.
   class(prism_fnl_pic_removal_object), intent(inout) :: self
   type(prism_fnl_pic_object),          intent(in)    :: pic_fnl
   type(prism_pic_object),              intent(in)    :: pic
   integer(I4P)                                       :: removed_all
   real(R8P), pointer :: q_pic_gpu(:,:)
   real(R8P)          :: wl1, wl2, wl3, wh1, wh2, wh3
   integer(I4P)       :: p, np, local, planes, folds, wsel, frefl, srefl

   local = 0_I4P
   np = pic_fnl%particle_number
   if (np > 0_I4P .and. pic%bc%absorb_at_plane) then
      q_pic_gpu => pic_fnl%q_pic_gpu
      call plane_data(pic=pic, planes=planes, folds=folds, wsel=wsel, frefl=frefl, srefl=srefl, wl1=wl1, wh1=wh1, &
                      wl2=wl2, wh2=wh2, wl3=wl3, wh3=wh3)
      !$acc parallel loop independent DEVICEVAR(q_pic_gpu) reduction(+:local) &
      !$acc& firstprivate(planes,folds,wsel,frefl,srefl,wl1,wl2,wl3,wh1,wh2,wh3)
      !$omp OMPLOOP DEVICEPTR(q_pic_gpu) reduction(+:local) &
      !$omp& firstprivate(planes,folds,wsel,frefl,srefl,wl1,wl2,wl3,wh1,wh2,wh3)
      do p=1, np
         local = local + removed_at_plane_dev(q_pic_gpu(p,1), q_pic_gpu(p,2), q_pic_gpu(p,3), q_pic_gpu(p,7), &
                                              q_pic_gpu(p,PIC_VAR_WALL), planes, folds, wsel, frefl, srefl,   &
                                              wl1, wh1, wl2, wh2, wl3, wh3)
      enddo
   endif
   self%removing = local
   call MPI_ALLREDUCE(local, removed_all, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   endfunction count_removed

   subroutine plane_data(pic, planes, folds, wsel, frefl, srefl, wl1, wh1, wl2, wh2, wl3, wh3)
   !< The planes and the wall data of removed_at_plane_dev as scalars.
   type(prism_pic_object), intent(in)  :: pic
   integer(I4P),           intent(out) :: planes !< Faces with a plane (bit f-1).
   integer(I4P),           intent(out) :: folds  !< Those whose wall may reflect.
   integer(I4P),           intent(out) :: wsel, frefl, srefl
   real(R8P),              intent(out) :: wl1, wh1, wl2, wh2, wl3, wh3
   integer(I4P)                        :: f

   planes = 0_I4P ; folds = 0_I4P
   do f=1, 6
      if (.not.pic%bc%has_plane(f)) cycle
      planes = ibset(planes, f-1_I4P)
      if (pic%bc%may_reflect(f)) folds = ibset(folds, f-1_I4P)
   enddo
   wsel = pic%bc%wall_selector ; frefl = pic%bc%face_reflects ; srefl = pic%bc%species_reflects
   wl1 = pic%bc%wall_x(1) ; wh1 = pic%bc%wall_x(2) ; wl2 = pic%bc%wall_x(3)
   wh2 = pic%bc%wall_x(4) ; wl3 = pic%bc%wall_x(5) ; wh3 = pic%bc%wall_x(6)
   endsubroutine plane_data

   pure function removed_at_plane_dev(x1, x2, x3, charge, marker, planes, folds, wsel, frefl, srefl, &
                                      wl1, wh1, wl2, wh2, wl3, wh3) result(removed)
   !< 1 if a particle is on or beyond the plane of a PML face that does not reflect it, else 0 (host rule:
   !< prism_pic_bc_object%removed_at_plane).
   !$acc routine seq
   !$omp declare target
   real(R8P),    intent(in), value :: x1, x2, x3, charge, marker
   integer(I4P), intent(in), value :: planes, folds, wsel, frefl, srefl
   real(R8P),    intent(in), value :: wl1, wh1, wl2, wh2, wl3, wh3
   integer(I4P)                    :: removed
   integer(I4P)                    :: beyond

   removed = 0_I4P
   beyond = 0_I4P
   if (x1 <= wl1) beyond = ibset(beyond, 0)
   if (x1 >= wh1) beyond = ibset(beyond, 1)
   if (x2 <= wl2) beyond = ibset(beyond, 2)
   if (x2 >= wh2) beyond = ibset(beyond, 3)
   if (x3 <= wl3) beyond = ibset(beyond, 4)
   if (x3 >= wh3) beyond = ibset(beyond, 5)
   beyond = iand(beyond, planes)
   if (beyond == 0_I4P) return
   if (folds /= 0_I4P) beyond = iand(beyond, not(wall_fold_mask(wsel, charge, marker, folds, frefl, srefl)))
   if (beyond /= 0_I4P) removed = 1_I4P
   endfunction removed_at_plane_dev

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

   subroutine remove_particles(self, pic_fnl, pic, removed_all)
   !< Remove the particles counted by count_removed: their indexes (sorted) and charges go to the host, the holes are
   !< filled on the device by the moves of the CPU backend (compaction_moves, the same order of the particles left), the
   !< free slots are zeroed. The caller deposits the charge again.
   class(prism_fnl_pic_removal_object), intent(inout) :: self
   type(prism_fnl_pic_object),          intent(inout) :: pic_fnl
   type(prism_pic_object),              intent(inout) :: pic
   integer(I4P),                        intent(in)    :: removed_all
   integer(I4P), allocatable                          :: departed(:), moves(:,:)
   real(R8P),    allocatable                          :: charge(:)
   real(R8P),    pointer                              :: q_pic_gpu(:,:), charge_gpu(:)
   integer(I4P), pointer                              :: index_gpu(:)
   real(R8P)                                          :: wl1, wl2, wl3, wh1, wh2, wh3
   integer(I4P)                                       :: p, k, v, np, m, last, n_moves, ierr
   integer(I4P)                                       :: planes, folds, wsel, frefl, srefl

   np = pic_fnl%particle_number ; m = self%removing
   if (m > 0_I4P) then
      if (m > self%capacity) then
         if (associated(self%index_gpu))  call dev_free(self%index_gpu, mydev)
         if (associated(self%charge_gpu)) call dev_free(self%charge_gpu, mydev)
         nullify(self%index_gpu, self%charge_gpu)
         self%capacity = max(1024_I4P, 2_I4P*m)
         call dev_alloc(fptr_dev=self%index_gpu, ubounds=[2*self%capacity], lbounds=[1], ierr=ierr)
         if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: index allocation failed')
         call dev_alloc(fptr_dev=self%charge_gpu, ubounds=[self%capacity], lbounds=[1], ierr=ierr)
         if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: charge allocation failed')
      endif
      q_pic_gpu => pic_fnl%q_pic_gpu ; index_gpu => self%index_gpu ; charge_gpu => self%charge_gpu
      call plane_data(pic=pic, planes=planes, folds=folds, wsel=wsel, frefl=frefl, srefl=srefl, wl1=wl1, wh1=wh1, &
                      wl2=wl2, wh2=wh2, wl3=wl3, wh3=wh3)
      ! the indexes, in any order (sorted on the host)
      last = 0_I4P
      !$acc parallel loop independent DEVICEVAR(q_pic_gpu, index_gpu) copy(last) private(k) &
      !$acc& firstprivate(planes,folds,wsel,frefl,srefl,wl1,wl2,wl3,wh1,wh2,wh3)
      !$omp OMPLOOP DEVICEPTR(q_pic_gpu, index_gpu) map(tofrom:last) private(k) &
      !$omp& firstprivate(planes,folds,wsel,frefl,srefl,wl1,wl2,wl3,wh1,wh2,wh3)
      do p=1, np
         if (removed_at_plane_dev(q_pic_gpu(p,1), q_pic_gpu(p,2), q_pic_gpu(p,3), q_pic_gpu(p,7), &
                                  q_pic_gpu(p,PIC_VAR_WALL), planes, folds, wsel, frefl, srefl,   &
                                  wl1, wh1, wl2, wh2, wl3, wh3) == 1_I4P) then
            !$acc atomic capture
            !$omp atomic capture
            last = last + 1_I4P
            k = last
            !$acc end atomic
            !$omp end atomic
            index_gpu(k) = p
         endif
      enddo
      if (last /= m) call mpih%error_stop(msg=': pic removal: the removed particles changed since their count')
      allocate(departed(m), charge(m))
      call dev_memcpy_from_device(dst=departed, src=self%index_gpu(1:m))
      call sort_ascending(departed)
      call dev_memcpy_to_device(dst=self%index_gpu(1:m), src=departed)
      !$acc parallel loop independent DEVICEVAR(q_pic_gpu, index_gpu, charge_gpu)
      !$omp OMPLOOP DEVICEPTR(q_pic_gpu, index_gpu, charge_gpu)
      do k=1, m
         charge_gpu(k) = q_pic_gpu(index_gpu(k),7)
      enddo
      call dev_memcpy_from_device(dst=charge, src=self%charge_gpu(1:m))
      if (pic%bc%removal_magnetic) call self%stash_removed(q_pic_gpu=q_pic_gpu, m=m)
      do k=1, m
         pic%bc%absorbed_charge = pic%bc%absorbed_charge + charge(k)
      enddo
      pic%bc%absorbed_number = pic%bc%absorbed_number + m
      ! the holes filled with the last particles left, the free slots zeroed
      call compaction_moves(particle_number=np, departed=departed, moves=moves, n_moves=n_moves)
      if (n_moves > 0_I4P) then
         call dev_memcpy_to_device(dst=self%index_gpu(1:2*n_moves), src=reshape(moves(:,1:n_moves), [2*n_moves]))
         !$acc parallel loop independent collapse(2) DEVICEVAR(index_gpu, q_pic_gpu)
         !$omp OMPLOOP collapse(2) DEVICEPTR(index_gpu, q_pic_gpu)
         do v=1, PIC_VARIABLES_NUMBER
            do k=1, n_moves
               q_pic_gpu(index_gpu(2*k),v) = q_pic_gpu(index_gpu(2*k-1),v)
            enddo
         enddo
      endif
      !$acc parallel loop independent collapse(2) DEVICEVAR(q_pic_gpu)
      !$omp OMPLOOP collapse(2) DEVICEPTR(q_pic_gpu)
      do v=1, PIC_VARIABLES_NUMBER
         do p=np-m+1, np
            q_pic_gpu(p,v) = 0._R8P
         enddo
      enddo
      pic_fnl%particle_number = np - m
   endif
   if (pic%bc%removal_magnetic .and. m == 0_I4P) call self%stash_removed(q_pic_gpu=pic_fnl%q_pic_gpu, m=0_I4P)
   pic%particle_number = pic_fnl%particle_number
   self%removed = self%removed + removed_all
   endsubroutine remove_particles

   pure subroutine sort_ascending(a)
   !< Ascending heapsort.
   integer(I4P), intent(inout) :: a(:)
   integer(I4P)                :: n, i, x

   n = size(a)
   do i=n/2, 1, -1
      call sift(i, n)
   enddo
   do i=n, 2, -1
      x = a(1) ; a(1) = a(i) ; a(i) = x
      call sift(1, i-1)
   enddo
   contains
      pure subroutine sift(first, last)
      integer(I4P), intent(in) :: first, last
      integer(I4P)             :: root, child, y

      root = first ; y = a(root)
      do
         child = 2*root
         if (child > last) exit
         if (child < last) then
            if (a(child+1) > a(child)) child = child + 1
         endif
         if (y >= a(child)) exit
         a(root) = a(child) ; root = child
      enddo
      a(root) = y
      endsubroutine sift
   endsubroutine sort_ascending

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

   subroutine static_start(self, q_gpu, ngc, nv, ni, nj, nk, pml_fnl, inv_eps_scale, t_solve, rho_max)
   !< [PIC] pml_static_t0: the static equilibrium of the CFS layers with the charge in q(nv) added to D and to the auxiliary
   !< fields fed by D: what solve_and_correct takes away for a removed charge, put in for all of it (removed 0 - q(nv)).
   class(prism_fnl_pic_removal_object), intent(inout) :: self
   integer(I4P), intent(in)    :: ngc, nv, ni, nj, nk
   real(R8P),    intent(inout) :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   type(prism_fnl_pml_object), intent(in) :: pml_fnl
   real(R8P),    intent(in)    :: inv_eps_scale
   real(R8P),    intent(out)   :: t_solve !< Seconds of the solve.
   real(R8P),    intent(out)   :: rho_max !< max|rho| (all ranks).
   real(R8P), pointer :: rho_old(:,:,:,:)
   integer(I4P)       :: b, i, j, k, nb

   rho_old => self%rho_old ; nb = size(rho_old, 1)
   !$acc parallel loop gang vector collapse(4) independent DEVICEVAR(rho_old)
   !$omp OMPLOOP collapse(4) DEVICEPTR(rho_old)
   do k=1, nk
      do j=1, nj
         do i=1, ni
            do b=1, nb
               rho_old(b,i,j,k) = 0._R8P
            enddo
         enddo
      enddo
   enddo
   call self%solve_and_correct(q_gpu=q_gpu, ngc=ngc, nv=nv, ni=ni, nj=nj, nk=nk, pml_fnl=pml_fnl, &
                               inv_eps_scale=inv_eps_scale, t_solve=t_solve, gauss_rho=rho_max)
   endsubroutine static_start

   subroutine moving_start(self, q_gpu, ngc, ni, nj, nk, var_J, pml_fnl, inv_eps_scale, mu, t_solve)
   !< [PIC] pml_static_t0, after static_start: the magnetic field of the current in q(var_J:var_J+2), the part of D that the
   !< layers add at first order in v/c and the auxiliary fields of both (prism_pic_removal_slab_object).
   class(prism_fnl_pic_removal_object), intent(inout) :: self
   integer(I4P), intent(in)    :: ngc, ni, nj, nk, var_J
   real(R8P),    intent(inout) :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   type(prism_fnl_pml_object), intent(in) :: pml_fnl
   real(R8P),    intent(in)    :: inv_eps_scale, mu
   real(R8P),    intent(out)   :: t_solve !< Seconds of the solves.
   real(R8P), pointer :: rho_old(:,:,:,:)
   integer(I4P)       :: b, i, j, k, d, v, nb

   rho_old => self%rho_old ; nb = size(rho_old, 1) ; t_solve = 0._R8P
   call self%start_open
   do d=1, 3
      v = var_J + d - 1_I4P
      !$acc parallel loop gang vector collapse(4) independent DEVICEVAR(q_gpu, rho_old) firstprivate(v)
      !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu, rho_old) firstprivate(v)
      do k=1, nk
         do j=1, nj
            do i=1, ni
               do b=1, nb
                  rho_old(b,i,j,k) = q_gpu(b,i,j,k,v)
               enddo
            enddo
         enddo
      enddo
      call self%start_current(axis=d, mu=mu, t_solve=t_solve)
   enddo
   call self%start_magnetic
   call add_start(var=VAR_BX, aux=2_I4P, scale=1._R8P/mu)
   call self%start_electric(t_solve=t_solve)
   call add_start(var=VAR_DX, aux=0_I4P, scale=inv_eps_scale)
   call self%start_close
   contains
      subroutine add_start(var, aux, scale)
      !< q(var:var+2) += sw(1:3) and the auxiliary fields aux+1, aux+2 of every face += scale sw(4:9).
      integer(I4P), intent(in) :: var   !< First component of the field.
      integer(I4P), intent(in) :: aux   !< Auxiliary fields before those of the field (0: fed by D, 2: by B).
      real(R8P),    intent(in) :: scale !< D to E, B to H.
      real(R8P), pointer :: sw(:,:,:,:,:)
      integer(I4P)       :: b, i, j, k, m

      sw => self%sw
      !$acc parallel loop gang vector collapse(5) independent DEVICEVAR(q_gpu, sw) firstprivate(var)
      !$omp OMPLOOP collapse(5) DEVICEPTR(q_gpu, sw) firstprivate(var)
      do m=1, 3
         do k=1, nk
            do j=1, nj
               do i=1, ni
                  do b=1, nb
                     q_gpu(b,i,j,k,var+m-1) = q_gpu(b,i,j,k,var+m-1) + sw(b,i,j,k,m)
                  enddo
               enddo
            enddo
         enddo
      enddo
      if (associated(pml_fnl%q_pml_x_m_gpu)) &
         call face_x(pml_fnl%q_pml_x_m_gpu, pml_fnl%blocks_x_m_gpu, pml_fnl%start_x_m_gpu, pml_fnl%cells_x_m_gpu, aux, scale)
      if (associated(pml_fnl%q_pml_x_p_gpu)) &
         call face_x(pml_fnl%q_pml_x_p_gpu, pml_fnl%blocks_x_p_gpu, pml_fnl%start_x_p_gpu, pml_fnl%cells_x_p_gpu, aux, scale)
      if (associated(pml_fnl%q_pml_y_m_gpu)) &
         call face_y(pml_fnl%q_pml_y_m_gpu, pml_fnl%blocks_y_m_gpu, pml_fnl%start_y_m_gpu, pml_fnl%cells_y_m_gpu, aux, scale)
      if (associated(pml_fnl%q_pml_y_p_gpu)) &
         call face_y(pml_fnl%q_pml_y_p_gpu, pml_fnl%blocks_y_p_gpu, pml_fnl%start_y_p_gpu, pml_fnl%cells_y_p_gpu, aux, scale)
      if (associated(pml_fnl%q_pml_z_m_gpu)) &
         call face_z(pml_fnl%q_pml_z_m_gpu, pml_fnl%blocks_z_m_gpu, pml_fnl%start_z_m_gpu, pml_fnl%cells_z_m_gpu, aux, scale)
      if (associated(pml_fnl%q_pml_z_p_gpu)) &
         call face_z(pml_fnl%q_pml_z_p_gpu, pml_fnl%blocks_z_p_gpu, pml_fnl%start_z_p_gpu, pml_fnl%cells_z_p_gpu, aux, scale)
      endsubroutine add_start

      subroutine face_x(qf, blocks, start, cells, aux, scale)
      real(R8P),    intent(inout) :: qf(:,:,:,:,:)   ! [lid, li, j, k, var]
      integer(I4P), intent(in)    :: blocks(:), start(:), cells(:), aux
      real(R8P),    intent(in)    :: scale
      real(R8P), pointer :: sw(:,:,:,:,:)
      integer(I4P) :: lid, li, j, k, b, il
      sw => self%sw
      !$acc parallel loop gang vector collapse(4) independent DEVICEVAR(qf, blocks, start, cells, sw) &
      !$acc& firstprivate(aux, scale) private(b, il)
      !$omp OMPLOOP collapse(4) DEVICEPTR(qf, blocks, start, cells, sw) firstprivate(aux, scale) private(b, il)
      do k=1, nk
         do j=1, nj
            do li=1, ubound(qf, dim=2)
               do lid=1, size(blocks)
                  if (li <= cells(lid)) then
                     b = blocks(lid) ; il = start(lid) + li - 1_I4P
                     qf(lid,li,j,k,aux+1) = qf(lid,li,j,k,aux+1) + scale * sw(b,il,j,k,4)
                     qf(lid,li,j,k,aux+2) = qf(lid,li,j,k,aux+2) + scale * sw(b,il,j,k,5)
                  endif
               enddo
            enddo
         enddo
      enddo
      endsubroutine face_x

      subroutine face_y(qf, blocks, start, cells, aux, scale)
      real(R8P),    intent(inout) :: qf(:,:,:,:,:)   ! [lid, i, lj, k, var]
      integer(I4P), intent(in)    :: blocks(:), start(:), cells(:), aux
      real(R8P),    intent(in)    :: scale
      real(R8P), pointer :: sw(:,:,:,:,:)
      integer(I4P) :: lid, lj, i, k, b, jl
      sw => self%sw
      !$acc parallel loop gang vector collapse(4) independent DEVICEVAR(qf, blocks, start, cells, sw) &
      !$acc& firstprivate(aux, scale) private(b, jl)
      !$omp OMPLOOP collapse(4) DEVICEPTR(qf, blocks, start, cells, sw) firstprivate(aux, scale) private(b, jl)
      do k=1, nk
         do lj=1, ubound(qf, dim=3)
            do i=1, ni
               do lid=1, size(blocks)
                  if (lj <= cells(lid)) then
                     b = blocks(lid) ; jl = start(lid) + lj - 1_I4P
                     qf(lid,i,lj,k,aux+1) = qf(lid,i,lj,k,aux+1) + scale * sw(b,i,jl,k,6)
                     qf(lid,i,lj,k,aux+2) = qf(lid,i,lj,k,aux+2) + scale * sw(b,i,jl,k,7)
                  endif
               enddo
            enddo
         enddo
      enddo
      endsubroutine face_y

      subroutine face_z(qf, blocks, start, cells, aux, scale)
      real(R8P),    intent(inout) :: qf(:,:,:,:,:)   ! [lid, i, j, lk, var]
      integer(I4P), intent(in)    :: blocks(:), start(:), cells(:), aux
      real(R8P),    intent(in)    :: scale
      real(R8P), pointer :: sw(:,:,:,:,:)
      integer(I4P) :: lid, lk, i, j, b, kl
      sw => self%sw
      !$acc parallel loop gang vector collapse(4) independent DEVICEVAR(qf, blocks, start, cells, sw) &
      !$acc& firstprivate(aux, scale) private(b, kl)
      !$omp OMPLOOP collapse(4) DEVICEPTR(qf, blocks, start, cells, sw) firstprivate(aux, scale) private(b, kl)
      do lk=1, ubound(qf, dim=4)
         do j=1, nj
            do i=1, ni
               do lid=1, size(blocks)
                  if (lk <= cells(lid)) then
                     b = blocks(lid) ; kl = start(lid) + lk - 1_I4P
                     qf(lid,i,j,lk,aux+1) = qf(lid,i,j,lk,aux+1) + scale * sw(b,i,j,kl,8)
                     qf(lid,i,j,lk,aux+2) = qf(lid,i,j,lk,aux+2) + scale * sw(b,i,j,kl,9)
                  endif
               enddo
            enddo
         enddo
      enddo
      endsubroutine face_z
   endsubroutine moving_start

   subroutine stash_removed(self, q_pic_gpu, m)
   !< Magnetic part: keep the rows of the m removed particles (index_gpu) before they are overwritten.
   class(prism_fnl_pic_removal_object), intent(inout) :: self
   real(R8P), pointer,                  intent(in)    :: q_pic_gpu(:,:)
   integer(I4P),                        intent(in)    :: m
   real(R8P),    pointer :: q_rem_gpu(:,:)
   integer(I4P), pointer :: index_gpu(:)
   integer(I4P)          :: k, v, ierr

   if (m > self%capacity_rem .or. self%capacity_rem == 0_I4P) then
      if (associated(self%q_rem_gpu))  call dev_free(self%q_rem_gpu, mydev)
      if (associated(self%nl_rem_gpu)) call dev_free(self%nl_rem_gpu, mydev)
      nullify(self%q_rem_gpu, self%nl_rem_gpu)
      self%capacity_rem = max(1024_I4P, 2_I4P*m)
      call dev_alloc(fptr_dev=self%q_rem_gpu, ubounds=[self%capacity_rem,PIC_VARIABLES_NUMBER], lbounds=[1,1], ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: removed particles allocation failed')
      call dev_alloc(fptr_dev=self%nl_rem_gpu, ubounds=[self%capacity_rem,PIC_NEIGHBOURS_NUMBER], lbounds=[1,1], ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: removed particles map allocation failed')
   endif
   if (m == 0_I4P) return
   q_rem_gpu => self%q_rem_gpu ; index_gpu => self%index_gpu
   !$acc parallel loop independent collapse(2) DEVICEVAR(q_pic_gpu, q_rem_gpu, index_gpu)
   !$omp OMPLOOP collapse(2) DEVICEPTR(q_pic_gpu, q_rem_gpu, index_gpu)
   do v=1, PIC_VARIABLES_NUMBER
      do k=1, m
         q_rem_gpu(k,v) = q_pic_gpu(index_gpu(k),v)
      enddo
   enddo
   endsubroutine stash_removed

   subroutine weigh_velocity(self, m, d)
   !< Magnetic part: the charge column of the stashed particles = charge times velocity d (d = 1..3; the
   !< charge is kept in charge_gpu).
   class(prism_fnl_pic_removal_object), intent(inout) :: self
   integer(I4P),                        intent(in)    :: m, d
   real(R8P), pointer :: q_rem_gpu(:,:), charge_gpu(:)
   integer(I4P)       :: k

   if (m == 0_I4P) return
   q_rem_gpu => self%q_rem_gpu ; charge_gpu => self%charge_gpu
   !$acc parallel loop independent DEVICEVAR(q_rem_gpu, charge_gpu)
   !$omp OMPLOOP DEVICEPTR(q_rem_gpu, charge_gpu)
   do k=1, m
      q_rem_gpu(k,7) = charge_gpu(k) * q_rem_gpu(k,3+d)
   enddo
   endsubroutine weigh_velocity

   subroutine swap_charge_slot(self, q_gpu, nv, save_slot)
   !< Magnetic part: rho_keep <- q(nv) (save_slot) or q(nv) <- rho_keep, ghosts included.
   class(prism_fnl_pic_removal_object), intent(inout) :: self
   real(R8P),    intent(inout) :: q_gpu(1:,1:,1:,1:,1:)
   integer(I4P), intent(in)    :: nv
   logical,      intent(in)    :: save_slot
   real(R8P), pointer :: rho_keep(:,:,:,:)
   integer(I4P)       :: b, i, j, k, n1, n2, n3, n4, ierr

   n1 = size(q_gpu,1) ; n2 = size(q_gpu,2) ; n3 = size(q_gpu,3) ; n4 = size(q_gpu,4)
   if (.not.associated(self%rho_keep)) then
      call dev_alloc(fptr_dev=self%rho_keep, ubounds=[n1,n2,n3,n4], lbounds=[1,1,1,1], ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': pic removal: rho_keep allocation failed')
   endif
   rho_keep => self%rho_keep
   !$acc parallel loop gang vector collapse(4) independent DEVICEVAR(q_gpu, rho_keep) firstprivate(save_slot)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu, rho_keep) firstprivate(save_slot)
   do k=1, n4
      do j=1, n3
         do i=1, n2
            do b=1, n1
               if (save_slot) then
                  rho_keep(b,i,j,k) = q_gpu(b,i,j,k,nv)
               else
                  q_gpu(b,i,j,k,nv) = rho_keep(b,i,j,k)
               endif
            enddo
         enddo
      enddo
   enddo
   endsubroutine swap_charge_slot

   subroutine weigh_single(self, m, p)
   !< Magnetic part: the charge column of the stashed particles = the charge of particle p alone (0 = none on this rank).
   class(prism_fnl_pic_removal_object), intent(inout) :: self
   integer(I4P),                        intent(in)    :: m, p
   real(R8P), pointer :: q_rem_gpu(:,:), charge_gpu(:)
   integer(I4P)       :: k

   if (m == 0_I4P) return
   q_rem_gpu => self%q_rem_gpu ; charge_gpu => self%charge_gpu
   !$acc parallel loop independent DEVICEVAR(q_rem_gpu, charge_gpu) firstprivate(p)
   !$omp OMPLOOP DEVICEPTR(q_rem_gpu, charge_gpu) firstprivate(p)
   do k=1, m
      q_rem_gpu(k,7) = merge(charge_gpu(k), 0._R8P, k == p)
   enddo
   endsubroutine weigh_single

   subroutine removed_velocities(self, removed_all, first, v)
   !< Magnetic part: the velocities of the particles removed in this step on all the ranks (few of them), in rank order;
   !< first is the number of those of the ranks before this one.
   class(prism_fnl_pic_removal_object), intent(in)  :: self
   integer(I4P),                        intent(in)  :: removed_all
   integer(I4P),                        intent(out) :: first
   real(R8P),                           intent(out) :: v(3,removed_all)
   real(R8P), pointer :: q_rem_gpu(:,:)
   integer(I4P)       :: k, m, p
   real(R8P)          :: v1, v2, v3

   first = 0_I4P ; v = 0._R8P ; m = self%removing
   call MPI_EXSCAN(m, first, 1, MPI_INTEGER, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   if (mpih%myrank == 0) first = 0_I4P
   q_rem_gpu => self%q_rem_gpu
   do p=1, m
      v1 = 0._R8P ; v2 = 0._R8P ; v3 = 0._R8P
      !$acc parallel loop independent DEVICEVAR(q_rem_gpu) reduction(+:v1, v2, v3) firstprivate(p)
      !$omp OMPLOOP DEVICEPTR(q_rem_gpu) reduction(+:v1, v2, v3) firstprivate(p)
      do k=1, m
         if (k == p) then
            v1 = v1 + q_rem_gpu(k,4) ; v2 = v2 + q_rem_gpu(k,5) ; v3 = v3 + q_rem_gpu(k,6)
         endif
      enddo
      v(:,first+p) = [v1, v2, v3]
   enddo
   call MPI_ALLREDUCE(MPI_IN_PLACE, v, 3*removed_all, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   endsubroutine removed_velocities

   subroutine correct_magnetic(self, q_gpu, ngc, nv, ni, nj, nk, w, mu, t_solve, solved)
   !< Magnetic part: B -= mu curl_s (w phi) = mu w x D_c (curl_s: h_d D_d; D_c,d = -h_d D_d phi), the field at first order in
   !< v/c of the charge density in q(nv) moving at w (a velocity, or a unit vector when the density already holds that
   !< component), or of the charge of the last solve (solved). The auxiliary fields fed by B stay: they decay into the static
   !< D that solve_and_correct removes (taking them away leaves a spurious charge in the layers for ever).
   class(prism_fnl_pic_removal_object), intent(inout) :: self
   integer(I4P), intent(in)    :: ngc, nv, ni, nj, nk
   real(R8P),    intent(inout) :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)
   real(R8P),    intent(in)    :: w(3), mu
   real(R8P),    intent(out)   :: t_solve
   logical,      intent(in)    :: solved !< bo already holds the derivatives of phi.
   real(R8P),    pointer :: bo(:,:,:,:,:), h1(:), h2(:), h3(:)
   integer(I4P), pointer :: off(:,:)
   integer(I4P)          :: b, i, j, k, nb
   real(R8P)             :: a1, a2, a3, w1, w2, w3

   t_solve = 0._R8P
   if (.not.solved) then
      call self%save_charge(q_gpu=q_gpu, ngc=ngc, nv=nv, ni=ni, nj=nj, nk=nk)
      call self%solve(t_solve=t_solve, first_only=.true.)
   endif
   bo => self%bo ; off => self%off ; h1 => self%h1 ; h2 => self%h2 ; h3 => self%h3
   nb = size(bo, 1) ; w1 = mu * w(1) ; w2 = mu * w(2) ; w3 = mu * w(3)
   !$acc parallel loop gang vector collapse(4) independent DEVICEVAR(q_gpu, bo, h1, h2, h3, off) private(a1, a2, a3) &
   !$acc& firstprivate(w1, w2, w3)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu, bo, h1, h2, h3, off) private(a1, a2, a3) firstprivate(w1, w2, w3)
   do k=1, nk
      do j=1, nj
         do i=1, ni
            do b=1, nb
               a1 = h1(off(b,1)+i) * bo(b,i,j,k,1)
               a2 = h2(off(b,2)+j) * bo(b,i,j,k,2)
               a3 = h3(off(b,3)+k) * bo(b,i,j,k,3)
               q_gpu(b,i,j,k,VAR_BX) = q_gpu(b,i,j,k,VAR_BX) + (w2 * a3 - w3 * a2)
               q_gpu(b,i,j,k,VAR_BY) = q_gpu(b,i,j,k,VAR_BY) + (w3 * a1 - w1 * a3)
               q_gpu(b,i,j,k,VAR_BZ) = q_gpu(b,i,j,k,VAR_BZ) + (w1 * a2 - w2 * a1)
            enddo
         enddo
      enddo
   enddo
   endsubroutine correct_magnetic
endmodule adam_prism_fnl_pic_removal_object
