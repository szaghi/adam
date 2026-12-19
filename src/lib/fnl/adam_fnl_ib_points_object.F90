#include "fundal.H"
!< ADAM, device twin of the point sets of the sharp immersed-boundary closure (issue #178 4.1).
module adam_fnl_ib_points_object
!< ADAM, device twin of the point sets of the sharp immersed-boundary closure (issue #178 4.1).
!<
!< The lists of `ib_points_object` that a fill reads (ghost point cells and frames, cloud offsets, nodes, slots and
!< weights), uploaded after every build (initialization, restart, regrid: the host builds them with phi), and the gather of
!< the remote cloud nodes on device buffers: the owners pack the cells their peers need on the device, the packed values
!< cross the ranks through the host (MPI_ALLTOALLV, the host lists' counts and order: `ib_points_object%gather`'s), and
!< land in a device buffer the fill reads by slot. Every device array has at least one element (a rank without ghost
!< points or without remote nodes still launches no kernel on them, but passes them as arguments).
use :: adam_ib_points_object, only : ib_points_object, NFUN
use :: adam_mpih_global,      only : mpih
use :: fundal
use :: mpi
use :: penf

implicit none
private
public :: ib_points_fnl_object

type :: ib_points_fnl_object
   !< Device twin of the point sets (one realm).
   integer(I4P)          :: ngp=0_I4P                    !< Ghost points.
   integer(I4P)          :: ncl=0_I4P                    !< Cloud nodes.
   integer(I4P)          :: nslots=0_I4P                 !< Gather buffer slots (remote nodes received).
   integer(I4P)          :: nsend=0_I4P                  !< Cells sent to the other ranks.
   integer(I4P)          :: nv=5_I4P                     !< Variables gathered.
   ! `=> null()` is mandatory: dev_assign_to_device / dev_alloc test associated(dst)
   integer(I4P), pointer :: gp_cell_gpu(:,:)   => null() !< Ghost point cells (i, j, k, b) [4, ngp].
   integer(I4P), pointer :: gp_solid_gpu(:)    => null() !< Owning solid, < 1 without weights [ngp].
   real(R8P),    pointer :: gp_frame_gpu(:,:)  => null() !< Normal into the solid, t1, t2 [9, ngp].
   real(R8P),    pointer :: gp_geom_gpu(:,:)   => null() !< Sample spacing h, auxiliary spacing, distance [3, ngp].
   integer(I4P), pointer :: cl_off_gpu(:)      => null() !< Cloud offsets [ngp+1].
   integer(I4P), pointer :: cl_cell_gpu(:,:)   => null() !< Cloud node cells (i, j, k, b) [4, ncl].
   integer(I4P), pointer :: cl_slot_gpu(:)     => null() !< Gather slot of a remote node, 0 local [ncl].
   real(R8P),    pointer :: cl_w_gpu(:,:)      => null() !< Weights of the functionals [NFUN, ncl].
   integer(I4P), pointer :: send_cell_gpu(:,:) => null() !< Cells sent, grouped by destination rank [4, nsend].
   real(R8P),    pointer :: send_gpu(:,:)      => null() !< Packed values [nv, nsend].
   real(R8P),    pointer :: buf_gpu(:,:)       => null() !< Gathered values [nv, nslots].
   real(R8P),    pointer :: gp_val_gpu(:,:)    => null() !< Ghost values before their scatter [5, ngp].
   real(R8P),    allocatable :: send(:,:)                !< Host staging of the packed values [nv, nsend].
   real(R8P),    allocatable :: buf(:,:)                 !< Host staging of the gathered values [nv, nslots].
   integer(I4P), allocatable :: send_count(:)            !< Cells sent to each rank [0:procs-1].
   integer(I4P), allocatable :: recv_count(:)            !< Slots received from each rank [0:procs-1].
   contains
      procedure, pass(self) :: destroy !< Free the device lists.
      procedure, pass(self) :: gather  !< Gather the remote cloud nodes' values into buf_gpu (collective).
      procedure, pass(self) :: upload  !< Upload the lists of a build.
endtype ib_points_fnl_object

contains
   subroutine destroy(self)
   !< Free the device lists.
   class(ib_points_fnl_object), intent(inout) :: self !< Device twin.

   call free_i2(self%gp_cell_gpu)
   call free_i1(self%gp_solid_gpu)
   call free_r2(self%gp_frame_gpu)
   call free_r2(self%gp_geom_gpu)
   call free_i1(self%cl_off_gpu)
   call free_i2(self%cl_cell_gpu)
   call free_i1(self%cl_slot_gpu)
   call free_r2(self%cl_w_gpu)
   call free_i2(self%send_cell_gpu)
   call free_r2(self%send_gpu)
   call free_r2(self%buf_gpu)
   call free_r2(self%gp_val_gpu)
   if (allocated(self%send)) deallocate(self%send)
   if (allocated(self%buf)) deallocate(self%buf)
   if (allocated(self%send_count)) deallocate(self%send_count)
   if (allocated(self%recv_count)) deallocate(self%recv_count)
   self%ngp = 0_I4P ; self%ncl = 0_I4P ; self%nslots = 0_I4P ; self%nsend = 0_I4P
   contains
      subroutine free_i1(p)
      integer(I4P), pointer, intent(inout) :: p(:) !< Device array.
      if (associated(p)) then
         call dev_free(p, mydev)
         nullify(p)
      endif
      endsubroutine free_i1
      subroutine free_i2(p)
      integer(I4P), pointer, intent(inout) :: p(:,:) !< Device array.
      if (associated(p)) then
         call dev_free(p, mydev)
         nullify(p)
      endif
      endsubroutine free_i2
      subroutine free_r2(p)
      real(R8P), pointer, intent(inout) :: p(:,:) !< Device array.
      if (associated(p)) then
         call dev_free(p, mydev)
         nullify(p)
      endif
      endsubroutine free_r2
   endsubroutine destroy

   subroutine upload(self, points, aux_spacing, nv)
   !< Upload the lists of a build of `points` (the host's, current): the previous ones are freed. `aux_spacing(g)` is the
   !< auxiliary spacing alpha delta of ghost point g (its block's diagonal, the host computes it as the CPU fill does).
   class(ib_points_fnl_object), intent(inout) :: self           !< Device twin.
   type(ib_points_object),      intent(in)    :: points         !< Host point sets.
   real(R8P),                   intent(in)    :: aux_spacing(:) !< Auxiliary spacing per ghost point [ngp].
   integer(I4P),                intent(in)    :: nv             !< Variables gathered.
   integer(I4P), allocatable                  :: i2(:,:), i1(:) !< Padded host copies.
   real(R8P),    allocatable                  :: r2(:,:)        !< Padded host copies.
   integer(I4P)                               :: g, ngp1, ncl1  !< Counter, padded sizes.

   call self%destroy
   self%ngp = points%ngp ; self%ncl = points%ncl ; self%nslots = points%nslots ; self%nsend = points%nsend
   self%nv = nv
   ngp1 = max(self%ngp, 1_I4P) ; ncl1 = max(self%ncl, 1_I4P)
   allocate(i2(4,ngp1), source=1_I4P) ; if (self%ngp > 0) i2(:,1:self%ngp) = points%gp_cell
   call dev_assign_to_device(dst=self%gp_cell_gpu, src=i2)
   allocate(i1(ngp1), source=0_I4P) ; if (self%ngp > 0) i1(1:self%ngp) = points%gp_solid
   call dev_assign_to_device(dst=self%gp_solid_gpu, src=i1)
   deallocate(i1)
   allocate(r2(9,ngp1), source=0._R8P)
   do g=1, self%ngp
      r2(1:3,g) = points%gp_normal(:,g)
      r2(4:6,g) = points%gp_tangent(:,1,g)
      r2(7:9,g) = points%gp_tangent(:,2,g)
   enddo
   call dev_assign_to_device(dst=self%gp_frame_gpu, src=r2)
   deallocate(r2) ; allocate(r2(3,ngp1), source=0._R8P)
   do g=1, self%ngp
      r2(:,g) = [points%gp_h(g), aux_spacing(g), points%gp_dist(g)]
   enddo
   call dev_assign_to_device(dst=self%gp_geom_gpu, src=r2)
   deallocate(r2)
   allocate(i1(ngp1+1), source=1_I4P) ; if (self%ngp > 0) i1(1:self%ngp+1) = points%cl_off
   call dev_assign_to_device(dst=self%cl_off_gpu, src=i1)
   deallocate(i1, i2)
   allocate(i2(4,ncl1), source=1_I4P) ; if (self%ncl > 0) i2(:,1:self%ncl) = points%cl_cell
   call dev_assign_to_device(dst=self%cl_cell_gpu, src=i2)
   allocate(i1(ncl1), source=0_I4P) ; if (self%ncl > 0) i1(1:self%ncl) = points%cl_slot
   call dev_assign_to_device(dst=self%cl_slot_gpu, src=i1)
   allocate(r2(NFUN,ncl1), source=0._R8P) ; if (self%ncl > 0) r2(:,1:self%ncl) = points%cl_w
   call dev_assign_to_device(dst=self%cl_w_gpu, src=r2)
   deallocate(i1, i2, r2)
   allocate(i2(4,max(self%nsend, 1_I4P)), source=1_I4P) ; if (self%nsend > 0) i2(:,1:self%nsend) = points%send_cell
   call dev_assign_to_device(dst=self%send_cell_gpu, src=i2)
   deallocate(i2)
   allocate(self%send(nv,max(self%nsend, 1_I4P)), source=0._R8P)
   allocate(self%buf(nv,max(self%nslots, 1_I4P)), source=0._R8P)
   call dev_assign_to_device(dst=self%send_gpu, src=self%send)
   call dev_assign_to_device(dst=self%buf_gpu, src=self%buf)
   allocate(r2(5,ngp1), source=0._R8P)
   call dev_assign_to_device(dst=self%gp_val_gpu, src=r2)
   allocate(self%send_count(0:mpih%procs_number-1), self%recv_count(0:mpih%procs_number-1), source=0_I4P)
   if (allocated(points%send_count)) self%send_count = points%send_count
   if (allocated(points%recv_count)) self%recv_count = points%recv_count
   endsubroutine upload

   subroutine gather(self, q_gpu, ngc)
   !< Gather the values of the remote cloud nodes into `buf_gpu(:, slot)` (collective; issue #178 4.1): the device packs
   !< the cells this rank sends, the host exchanges them (the counts and order of `ib_points_object%gather`), the device
   !< receives them. `q_gpu` [b, i, j, k, v] must hold current interior values on every rank.
   class(ib_points_fnl_object), intent(inout) :: self                                  !< Device twin.
   integer(I4P),                intent(in)    :: ngc                                   !< Ghost cells.
   real(R8P),                   intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)     !< State on the device.
   integer(I4P), allocatable                  :: sdisp(:), rdisp(:)                    !< Displacements.
   integer(I4P)                               :: r, procs, ierr                        !< Counter, ranks, error.

   procs = mpih%procs_number
   if (procs == 1_I4P) return ! every node local
   if (self%nsend > 0_I4P) then
      call pack_cells_dev(nsend=self%nsend, nv=self%nv, ngc=ngc, send_cell_gpu=self%send_cell_gpu, q_gpu=q_gpu, &
                          send_gpu=self%send_gpu)
      call dev_memcpy_from_device(dst=self%send, src=self%send_gpu)
   endif
   allocate(sdisp(0:procs-1), rdisp(0:procs-1))
   sdisp(0) = 0 ; rdisp(0) = 0
   do r=1, procs-1
      sdisp(r) = sdisp(r-1) + self%nv * self%send_count(r-1)
      rdisp(r) = rdisp(r-1) + self%nv * self%recv_count(r-1)
   enddo
   call MPI_ALLTOALLV(self%send, self%nv * self%send_count, sdisp, MPI_REAL8, self%buf, self%nv * self%recv_count, rdisp, &
                      MPI_REAL8, MPI_COMM_WORLD, ierr)
   if (self%nslots > 0_I4P) call dev_memcpy_to_device(dst=self%buf_gpu, src=self%buf)
   endsubroutine gather

   ! private kernels
   subroutine pack_cells_dev(nsend, nv, ngc, send_cell_gpu, q_gpu, send_gpu)
   !< Pack the cells sent to the other ranks: send(v, c) = q(b, i, j, k, v) of send_cell(:, c).
   integer(I4P), intent(in)    :: nsend                              !< Cells sent.
   integer(I4P), intent(in)    :: nv                                 !< Variables.
   integer(I4P), intent(in)    :: ngc                                !< Ghost cells.
   integer(I4P), intent(in)    :: send_cell_gpu(1:,1:)               !< Cells (i, j, k, b) [4, nsend].
   real(R8P),    intent(in)    :: q_gpu(1:,1-ngc:,1-ngc:,1-ngc:,1:)  !< State.
   real(R8P),    intent(inout) :: send_gpu(1:,1:)                    !< Packed values [nv, nsend].
   integer(I4P)                :: c, v                               !< Counters.

   !$acc parallel loop independent gang vector collapse(2) DEVICEVAR(send_cell_gpu, q_gpu, send_gpu)
   !$omp OMPLOOP collapse(2) DEVICEPTR(send_cell_gpu, q_gpu, send_gpu)
   do c=1, nsend
      do v=1, nv
         send_gpu(v,c) = q_gpu(send_cell_gpu(4,c),send_cell_gpu(1,c),send_cell_gpu(2,c),send_cell_gpu(3,c),v)
      enddo
   enddo
   endsubroutine pack_cells_dev
endmodule adam_fnl_ib_points_object
