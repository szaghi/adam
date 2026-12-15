!< ADAM, field class definition, FNL backend.

#include "fundal.H"

module adam_fnl_field_object
!< ADAM, field class definition, FNL backend.

! ADAM modules
use :: adam_field_object, only : field_object
use :: adam_grid_object,  only : grid_object
use :: adam_maps_object,  only : maps_object
use :: adam_parameters,   only : FEC_1_6_ARRAY
use :: adam_fnl_field_kernels
use :: adam_fnl_maps_object
use :: adam_mpih_global,     only : mpih
! third party modules
use :: fundal
use :: penf
! sdk modules
use :: mpi

implicit none
save
private
public :: field_fnl_object

type :: field_fnl_object
   !< Field class, FNL backend.
   type(maps_fnl_object)  :: maps                            !< Maps handler.
   ! device data
   integer(I4P), pointer :: fec_1_6_array_gpu(:)=>null()    !< Mapping fec1-26 to fec1-6 for boundaries (GPU).
   ! device data copied from field singleton
   real(R8P), pointer :: x_cell_gpu(:,:)=>null() !< Cells x coordinates on GPU [nb,1-ngc:ni+ngc].
   real(R8P), pointer :: y_cell_gpu(:,:)=>null() !< Cells y coordinates on GPU [nb,1-ngc:nj+ngc].
   real(R8P), pointer :: z_cell_gpu(:,:)=>null() !< Cells z coordinates on GPU [nb,1-ngc:nk+ngc].
   real(R8P), pointer :: dxyz_gpu(:,:)=>null()   !< Delta cells GPU [nb,3].
   ! grid/field data replica for easy handling
   integer(I4P), pointer :: ngc=>null()           !< Number of ghost cells.
   integer(I4P), pointer :: ni=>null()            !< Number of cells in i direction.
   integer(I4P), pointer :: nj=>null()            !< Number of cells in j direction.
   integer(I4P), pointer :: nk=>null()            !< Number of cells in k direction.
   integer(I4P), pointer :: nb=>null()            !< Total blocks number for MPI.
   integer(I4P), pointer :: blocks_number=>null() !< Actual blocks number.
   integer(I4P), pointer :: nv=>null()            !< Number of variables in q vector.
   contains
      ! public methods
      procedure, pass(self) :: compute_q_gradient     !< Compute maximum gradient module of q element of a block.
      procedure, pass(self) :: copy_cpu_gpu           !< Copy data from realm-local CPU field/maps to (field_fnl_object) GPU.
      ! procedure, pass(self) :: copy_transpose_cpu_gpu !< Transpose data from GPU to CPU.
      ! procedure, pass(self) :: copy_transpose_gpu_cpu !< Transpose data from GPU to CPU.
      procedure, pass(self) :: destroy                !< Free device data owned by the helper.
      procedure, pass(self) :: initialize             !< Initialize field from realm-local CPU grid/field/maps.
      procedure, pass(self) :: reduce_ghost_local_gpu !< Fold deposited ghosts back onto their owner cells locally.
      procedure, pass(self) :: reduce_ghost_mpi_gpu   !< Fold deposited ghosts back onto their owner cells of other ranks.
      procedure, pass(self) :: update_ghost_local_gpu !< Update ghosts locally.
      procedure, pass(self) :: update_ghost_mpi_gpu   !< Update ghosts MPI.
      procedure, pass(self) :: update_ghost_local_gpu_maps !< Update ghosts locally through other maps (#156 L2).
      procedure, pass(self) :: update_ghost_mpi_gpu_maps   !< Update ghosts MPI through other maps (#156 L2).
endtype field_fnl_object

contains
   ! public methods
   subroutine compute_q_gradient(self, b, ivar, dx, dy, dz, q_gpu, gradient)
   !< Compute gradient (module) over q elements.
   class(field_fnl_object), intent(in)  :: self      !< The field.
   integer(I4P),            intent(in)  :: b         !< Block index.
   integer(I4P),            intent(in)  :: ivar      !< Index of q variable.
   real(R8P),               intent(in)  :: dx        !< X space step of block `b` (caller supplies realm field dxyz(1,b)).
   real(R8P),               intent(in)  :: dy        !< Y space step of block `b` (caller supplies realm field dxyz(2,b)).
   real(R8P),               intent(in)  :: dz        !< Z space step of block `b` (caller supplies realm field dxyz(3,b)).
   real(R8P),               intent(in)  :: q_gpu(1:,                    &
                                                 1-self%ngc:,&
                                                 1-self%ngc:,&
                                                 1-self%ngc:,&
                                                 1:) !< Field component to which apply gradient.
   real(R8P),               intent(out) :: gradient  !< Maximum gradient of q(ivar).

   call compute_q_gradient_dev(b=b, ni=self%ni, nj=self%nj, nk=self%nk, ngc=self%ngc, &
                               dx=dx, dy=dy, dz=dz,                                    &
                               q_gpu=q_gpu, ivar=ivar, gradient=gradient)
   endsubroutine compute_q_gradient

   subroutine copy_cpu_gpu(self, field, maps, verbose)
   !< Copy data from the (realm-local) CPU `field`/`maps` to this (field_fnl_object) GPU.
   class(field_fnl_object), intent(inout)        :: self     !< The field.
   type(field_object),      intent(in)           :: field
                                                             !< Realm-local CPU field (cell coords, dxyz); was the `field`
                                                             !< singleton.
   type(maps_object),       intent(in)           :: maps     !< Realm-local CPU maps (ghost buffers); was the `maps` singleton.
   logical,                 intent(in), optional :: verbose  !< Flag to activate verbose mode.
   logical                                       :: verbose_ !< Flag to activate verbose mode, local var.
   character(:), allocatable                     :: r        !< My rank stringified.

   verbose_ = .false. ; if (present(verbose)) verbose_ = verbose
   if (verbose_) call mpih%print_message('field_fnl_object%copy_cpu_gpu start')
   r = mpih%myrankstr
   call self%maps%copy_cpu_gpu(maps=maps, nijk=[self%ni, self%nj, self%nk], ngc=self%ngc, verbose=verbose_)
   call dev_assign_to_device(src=field%x_cell, dst=self%x_cell_gpu, ij=[1,2])
   call dev_assign_to_device(src=field%y_cell, dst=self%y_cell_gpu, ij=[1,2])
   call dev_assign_to_device(src=field%z_cell, dst=self%z_cell_gpu, ij=[1,2])
   call dev_assign_to_device(src=field%dxyz,   dst=self%dxyz_gpu,   ij=[1,2])
   if (verbose_) call mpih%print_message('field_fnl_object%copy_cpu_gpu finish')
   endsubroutine copy_cpu_gpu

   subroutine copy_transpose_cpu_gpu(self, nv, q_cpu, q_t, q_gpu)
   !< Copy transposed data from CPU to GPU.
   !< This routine is called by equation typically passing either q_gpu or q_aux_gpu.
   class(field_fnl_object), intent(inout) :: self      !< The field.
   integer(I4P),            intent(in)    :: nv        !< Number of varibales.
   real(R8P),               intent(in)    :: q_cpu(1:,         &
                                                   1-self%ngc:,&
                                                   1-self%ngc:,&
                                                   1-self%ngc:,&
                                                   1:) !< Conservative variables on CPU.
   real(R8P),               intent(inout) :: q_t(1:,         &
                                                 1-self%ngc:,&
                                                 1-self%ngc:,&
                                                 1-self%ngc:,&
                                                 1:)   !< Transposed conservative variables on CPU.
   real(R8P),               intent(inout) :: q_gpu(1:,         &
                                                   1-self%ngc:,&
                                                   1-self%ngc:,&
                                                   1-self%ngc:,&
                                                   1:) !< Conservative variables on GPU.
   integer(I4P)                           :: i,j,k,b,v !< Counter.

   associate(blocks_number=>self%blocks_number,ni=>self%ni,nj=>self%nj,nk=>self%nk,ngc=>self%ngc)
   do b=1, blocks_number
   do k=1-ngc, nk+ngc
   do j=1-ngc, nj+ngc
   do i=1-ngc, ni+ngc
   do v=1, nv
      q_t(b,i,j,k,v) = q_cpu(v,i,j,k,b)
   enddo
   enddo
   enddo
   enddo
   enddo
   call dev_memcpy_to_device(dst=q_gpu, src=q_t)
   endassociate
   endsubroutine copy_transpose_cpu_gpu

   subroutine copy_transpose_gpu_cpu(self, nv, q_gpu, q_t_gpu, q_cpu)
   !< Copy transposed data from GPU to CPU.
   !< This routine is called by equation typically passing either q_gpu or q_aux_gpu.
   class(field_fnl_object), intent(inout) :: self        !< The field.
   integer(I4P),            intent(in)    :: nv          !< Number of varibales.
   real(R8P),               intent(in)    :: q_gpu(1:,         &
                                                   1-self%ngc:,&
                                                   1-self%ngc:,&
                                                   1-self%ngc:,&
                                                   1:)   !< Conservative variables on GPU.
   real(R8P),               intent(inout) :: q_t_gpu(1:,         &
                                                     1-self%ngc:,&
                                                     1-self%ngc:,&
                                                     1-self%ngc:,&
                                                     1:) !< Transposed conservative variables on GPU.
   real(R8P),               intent(inout) :: q_cpu(1:,         &
                                                   1-self%ngc:,&
                                                   1-self%ngc:,&
                                                   1-self%ngc:,&
                                                   1:)   !< Conservative variables on CPU.
   integer(I4P)                           :: i,j,k,b,v   !< Counter.

   associate(blocks_number=>self%blocks_number,ni=>self%ni,nj=>self%nj,nk=>self%nk,ngc=>self%ngc)
   !$acc parallel loop independent DEVICEVAR(q_gpu, q_t_gpu)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu, q_t_gpu)
   do b=1, blocks_number
   do k=1-ngc, nk+ngc
   do j=1-ngc, nj+ngc
   do i=1-ngc, ni+ngc
   do v=1, nv
      q_t_gpu(v,i,j,k,b) = q_gpu(b,i,j,k,v)
   enddo
   enddo
   enddo
   enddo
   enddo
   call dev_memcpy_from_device(dst=q_cpu, src=q_t_gpu)
   endassociate
   endsubroutine copy_transpose_gpu_cpu

   subroutine destroy(self)
   !< Free device data owned by the field FNL helper, maps included.
   class(field_fnl_object), intent(inout) :: self !< The FNL helper.

   call self%maps%destroy()
   if (associated(self%fec_1_6_array_gpu)) then
      call dev_free(self%fec_1_6_array_gpu, mydev)
      nullify(self%fec_1_6_array_gpu)
   endif
   if (associated(self%x_cell_gpu)) then
      call dev_free(self%x_cell_gpu, mydev)
      nullify(self%x_cell_gpu)
   endif
   if (associated(self%y_cell_gpu)) then
      call dev_free(self%y_cell_gpu, mydev)
      nullify(self%y_cell_gpu)
   endif
   if (associated(self%z_cell_gpu)) then
      call dev_free(self%z_cell_gpu, mydev)
      nullify(self%z_cell_gpu)
   endif
   if (associated(self%dxyz_gpu)) then
      call dev_free(self%dxyz_gpu, mydev)
      nullify(self%dxyz_gpu)
   endif
   nullify(self%ngc)
   nullify(self%ni)
   nullify(self%nj)
   nullify(self%nk)
   nullify(self%nb)
   nullify(self%blocks_number)
   nullify(self%nv)
   endsubroutine destroy

   subroutine initialize(self, grid, field, maps, nv_aux, q_gpu, verbose)
   !< Initialize field from the (realm-local) CPU `grid`, `field` and `maps`.
   !< Requires `mpih` (adam_mpih_global) initialized and the passed CPU objects populated before calling.
   class(field_fnl_object), intent(inout)           :: self             !< The field.
   type(grid_object),       intent(in),    target   :: grid
                                                                        !< Realm-local CPU grid (ngc, ni/nj/nk); was the `grid`
                                                                        !< singleton.
   type(field_object),      intent(in),    target   :: field
                                                                        !< Realm-local CPU field (nb, nv, coords); was the `field`
                                                                        !< singleton.
   type(maps_object),       intent(in)              :: maps
                                                                        !< Realm-local CPU maps (ghost buffers/maps); was the `maps`
                                                                        !< singleton.
   integer(I4P),            intent(in),    optional :: nv_aux           !< Number of auxiliary variables.
   real(R8P), pointer,      intent(inout), optional :: q_gpu(:,:,:,:,:) !< Field cell centered variables.
   logical,                 intent(in),    optional :: verbose          !< Flag to activate verbose mode.
   integer(I4P)                                     :: nv_aux_          !< Number of auxiliary variables (local var).
   integer(I4P)                                     :: ierr             !< Error status.

   call mpih%print_message('field_fnl_object%initialize start')
   self%ngc           => grid%ngc
   self%ni            => grid%ni
   self%nj            => grid%nj
   self%nk            => grid%nk
   self%nb            => field%nb
   self%blocks_number => field%blocks_number
   self%nv            => field%nv
   call self%maps%initialize(maps=maps, nijk=[grid%ni, grid%nj, grid%nk], ngc=grid%ngc)
   associate(nb=>field%nb, ngc=>grid%ngc, ni=>grid%ni, nj=>grid%nj, nk=>grid%nk, nv=>field%nv)
      if (present(q_gpu)) then
         call dev_alloc(fptr_dev=q_gpu, ubounds=[nb,ni+ngc,nj+ngc,nk+ngc,nv], lbounds=[1,1-ngc,1-ngc,1-ngc,1], ierr=ierr)
         if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate q_gpu in field_fnl_object%initialize')
      endif
      call dev_assign_to_device(dst=self%fec_1_6_array_gpu, src=FEC_1_6_ARRAY)
      nv_aux_ = field%nv ; if (present(nv_aux)) nv_aux_ = max(nv_aux_, nv_aux)
   endassociate
   call self%copy_cpu_gpu(field=field, maps=maps, verbose=verbose)
   call mpih%print_message('field_fnl_object%initialize finish')
   endsubroutine initialize

   subroutine update_ghost_local_gpu(self, q_gpu, seam_guard)
   !< Update (local) ghost cells.
   class(field_fnl_object), intent(in)    :: self      !< The field.
   real(R8P),               intent(inout) :: q_gpu(1:,                    &
                                                   1-self%ngc:,&
                                                   1-self%ngc:,&
                                                   1-self%ngc:,&
                                                   1:) !< Field component to be updated.
   logical, intent(in), optional          :: seam_guard !< Apply the seam fill guard of maps%seam_density_var (default):
                                                        !< .false. for a field that is not the state.
   integer(I4P)                           :: density_var !< The guard's density index for this field (0: off).

   density_var = self%maps%seam_density_var
   if (present(seam_guard)) then
      if (.not.seam_guard) density_var = 0_I4P
   endif
   ! two launches (#157 C4): the restriction and prolongation rows in the map's order, then the copy rows, packed and
   ! sorted with the receiving block fastest
   call update_ghost_local_gpu_dev(l_map_ghost_cell_gpu=self%maps%local_map_ghost_heavy_gpu,ngc=self%ngc,&
                                   seam_ghost_fill=self%maps%seam_ghost_fill,                          &
                                   seam_restriction=self%maps%seam_restriction,                        &
                                   ri=self%maps%refine_ratio(1),                                       &
                                   rj=self%maps%refine_ratio(2),                                       &
                                   rk=self%maps%refine_ratio(3),q_gpu=q_gpu,                           &
                                   seam_density_var=density_var,                                       &
                                   prolongation_rows_gpu=self%maps%local_map_ghost_cell_prol_gpu,      &
                                   seam_rho_gpu=self%maps%seam_rho_gpu)
   call check_copy_extent(maps=self%maps, field_shape=shape(q_gpu))
   call update_ghost_local_copy_gpu_dev(ngc=self%ngc, extent=self%maps%copy_extent,                  &
                                        copy_rows_gpu=self%maps%local_map_ghost_copy_gpu, q_gpu=q_gpu)
   endsubroutine update_ghost_local_gpu

   subroutine reduce_ghost_local_gpu(self, q_gpu, v_first, v_last)
   !< Fold (local) ghost cells back onto the cells they mirror, the transpose of update_ghost_local_gpu.
   !< Device twin of `field_object%reduce_ghost_local` (see there for the semantics).
   class(field_fnl_object), intent(in)    :: self      !< The field.
   real(R8P),               intent(inout) :: q_gpu(1:,                    &
                                                   1-self%ngc:,&
                                                   1-self%ngc:,&
                                                   1-self%ngc:,&
                                                   1:) !< Field component to be reduced.
   integer(I4P),            intent(in)    :: v_first   !< First variable to reduce.
   integer(I4P),            intent(in)    :: v_last    !< Last variable to reduce.
   integer(I4P)                           :: bad_rows  !< Number of 2:1 rows.

   call reduce_ghost_local_gpu_dev(ngc=self%ngc, v_first=v_first, v_last=v_last,                 &
                                   l_map_ghost_cell_gpu=self%maps%local_map_ghost_cell_gpu, q_gpu=q_gpu, &
                                   bad_rows=bad_rows)
   if (bad_rows > 0_I4P) call mpih%error_stop(msg=': reduce_ghost_local_gpu does not support 2:1 (AMR) ghost rows')
   endsubroutine reduce_ghost_local_gpu

   subroutine reduce_ghost_mpi_gpu(self, comm_map_send_ptr_ghost, comm_map_recv_ptr_ghost, q_gpu, v_first, v_last)
   !< Fold the ghost cells filled by other ranks back onto their donor cells, the transpose of update_ghost_mpi_gpu.
   !< Device twin of `field_object%reduce_ghost_mpi` (see there for the semantics): the ghosts are not refilled, the caller
   !< completes the reduction with update_ghost_local_gpu + update_ghost_mpi_gpu. Collective. GPU-direct buffers, as in
   !< update_ghost_mpi_gpu.
   class(field_fnl_object), intent(inout) :: self                        !< The field.
   integer(I4P),            intent(in)    :: comm_map_send_ptr_ghost(0:) !< Per-rank send offsets (realm-local CPU map).
   integer(I4P),            intent(in)    :: comm_map_recv_ptr_ghost(0:) !< Per-rank recv offsets (realm-local CPU map).
   real(R8P),               intent(inout) :: q_gpu(1:,                    &
                                                   1-self%ngc:,&
                                                   1-self%ngc:,&
                                                   1-self%ngc:,&
                                                   1:)                   !< Field component to be reduced.
   integer(I4P),            intent(in)    :: v_first                     !< First variable to reduce.
   integer(I4P),            intent(in)    :: v_last                      !< Last variable to reduce.
   integer(I4P)                           :: p                           !< Counter.
   integer(I4P)                           :: ptr_start, ptr_end, n_slots !< Buffer segment.
   integer(I4P)                           :: bad_rows                    !< Number of 2:1 rows.

   if (mpih%procs_number == 1_I4P) return
   associate(procs_number=>mpih%procs_number, error=>mpih%error, req_send_recv=>mpih%req_send_recv, &
             recv_buffer_ghost_gpu=>self%maps%recv_buffer_ghost_gpu, send_buffer_ghost_gpu=>self%maps%send_buffer_ghost_gpu)
   req_send_recv = MPI_REQUEST_NULL
   call pack_reduce_ghost_mpi_gpu_dev(ngc=self%ngc, v_first=v_first, v_last=v_last,                          &
                                      comm_map_recv_ghost_cell_gpu=self%maps%comm_map_recv_ghost_cell_gpu, &
                                      recv_buffer_ghost_gpu=self%maps%recv_buffer_ghost_gpu, q_gpu=q_gpu)
   ! the receive segments go back to their senders, which collect them in their send segments
   do p=0, procs_number - 1_I4P
      ptr_start = comm_map_send_ptr_ghost(p) + 1 ; ptr_end = comm_map_send_ptr_ghost(p+1)
      n_slots = ptr_end - ptr_start + 1
      if (n_slots > 0) call MPI_IRECV(send_buffer_ghost_gpu(ptr_start), n_slots, MPI_REAL8, p, 101, MPI_COMM_WORLD, &
                                      req_send_recv(p), error)
   enddo
   do p=0, procs_number - 1_I4P
      ptr_start = comm_map_recv_ptr_ghost(p) + 1 ; ptr_end = comm_map_recv_ptr_ghost(p+1)
      n_slots = ptr_end - ptr_start + 1
      if (n_slots > 0) call MPI_ISEND(recv_buffer_ghost_gpu(ptr_start), n_slots, MPI_REAL8, p, 101, MPI_COMM_WORLD, &
                                      req_send_recv(p+procs_number), error)
   enddo
   call MPI_WAITALL(procs_number * 2, req_send_recv, MPI_STATUSES_IGNORE, error)
   call fold_reduce_ghost_mpi_gpu_dev(ngc=self%ngc, v_first=v_first, v_last=v_last,                          &
                                      comm_map_send_ghost_cell_gpu=self%maps%comm_map_send_ghost_cell_gpu, &
                                      send_buffer_ghost_gpu=self%maps%send_buffer_ghost_gpu, q_gpu=q_gpu,  &
                                      bad_rows=bad_rows)
   if (bad_rows > 0_I4P) call mpih%error_stop(msg=': reduce_ghost_mpi_gpu does not support 2:1 (AMR) ghost rows')
   endassociate
   endsubroutine reduce_ghost_mpi_gpu

   subroutine update_ghost_mpi_gpu(self, comm_map_send_ptr_ghost, comm_map_recv_ptr_ghost, q_gpu, step, seam_guard, v_count)
   !< Update ghost cells within other processes.
   !<
   !< GPU-direct path: the device-resident send/recv buffers are handed straight to `MPI_Isend`/`MPI_Irecv`. On a
   !< healthy CUDA-aware MPI stack (real InfiniBand + GPUDirect RDMA) this is the fast path.
   !<
   !< The per-rank pointer/offset maps (`comm_map_send_ptr_ghost`/`comm_map_recv_ptr_ghost`) are the caller's
   !< realm-local CPU maps (e.g. `self%adam%maps%comm_map_*_ptr_ghost`), passed in rather than read off a global
   !< singleton — so a multi-realm caller exchanges with its own decomposition, never the last-bound realm's.
   class(field_fnl_object), intent(inout)        :: self                          !< The field.
   integer(I4P),            intent(in)           :: comm_map_send_ptr_ghost(0:)   !< Per-rank send offsets (realm-local CPU map).
   integer(I4P),            intent(in)           :: comm_map_recv_ptr_ghost(0:)   !< Per-rank recv offsets (realm-local CPU map).
   real(R8P),               intent(inout)        :: q_gpu(1:,                    &
                                                          1-self%ngc:,&
                                                          1-self%ngc:,&
                                                          1-self%ngc:,&
                                                          1:)          !< Field component to be updated.
   integer(I4P),            intent(in), optional :: step               !< Step to be perfordmed in asyncronous comp.
   logical,                 intent(in), optional :: seam_guard         !< Apply the seam fill guard (default):
                                                                       !< .false. for a field that is not the state.
   integer(I4P),            intent(in), optional :: v_count            !< Variables exchanged (default all): a field of
                                                                       !< fewer components than the state's maps reads
                                                                       !< and writes its own only (#175 3.2).
   integer(I4P)                                  :: density_var        !< The guard's density index (0: off).
   integer(I4P)                                  :: vc                 !< Variables exchanged, the kernels' count.
   logical                                       :: do_step(3)         !< Steps performed in async comp.
   integer(I4P)                                  :: p                  !< Counter.
   integer(I4P)                                  :: ptr_start, ptr_end !< Counter.
   integer(I4P)                                  :: n_recv, n_send     !< Counter.

   density_var = self%maps%seam_density_var
   if (present(seam_guard)) then
      if (.not.seam_guard) density_var = 0_I4P
   endif
   vc = huge(1_I4P)
   if (present(v_count)) vc = v_count
   associate(procs_number=>mpih%procs_number,                                 &
             error=>mpih%error,                                               &
             req_send_recv=>mpih%req_send_recv,                               &
             recv_buffer_ghost_gpu=>self%maps%recv_buffer_ghost_gpu,               &
             send_buffer_ghost_gpu=>self%maps%send_buffer_ghost_gpu,               &
             ngc=>self%ngc, q_gpu=>q_gpu)
   do_step = .true.
   if (present(step)) then
      do_step = .false.
      do_step(step) = .true.
   endif

   ! Reset the request handles unconditionally (issue #12, H1): MPI_Waitall on `step=3` walks all
   ! `procs_number*2` slots, so any slot not (re)posted this cycle must hold MPI_REQUEST_NULL rather than a
   ! stale handle. The reset is cheap and keeps the async `step` split honest for future callers.
   if (do_step(1)) req_send_recv = MPI_REQUEST_NULL

   if (do_step(1)) then
      call populate_send_buffer_ghost_gpu_dev(ngc=ngc, seam_ghost_fill=self%maps%seam_ghost_fill,                  &
                                              seam_restriction=self%maps%seam_restriction,                         &
                                              ri=self%maps%refine_ratio(1), rj=self%maps%refine_ratio(2),          &
                                              rk=self%maps%refine_ratio(3),                                        &
                                              comm_map_send_ghost_cell_gpu=self%maps%comm_map_send_ghost_cell_gpu, &
                                              send_buffer_ghost_gpu=self%maps%send_buffer_ghost_gpu,               &
                                              q_gpu=q_gpu, seam_density_var=density_var,                           &
                                              density_rows_gpu=self%maps%comm_map_send_density_rows_gpu,           &
                                              seam_rho_gpu=self%maps%seam_rho_send_gpu, v_count=vc)
   endif

   if (do_step(2)) then
      ! receive
      do p=0, procs_number - 1_I4P
         ptr_start = comm_map_recv_ptr_ghost(p) + 1
         ptr_end   = comm_map_recv_ptr_ghost(p+1)
         n_recv    = ptr_end - ptr_start + 1
         if (n_recv > 0) then
            call MPI_IRECV(recv_buffer_ghost_gpu(ptr_start), n_recv, MPI_REAL8, p, 100, MPI_COMM_WORLD, &
                           req_send_recv(p), error)
         endif
      enddo
      ! send
      do p=0, procs_number - 1_I4P
         ptr_start = comm_map_send_ptr_ghost(p) + 1
         ptr_end   = comm_map_send_ptr_ghost(p+1)
         n_send    = ptr_end - ptr_start + 1
         if (n_send > 0) then
            call MPI_ISEND(send_buffer_ghost_gpu(ptr_start), n_send, MPI_REAL8, p, 100, MPI_COMM_WORLD, &
                           req_send_recv(p+procs_number), error)
         endif
      enddo
   endif

   if (do_step(3)) then
      ! No barrier before or after (issue #156 L1), as in the CPU update_ghost_mpi: after MPI_WAITALL the receive buffer
      ! is filled and the send buffer free; tag reuse across exchanges is safe by MPI's non-overtaking rule.
      call MPI_WAITALL(procs_number * 2, req_send_recv, MPI_STATUSES_IGNORE, error)
      call receive_recv_buffer_ghost_gpu_dev(ngc=ngc,                                                             &
                                             comm_map_recv_ghost_cell_gpu=self%maps%comm_map_recv_ghost_cell_gpu, &
                                             recv_buffer_ghost_gpu=self%maps%recv_buffer_ghost_gpu,               &
                                             q_gpu=q_gpu, v_count=vc)
   endif
   endassociate
   endsubroutine update_ghost_mpi_gpu

   subroutine update_ghost_local_gpu_maps(self, maps, q_gpu)
   !< Update (local) ghost cells through `maps` instead of the field's own: the restricted maps of a partial ghost update
   !< (#156 L2, the eikonal sweeps' ghost cells). The same kernel as update_ghost_local_gpu, with the seam fill guard.
   class(field_fnl_object), intent(in)    :: self  !< The field.
   type(maps_fnl_object),   intent(in)    :: maps  !< The maps of the rows to fill (device).
   real(R8P),               intent(inout) :: q_gpu(1:,           &
                                                   1-self%ngc:, &
                                                   1-self%ngc:, &
                                                   1-self%ngc:, &
                                                   1:)          !< Field component to be updated.

   if (.not.associated(maps%local_map_ghost_cell_gpu)) return
   ! the two launches of update_ghost_local_gpu (#157 C4)
   call update_ghost_local_gpu_dev(l_map_ghost_cell_gpu=maps%local_map_ghost_heavy_gpu, ngc=self%ngc,  &
                                   seam_ghost_fill=maps%seam_ghost_fill,                             &
                                   seam_restriction=maps%seam_restriction,                           &
                                   ri=maps%refine_ratio(1), rj=maps%refine_ratio(2),                 &
                                   rk=maps%refine_ratio(3), q_gpu=q_gpu,                             &
                                   seam_density_var=maps%seam_density_var,                           &
                                   prolongation_rows_gpu=maps%local_map_ghost_cell_prol_gpu,         &
                                   seam_rho_gpu=maps%seam_rho_gpu)
   call check_copy_extent(maps=maps, field_shape=shape(q_gpu))
   call update_ghost_local_copy_gpu_dev(ngc=self%ngc, extent=maps%copy_extent,                       &
                                        copy_rows_gpu=maps%local_map_ghost_copy_gpu, q_gpu=q_gpu)
   endsubroutine update_ghost_local_gpu_maps

   subroutine update_ghost_mpi_gpu_maps(self, maps, comm_map_send_ptr_ghost, comm_map_recv_ptr_ghost, q_gpu)
   !< Update ghost cells within other processes through `maps` instead of the field's own: the restricted maps of a
   !< partial ghost update (#156 L2). The same pack, GPU-direct exchange and unpack as update_ghost_mpi_gpu, with the
   !< seam fill guard; `comm_map_*_ptr_ghost` are the CPU segment pointers of those maps.
   class(field_fnl_object), intent(inout) :: self                        !< The field.
   type(maps_fnl_object),   intent(inout) :: maps                        !< The maps of the rows to fill (device).
   integer(I4P),            intent(in)    :: comm_map_send_ptr_ghost(0:) !< Per-rank send offsets of `maps` (CPU).
   integer(I4P),            intent(in)    :: comm_map_recv_ptr_ghost(0:) !< Per-rank recv offsets of `maps` (CPU).
   real(R8P),               intent(inout) :: q_gpu(1:,                    &
                                                   1-self%ngc:,          &
                                                   1-self%ngc:,          &
                                                   1-self%ngc:,          &
                                                   1:)                   !< Field component to be updated.
   integer(I4P)                           :: p                           !< Counter.
   integer(I4P)                           :: ptr_start, ptr_end          !< Segment bounds.
   integer(I4P)                           :: n_recv, n_send              !< Segment sizes.

   if (mpih%procs_number == 1_I4P) return
   associate(procs_number=>mpih%procs_number, error=>mpih%error, req_send_recv=>mpih%req_send_recv)
   req_send_recv = MPI_REQUEST_NULL
   if (associated(maps%comm_map_send_ghost_cell_gpu))                                                         &
      call populate_send_buffer_ghost_gpu_dev(ngc=self%ngc, seam_ghost_fill=maps%seam_ghost_fill,            &
                                              seam_restriction=maps%seam_restriction,                       &
                                              ri=maps%refine_ratio(1), rj=maps%refine_ratio(2),             &
                                              rk=maps%refine_ratio(3),                                      &
                                              comm_map_send_ghost_cell_gpu=maps%comm_map_send_ghost_cell_gpu, &
                                              send_buffer_ghost_gpu=maps%send_buffer_ghost_gpu,             &
                                              q_gpu=q_gpu, seam_density_var=maps%seam_density_var,          &
                                              density_rows_gpu=maps%comm_map_send_density_rows_gpu,         &
                                              seam_rho_gpu=maps%seam_rho_send_gpu, v_count=huge(1_I4P))
   do p=0, procs_number - 1_I4P
      ptr_start = comm_map_recv_ptr_ghost(p) + 1
      ptr_end   = comm_map_recv_ptr_ghost(p+1)
      n_recv    = ptr_end - ptr_start + 1
      if (n_recv > 0) call MPI_IRECV(maps%recv_buffer_ghost_gpu(ptr_start), n_recv, MPI_REAL8, p, 100, MPI_COMM_WORLD, &
                                     req_send_recv(p), error)
   enddo
   do p=0, procs_number - 1_I4P
      ptr_start = comm_map_send_ptr_ghost(p) + 1
      ptr_end   = comm_map_send_ptr_ghost(p+1)
      n_send    = ptr_end - ptr_start + 1
      if (n_send > 0) call MPI_ISEND(maps%send_buffer_ghost_gpu(ptr_start), n_send, MPI_REAL8, p, 100, MPI_COMM_WORLD, &
                                     req_send_recv(p+procs_number), error)
   enddo
   call MPI_WAITALL(procs_number * 2, req_send_recv, MPI_STATUSES_IGNORE, error)
   call receive_recv_buffer_ghost_gpu_dev(ngc=self%ngc, comm_map_recv_ghost_cell_gpu=maps%comm_map_recv_ghost_cell_gpu, &
                                          recv_buffer_ghost_gpu=maps%recv_buffer_ghost_gpu, q_gpu=q_gpu,         &
                                          v_count=huge(1_I4P))
   endassociate
   endsubroutine update_ghost_mpi_gpu_maps

   subroutine check_copy_extent(maps, field_shape)
   !< Stop when the field's blocks differ from those the copy rows were built for (#173): their linear cell indexes would
   !< address other cells. Host-side, on the field's shape only.
   type(maps_fnl_object), intent(in) :: maps           !< The maps whose copy rows fill the field.
   integer,               intent(in) :: field_shape(:) !< The field's shape [nb, i, j, k, nv], ghosts included.

   if (.not.associated(maps%local_map_ghost_copy_gpu)) return
   if (any(field_shape(2:4) /= maps%copy_extent)) &
      call mpih%error_stop(msg=': field_fnl_object: the copy rows were built for blocks of '// &
                           trim(str(maps%copy_extent(1)))//' x '//trim(str(maps%copy_extent(2)))//' x '// &
                           trim(str(maps%copy_extent(3)))//' cells (ghosts included), the field has '// &
                           trim(str(field_shape(2)))//' x '//trim(str(field_shape(3)))//' x '//trim(str(field_shape(4)))//' (#173)')
   endsubroutine check_copy_extent
endmodule adam_fnl_field_object
