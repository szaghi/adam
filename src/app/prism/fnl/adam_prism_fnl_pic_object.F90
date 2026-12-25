!< ADAM, PRISM Particle-in-Cell definition, FNL backend.

#include "fundal.H"

module adam_prism_fnl_pic_object
!< ADAM, PRISM Particle-in-Cell definition, FNL backend.

! ADAM classes, libraries, parameters
use :: adam_common_library
! ADAM FNL classes, libraries, parameters
use :: adam_fnl_library
! PRISM common classes, libraries, parameters
use :: adam_prism_common_library
use :: adam_prism_pic_bc_object, only : bound_in_potential, wall_fold_mask, FATE_PENDING
! third party modules
use :: fundal
use :: mpi
use :: adam_prism_pic_wall_sampling, only : wall_thermal_velocity, wall_elastic_velocity
use, intrinsic :: iso_c_binding, only : c_f_pointer, c_loc
use :: penf

implicit none
private
public :: prism_fnl_pic_object
public :: bspline_weight_dev
public :: set_bspline_stencil_dev
public :: bspline_closed_weights_dev
public :: PIC_VARIABLES_NUMBER, PIC_FIELDS_NUMBER, PIC_NEIGHBOURS_NUMBER
public :: pic_fnl_device_bytes

integer(I4P), parameter :: PIC_VARIABLES_NUMBER   = PIC_VARIABLES !< Width of the device particle arrays (q_pic_gpu and
                                                                   !< its copies): adam_prism_parameters.
integer(I4P), parameter :: PIC_FIELDS_NUMBER      = 6_I4P !< Width of pic_fields_gpu: the fields at a particle.
integer(I4P), parameter :: PIC_NEIGHBOURS_NUMBER  = 4_I4P !< Width of neighbour_list_gpu: the particle-cell map.

type :: prism_fnl_pic_object
   real(R8P),    pointer :: q_pic_gpu(:,:)          => null() !< PIC variables on device [particle, variable].
   real(R8P),    pointer :: pic_fields_gpu(:,:)     => null() !< Fields at particle locations on device [particle, field].
   integer(I4P), pointer :: neighbour_list_gpu(:,:) => null() !< Particle-cell map on device [particle, entry].
   integer(I4P)          :: db2_q_pic(2,2)          = 0_I4P   !< Device bounds for q_pic_gpu.
   integer(I4P)          :: hb2_q_pic(2,2)          = 0_I4P   !< Host bounds for q_pic.
   integer(I4P)          :: db2_pic_fields(2,2)     = 0_I4P   !< Device bounds for pic_fields_gpu.
   integer(I4P)          :: hb2_pic_fields(2,2)     = 0_I4P   !< Host bounds for pic_fields.
   integer(I4P)          :: db2_neighbour_list(2,2) = 0_I4P   !< Device bounds for neighbour_list_gpu.
   integer(I4P)          :: hb2_neighbour_list(2,2) = 0_I4P   !< Host bounds for neighbour_list.
   real(R8P), allocatable :: buf_q_pic_R8P(:,:)           !< Host buffer with device layout for q_pic copies.
   real(R8P), allocatable :: buf_pic_fields_R8P(:,:)      !< Host buffer with device layout for pic_fields copies.
   integer(I4P), allocatable :: buf_neighbour_list_I4P(:,:) !< Host buffer with device layout for neighbour_list copies.
   integer(I4P), pointer :: mig_index_gpu(:) => null()        !< Migration: ownership flags, then indexes [capacity*2].
   real(R8P),    pointer :: mig_buffer_gpu(:) => null()       !< Migration: packed particles [capacity*variables].
   logical               :: mig_scratch = .false.              !< The packed particles go to the caller's scratch (issue
                                                               !< #112 A5): mig_buffer_gpu is not allocated.
   real(R8P)             :: sigma        = 0.0_R8P           !< Standard deviation for Gaussian weighting.
   real(R8P)             :: cutoff_sigma = 0.0_R8P           !< Gaussian cutoff radius in sigma units.
   integer(I4P)          :: gaussian_support_cells = -1_I4P  !< Gaussian compact support radius in cells.
   logical               :: filter_deposition = .false.      !< Apply binomial filtering to particle weighting.
   integer(I4P)          :: stencil_radius = 0_I4P           !< Max cells reached by deposit/gather stencils (multi-block check).
   logical               :: is_periodic(3) = .false.         !< Periodic particle closure along each axis (host pic%bc).
   logical               :: is_absorbing(6) = .false.        !< Absorbing particle closure of each face (host pic%bc).
   logical               :: is_wall(6) = .false.             !< Absorbing or reflecting closure of each face (host pic%bc).
   logical               :: is_reflecting(6) = .false.       !< Reflecting closure of each face (host pic%bc).
   integer(I4P)          :: wall_model(6) = 0_I4P            !< Wall model of each face (host pic%bc).
   real(R8P)             :: wall_temperature = 0.0_R8P       !< Temperature of the diffuse walls, K (host pic%bc).
   real(R8P)             :: wall_drift(3) = 0.0_R8P          !< Mean velocity of the diffuse re-emission (host pic%bc).
   integer(I4P)          :: wall_seed = 0_I4P                !< Seed of the wall random numbers (host pic%bc).
   real(R8P)             :: domain_emin(3) = 0.0_R8P         !< Domain minimum coordinates (host pic%bc).
   real(R8P)             :: domain_emax(3) = 0.0_R8P         !< Domain maximum coordinates (host pic%bc).
   real(R8P)             :: domain_length(3) = 0.0_R8P       !< Domain lengths (host pic%bc).
   integer(I4P)          :: fold_faces = 0_I4P               !< Faces whose wall can fold (host pic%bc, bit f-1).
   integer(I4P)          :: gather_fold = 0_I4P              !< Faces whose wall folds the gather nodes (no ghost images).
   integer(I4P)          :: wall_fold(9) = 0_I4P             !< Fold data: selector, faces and classes reflected, wall indices.
   real(R8P)             :: wall_x(6) = 0.0_R8P              !< Coordinates of the reflecting walls (host pic%bc).
   real(R8P)             :: wall_barrier(6) = 0.0_R8P        !< Potential barrier of each face, V (host pic%bc).
   logical               :: may_reflect(6) = .false.         !< Some particle can be reflected by the face (host pic%bc).
   integer(I4P)          :: species_model(3) = 0_I4P         !< Wall model of each class (host pic%bc).
   integer(I4P)          :: barrier_model = 1_I4P            !< Wall model of the barrier reflections (host pic%bc).
   real(R8P)             :: decide_distance(3) = 0.0_R8P     !< Barrier fate decision distance (host pic%bc).
   real(R8P)             :: reset_distance(3) = 0.0_R8P      !< Barrier fate reset distance (host pic%bc).
   integer(I4P), pointer :: fate_index_gpu(:) => null()       !< Barrier coulomb: particles deciding their fate.
   real(R8P),    pointer :: fate_x_gpu(:) => null()           !< Barrier coulomb: positions [3*n] of the deciding ones.
   real(R8P),    pointer :: fate_phi_gpu(:) => null()         !< Barrier coulomb: potential at the deciding ones.
   real(R8P),    pointer :: fate_sum_gpu(:) => null()         !< Barrier coulomb: partial sums of the potential.
   integer(I4P)          :: particle_number = 0_I4P          !< Total number of particles.
   integer(I4P)          :: n_ions         = 0_I4P           !< Total ions number.
   integer(I4P)          :: n_electrons    = 0_I4P           !< Total electrons number.
   integer(I4P)          :: n_neutrals     = 0_I4P           !< Total neutrals number.
   procedure(particle_cartesian_grid_index_interface_dev), pass(self), pointer :: particle_cartesian_grid_index_dev => null()
   procedure(particle_weighting_interface_dev),            pass(self), pointer :: particle_weighting_dev            => null()
   procedure(current_weighting_interface_dev),             pass(self), pointer :: current_weighting_dev             => null()
   procedure(field_weighting_interface_dev),               pass(self), pointer :: field_weighting_dev               => null()
contains
   procedure, pass(self) :: allocated_bytes
   procedure, pass(self) :: copy_cpu_gpu
   procedure, pass(self) :: copy_gpu_cpu
   procedure, pass(self) :: copy_q_pic_gpu_cpu
   procedure, pass(self) :: destroy
   procedure, pass(self) :: initialize
   procedure, pass(self) :: migrate_particles_dev
   procedure, pass(self) :: sort_particles_dev
   procedure, pass(self) :: particle_cartesian_grid_index_dev_impl
   procedure, pass(self) :: wrap_periodic_positions_dev
   procedure, pass(self) :: remove_absorbed_dev
   procedure, pass(self) :: decide_fates_dev
   procedure, pass(self) :: settle_fates_dev
   procedure, pass(self) :: reflect_particles_dev
   procedure, pass(self) :: NGP_charge_weighting_dev
   procedure, pass(self) :: CIC_charge_weighting_dev
   procedure, pass(self) :: TSC_charge_weighting_dev
   procedure, pass(self) :: cubic_charge_weighting_dev
   procedure, pass(self) :: quartic_charge_weighting_dev
   procedure, pass(self) :: quintic_charge_weighting_dev
   procedure, pass(self) :: sextic_charge_weighting_dev
   procedure, pass(self) :: Gaussian_charge_weighting_dev
   procedure, pass(self) :: NGP_current_weighting_dev
   procedure, pass(self) :: CIC_current_weighting_dev
   procedure, pass(self) :: TSC_current_weighting_dev
   procedure, pass(self) :: cubic_current_weighting_dev
   procedure, pass(self) :: quartic_current_weighting_dev
   procedure, pass(self) :: quintic_current_weighting_dev
   procedure, pass(self) :: sextic_current_weighting_dev
   procedure, pass(self) :: Gaussian_current_weighting_dev
   procedure, pass(self) :: zeroD_field_weighting_dev
   procedure, pass(self) :: oneD_field_weighting_dev
   procedure, pass(self) :: twoD_field_weighting_dev
   procedure, pass(self) :: threeD_field_weighting_dev
   procedure, pass(self) :: fourD_field_weighting_dev
   procedure, pass(self) :: fiveD_field_weighting_dev
   procedure, pass(self) :: sixD_field_weighting_dev
   procedure, pass(self) :: Gaussian_field_weighting_dev
endtype prism_fnl_pic_object

interface
   subroutine particle_cartesian_grid_index_interface_dev(self, field_fnl, field, grid, q_pic_gpu, owned_only)
   import :: prism_fnl_pic_object, field_fnl_object, field_object, grid_object, R8P
   class(prism_fnl_pic_object), intent(inout)        :: self             !< PIC object on device.
   type(field_fnl_object),      intent(in)           :: field_fnl        !< Device field helper.
   type(field_object),          intent(in)           :: field            !< Host field helper.
   type(grid_object),           intent(in)           :: grid             !< Host grid helper.
   real(R8P),                   intent(in)           :: q_pic_gpu(1:,1:) !< PIC variables on device.
   logical,                     intent(in), optional :: owned_only       !< Locate owned particles only, no halo search.
   endsubroutine particle_cartesian_grid_index_interface_dev

   subroutine particle_weighting_interface_dev(self, field_fnl, field, grid, q_gpu, q_pic_gpu, nv)
   import :: prism_fnl_pic_object, field_fnl_object, field_object, grid_object, I4P, R8P
   class(prism_fnl_pic_object), intent(inout) :: self                     !< PIC object on device.
   type(field_fnl_object),      intent(in)    :: field_fnl                !< Device field helper.
   type(field_object),          intent(in)    :: field                    !< Host field helper.
   type(grid_object),           intent(in)    :: grid                     !< Host grid helper.
   real(R8P),                   intent(inout) :: q_gpu(1:,               &
                                                      1-grid%ngc:,       &
                                                      1-grid%ngc:,       &
                                                      1-grid%ngc:,1:)    !< Field variables on device.
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)         !< PIC variables on device.
   integer(I4P),                intent(in)    :: nv                       !< Number of variables.
   endsubroutine particle_weighting_interface_dev

   subroutine current_weighting_interface_dev(self, field_fnl, field, grid, q_gpu, q_pic_gpu, nv)
   import :: prism_fnl_pic_object, field_fnl_object, field_object, grid_object, I4P, R8P
   class(prism_fnl_pic_object), intent(inout) :: self                     !< PIC object on device.
   type(field_fnl_object),      intent(in)    :: field_fnl                !< Device field helper.
   type(field_object),          intent(in)    :: field                    !< Host field helper.
   type(grid_object),           intent(in)    :: grid                     !< Host grid helper.
   real(R8P),                   intent(inout) :: q_gpu(1:,               &
                                                      1-grid%ngc:,       &
                                                      1-grid%ngc:,       &
                                                      1-grid%ngc:,1:)    !< Field variables on device.
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)         !< PIC variables on device.
   integer(I4P),                intent(in)    :: nv                       !< Number of variables.
   endsubroutine current_weighting_interface_dev

   subroutine field_weighting_interface_dev(self, field_fnl, field, grid, pic_fields_gpu, q_gpu, q_pic_gpu, nv)
   import :: prism_fnl_pic_object, field_fnl_object, field_object, grid_object, I4P, R8P
   class(prism_fnl_pic_object), intent(inout) :: self                     !< PIC object on device.
   type(field_fnl_object),      intent(in)    :: field_fnl                !< Device field helper.
   type(field_object),          intent(in)    :: field                    !< Host field helper.
   type(grid_object),           intent(in)    :: grid                     !< Host grid helper.
   real(R8P),                   intent(inout) :: pic_fields_gpu(1:,1:)    !< Fields at particle locations on device.
   real(R8P),                   intent(in)    :: q_gpu(1:,               &
                                                      1-grid%ngc:,       &
                                                      1-grid%ngc:,       &
                                                      1-grid%ngc:,1:)    !< Field variables on device.
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)         !< PIC variables on device.
   integer(I4P),                intent(in)    :: nv                       !< Number of variables.
   endsubroutine field_weighting_interface_dev
endinterface

contains
   pure function pic_fnl_device_bytes(capacity, ranks, migration_scratch) result(bytes)
   !< Device bytes of the particle arrays of prism_fnl_pic_object, as initialize allocates them (issue #130): the blocks
   !< budget reserves them before the grid exists. migration_scratch as initialize's: no mig_buffer_gpu.
   integer(I4P), intent(in)           :: capacity          !< Particle capacity of a rank.
   integer(I4P), intent(in)           :: ranks             !< MPI processes.
   logical,      intent(in), optional :: migration_scratch !< The migration packs into the caller's scratch.
   integer(I8P)                       :: bytes             !< Bytes.
   integer(I8P)                       :: cap               !< Capacity.
   logical                            :: scratch           !< Local copy of migration_scratch.

   bytes = 0_I8P
   if (capacity <= 0_I4P) return
   cap = int(capacity, I8P)
   bytes = cap*(8_I8P*(PIC_VARIABLES_NUMBER + PIC_FIELDS_NUMBER) + 4_I8P*PIC_NEIGHBOURS_NUMBER) ! q_pic, pic_fields, neighbours
   scratch = .false. ; if (present(migration_scratch)) scratch = migration_scratch
   if (ranks > 1_I4P) bytes = bytes + cap*4_I8P*2_I8P                                            ! mig_index
   if (ranks > 1_I4P .and. .not.scratch) bytes = bytes + cap*8_I8P*PIC_VARIABLES_NUMBER          ! mig_buffer
   endfunction pic_fnl_device_bytes

   function allocated_bytes(self) result(bytes)
   !< Device bytes of the particle arrays allocated now, array by array (issue #130): the end-of-initialization check of
   !< pic_fnl_device_bytes.
   class(prism_fnl_pic_object), intent(in) :: self  !< PIC object on device.
   integer(I8P)                            :: bytes !< Bytes.

   bytes = 0_I8P
   if (associated(self%q_pic_gpu))          bytes = bytes + r8_bytes(size(self%q_pic_gpu, kind=I8P))
   if (associated(self%pic_fields_gpu))     bytes = bytes + r8_bytes(size(self%pic_fields_gpu, kind=I8P))
   if (associated(self%neighbour_list_gpu)) bytes = bytes + i4_bytes(size(self%neighbour_list_gpu, kind=I8P))
   if (associated(self%mig_index_gpu))      bytes = bytes + i4_bytes(size(self%mig_index_gpu, kind=I8P))
   if (associated(self%fate_index_gpu))     bytes = bytes + i4_bytes(size(self%fate_index_gpu, kind=I8P))
   if (associated(self%fate_x_gpu))         bytes = bytes + r8_bytes(size(self%fate_x_gpu, kind=I8P))
   if (associated(self%fate_phi_gpu))       bytes = bytes + r8_bytes(size(self%fate_phi_gpu, kind=I8P))
   if (associated(self%fate_sum_gpu))       bytes = bytes + r8_bytes(size(self%fate_sum_gpu, kind=I8P))
   if (associated(self%mig_buffer_gpu))     bytes = bytes + r8_bytes(size(self%mig_buffer_gpu, kind=I8P))
   contains
      pure function r8_bytes(n) result(b)
      integer(I8P), intent(in) :: n
      integer(I8P)             :: b
      b = n*storage_size(1._R8P, kind=I8P)/8_I8P
      endfunction r8_bytes
      pure function i4_bytes(n) result(b)
      integer(I8P), intent(in) :: n
      integer(I8P)             :: b
      b = n*storage_size(1_I4P, kind=I8P)/8_I8P
      endfunction i4_bytes
   endfunction allocated_bytes

   subroutine destroy(self)
   !< Free device and host staging data owned by this object.
   class(prism_fnl_pic_object), intent(inout) :: self !< PIC object on device.

   if (associated(self%q_pic_gpu)) then
      call dev_free(self%q_pic_gpu, mydev)
      nullify(self%q_pic_gpu)
   endif
   if (associated(self%fate_index_gpu)) call dev_free(self%fate_index_gpu, mydev)
   if (associated(self%fate_x_gpu))     call dev_free(self%fate_x_gpu, mydev)
   if (associated(self%fate_phi_gpu))   call dev_free(self%fate_phi_gpu, mydev)
   if (associated(self%fate_sum_gpu))   call dev_free(self%fate_sum_gpu, mydev)
   nullify(self%fate_index_gpu, self%fate_x_gpu, self%fate_phi_gpu, self%fate_sum_gpu)
   if (associated(self%mig_index_gpu)) then
      call dev_free(self%mig_index_gpu, mydev)
      nullify(self%mig_index_gpu)
   endif
   if (associated(self%mig_buffer_gpu)) then
      call dev_free(self%mig_buffer_gpu, mydev)
      nullify(self%mig_buffer_gpu)
   endif
   if (associated(self%pic_fields_gpu)) then
      call dev_free(self%pic_fields_gpu, mydev)
      nullify(self%pic_fields_gpu)
   endif
   if (associated(self%neighbour_list_gpu)) then
      call dev_free(self%neighbour_list_gpu, mydev)
      nullify(self%neighbour_list_gpu)
   endif
   if (allocated(self%buf_q_pic_R8P)) deallocate(self%buf_q_pic_R8P)
   if (allocated(self%buf_pic_fields_R8P)) deallocate(self%buf_pic_fields_R8P)
   if (allocated(self%buf_neighbour_list_I4P)) deallocate(self%buf_neighbour_list_I4P)
   self%db2_q_pic = 0_I4P
   self%hb2_q_pic = 0_I4P
   self%db2_pic_fields = 0_I4P
   self%hb2_pic_fields = 0_I4P
   self%db2_neighbour_list = 0_I4P
   self%hb2_neighbour_list = 0_I4P
   self%particle_number = 0_I4P
   self%n_ions = 0_I4P
   self%n_electrons = 0_I4P
   self%n_neutrals = 0_I4P
   nullify(self%particle_cartesian_grid_index_dev)
   nullify(self%particle_weighting_dev)
   nullify(self%current_weighting_dev)
   nullify(self%field_weighting_dev)
   endsubroutine destroy

   subroutine copy_cpu_gpu(self, pic, q_pic, pic_fields, verbose)
   !< Copy PIC data from CPU to GPU.
   class(prism_fnl_pic_object), intent(inout)         :: self             !< PIC object on device.
   class(prism_pic_object),     intent(in)            :: pic              !< PIC object on host.
   real(R8P),                   intent(in), target    :: q_pic(1:,1:)     !< PIC variables on host.
   real(R8P),                   intent(in), target    :: pic_fields(1:,1:) !< Fields at particle locations on host.
   logical,                     intent(in), optional  :: verbose          !< Trigger verbose output.
   logical                                            :: verbose_         !< Trigger verbose output, local var.

   verbose_ = .false. ; if (present(verbose)) verbose_ = verbose
   if (.not.associated(self%q_pic_gpu)) return ! no particles in the whole run; a rank with none still zeroes and copies
   if (verbose_) call mpih%print_message('prism_fnl_pic_object%copy_cpu_gpu start')
   call dev_memcpy_to_device(bb=self%db2_q_pic,              tb=self%hb2_q_pic,              &
                             dst=self%q_pic_gpu,             src=q_pic,                       &
                             buf=self%buf_q_pic_R8P)
   call dev_memcpy_to_device(bb=self%db2_pic_fields,         tb=self%hb2_pic_fields,         &
                             dst=self%pic_fields_gpu,        src=pic_fields,                  &
                             buf=self%buf_pic_fields_R8P)
   call dev_memcpy_to_device(bb=self%db2_neighbour_list,     tb=self%hb2_neighbour_list,     &
                             dst=self%neighbour_list_gpu,    src=pic%neighbour_list,          &
                             buf=self%buf_neighbour_list_I4P)
   if (verbose_) call mpih%print_message('prism_fnl_pic_object%copy_cpu_gpu finish')
   endsubroutine copy_cpu_gpu

   subroutine copy_gpu_cpu(self, pic, q_pic, pic_fields, verbose)
   !< Copy PIC data from GPU to CPU.
   class(prism_fnl_pic_object), intent(inout)          :: self              !< PIC object on device.
   class(prism_pic_object),     intent(inout)          :: pic               !< PIC object on host.
   real(R8P),                   intent(inout), target  :: q_pic(1:,1:)      !< PIC variables on host.
   real(R8P),                   intent(inout), target  :: pic_fields(1:,1:) !< Fields at particle locations on host.
   logical,                     intent(in), optional   :: verbose           !< Trigger verbose output.
   logical                                             :: verbose_          !< Trigger verbose output, local var.

   verbose_ = .false. ; if (present(verbose)) verbose_ = verbose
   if (.not.associated(self%q_pic_gpu)) return ! no particles in the whole run; a rank with none still zeroes and copies
   if (verbose_) call mpih%print_message('prism_fnl_pic_object%copy_gpu_cpu start')
   call dev_memcpy_from_device(bb=self%db2_q_pic,           tb=self%hb2_q_pic,           &
                               dst=q_pic,                   src=self%q_pic_gpu,           &
                               buf=self%buf_q_pic_R8P)
   call dev_memcpy_from_device(bb=self%db2_pic_fields,      tb=self%hb2_pic_fields,      &
                               dst=pic_fields,              src=self%pic_fields_gpu,      &
                               buf=self%buf_pic_fields_R8P)
   call dev_memcpy_from_device(bb=self%db2_neighbour_list,  tb=self%hb2_neighbour_list,  &
                               dst=pic%neighbour_list,      src=self%neighbour_list_gpu,  &
                               buf=self%buf_neighbour_list_I4P)
   if (verbose_) call mpih%print_message('prism_fnl_pic_object%copy_gpu_cpu finish')
   endsubroutine copy_gpu_cpu

   subroutine copy_q_pic_gpu_cpu(self, q_pic, verbose)
   !< Copy only PIC particle state from GPU to CPU.
   class(prism_fnl_pic_object), intent(inout)        :: self         !< PIC object on device.
   real(R8P),                   intent(inout), target :: q_pic(1:,1:) !< PIC variables on host.
   logical,                     intent(in), optional :: verbose      !< Trigger verbose output.
   logical                                           :: verbose_     !< Trigger verbose output, local var.

   verbose_ = .false. ; if (present(verbose)) verbose_ = verbose
   if (.not.associated(self%q_pic_gpu)) return ! no particles in the whole run; a rank with none still zeroes and copies
   if (verbose_) call mpih%print_message('prism_fnl_pic_object%copy_q_pic_gpu_cpu start')
   call dev_memcpy_from_device(bb=self%db2_q_pic, tb=self%hb2_q_pic, dst=q_pic, src=self%q_pic_gpu, buf=self%buf_q_pic_R8P)
   if (verbose_) call mpih%print_message('prism_fnl_pic_object%copy_q_pic_gpu_cpu finish')
   endsubroutine copy_q_pic_gpu_cpu

   subroutine initialize(self, pic, q_pic, pic_fields, migration_scratch)
   !< Initialize PIC device mirrors and dispatch hooks.
   !< migration_scratch (issue #112 A5): the caller hands migrate_particles_dev a free device array [capacity,
   !< PIC_VARIABLES_NUMBER] at every migration (the conserving stage target), so mig_buffer_gpu is not allocated.
   implicit none
   class(prism_fnl_pic_object), intent(inout)        :: self              !< PIC object on device.
   type(prism_pic_object),      intent(in)           :: pic               !< PIC object on host.
   real(R8P),                   intent(in), target   :: q_pic(1:,1:)      !< PIC variables on host.
   real(R8P),                   intent(in), target   :: pic_fields(1:,1:) !< Fields at particle locations on host.
   logical,                     intent(in), optional :: migration_scratch !< The migration packs into a scratch.
   integer(I4P)                                :: ierr              !< Error status.
   integer(I4P)                                :: capacity          !< Particle arrays capacity of the rank.
   integer(I4P)                                :: f                 !< Counter.

   call mpih%print_message('prism_fnl_pic_object%initialize start')
   call self%destroy()
   self%mig_scratch = .false. ; if (present(migration_scratch)) self%mig_scratch = migration_scratch

   ! the arrays hold the capacity of the rank (issue #112); the particles in them are set by sync_particle_number
   capacity             = pic%particle_capacity
   self%particle_number = min(pic%particle_number, capacity)
   self%n_ions          = pic%n_ions
   self%n_electrons     = pic%n_electrons
   self%n_neutrals      = pic%n_neutrals
   self%sigma           = pic%sigma
   self%cutoff_sigma    = pic%cutoff_sigma
   self%gaussian_support_cells = pic%gaussian_support_cells
   self%filter_deposition = pic%filter_deposition
   self%stencil_radius    = pic%stencil_radius_cells()
   self%is_periodic       = pic%bc%is_periodic
   self%is_absorbing      = pic%bc%is_absorbing
   self%is_wall           = pic%bc%is_wall
   self%is_reflecting     = pic%bc%is_reflecting
   self%wall_model        = pic%bc%wall_model
   self%wall_temperature  = pic%bc%wall_temperature
   self%wall_drift        = pic%bc%wall_drift
   self%wall_seed         = pic%bc%wall_seed
   self%domain_emin       = pic%bc%domain_emin
   self%domain_emax       = pic%bc%domain_emax
   ! phase R6: per-particle walls (inner planes of the PML faces, species and barrier selectors)
   self%fold_faces        = pic%bc%fold_faces
   self%gather_fold       = 0_I4P
   do f=1, 6
      if (btest(pic%bc%fold_faces, f-1) .and. .not.pic%bc%images_in_ghosts(f)) self%gather_fold = ibset(self%gather_fold, f-1)
   enddo
   self%wall_fold         = [pic%bc%wall_selector, pic%bc%face_reflects, pic%bc%species_reflects, pic%bc%wall_index]
   self%wall_x            = pic%bc%wall_x
   self%wall_barrier      = pic%bc%wall_barrier
   self%may_reflect       = pic%bc%may_reflect
   self%species_model     = pic%bc%species_model
   self%barrier_model     = pic%bc%barrier_model
   self%decide_distance   = pic%bc%decide_distance
   self%reset_distance    = pic%bc%reset_distance
   self%domain_length     = pic%bc%domain_length

   self%particle_cartesian_grid_index_dev => particle_cartesian_grid_index_dev_impl

   select case(trim(pic%particle_weighting_model))
   case('NGP')
      self%particle_weighting_dev => NGP_charge_weighting_dev
   case('CIC')
      self%particle_weighting_dev => CIC_charge_weighting_dev
   case('TSC')
      self%particle_weighting_dev => TSC_charge_weighting_dev
   case('cubic')
      self%particle_weighting_dev => cubic_charge_weighting_dev
   case('quartic')
      self%particle_weighting_dev => quartic_charge_weighting_dev
   case('quintic')
      self%particle_weighting_dev => quintic_charge_weighting_dev
   case('sextic')
      self%particle_weighting_dev => sextic_charge_weighting_dev
   case('Gaussian')
      self%particle_weighting_dev => Gaussian_charge_weighting_dev
   case default
      call mpih%error_stop(msg=': invalid particle weighting model in prism_fnl_pic_object%initialize')
   endselect

   select case(trim(pic%current_weighting_model))
   case('NGP')
      self%current_weighting_dev => NGP_current_weighting_dev
   case('CIC')
      self%current_weighting_dev => CIC_current_weighting_dev
   case('TSC')
      self%current_weighting_dev => TSC_current_weighting_dev
   case('cubic')
      self%current_weighting_dev => cubic_current_weighting_dev
   case('quartic')
      self%current_weighting_dev => quartic_current_weighting_dev
   case('quintic')
      self%current_weighting_dev => quintic_current_weighting_dev
   case('sextic')
      self%current_weighting_dev => sextic_current_weighting_dev
   case('Gaussian')
      self%current_weighting_dev => Gaussian_current_weighting_dev
   case(CONSERVING_CURRENT_WEIGHTING_MODEL)
      ! CPU parity (prism_pic_object%initialize): bind the direct deposit of the particle shape; the conserving current
      ! itself is built by prism_fnl_pic_conserving_object.
      select case(trim(pic%particle_weighting_model))
      case('NGP')      ; self%current_weighting_dev => NGP_current_weighting_dev
      case('CIC')      ; self%current_weighting_dev => CIC_current_weighting_dev
      case('TSC')      ; self%current_weighting_dev => TSC_current_weighting_dev
      case('cubic')    ; self%current_weighting_dev => cubic_current_weighting_dev
      case('quartic')  ; self%current_weighting_dev => quartic_current_weighting_dev
      case('quintic')  ; self%current_weighting_dev => quintic_current_weighting_dev
      case('sextic')   ; self%current_weighting_dev => sextic_current_weighting_dev
      case('Gaussian') ; self%current_weighting_dev => Gaussian_current_weighting_dev
      case default
         call mpih%error_stop(msg=': invalid particle weighting model for conserving current initialization')
      endselect
   case default
      call mpih%error_stop(msg=': invalid current weighting model in prism_fnl_pic_object%initialize')
   endselect

   select case(trim(pic%field_weighting_model))
   case('0D')
      self%field_weighting_dev => zeroD_field_weighting_dev
   case('1D')
      self%field_weighting_dev => oneD_field_weighting_dev
   case('2D')
      self%field_weighting_dev => twoD_field_weighting_dev
   case('3D')
      self%field_weighting_dev => threeD_field_weighting_dev
   case('4D')
      self%field_weighting_dev => fourD_field_weighting_dev
   case('5D')
      self%field_weighting_dev => fiveD_field_weighting_dev
   case('6D')
      self%field_weighting_dev => sixD_field_weighting_dev
   case('Gaussian')
      self%field_weighting_dev => Gaussian_field_weighting_dev
   case default
      if (.not.pic%coherent_gather()) &
         call mpih%error_stop(msg=': invalid field weighting model in prism_fnl_pic_object%initialize')
      ! coherent gathers: the particle-shape gather (on the P^T-filtered fields of conserving_fnl for totorica and
      ! esirkepov_Q<N>, which also switch the binomial filter off; CPU twin: shape_field_weighting)
      select case(trim(pic%particle_weighting_model))
      case('NGP')      ; self%field_weighting_dev => zeroD_field_weighting_dev
      case('CIC')      ; self%field_weighting_dev => oneD_field_weighting_dev
      case('TSC')      ; self%field_weighting_dev => twoD_field_weighting_dev
      case('cubic')    ; self%field_weighting_dev => threeD_field_weighting_dev
      case('quartic')  ; self%field_weighting_dev => fourD_field_weighting_dev
      case('quintic')  ; self%field_weighting_dev => fiveD_field_weighting_dev
      case('sextic')   ; self%field_weighting_dev => sixD_field_weighting_dev
      case('Gaussian') ; self%field_weighting_dev => Gaussian_field_weighting_dev
      endselect
   endselect

   if (capacity == 0) then
      call mpih%print_message('prism_fnl_pic_object%initialize finish (no particles: nothing on device)')
      return
   endif

   call dev_alloc(fptr_dev=self%q_pic_gpu,          ubounds=[capacity, PIC_VARIABLES_NUMBER ], &
                  lbounds=[1,1], ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate q_pic_gpu in prism_fnl_pic_object%initialize')
   call dev_alloc(fptr_dev=self%pic_fields_gpu,     ubounds=[capacity, PIC_FIELDS_NUMBER    ], &
                  lbounds=[1,1], ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate pic_fields_gpu in prism_fnl_pic_object%initialize')
   call dev_alloc(fptr_dev=self%neighbour_list_gpu, ubounds=[capacity, PIC_NEIGHBOURS_NUMBER], &
                  lbounds=[1,1], ierr=ierr)
   if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate neighbour_list_gpu in prism_fnl_pic_object%initialize')
   ! the migration buffers, needed from the first step on: allocated here, as pic_fnl_device_bytes counts them (issue #130)
   if (mpih%procs_number > 1_I4P) then
      call dev_alloc(fptr_dev=self%mig_index_gpu, ubounds=[2*capacity], lbounds=[1], ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate mig_index_gpu in prism_fnl_pic_object%initialize')
      if (.not.self%mig_scratch) then
         call dev_alloc(fptr_dev=self%mig_buffer_gpu, ubounds=[PIC_VARIABLES_NUMBER*capacity], lbounds=[1], ierr=ierr)
         if (ierr /= 0_I4P) &
            call mpih%error_stop(msg=': failed to allocate mig_buffer_gpu in prism_fnl_pic_object%initialize')
      endif
   endif
   allocate(self%buf_q_pic_R8P(1:capacity,1:PIC_VARIABLES_NUMBER), stat=ierr)
   if (ierr /= 0) call mpih%error_stop(msg=': failed host allocation of buf_q_pic_R8P in prism_fnl_pic_object%initialize')
   allocate(self%buf_pic_fields_R8P(1:capacity,1:PIC_FIELDS_NUMBER), stat=ierr)
   if (ierr /= 0) call mpih%error_stop(msg=': failed host allocation of buf_pic_fields_R8P in prism_fnl_pic_object%initialize')
   allocate(self%buf_neighbour_list_I4P(1:capacity,1:PIC_NEIGHBOURS_NUMBER), stat=ierr)
   if (ierr /= 0) &
      call mpih%error_stop(msg=': failed host allocation of buf_neighbour_list_I4P in prism_fnl_pic_object%initialize')
   self%db2_q_pic(1,:)          = [1_I4P, 1_I4P]
   self%db2_q_pic(2,:)          = [capacity, PIC_VARIABLES_NUMBER]
   self%hb2_q_pic(1,:)          = [1_I4P, 1_I4P]
   self%hb2_q_pic(2,:)          = [PIC_VARIABLES_NUMBER, capacity]
   self%db2_pic_fields(1,:)     = [1_I4P, 1_I4P]
   self%db2_pic_fields(2,:)     = [capacity, PIC_FIELDS_NUMBER]
   self%hb2_pic_fields(1,:)     = [1_I4P, 1_I4P]
   self%hb2_pic_fields(2,:)     = [PIC_FIELDS_NUMBER, capacity]
   self%db2_neighbour_list(1,:) = [1_I4P, 1_I4P]
   self%db2_neighbour_list(2,:) = [capacity, PIC_NEIGHBOURS_NUMBER]
   self%hb2_neighbour_list(1,:) = [1_I4P, 1_I4P]
   self%hb2_neighbour_list(2,:) = [PIC_NEIGHBOURS_NUMBER, capacity]
   call self%copy_cpu_gpu(pic=pic, q_pic=q_pic, pic_fields=pic_fields)
   call mpih%print_message('prism_fnl_pic_object%initialize finish')
   endsubroutine initialize

   subroutine migrate_particles_dev(self, pic, field_fnl, field, grid, scratch)
   !< Hand the particles that left the local blocks to the owner ranks (end of a time step). Device twin of
   !< prism_pic_object%migrate_particles: the ownership flags and the compaction indexes go through the host (deterministic
   !< order), the particles are packed, moved and appended on the device; the departing ones travel through the host
   !< (prism_pic_object%exchange_particles, MPI_Allgatherv). The host pic%particle_number is updated as well. Collective;
   !< with one rank it is a no-op.
   class(prism_fnl_pic_object), intent(inout) :: self      !< PIC object on device.
   type(prism_pic_object),      intent(inout) :: pic       !< PIC object on host.
   type(field_fnl_object),      intent(in)    :: field_fnl !< Device field helper.
   type(field_object),          intent(in)    :: field     !< Host field helper.
   type(grid_object),           intent(in)    :: grid      !< Host grid helper.
   real(R8P), pointer,          intent(in), optional :: scratch(:,:) !< Free device array [capacity, PIC_VARIABLES_NUMBER]
                                                                     !< (issue #112 A5: the packing buffer when the
                                                                     !< object was initialized with migration_scratch).
   integer(I4P), allocatable                  :: owned(:), departed(:), moves(:,:)
   real(R8P),    allocatable                  :: departing(:,:), arrived(:,:), packed(:)
   integer(I4P)                               :: np, capacity, n, k, v, n_dep, n_arrived, n_moves, n_keep, ierr
   integer(I4P), pointer                      :: mig_index_gpu(:), neighbour_list_gpu(:,:)
   real(R8P),    pointer                      :: mig_buffer_gpu(:), q_pic_gpu(:,:)

   if (mpih%procs_number == 1_I4P .or. .not.associated(self%q_pic_gpu)) return
   capacity = size(self%q_pic_gpu, dim=1)
   if (.not.associated(self%mig_index_gpu)) &
      call mpih%error_stop(msg=': migrate_particles_dev without the migration buffers (allocated at initialize)')
   mig_index_gpu => self%mig_index_gpu
   if (self%mig_scratch) then
      ! the packed particles in the storage of the scratch, seen as one contiguous line (no copy, no allocation)
      if (.not.present(scratch)) &
         call mpih%error_stop(msg=': migrate_particles_dev: initialized with migration_scratch but called without it')
      if (.not.associated(scratch)) &
         call mpih%error_stop(msg=': migrate_particles_dev: the migration scratch is not allocated')
      if (size(scratch, kind=I8P) < int(PIC_VARIABLES_NUMBER, I8P)*int(capacity, I8P)) &
         call mpih%error_stop(msg=': migrate_particles_dev: the migration scratch is smaller than the particle arrays')
      call c_f_pointer(c_loc(scratch(1,1)), mig_buffer_gpu, [PIC_VARIABLES_NUMBER*capacity])
   else
      mig_buffer_gpu => self%mig_buffer_gpu
   endif
   q_pic_gpu => self%q_pic_gpu
   neighbour_list_gpu => self%neighbour_list_gpu
   np = self%particle_number

   ! ownership flags
   call self%particle_cartesian_grid_index_dev(field_fnl=field_fnl, field=field, grid=grid, q_pic_gpu=self%q_pic_gpu, &
                                               owned_only=.true.)
   allocate(owned(1:max(1_I4P,np)))
   if (np > 0_I4P) then
      !$acc parallel loop independent DEVICEVAR(mig_index_gpu, neighbour_list_gpu)
      !$omp OMPLOOP DEVICEPTR(mig_index_gpu, neighbour_list_gpu)
      do n=1, np
         mig_index_gpu(n) = neighbour_list_gpu(n,1)
      enddo
      call dev_memcpy_from_device(dst=owned(1:np), src=self%mig_index_gpu(1:np))
   endif
   n_dep = count(owned(1:np) == 0_I4P)
   allocate(departed(n_dep))
   k = 0_I4P
   do n=1, np
      if (owned(n) /= 0_I4P) cycle
      k = k + 1_I4P
      departed(k) = n
   enddo

   ! pack the departing particles: indexes up, particles down
   allocate(departing(PIC_VARIABLES_NUMBER, n_dep))
   if (n_dep > 0_I4P) then
      call dev_memcpy_to_device(dst=self%mig_index_gpu(1:n_dep), src=departed)
      !$acc parallel loop independent collapse(2) DEVICEVAR(mig_index_gpu, mig_buffer_gpu, q_pic_gpu)
      !$omp OMPLOOP collapse(2) DEVICEPTR(mig_index_gpu, mig_buffer_gpu, q_pic_gpu)
      do k=1, n_dep
         do v=1, PIC_VARIABLES_NUMBER
            mig_buffer_gpu(PIC_VARIABLES_NUMBER*(k-1)+v) = q_pic_gpu(mig_index_gpu(k),v)
         enddo
      enddo
      allocate(packed(PIC_VARIABLES_NUMBER*n_dep))
      call dev_memcpy_from_device(dst=packed, src=mig_buffer_gpu(1:PIC_VARIABLES_NUMBER*n_dep))
      departing = reshape(packed, [PIC_VARIABLES_NUMBER, n_dep])
      deallocate(packed)
   endif
   call pic%exchange_particles(field=field, grid=grid, departing=departing, arrived=arrived, n_arrived=n_arrived)

   ! fill the holes with the last particles (same moves as the host twin)
   call compaction_moves(particle_number=np, departed=departed, moves=moves, n_moves=n_moves)
   if (n_moves > 0_I4P) then
      call dev_memcpy_to_device(dst=self%mig_index_gpu(1:2*n_moves), src=reshape(moves(:,1:n_moves), [2*n_moves]))
      !$acc parallel loop independent collapse(2) DEVICEVAR(mig_index_gpu, q_pic_gpu)
      !$omp OMPLOOP collapse(2) DEVICEPTR(mig_index_gpu, q_pic_gpu)
      do k=1, n_moves
         do v=1, PIC_VARIABLES_NUMBER
            q_pic_gpu(mig_index_gpu(2*k),v) = q_pic_gpu(mig_index_gpu(2*k-1),v)
         enddo
      enddo
   endif
   n_keep = np - n_dep
   if (n_keep + n_arrived > capacity) &
      call mpih%error_stop(msg=': PIC migration: local particles exceed the particle arrays capacity '// &
                                   trim(str(capacity,.true.))//': raise [PIC].(particle_capacity_factor) (or remove it)')
   ! append the arrived particles, zero the slots left free
   if (n_arrived > 0_I4P) then
      call dev_memcpy_to_device(dst=mig_buffer_gpu(1:PIC_VARIABLES_NUMBER*n_arrived), &
                                src=reshape(arrived(:,1:n_arrived), [PIC_VARIABLES_NUMBER*n_arrived]))
      !$acc parallel loop independent collapse(2) DEVICEVAR(mig_buffer_gpu, q_pic_gpu)
      !$omp OMPLOOP collapse(2) DEVICEPTR(mig_buffer_gpu, q_pic_gpu)
      do k=1, n_arrived
         do v=1, PIC_VARIABLES_NUMBER
            q_pic_gpu(n_keep+k,v) = mig_buffer_gpu(PIC_VARIABLES_NUMBER*(k-1)+v)
         enddo
      enddo
   endif
   if (n_keep + n_arrived < np) then
      !$acc parallel loop independent collapse(2) DEVICEVAR(q_pic_gpu)
      !$omp OMPLOOP collapse(2) DEVICEPTR(q_pic_gpu)
      do n=n_keep+n_arrived+1, np
         do v=1, PIC_VARIABLES_NUMBER
            q_pic_gpu(n,v) = 0._R8P
         enddo
      enddo
   endif
   self%particle_number = n_keep + n_arrived
   pic%particle_number  = self%particle_number
   call self%particle_cartesian_grid_index_dev(field_fnl=field_fnl, field=field, grid=grid, q_pic_gpu=self%q_pic_gpu)
   endsubroutine migrate_particles_dev

   subroutine sort_particles_dev(self, scratch, ni, nj, nk, ngc)
   !< Order the particles by block and cell (issue #112 A2): the particles of a cell, and the cells of a block, contiguous in
   !< q_pic_gpu, so that neighbouring device threads gather and deposit on neighbouring cells. The key comes from the
   !< particle-cell map (current: the caller refreshes it before and after); the order is a stable radix sort on the host
   !< (16-bit digits), deterministic, so that a restart orders as the uninterrupted run. q_pic_gpu is the only particle
   !< state kept between steps: the stage registers start from it, the map and the fields at the particles are rebuilt.
   !< scratch: a free device array [capacity, PIC_VARIABLES_NUMBER] (the conserving stage target, unused between steps);
   !< the permutation travels in the first column of the particle-cell map, which the caller rebuilds afterwards.
   class(prism_fnl_pic_object), intent(inout) :: self             !< PIC object on device.
   real(R8P),    pointer,       intent(inout) :: scratch(:,:)     !< Free device array [capacity, PIC_VARIABLES_NUMBER].
   integer(I4P),                intent(in)    :: ni, nj, nk, ngc  !< Block cells and ghost cells.
   integer(I4P), allocatable                  :: map(:,:), perm(:), tmp(:)
   integer(I8P), allocatable                  :: key(:)
   integer(I8P)                               :: si, sj, sk, kmax
   integer(I4P)                               :: np, n, v, d, shift, run, cnt, pos(0:65535)
   integer(I4P), pointer                      :: nl(:,:)
   real(R8P),    pointer                      :: qp(:,:), sc(:,:)

   np = self%particle_number
   if (np < 2_I4P) return
   if (size(scratch, dim=1) < np .or. size(scratch, dim=2) < PIC_VARIABLES_NUMBER) &
      call mpih%error_stop(msg=': sort_particles_dev: the scratch array is smaller than the particles')
   ! the whole map array (no section of a device array: a section may be copied through a host temporary)
   allocate(map(size(self%neighbour_list_gpu, dim=1), size(self%neighbour_list_gpu, dim=2)), key(np), perm(np), tmp(np))
   call dev_memcpy_from_device(dst=map, src=self%neighbour_list_gpu)
   ! block, then k, j, i (ghost cells included, so that the key is non-negative and one-to-one for any cell index)
   si = int(ni + 2*ngc + 1, I8P) ; sj = int(nj + 2*ngc + 1, I8P) ; sk = int(nk + 2*ngc + 1, I8P)
   do n=1, np
      key(n) = ((int(max(map(n,1), 0_I4P), I8P)*sk + int(min(max(map(n,4)+ngc, 0_I4P), nk+2*ngc), I8P))*sj + &
                int(min(max(map(n,3)+ngc, 0_I4P), nj+2*ngc), I8P))*si + int(min(max(map(n,2)+ngc, 0_I4P), ni+2*ngc), I8P)
      perm(n) = n
   enddo
   kmax = maxval(key)
   shift = 0_I4P
   do while (shift < 63_I4P .and. ishft(kmax, -shift) > 0_I8P)
      pos = 0_I4P
      do n=1, np
         d = int(iand(ishft(key(perm(n)), -shift), 65535_I8P), I4P)
         pos(d) = pos(d) + 1_I4P
      enddo
      ! exclusive prefix sum: pos(d) = particles with a smaller digit
      run = 0_I4P
      do d=0, 65535
         cnt = pos(d) ; pos(d) = run ; run = run + cnt
      enddo
      do n=1, np
         d = int(iand(ishft(key(perm(n)), -shift), 65535_I8P), I4P)
         pos(d) = pos(d) + 1_I4P
         tmp(pos(d)) = perm(n)
      enddo
      perm = tmp
      shift = shift + 16_I4P
   enddo
   map(1:np,1) = perm
   call dev_memcpy_to_device(dst=self%neighbour_list_gpu, src=map)
   nl => self%neighbour_list_gpu ; qp => self%q_pic_gpu ; sc => scratch
   !$acc parallel loop independent gang vector collapse(2) DEVICEVAR(nl,qp,sc)
   !$omp OMPLOOP collapse(2) DEVICEPTR(nl,qp,sc)
   do v=1, PIC_VARIABLES_NUMBER
      do n=1, np
         sc(n,v) = qp(nl(n,1),v)
      enddo
   enddo
   !$acc parallel loop independent gang vector collapse(2) DEVICEVAR(qp,sc)
   !$omp OMPLOOP collapse(2) DEVICEPTR(qp,sc)
   do v=1, PIC_VARIABLES_NUMBER
      do n=1, np
         qp(n,v) = sc(n,v)
      enddo
   enddo
   endsubroutine sort_particles_dev

   subroutine particle_cartesian_grid_index_dev_impl(self, field_fnl, field, grid, q_pic_gpu, owned_only)
   !< Compute the grid index corresponding to a particle position. Good for cartesian grids only.
   !< CPU twin: prism_pic_object%particle_cartesian_grid_index (ownership first, then the ghost halo of a local block within
   !< halo_margin cells; owned_only skips the halo search and leaves non-owned particles with a zero row, without errors).
   class(prism_fnl_pic_object), intent(inout)        :: self             !< PIC object on device.
   type(field_fnl_object),      intent(in)           :: field_fnl        !< Device field helper.
   type(field_object),          intent(in)           :: field            !< Host field helper.
   type(grid_object),           intent(in)           :: grid             !< Host grid helper.
   real(R8P),                   intent(in)           :: q_pic_gpu(1:,1:) !< PIC variables on device.
   logical,                     intent(in), optional :: owned_only       !< Locate owned particles only, no halo search.
   logical                                    :: owned_only_       !< Locate owned particles only, local var.
   integer(I4P)                               :: n, b, pass        !< Counters.
   integer(I4P)                               :: ngc               !< Ghost cells number.
   integer(I4P)                               :: ni, nj, nk        !< Grid sizes.
   integer(I4P)                               :: m, mm             !< Halo margin (pass 2), margin of the current pass.
   integer(I4P)                               :: blocks_number     !< Number of blocks.
   integer(I4P)                               :: i_p, j_p, k_p     !< Particle cell indices.
   integer(I4P)                               :: block_p           !< Particle block index.
   real(R8P)                                  :: x_p, y_p, z_p     !< Particle coordinates.
   real(R8P)                                  :: dx, dy, dz        !< Local cell spacings.
   real(R8P)                                  :: emin_x, emin_y, emin_z !< Block minimum coordinates.
   real(R8P)                                  :: dmin_x, dmin_y, dmin_z, dmax_x, dmax_y, dmax_z !< Domain bounds.
   logical                                    :: per_x, per_y, per_z !< Periodic particle closure along each axis.
   logical                                    :: abs_xl, abs_xh, abs_yl, abs_yh, abs_zl, abs_zh, absorbing !< Absorbing faces.
   real(R8P)                                  :: xo, yo, zo        !< Position clamped inside along the absorbing faces.
   integer(I4P)                               :: deep              !< Particles beyond an absorbing face deeper than ngc.
   real(R8P), pointer                        :: x_cell_gpu(:,:)   !< Cells x coordinates on GPU.
   real(R8P), pointer                        :: y_cell_gpu(:,:)   !< Cells y coordinates on GPU.
   real(R8P), pointer                        :: z_cell_gpu(:,:)   !< Cells z coordinates on GPU.
   real(R8P), pointer                        :: dxyz_gpu(:,:)     !< Cells deltas on GPU.
   integer(I4P), pointer                     :: neighbour_list_gpu(:,:) !< Neighbour list on GPU.
   integer(I4P)                               :: outside           !< Particles outside the domain.
   integer(I4P)                               :: lost              !< Particles beyond the ghost halo of every local block.
   integer(I4P)                               :: np                !< Particles number (local: no implicit copy of self).

   if (self%particle_number == 0) return
   owned_only_ = .false. ; if (present(owned_only)) owned_only_ = owned_only
   ! CPU twin of the multi-block stencil check of prism_pic_object%particle_cartesian_grid_index
   if (field_fnl%blocks_number > 1_I4P .and. self%stencil_radius > grid%ngc) &
      call mpih%error_stop(msg=': PIC multi-block needs deposit/gather stencils within ngc cells (stencil radius '// &
                                   trim(str(self%stencil_radius,.true.))//', ngc '//trim(str(grid%ngc,.true.))//')')

   ngc = grid%ngc
   ni = grid%ni
   nj = grid%nj
   nk = grid%nk
   m = max(0_I4P, ngc - self%stencil_radius - 1_I4P) ! CPU twin: prism_pic_object%halo_margin_cells
   ! CPU twin of the halo check of prism_pic_object%particle_cartesian_grid_index
   if ((mpih%procs_number > 1_I4P .or. any(self%is_periodic)) .and. m < 1_I4P) &
      call mpih%error_stop(msg=': PIC needs ngc >= stencil radius + 2 = '//trim(str(self%stencil_radius+2_I4P,.true.))// &
                                   ' (ngc '//trim(str(ngc,.true.))//'): one ghost cell of halo for the particles that leave '// &
                                   'the blocks of their rank within a time step (more ranks or periodic faces)')
   if (owned_only_) m = -1_I4P
   dmin_x = grid%domain_emin(1) ; dmin_y = grid%domain_emin(2) ; dmin_z = grid%domain_emin(3)
   dmax_x = grid%domain_emax(1) ; dmax_y = grid%domain_emax(2) ; dmax_z = grid%domain_emax(3)
   per_x = self%is_periodic(1) ; per_y = self%is_periodic(2) ; per_z = self%is_periodic(3)
   ! the walls: absorbing and reflecting faces (beyond a reflecting face a particle is unfolded within the step)
   abs_xl = self%is_wall(1) ; abs_xh = self%is_wall(2) ; abs_yl = self%is_wall(3)
   abs_yh = self%is_wall(4) ; abs_zl = self%is_wall(5) ; abs_zh = self%is_wall(6)
   absorbing = any(self%is_wall)
   deep = 0_I4P
   blocks_number = field_fnl%blocks_number
   x_cell_gpu => field_fnl%x_cell_gpu
   y_cell_gpu => field_fnl%y_cell_gpu
   z_cell_gpu => field_fnl%z_cell_gpu
   dxyz_gpu   => field_fnl%dxyz_gpu
   neighbour_list_gpu => self%neighbour_list_gpu

   outside = 0_I4P
   lost = 0_I4P
   np = self%particle_number
   !$acc parallel loop independent DEVICEVAR(q_pic_gpu, x_cell_gpu, y_cell_gpu, z_cell_gpu, dxyz_gpu, neighbour_list_gpu)&
   !$acc& private(x_p, y_p, z_p, dx, dy, dz, emin_x, emin_y, emin_z, i_p, j_p, k_p, block_p, mm, xo, yo, zo) &
   !$acc& reduction(+:lost,outside,deep)
   !$omp OMPLOOP DEVICEPTR(q_pic_gpu, x_cell_gpu, y_cell_gpu, z_cell_gpu, dxyz_gpu, neighbour_list_gpu) &
   !$omp& private(x_p, y_p, z_p, dx, dy, dz, emin_x, emin_y, emin_z, i_p, j_p, k_p, block_p, mm, xo, yo, zo) &
   !$omp& reduction(+:lost,outside,deep)
   do n = 1, np
      x_p = q_pic_gpu(n,1)
      y_p = q_pic_gpu(n,2)
      z_p = q_pic_gpu(n,3)

      block_p = 0_I4P
      i_p = 0_I4P ; j_p = 0_I4P ; k_p = 0_I4P

      ! pass 1: ownership (interior cells); pass 2: ghost halo within m cells (inside the domain, or beyond a periodic face)
      !$acc loop seq
      do pass = 1, 2
         if (pass == 2) then
            if (m < 0_I4P) exit
            ! outside across a face without particle closure (neither periodic nor absorbing)
            if (((.not.per_x) .and. ((x_p <= dmin_x .and. .not.abs_xl) .or. (x_p > dmax_x .and. .not.abs_xh))) .or. &
                ((.not.per_y) .and. ((y_p <= dmin_y .and. .not.abs_yl) .or. (y_p > dmax_y .and. .not.abs_yh))) .or. &
                ((.not.per_z) .and. ((z_p <= dmin_z .and. .not.abs_zl) .or. (z_p > dmax_z .and. .not.abs_zh)))) then
               outside = outside + 1_I4P
               exit
            endif
         endif
         mm = 0_I4P ; if (pass == 2) mm = m
         !$acc loop seq
         do b = 1, blocks_number
            dx = dxyz_gpu(b,1)
            dy = dxyz_gpu(b,2)
            dz = dxyz_gpu(b,3)
            emin_x = x_cell_gpu(b,1+ngc) - 0.5_R8P * dx
            emin_y = y_cell_gpu(b,1+ngc) - 0.5_R8P * dy
            emin_z = z_cell_gpu(b,1+ngc) - 0.5_R8P * dz
            ! CPU twin: beyond an absorbing face a particle is owned by the block on that face (position clamped inside)
            ! and located at its true cell, in the boundary ghosts; in the halo pass too (the block on the face may belong
            ! to another rank, the particle still in the halo of a block of this one until the migration)
            xo = x_p ; yo = y_p ; zo = z_p
            if (absorbing) then
               if (abs_xl) xo = max(xo, dmin_x + 0.5_R8P*dx)
               if (abs_xh) xo = min(xo, dmax_x - 0.5_R8P*dx)
               if (abs_yl) yo = max(yo, dmin_y + 0.5_R8P*dy)
               if (abs_yh) yo = min(yo, dmax_y - 0.5_R8P*dy)
               if (abs_zl) zo = max(zo, dmin_z + 0.5_R8P*dz)
               if (abs_zh) zo = min(zo, dmax_z - 0.5_R8P*dz)
            endif
            i_p = ceiling((xo - emin_x) / dx, kind=I4P)
            j_p = ceiling((yo - emin_y) / dy, kind=I4P)
            k_p = ceiling((zo - emin_z) / dz, kind=I4P)
            if (i_p >= 1_I4P-mm .and. i_p <= ni+mm .and. &
                j_p >= 1_I4P-mm .and. j_p <= nj+mm .and. &
                k_p >= 1_I4P-mm .and. k_p <= nk+mm) then
               block_p = b
               if (absorbing) then
                  i_p = ceiling((x_p - emin_x) / dx, kind=I4P)
                  j_p = ceiling((y_p - emin_y) / dy, kind=I4P)
                  k_p = ceiling((z_p - emin_z) / dz, kind=I4P)
                  if (min(i_p, j_p, k_p) < 1_I4P-ngc .or. i_p > ni+ngc .or. j_p > nj+ngc .or. k_p > nk+ngc) &
                     deep = deep + 1_I4P
               endif
               exit
            endif
         enddo
         if (block_p > 0_I4P) exit
         if (pass == 2) lost = lost + 1_I4P
      enddo
      if (block_p == 0_I4P) then
         i_p = 0_I4P
         j_p = 0_I4P
         k_p = 0_I4P
      endif

      neighbour_list_gpu(n,1) = block_p
      neighbour_list_gpu(n,2) = i_p
      neighbour_list_gpu(n,3) = j_p
      neighbour_list_gpu(n,4) = k_p
   enddo
   ! CPU twin: a particle outside the domain across a face without particle closure stops the run
   if (outside > 0_I4P) call mpih%error_stop(msg=': '//trim(str(outside,.true.))//' PIC particle(s) outside the '// &
                                                     'domain across a face without particle closure (only periodic is '// &
                                                     'implemented)')
   if (lost > 0_I4P) call mpih%error_stop(msg=': '//trim(str(lost,.true.))//' PIC particle(s) moved beyond the '// &
                                                  'ghost halo of their rank within a time step')
   if (deep > 0_I4P) call mpih%error_stop(msg=': '//trim(str(deep,.true.))//' PIC particle(s) beyond an absorbing '// &
                                                  'face by more than the ghost cells before their removal')
   endsubroutine particle_cartesian_grid_index_dev_impl

   subroutine remove_absorbed_dev(self, pic, q_pic, field_fnl, field, grid)
   !< Remove the particles whose base shape is entirely beyond an absorbing face (end of a step, after the end-of-step
   !< deposit, before the migration). CPU twin: prism_pic_object%remove_absorbed, which does the removal here too: a
   !< device count first (no copy on the steps without absorption), then the particles go through the host and back.
   class(prism_fnl_pic_object), intent(inout)         :: self         !< PIC object on device.
   type(prism_pic_object),      intent(inout)         :: pic          !< PIC object on host.
   real(R8P),                   intent(inout), target :: q_pic(1:,1:) !< PIC variables on host (scratch of the removal).
   type(field_fnl_object),      intent(in)            :: field_fnl    !< Device field helper.
   type(field_object),          intent(in)            :: field        !< Host field helper.
   type(grid_object),           intent(in)            :: grid         !< Host grid helper.
   real(R8P), pointer                                 :: q_pic_gpu(:,:)
   real(R8P)                                          :: depth(3), dl1, dl2, dl3, dh1, dh2, dh3
   logical                                            :: al1, al2, al3, ah1, ah2, ah3
   integer(I4P)                                       :: n, np, absorbed

   if (.not.any(self%is_absorbing)) return
   if (self%particle_number == 0_I4P) return
   q_pic_gpu => self%q_pic_gpu
   np = self%particle_number
   depth = pic%removal_depth(field%dxyz(:,1))
   dl1 = pic%bc%domain_emin(1) - depth(1) ; dh1 = pic%bc%domain_emax(1) + depth(1)
   dl2 = pic%bc%domain_emin(2) - depth(2) ; dh2 = pic%bc%domain_emax(2) + depth(2)
   dl3 = pic%bc%domain_emin(3) - depth(3) ; dh3 = pic%bc%domain_emax(3) + depth(3)
   al1 = self%is_absorbing(1) ; ah1 = self%is_absorbing(2) ; al2 = self%is_absorbing(3)
   ah2 = self%is_absorbing(4) ; al3 = self%is_absorbing(5) ; ah3 = self%is_absorbing(6)
   absorbed = 0_I4P
   !$acc parallel loop independent DEVICEVAR(q_pic_gpu) firstprivate(dl1,dl2,dl3,dh1,dh2,dh3,al1,al2,al3,ah1,ah2,ah3) &
   !$acc& reduction(+:absorbed)
   !$omp OMPLOOP DEVICEPTR(q_pic_gpu) firstprivate(dl1,dl2,dl3,dh1,dh2,dh3,al1,al2,al3,ah1,ah2,ah3) reduction(+:absorbed)
   do n=1, np
      if ((al1 .and. q_pic_gpu(n,1) <= dl1) .or. (ah1 .and. q_pic_gpu(n,1) >= dh1) .or. &
          (al2 .and. q_pic_gpu(n,2) <= dl2) .or. (ah2 .and. q_pic_gpu(n,2) >= dh2) .or. &
          (al3 .and. q_pic_gpu(n,3) <= dl3) .or. (ah3 .and. q_pic_gpu(n,3) >= dh3)) absorbed = absorbed + 1_I4P
   enddo
   if (absorbed == 0_I4P) return
   call self%copy_q_pic_gpu_cpu(q_pic=q_pic)
   pic%particle_number = np
   call pic%remove_absorbed(q_pic=q_pic, dxyz=field%dxyz(:,1))
   call dev_memcpy_to_device(bb=self%db2_q_pic, tb=self%hb2_q_pic, dst=self%q_pic_gpu, src=q_pic, buf=self%buf_q_pic_R8P)
   self%particle_number = pic%particle_number
   call self%particle_cartesian_grid_index_dev(field_fnl=field_fnl, field=field, grid=grid, q_pic_gpu=self%q_pic_gpu)
   endsubroutine remove_absorbed_dev

   subroutine reflect_particles_dev(self, step)
   !< Mirror back the particles beyond a wall that reflects them (end of a step, after the end-of-step deposit and the sink
   !< removal, before the periodic wrap and the migration), velocities by the wall model of the face or of their fate. The
   !< walls are the reflecting PEC faces and the inner planes of the PML faces (wall_x), per particle (wall_fold_mask).
   !< CPU twin, same arithmetic and the same counter-based random numbers: prism_pic_bc_object%reflect_particles.
   class(prism_fnl_pic_object), intent(inout) :: self           !< PIC object on device.
   integer(I4P),                intent(in)    :: step           !< Time step (counter of the random numbers).
   real(R8P), pointer                         :: q_pic_gpu(:,:) !< PIC variables on device.
   integer(I4P)                               :: n, d, f, np, t1, t2, seed, ierr, errs, model, pm
   integer(I4P)                               :: wm1, wm2, wm3, wm4, wm5, wm6, sm1, sm2, sm3, bm, wsel, ffaces, frefl, srefl
   integer(I8P)                               :: id
   logical                                    :: rlo, rhi, hit_lo, hit_hi, resampled
   real(R8P)                                  :: wx1, wx2, wx3, wx4, wx5, wx6, lo, hi, tw, dr1, dr2, dr3
   real(R8P)                                  :: inward(3), drift(3), v_n, v_t1, v_t2, sgn, kbt

   if (self%fold_faces == 0_I4P .or. self%particle_number == 0_I4P .or. .not.associated(self%q_pic_gpu)) return
   q_pic_gpu => self%q_pic_gpu
   np = self%particle_number
   wm1 = self%wall_model(1) ; wm2 = self%wall_model(2) ; wm3 = self%wall_model(3)
   wm4 = self%wall_model(4) ; wm5 = self%wall_model(5) ; wm6 = self%wall_model(6)
   sm1 = self%species_model(1) ; sm2 = self%species_model(2) ; sm3 = self%species_model(3) ; bm = self%barrier_model
   wsel = self%wall_fold(1) ; frefl = self%wall_fold(2) ; srefl = self%wall_fold(3) ; ffaces = self%fold_faces
   wx1 = self%wall_x(1) ; wx2 = self%wall_x(2) ; wx3 = self%wall_x(3)
   wx4 = self%wall_x(4) ; wx5 = self%wall_x(5) ; wx6 = self%wall_x(6)
   dr1 = self%wall_drift(1) ; dr2 = self%wall_drift(2) ; dr3 = self%wall_drift(3)
   tw = self%wall_temperature ; seed = self%wall_seed ; kbt = K_B*tw
   errs = 0_I4P
   !$acc parallel loop independent DEVICEVAR(q_pic_gpu) &
   !$acc& firstprivate(wm1,wm2,wm3,wm4,wm5,wm6,sm1,sm2,sm3,bm,wsel,ffaces,frefl,srefl,wx1,wx2,wx3,wx4,wx5,wx6) &
   !$acc& firstprivate(dr1,dr2,dr3,seed,kbt,step) &
   !$acc& private(d,f,t1,t2,ierr,model,pm,id,rlo,rhi,hit_lo,hit_hi,resampled,lo,hi,inward,drift,v_n,v_t1,v_t2,sgn) &
   !$acc& reduction(+:errs)
   !$omp OMPLOOP DEVICEPTR(q_pic_gpu) &
   !$omp& firstprivate(wm1,wm2,wm3,wm4,wm5,wm6,sm1,sm2,sm3,bm,wsel,ffaces,frefl,srefl,wx1,wx2,wx3,wx4,wx5,wx6) &
   !$omp& firstprivate(dr1,dr2,dr3,seed,kbt,step) &
   !$omp& private(d,f,t1,t2,ierr,model,pm,id,rlo,rhi,hit_lo,hit_hi,resampled,lo,hi,inward,drift,v_n,v_t1,v_t2,sgn) &
   !$omp& reduction(+:errs)
   do n=1, np
      resampled = .false.
      inward(1) = 0._R8P ; inward(2) = 0._R8P ; inward(3) = 0._R8P
      drift(1) = dr1 ; drift(2) = dr2 ; drift(3) = dr3
      pm = wall_fold_mask(wsel, q_pic_gpu(n,7), q_pic_gpu(n,PIC_VAR_WALL), ffaces, frefl, srefl)
      !$acc loop seq
      do d=1, 3
         rlo = btest(pm, 2_I4P*d-2_I4P) ; rhi = btest(pm, 2_I4P*d-1_I4P)
         select case(d)
         case(1) ; lo = wx1 ; hi = wx2
         case(2) ; lo = wx3 ; hi = wx4
         case default ; lo = wx5 ; hi = wx6
         endselect
         hit_lo = rlo .and. q_pic_gpu(n,d) <= lo
         hit_hi = (.not.hit_lo) .and. rhi .and. q_pic_gpu(n,d) > hi
         if (hit_lo .or. hit_hi) then
            if (hit_lo) then
               q_pic_gpu(n,d) = 2._R8P*lo - q_pic_gpu(n,d)
               if (q_pic_gpu(n,d) <= lo) q_pic_gpu(n,d) = nearest(lo, 1._R8P)
               f = 2_I4P*d - 1_I4P ; sgn = 1._R8P
            else
               q_pic_gpu(n,d) = 2._R8P*hi - q_pic_gpu(n,d)
               f = 2_I4P*d ; sgn = -1._R8P
            endif
            inward(d) = sgn
            ! the reflection model of the selector (prism_pic_bc_object%reflection_model)
            if (wsel == 1_I4P) then
               if (q_pic_gpu(n,7) < 0._R8P) then
                  model = sm1
               elseif (q_pic_gpu(n,7) > 0._R8P) then
                  model = sm2
               else
                  model = sm3
               endif
            elseif (wsel == 2_I4P) then
               model = bm
            else
               select case(f)
               case(1) ; model = wm1
               case(2) ; model = wm2
               case(3) ; model = wm3
               case(4) ; model = wm4
               case(5) ; model = wm5
               case default ; model = wm6
               endselect
            endif
            t1 = mod(d, 3_I4P) + 1_I4P ; t2 = mod(d+1_I4P, 3_I4P) + 1_I4P
            id = nint(q_pic_gpu(n,PIC_VAR_ID), I8P)
            if (model == 1_I4P) then       ! specular
               q_pic_gpu(n,3+d) = -q_pic_gpu(n,3+d)
            elseif (model == 2_I4P) then   ! diffuse (thermal)
               call wall_thermal_velocity(seed=seed, id=id, step=step, k0=8_I4P*(d-1_I4P)+1_I4P,                    &
                                          sigma=sqrt(kbt/q_pic_gpu(n,8)), drift_n=abs(drift(d)), drift_t1=drift(t1), &
                                          drift_t2=drift(t2), v_n=v_n, v_t1=v_t1, v_t2=v_t2, ierr=ierr)
               errs = errs + ierr
               q_pic_gpu(n,3+d) = sgn*v_n ; q_pic_gpu(n,3+t1) = v_t1 ; q_pic_gpu(n,3+t2) = v_t2
               resampled = .true.
            elseif (model == 3_I4P) then   ! diffuse_elastic
               call wall_elastic_velocity(seed=seed, id=id, step=step, k0=8_I4P*(d-1_I4P)+1_I4P,                    &
                                          speed=sqrt(q_pic_gpu(n,4)**2 + q_pic_gpu(n,5)**2 + q_pic_gpu(n,6)**2), &
                                          v_n=v_n, v_t1=v_t1, v_t2=v_t2)
               q_pic_gpu(n,3+d) = sgn*v_n ; q_pic_gpu(n,3+t1) = v_t1 ; q_pic_gpu(n,3+t2) = v_t2
               resampled = .true.
            endif
         endif
         if ((rlo .and. q_pic_gpu(n,d) <= lo) .or. (rhi .and. q_pic_gpu(n,d) > hi)) errs = errs + 1000000_I4P
      enddo
      if (resampled) then
         !$acc loop seq
         do d=1, 3
            if (inward(d) /= 0._R8P) q_pic_gpu(n,3+d) = inward(d)*abs(q_pic_gpu(n,3+d))
         enddo
      endif
   enddo
   if (errs >= 1000000_I4P) call mpih%error_stop(msg=': PIC particle(s) beyond a reflecting face by more than the '// &
                                                     'domain length in a step')
   if (errs > 0_I4P) call mpih%error_stop(msg=': diffuse wall: the drifting flux sampling did not accept')
   endsubroutine reflect_particles_dev

   subroutine decide_fates_dev(self, pic)
   !< Barrier selector: decide (and reset) the wall fates of the particles (end of a step, after the reflections). CPU twin,
   !< same arithmetic: prism_pic_bc_object%decide_fates.
   class(prism_fnl_pic_object), intent(inout) :: self           !< PIC object on device.
   type(prism_pic_object),      intent(inout) :: pic            !< PIC object on host.
   real(R8P), pointer                         :: q_pic_gpu(:,:) !< PIC variables on device.
   integer(I4P)                               :: n, f, d, m, np
   integer(I4P)                               :: nd      !< Particles deciding with the potential.
   logical                                    :: coulomb !< Barrier from the potential of the particles.
   logical                                    :: mr1, mr2, mr3, mr4, mr5, mr6, mr
   real(R8P)                                  :: wx1, wx2, wx3, wx4, wx5, wx6, wb1, wb2, wb3, wb4, wb5, wb6
   real(R8P)                                  :: dd1, dd2, dd3, rd1, rd2, rd3, wx, wb, dd, rd, dist, v_out

   if (self%wall_fold(1) /= 2_I4P) return
   coulomb = pic%bc%barrier_coulomb
   np = 0_I4P ; if (associated(self%q_pic_gpu)) np = self%particle_number
   if (np == 0_I4P) then
      if (coulomb) call self%settle_fates_dev(pic=pic, nd=0_I4P) ! every rank, also without particles
      return
   endif
   q_pic_gpu => self%q_pic_gpu
   nd = 0_I4P
   mr1 = self%may_reflect(1) ; mr2 = self%may_reflect(2) ; mr3 = self%may_reflect(3)
   mr4 = self%may_reflect(4) ; mr5 = self%may_reflect(5) ; mr6 = self%may_reflect(6)
   wx1 = self%wall_x(1) ; wx2 = self%wall_x(2) ; wx3 = self%wall_x(3)
   wx4 = self%wall_x(4) ; wx5 = self%wall_x(5) ; wx6 = self%wall_x(6)
   wb1 = self%wall_barrier(1) ; wb2 = self%wall_barrier(2) ; wb3 = self%wall_barrier(3)
   wb4 = self%wall_barrier(4) ; wb5 = self%wall_barrier(5) ; wb6 = self%wall_barrier(6)
   dd1 = self%decide_distance(1) ; dd2 = self%decide_distance(2) ; dd3 = self%decide_distance(3)
   rd1 = self%reset_distance(1) ; rd2 = self%reset_distance(2) ; rd3 = self%reset_distance(3)
   !$acc parallel loop independent DEVICEVAR(q_pic_gpu) &
   !$acc& firstprivate(mr1,mr2,mr3,mr4,mr5,mr6,wx1,wx2,wx3,wx4,wx5,wx6,wb1,wb2,wb3,wb4,wb5,wb6,dd1,dd2,dd3,rd1,rd2,rd3) &
   !$acc& firstprivate(coulomb) private(f,d,m,mr,wx,wb,dd,rd,dist,v_out) reduction(+:nd)
   !$omp OMPLOOP DEVICEPTR(q_pic_gpu) &
   !$omp& firstprivate(mr1,mr2,mr3,mr4,mr5,mr6,wx1,wx2,wx3,wx4,wx5,wx6,wb1,wb2,wb3,wb4,wb5,wb6,dd1,dd2,dd3,rd1,rd2,rd3) &
   !$omp& firstprivate(coulomb) private(f,d,m,mr,wx,wb,dd,rd,dist,v_out) reduction(+:nd)
   do n=1, np
      m = nint(q_pic_gpu(n,PIC_VAR_WALL), I4P)
      !$acc loop seq
      do f=1, 6
         select case(f)
         case(1) ; mr = mr1 ; wx = wx1 ; wb = wb1
         case(2) ; mr = mr2 ; wx = wx2 ; wb = wb2
         case(3) ; mr = mr3 ; wx = wx3 ; wb = wb3
         case(4) ; mr = mr4 ; wx = wx4 ; wb = wb4
         case(5) ; mr = mr5 ; wx = wx5 ; wb = wb5
         case default ; mr = mr6 ; wx = wx6 ; wb = wb6
         endselect
         if (.not.mr) cycle
         d = (f + 1_I4P) / 2_I4P
         select case(d)
         case(1) ; dd = dd1 ; rd = rd1
         case(2) ; dd = dd2 ; rd = rd2
         case default ; dd = dd3 ; rd = rd3
         endselect
         if (mod(f, 2_I4P) == 1_I4P) then
            dist = q_pic_gpu(n,d) - wx ; v_out = -q_pic_gpu(n,3+d)
         else
            dist = wx - q_pic_gpu(n,d) ; v_out = q_pic_gpu(n,3+d)
         endif
         if (btest(m, f-1_I4P)) then
            if (dist > rd) m = ibclr(ibclr(m, f-1_I4P), 5_I4P+f)
         elseif (dist <= dd) then
            m = ibset(m, f-1_I4P)
            if (coulomb) then
               m = ibset(m, FATE_PENDING+f-1_I4P)
            elseif (q_pic_gpu(n,7)*wb > 0.5_R8P*q_pic_gpu(n,8)*max(v_out, 0._R8P)**2) then
               m = ibset(m, 5_I4P+f)
            endif
         endif
      enddo
      if (ishft(m, -FATE_PENDING) /= 0_I4P) nd = nd + 1_I4P
      q_pic_gpu(n,PIC_VAR_WALL) = real(m, R8P)
   enddo
   if (coulomb) call self%settle_fates_dev(pic=pic, nd=nd)
   endsubroutine decide_fates_dev

   subroutine settle_fates_dev(self, pic, nd)
   !< Barrier coulomb: the potential of all the other particles at each of those deciding their fate (marker bits
   !< FATE_PENDING+f-1), a direct sum on the device of every rank, and the fates: reflected if bound in it. Collective. CPU
   !< twin: the second half of prism_pic_bc_object%decide_fates.
   class(prism_fnl_pic_object), intent(inout) :: self                 !< PIC object on device.
   type(prism_pic_object),      intent(in)    :: pic                  !< PIC object on host.
   integer(I4P),                intent(in)    :: nd                   !< Deciding particles of this rank.
   integer(I4P), parameter                    :: CHUNK = 2048_I4P     !< Particles of a partial sum.
   integer(I4P), parameter                    :: BATCH = 256_I4P      !< Deciding particles summed together.
   real(R8P),    pointer                      :: q_pic_gpu(:,:), x_gpu(:), phi_gpu(:), sum_gpu(:)
   integer(I4P), pointer                      :: index_gpu(:)
   real(R8P),    allocatable                  :: x(:), x_all(:,:), phi(:) !< Positions (rank, all ranks), potential.
   real(R8P)                                  :: soft2, own, fpe, s, x1, x2, x3
   integer(I4P)                               :: np, nt, first, j, j0, nb, c, nc, n, k, m, pending

   np = 0_I4P ; if (associated(self%q_pic_gpu)) np = self%particle_number
   q_pic_gpu => self%q_pic_gpu
   allocate(x(3*nd))
   if (nd > 0_I4P) then
      call grow_i4(self%fate_index_gpu, nd)
      call grow_r8(self%fate_x_gpu, 3_I4P*nd)
      index_gpu => self%fate_index_gpu ; x_gpu => self%fate_x_gpu
      k = 0_I4P
      !$acc parallel loop independent DEVICEVAR(q_pic_gpu,index_gpu,x_gpu) copy(k) private(j)
      !$omp OMPLOOP DEVICEPTR(q_pic_gpu,index_gpu,x_gpu) map(tofrom:k) private(j)
      do n=1, np
         if (ishft(nint(q_pic_gpu(n,PIC_VAR_WALL), I4P), -FATE_PENDING) /= 0_I4P) then
            !$acc atomic capture
            !$omp atomic capture
            k = k + 1_I4P
            j = k
            !$acc end atomic
            !$omp end atomic
            index_gpu(j) = n
            x_gpu(3*j-2) = q_pic_gpu(n,1) ; x_gpu(3*j-1) = q_pic_gpu(n,2) ; x_gpu(3*j) = q_pic_gpu(n,3)
         endif
      enddo
      call dev_memcpy_from_device(dst=x, src=self%fate_x_gpu(1:3*nd))
   endif
   call pic%bc%gather_deciding(x=reshape(x, [3_I4P,nd]), x_all=x_all, first=first)
   nt = size(x_all, dim=2, kind=I4P)
   if (nt == 0_I4P) return
   allocate(phi(nt)) ; phi = 0._R8P
   soft2 = pic%bc%softening**2
   if (np > 0_I4P) then
      nc = (np - 1_I4P)/CHUNK + 1_I4P
      call grow_r8(self%fate_x_gpu, 3_I4P*nt)
      call grow_r8(self%fate_phi_gpu, nt)
      call grow_r8(self%fate_sum_gpu, nc*min(BATCH, nt))
      x_gpu => self%fate_x_gpu ; phi_gpu => self%fate_phi_gpu ; sum_gpu => self%fate_sum_gpu
      call dev_memcpy_to_device(dst=self%fate_x_gpu(1:3*nt), src=reshape(x_all, [3*nt]))
      do j0=0, nt-1, BATCH
         nb = min(BATCH, nt-j0)
         ! partial sums over chunks of particles, then their sum: both levels parallel also with a single deciding particle
         !$acc parallel loop independent gang collapse(2) DEVICEVAR(q_pic_gpu,x_gpu,sum_gpu) firstprivate(np,nc,j0,soft2) &
         !$acc& private(s,x1,x2,x3)
         !$omp OMPLOOP collapse(2) DEVICEPTR(q_pic_gpu,x_gpu,sum_gpu) firstprivate(np,nc,j0,soft2) private(s,x1,x2,x3,n)
         do j=1, nb
         do c=1, nc
            x1 = x_gpu(3*(j0+j)-2) ; x2 = x_gpu(3*(j0+j)-1) ; x3 = x_gpu(3*(j0+j))
            s = 0._R8P
            !$acc loop vector reduction(+:s)
            do n=(c-1)*CHUNK+1, min(np, c*CHUNK)
               s = s + q_pic_gpu(n,7)/sqrt((q_pic_gpu(n,1)-x1)**2 + (q_pic_gpu(n,2)-x2)**2 + (q_pic_gpu(n,3)-x3)**2 + soft2)
            enddo
            sum_gpu(nc*(j-1)+c) = s
         enddo
         enddo
         !$acc parallel loop independent gang DEVICEVAR(sum_gpu,phi_gpu) firstprivate(nc,j0) private(s)
         !$omp OMPLOOP DEVICEPTR(sum_gpu,phi_gpu) firstprivate(nc,j0) private(s,c)
         do j=1, nb
            s = 0._R8P
            !$acc loop vector reduction(+:s)
            do c=1, nc
               s = s + sum_gpu(nc*(j-1)+c)
            enddo
            phi_gpu(j0+j) = s
         enddo
      enddo
      call dev_memcpy_from_device(dst=phi, src=self%fate_phi_gpu(1:nt))
   endif
   call MPI_ALLREDUCE(MPI_IN_PLACE, phi, nt, MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   if (nd == 0_I4P) return
   call dev_memcpy_to_device(dst=self%fate_phi_gpu(1:nd), src=phi(first+1:first+nd))
   index_gpu => self%fate_index_gpu ; phi_gpu => self%fate_phi_gpu
   fpe = 1._R8P/(4._R8P*acos(-1._R8P)*EPS0) ; own = 1._R8P/pic%bc%softening ! the sum holds the particle itself, at distance 0
   !$acc parallel loop independent DEVICEVAR(q_pic_gpu,index_gpu,phi_gpu) firstprivate(fpe,own) private(n,m,pending)
   !$omp OMPLOOP DEVICEPTR(q_pic_gpu,index_gpu,phi_gpu) firstprivate(fpe,own) private(n,m,pending)
   do j=1, nd
      n = index_gpu(j)
      m = nint(q_pic_gpu(n,PIC_VAR_WALL), I4P)
      pending = ishft(m, -FATE_PENDING)
      m = ibits(m, 0_I4P, FATE_PENDING)
      if (bound_in_potential(q_pic_gpu(n,4), q_pic_gpu(n,5), q_pic_gpu(n,6), q_pic_gpu(n,7), q_pic_gpu(n,8), &
                             fpe*(phi_gpu(j) - own*q_pic_gpu(n,7)))) m = ior(m, ishft(pending, 6_I4P))
      q_pic_gpu(n,PIC_VAR_WALL) = real(m, R8P)
   enddo
   contains
      subroutine grow_i4(a, n)
      !< Device buffer of at least n elements (the content is lost when it grows).
      integer(I4P), pointer, intent(inout) :: a(:) !< Buffer.
      integer(I4P),          intent(in)    :: n    !< Elements.
      integer(I4P)                         :: ierr !< Error status.

      if (associated(a)) then
         if (size(a) >= n) return
         call dev_free(a, mydev) ; nullify(a)
      endif
      call dev_alloc(fptr_dev=a, ubounds=[2_I4P*n], lbounds=[1], ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate the index buffer of the barrier fates')
      endsubroutine grow_i4

      subroutine grow_r8(a, n)
      !< Device buffer of at least n elements (the content is lost when it grows).
      real(R8P), pointer, intent(inout) :: a(:) !< Buffer.
      integer(I4P),       intent(in)    :: n    !< Elements.
      integer(I4P)                      :: ierr !< Error status.

      if (associated(a)) then
         if (size(a) >= n) return
         call dev_free(a, mydev) ; nullify(a)
      endif
      call dev_alloc(fptr_dev=a, ubounds=[2_I4P*n], lbounds=[1], ierr=ierr)
      if (ierr /= 0_I4P) call mpih%error_stop(msg=': failed to allocate a buffer of the barrier fates')
      endsubroutine grow_r8
   endsubroutine settle_fates_dev

   subroutine wrap_periodic_positions_dev(self)
   !< Bring the particles that crossed a periodic face back in the domain (emin, emax], by one domain length. Particles
   !< inside the domain are not touched (bitwise). CPU twin: prism_pic_bc_object%wrap_periodic_positions.
   class(prism_fnl_pic_object), intent(inout) :: self           !< PIC object on device.
   real(R8P), pointer                         :: q_pic_gpu(:,:) !< PIC variables on device.
   integer(I4P)                               :: n              !< Counter.
   integer(I4P)                               :: np             !< Particles number (local: no implicit copy of self).
   integer(I4P)                               :: escaped        !< Particle coordinates still outside after one shift.
   logical                                    :: per_x, per_y, per_z    !< Periodic particle closure along each axis.
   real(R8P)                                  :: dmin_x, dmin_y, dmin_z !< Domain minimum coordinates.
   real(R8P)                                  :: dmax_x, dmax_y, dmax_z !< Domain maximum coordinates.
   real(R8P)                                  :: len_x, len_y, len_z    !< Domain lengths.

   if (.not.any(self%is_periodic) .or. self%particle_number == 0_I4P .or. .not.associated(self%q_pic_gpu)) return
   q_pic_gpu => self%q_pic_gpu
   np = self%particle_number
   per_x = self%is_periodic(1) ; per_y = self%is_periodic(2) ; per_z = self%is_periodic(3)
   dmin_x = self%domain_emin(1) ; dmin_y = self%domain_emin(2) ; dmin_z = self%domain_emin(3)
   dmax_x = self%domain_emax(1) ; dmax_y = self%domain_emax(2) ; dmax_z = self%domain_emax(3)
   len_x = self%domain_length(1) ; len_y = self%domain_length(2) ; len_z = self%domain_length(3)
   escaped = 0_I4P
   !$acc parallel loop independent DEVICEVAR(q_pic_gpu) reduction(+:escaped)
   !$omp OMPLOOP DEVICEPTR(q_pic_gpu) reduction(+:escaped)
   do n = 1, np
      if (per_x) then
         if (q_pic_gpu(n,1) > dmax_x) then
            q_pic_gpu(n,1) = q_pic_gpu(n,1) - len_x
         elseif (q_pic_gpu(n,1) <= dmin_x) then
            q_pic_gpu(n,1) = q_pic_gpu(n,1) + len_x
         endif
         if (q_pic_gpu(n,1) > dmax_x .or. q_pic_gpu(n,1) <= dmin_x) escaped = escaped + 1_I4P
      endif
      if (per_y) then
         if (q_pic_gpu(n,2) > dmax_y) then
            q_pic_gpu(n,2) = q_pic_gpu(n,2) - len_y
         elseif (q_pic_gpu(n,2) <= dmin_y) then
            q_pic_gpu(n,2) = q_pic_gpu(n,2) + len_y
         endif
         if (q_pic_gpu(n,2) > dmax_y .or. q_pic_gpu(n,2) <= dmin_y) escaped = escaped + 1_I4P
      endif
      if (per_z) then
         if (q_pic_gpu(n,3) > dmax_z) then
            q_pic_gpu(n,3) = q_pic_gpu(n,3) - len_z
         elseif (q_pic_gpu(n,3) <= dmin_z) then
            q_pic_gpu(n,3) = q_pic_gpu(n,3) + len_z
         endif
         if (q_pic_gpu(n,3) > dmax_z .or. q_pic_gpu(n,3) <= dmin_z) escaped = escaped + 1_I4P
      endif
   enddo
   if (escaped > 0_I4P) call mpih%error_stop(msg=': '//trim(str(escaped,.true.))//' PIC particle coordinate(s) '// &
                                                     'moved more than one domain length in a step')
   endsubroutine wrap_periodic_positions_dev

   subroutine NGP_charge_weighting_dev(self, field_fnl, field, grid, q_gpu, q_pic_gpu, nv)
   !< Nearest Grid Point weighting of particle charge density to the grid.
   class(prism_fnl_pic_object), intent(inout) :: self                     !< PIC object on device.
   type(field_fnl_object),      intent(in)    :: field_fnl                !< Device field helper.
   type(field_object),          intent(in)    :: field                    !< Host field helper.
   type(grid_object),           intent(in)    :: grid                     !< Host grid helper.
   real(R8P),                   intent(inout) :: q_gpu(1:,               &
                                                      1-grid%ngc:,       &
                                                      1-grid%ngc:,       &
                                                      1-grid%ngc:,1:)    !< Field variables on device.
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)         !< PIC variables on device.
   integer(I4P),                intent(in)    :: nv                       !< Charge variable index.

   call deposit_bspline_charge_dev(self=self, field_fnl=field_fnl, grid=grid, q_gpu=q_gpu, q_pic_gpu=q_pic_gpu, nv=nv, order=0_I4P)
   endsubroutine NGP_charge_weighting_dev

   subroutine CIC_charge_weighting_dev(self, field_fnl, field, grid, q_gpu, q_pic_gpu, nv)
   !< Cloud-in-Cell weighting of particle charge density to the grid.
   class(prism_fnl_pic_object), intent(inout) :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(field_object),          intent(in)    :: field
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv

   call deposit_bspline_charge_dev(self=self, field_fnl=field_fnl, grid=grid, q_gpu=q_gpu, q_pic_gpu=q_pic_gpu, nv=nv, order=1_I4P)
   endsubroutine CIC_charge_weighting_dev

   subroutine TSC_charge_weighting_dev(self, field_fnl, field, grid, q_gpu, q_pic_gpu, nv)
   !< Triangular-Shaped-Cloud weighting of particle charge density to the grid.
   class(prism_fnl_pic_object), intent(inout) :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(field_object),          intent(in)    :: field
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv

   call deposit_bspline_charge_dev(self=self, field_fnl=field_fnl, grid=grid, q_gpu=q_gpu, q_pic_gpu=q_pic_gpu, nv=nv, order=2_I4P)
   endsubroutine TSC_charge_weighting_dev

   subroutine cubic_charge_weighting_dev(self, field_fnl, field, grid, q_gpu, q_pic_gpu, nv)
   !< Cubic B-spline weighting of particle charge density to the grid.
   class(prism_fnl_pic_object), intent(inout) :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(field_object),          intent(in)    :: field
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv

   call deposit_bspline_charge_dev(self=self, field_fnl=field_fnl, grid=grid, q_gpu=q_gpu, q_pic_gpu=q_pic_gpu, nv=nv, order=3_I4P)
   endsubroutine cubic_charge_weighting_dev

   subroutine quartic_charge_weighting_dev(self, field_fnl, field, grid, q_gpu, q_pic_gpu, nv)
   !< Quartic B-spline weighting of particle charge density to the grid.
   class(prism_fnl_pic_object), intent(inout) :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(field_object),          intent(in)    :: field
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv

   call deposit_bspline_charge_dev(self=self, field_fnl=field_fnl, grid=grid, q_gpu=q_gpu, q_pic_gpu=q_pic_gpu, nv=nv, order=4_I4P)
   endsubroutine quartic_charge_weighting_dev

   subroutine quintic_charge_weighting_dev(self, field_fnl, field, grid, q_gpu, q_pic_gpu, nv)
   !< Quintic B-spline weighting of particle charge density to the grid.
   class(prism_fnl_pic_object), intent(inout) :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(field_object),          intent(in)    :: field
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv

   call deposit_bspline_charge_dev(self=self, field_fnl=field_fnl, grid=grid, q_gpu=q_gpu, q_pic_gpu=q_pic_gpu, nv=nv, order=5_I4P)
   endsubroutine quintic_charge_weighting_dev

   subroutine sextic_charge_weighting_dev(self, field_fnl, field, grid, q_gpu, q_pic_gpu, nv)
   !< Sextic B-spline weighting of particle charge density to the grid.
   implicit none
   class(prism_fnl_pic_object), intent(inout) :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(field_object),          intent(in)    :: field
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv

   call deposit_bspline_charge_dev(self=self, field_fnl=field_fnl, grid=grid, q_gpu=q_gpu, q_pic_gpu=q_pic_gpu, nv=nv, order=6_I4P)
   endsubroutine sextic_charge_weighting_dev

   subroutine Gaussian_charge_weighting_dev(self, field_fnl, field, grid, q_gpu, q_pic_gpu, nv)
   !< Gaussian weighting of particle charge density to the grid.
   class(prism_fnl_pic_object), intent(inout) :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(field_object),          intent(in)    :: field
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv

   call deposit_gaussian_charge_dev(self=self, field_fnl=field_fnl, grid=grid, q_gpu=q_gpu, q_pic_gpu=q_pic_gpu, nv=nv)
   endsubroutine Gaussian_charge_weighting_dev

   subroutine NGP_current_weighting_dev(self, field_fnl, field, grid, q_gpu, q_pic_gpu, nv)
   !< Nearest Grid Point weighting of particle current density to the grid.
   class(prism_fnl_pic_object), intent(inout) :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(field_object),          intent(in)    :: field
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv

   call deposit_bspline_current_dev(self=self, field_fnl=field_fnl, grid=grid, q_gpu=q_gpu, q_pic_gpu=q_pic_gpu, nv=nv, order=0_I4P)
   endsubroutine NGP_current_weighting_dev

   subroutine CIC_current_weighting_dev(self, field_fnl, field, grid, q_gpu, q_pic_gpu, nv)
   !< Cloud-in-Cell weighting of particle current density to the grid.
   class(prism_fnl_pic_object), intent(inout) :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(field_object),          intent(in)    :: field
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv

   call deposit_bspline_current_dev(self=self, field_fnl=field_fnl, grid=grid, q_gpu=q_gpu, q_pic_gpu=q_pic_gpu, nv=nv, order=1_I4P)
   endsubroutine CIC_current_weighting_dev

   subroutine TSC_current_weighting_dev(self, field_fnl, field, grid, q_gpu, q_pic_gpu, nv)
   !< Triangular-Shaped-Cloud weighting of particle current density to the grid.
   class(prism_fnl_pic_object), intent(inout) :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(field_object),          intent(in)    :: field
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv

   call deposit_bspline_current_dev(self=self, field_fnl=field_fnl, grid=grid, q_gpu=q_gpu, q_pic_gpu=q_pic_gpu, nv=nv, order=2_I4P)
   endsubroutine TSC_current_weighting_dev

   subroutine cubic_current_weighting_dev(self, field_fnl, field, grid, q_gpu, q_pic_gpu, nv)
   !< Cubic B-spline weighting of particle current density to the grid.
   class(prism_fnl_pic_object), intent(inout) :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(field_object),          intent(in)    :: field
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv

   call deposit_bspline_current_dev(self=self, field_fnl=field_fnl, grid=grid, q_gpu=q_gpu, q_pic_gpu=q_pic_gpu, nv=nv, order=3_I4P)
   endsubroutine cubic_current_weighting_dev

   subroutine quartic_current_weighting_dev(self, field_fnl, field, grid, q_gpu, q_pic_gpu, nv)
   !< Quartic B-spline weighting of particle current density to the grid.
   class(prism_fnl_pic_object), intent(inout) :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(field_object),          intent(in)    :: field
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv

   call deposit_bspline_current_dev(self=self, field_fnl=field_fnl, grid=grid, q_gpu=q_gpu, q_pic_gpu=q_pic_gpu, nv=nv, order=4_I4P)
   endsubroutine quartic_current_weighting_dev

   subroutine quintic_current_weighting_dev(self, field_fnl, field, grid, q_gpu, q_pic_gpu, nv)
   !< Quintic B-spline weighting of particle current density to the grid.
   class(prism_fnl_pic_object), intent(inout) :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(field_object),          intent(in)    :: field
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv

   call deposit_bspline_current_dev(self=self, field_fnl=field_fnl, grid=grid, q_gpu=q_gpu, q_pic_gpu=q_pic_gpu, nv=nv, order=5_I4P)
   endsubroutine quintic_current_weighting_dev

   subroutine sextic_current_weighting_dev(self, field_fnl, field, grid, q_gpu, q_pic_gpu, nv)
   !< Sextic B-spline weighting of particle current density to the grid.
   implicit none
   class(prism_fnl_pic_object), intent(inout) :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(field_object),          intent(in)    :: field
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv

   call deposit_bspline_current_dev(self=self, field_fnl=field_fnl, grid=grid, q_gpu=q_gpu, q_pic_gpu=q_pic_gpu, nv=nv, order=6_I4P)
   endsubroutine sextic_current_weighting_dev

   subroutine Gaussian_current_weighting_dev(self, field_fnl, field, grid, q_gpu, q_pic_gpu, nv)
   !< Gaussian weighting of particle current density to the grid.
   class(prism_fnl_pic_object), intent(inout) :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(field_object),          intent(in)    :: field
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv

   call deposit_gaussian_current_dev(self=self, field_fnl=field_fnl, grid=grid, q_gpu=q_gpu, q_pic_gpu=q_pic_gpu, nv=nv)
   endsubroutine Gaussian_current_weighting_dev

   subroutine zeroD_field_weighting_dev(self, field_fnl, field, grid, pic_fields_gpu, q_gpu, q_pic_gpu, nv)
   !< Zeroth-order spatial interpolation of cell-centered fields to particle locations.
   class(prism_fnl_pic_object), intent(inout) :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(field_object),          intent(in)    :: field
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: pic_fields_gpu(1:,1:)
   real(R8P),                   intent(in)    :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv

   call gather_bspline_fields_dev(self=self, field_fnl=field_fnl, grid=grid, pic_fields_gpu=pic_fields_gpu, q_gpu=q_gpu, &
        q_pic_gpu=q_pic_gpu, order=0_I4P)
   endsubroutine zeroD_field_weighting_dev

   subroutine oneD_field_weighting_dev(self, field_fnl, field, grid, pic_fields_gpu, q_gpu, q_pic_gpu, nv)
   !< First-order spatial interpolation of cell-centered fields to particle locations.
   class(prism_fnl_pic_object), intent(inout) :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(field_object),          intent(in)    :: field
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: pic_fields_gpu(1:,1:)
   real(R8P),                   intent(in)    :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv

   call gather_bspline_fields_dev(self=self, field_fnl=field_fnl, grid=grid, pic_fields_gpu=pic_fields_gpu, q_gpu=q_gpu, &
        q_pic_gpu=q_pic_gpu, order=1_I4P)
   endsubroutine oneD_field_weighting_dev

   subroutine twoD_field_weighting_dev(self, field_fnl, field, grid, pic_fields_gpu, q_gpu, q_pic_gpu, nv)
   !< Second-order spatial interpolation of cell-centered fields to particle locations.
   class(prism_fnl_pic_object), intent(inout) :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(field_object),          intent(in)    :: field
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: pic_fields_gpu(1:,1:)
   real(R8P),                   intent(in)    :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv

   call gather_bspline_fields_dev(self=self, field_fnl=field_fnl, grid=grid, pic_fields_gpu=pic_fields_gpu, q_gpu=q_gpu, &
        q_pic_gpu=q_pic_gpu, order=2_I4P)
   endsubroutine twoD_field_weighting_dev

   subroutine threeD_field_weighting_dev(self, field_fnl, field, grid, pic_fields_gpu, q_gpu, q_pic_gpu, nv)
   !< Third-order spatial interpolation of cell-centered fields to particle locations.
   class(prism_fnl_pic_object), intent(inout) :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(field_object),          intent(in)    :: field
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: pic_fields_gpu(1:,1:)
   real(R8P),                   intent(in)    :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv

   call gather_bspline_fields_dev(self=self, field_fnl=field_fnl, grid=grid, pic_fields_gpu=pic_fields_gpu, q_gpu=q_gpu, &
        q_pic_gpu=q_pic_gpu, order=3_I4P)
   endsubroutine threeD_field_weighting_dev

   subroutine fourD_field_weighting_dev(self, field_fnl, field, grid, pic_fields_gpu, q_gpu, q_pic_gpu, nv)
   !< Fourth-order spatial interpolation of cell-centered fields to particle locations.
   class(prism_fnl_pic_object), intent(inout) :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(field_object),          intent(in)    :: field
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: pic_fields_gpu(1:,1:)
   real(R8P),                   intent(in)    :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv

   call gather_bspline_fields_dev(self=self, field_fnl=field_fnl, grid=grid, pic_fields_gpu=pic_fields_gpu, q_gpu=q_gpu, &
        q_pic_gpu=q_pic_gpu, order=4_I4P)
   endsubroutine fourD_field_weighting_dev

   subroutine fiveD_field_weighting_dev(self, field_fnl, field, grid, pic_fields_gpu, q_gpu, q_pic_gpu, nv)
   !< Fifth-order spatial interpolation of cell-centered fields to particle locations.
   class(prism_fnl_pic_object), intent(inout) :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(field_object),          intent(in)    :: field
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: pic_fields_gpu(1:,1:)
   real(R8P),                   intent(in)    :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv

   call gather_bspline_fields_dev(self=self, field_fnl=field_fnl, grid=grid, pic_fields_gpu=pic_fields_gpu, q_gpu=q_gpu, &
        q_pic_gpu=q_pic_gpu, order=5_I4P)
   endsubroutine fiveD_field_weighting_dev

   subroutine sixD_field_weighting_dev(self, field_fnl, field, grid, pic_fields_gpu, q_gpu, q_pic_gpu, nv)
   !< Sixth-order spatial interpolation of cell-centered fields to particle locations.
   implicit none
   class(prism_fnl_pic_object), intent(inout) :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(field_object),          intent(in)    :: field
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: pic_fields_gpu(1:,1:)
   real(R8P),                   intent(in)    :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv

   call gather_bspline_fields_dev(self=self, field_fnl=field_fnl, grid=grid, pic_fields_gpu=pic_fields_gpu, q_gpu=q_gpu, &
        q_pic_gpu=q_pic_gpu, order=6_I4P)
   endsubroutine sixD_field_weighting_dev

   subroutine Gaussian_field_weighting_dev(self, field_fnl, field, grid, pic_fields_gpu, q_gpu, q_pic_gpu, nv)
   !< Gaussian interpolation of cell-centered fields to particle locations.
   class(prism_fnl_pic_object), intent(inout) :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(field_object),          intent(in)    :: field
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: pic_fields_gpu(1:,1:)
   real(R8P),                   intent(in)    :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv

   call gather_gaussian_fields_dev(self=self, field_fnl=field_fnl, grid=grid, pic_fields_gpu=pic_fields_gpu, q_gpu=q_gpu, &
        q_pic_gpu=q_pic_gpu)
   endsubroutine Gaussian_field_weighting_dev

   subroutine deposit_bspline_charge_dev(self, field_fnl, grid, q_gpu, q_pic_gpu, nv, order)
   !< Deposit particle charge density with centered cardinal B-splines.
   implicit none
   class(prism_fnl_pic_object), intent(in)    :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv
   integer(I4P),                intent(in)    :: order
   integer(I4P)                               :: b, i, j, k, n
   integer(I4P)                               :: ngc, ni, nj, nk, blocks_number
   integer(I4P)                               :: block_p, i_p, j_p, k_p
   integer(I4P)                               :: i_min, i_max, j_min, j_max, k_min, k_max
   real(R8P)                                  :: dx, dy, dz, charge_density
   real(R8P)                                  :: wx, wy, wz, weight
   real(R8P)                                  :: xcx(7), xcy(7), xcz(7), wx7(7), wy7(7), wz7(7), pu_error
   integer(I4P)                               :: m, i_lo, j_lo, k_lo
   logical                                    :: closed
   logical                                    :: absorbing !< Some face absorbs (stencils may pass the ghosts).
   real(R8P),    pointer                      :: x_cell_gpu(:,:), y_cell_gpu(:,:), z_cell_gpu(:,:), dxyz_gpu(:,:)
   integer(I4P), pointer                      :: neighbour_list_gpu(:,:)

   if (.not.associated(self%q_pic_gpu)) return ! no particles in the whole run; a rank with none still zeroes and copies

   ngc = grid%ngc ; ni = grid%ni ; nj = grid%nj ; nk = grid%nk
   blocks_number = field_fnl%blocks_number
   x_cell_gpu => field_fnl%x_cell_gpu
   y_cell_gpu => field_fnl%y_cell_gpu
   z_cell_gpu => field_fnl%z_cell_gpu
   dxyz_gpu   => field_fnl%dxyz_gpu
   neighbour_list_gpu => self%neighbour_list_gpu

   !$acc parallel loop collapse(4) independent DEVICEVAR(q_gpu)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu)
   do k = 1-ngc, nk+ngc
      do j = 1-ngc, nj+ngc
         do i = 1-ngc, ni+ngc
            do b = 1, blocks_number
               q_gpu(b,i,j,k,nv) = 0.0_R8P
            enddo
         enddo
      enddo
   enddo

   absorbing = any(self%is_wall)
   !$acc parallel loop independent DEVICEVAR(q_gpu, q_pic_gpu, x_cell_gpu, y_cell_gpu, z_cell_gpu, dxyz_gpu, neighbour_list_gpu)&
   !$acc& private(block_p, i_p, j_p, k_p, i_min, i_max, j_min, j_max, k_min, k_max, dx, dy, dz, charge_density, wx, wy, wz, weight)&
   !$acc& private(closed, xcx, xcy, xcz, wx7, wy7, wz7, pu_error, m, i_lo, j_lo, k_lo)
   !$omp OMPLOOP DEVICEPTR(q_gpu, q_pic_gpu, x_cell_gpu, y_cell_gpu, z_cell_gpu, dxyz_gpu, neighbour_list_gpu) &
   !$omp& private(block_p, i_p, j_p, k_p, i_min, i_max, j_min, j_max, k_min, k_max, dx, dy, dz, charge_density, wx, wy, wz, weight)&
   !$omp& private(closed, xcx, xcy, xcz, wx7, wy7, wz7, pu_error, m, i_lo, j_lo, k_lo)
   do n = 1, self%particle_number
      block_p = neighbour_list_gpu(n,1)
      if (block_p <= 0_I4P) cycle
      i_p = neighbour_list_gpu(n,2)
      j_p = neighbour_list_gpu(n,3)
      k_p = neighbour_list_gpu(n,4)

      dx = dxyz_gpu(block_p,1)
      dy = dxyz_gpu(block_p,2)
      dz = dxyz_gpu(block_p,3)
      charge_density = q_pic_gpu(n,7) / (dx * dy * dz)

      call set_bspline_stencil_dev(order=order, x_p=q_pic_gpu(n,1), &
                                   x_c=x_cell_gpu(block_p,i_p+ngc), i_p=i_p, &
                                   i_min=i_min, i_max=i_max)
      call set_bspline_stencil_dev(order=order, x_p=q_pic_gpu(n,2), &
                                   x_c=y_cell_gpu(block_p,j_p+ngc), i_p=j_p, &
                                   i_min=j_min, i_max=j_max)
      call set_bspline_stencil_dev(order=order, x_p=q_pic_gpu(n,3), &
                                   x_c=z_cell_gpu(block_p,k_p+ngc), i_p=k_p, &
                                   i_min=k_min, i_max=k_max)

      if (self%filter_deposition) then
         i_min = i_min - 1_I4P ; i_max = i_max + 1_I4P
         j_min = j_min - 1_I4P ; j_max = j_max + 1_I4P
         k_min = k_min - 1_I4P ; k_max = k_max + 1_I4P
      endif

      ! Unfiltered shapes: close each 1D stencil to sum exactly 1 (CPU twin: bspline_closed_weights in
      ! bspline_charge_weighting). The Esirkepov current is built from the same closed weights, so rho must match.
      closed = .not.self%filter_deposition
      ! beyond an absorbing face the stencil may pass the ghosts (CPU twin: analytic centers there, the part beyond the
      ! ghosts dropped below)
      if (closed .and. .not.absorbing) closed = i_min >= 1-ngc .and. i_max <= ni+ngc .and. &
                                                j_min >= 1-ngc .and. j_max <= nj+ngc .and. &
                                                k_min >= 1-ngc .and. k_max <= nk+ngc
      if (closed) then
         ! one stencil array per direction: nvfortran 25.11 -fast can lose a second store into a reused private array
         ! (see particle_support in adam_prism_fnl_pic_conserving_object)
         i_lo = i_min ; j_lo = j_min ; k_lo = k_min
         !$acc loop seq
         do m = 1, i_max-i_min+1
            if (i_min-1+m >= 1-ngc .and. i_min-1+m <= ni+ngc) then
               xcx(m) = x_cell_gpu(block_p,i_min-1+m+ngc)
            else
               xcx(m) = x_cell_gpu(block_p,1+ngc) + real(i_min-2+m, R8P)*dx
            endif
         enddo
         call bspline_closed_weights_dev(order=order, x_p=q_pic_gpu(n,1), x_cell=xcx, n=i_max-i_min+1, dx=dx, w=wx7, &
                                         pu_error=pu_error)
         !$acc loop seq
         do m = 1, j_max-j_min+1
            if (j_min-1+m >= 1-ngc .and. j_min-1+m <= nj+ngc) then
               xcy(m) = y_cell_gpu(block_p,j_min-1+m+ngc)
            else
               xcy(m) = y_cell_gpu(block_p,1+ngc) + real(j_min-2+m, R8P)*dy
            endif
         enddo
         call bspline_closed_weights_dev(order=order, x_p=q_pic_gpu(n,2), x_cell=xcy, n=j_max-j_min+1, dx=dy, w=wy7, &
                                         pu_error=pu_error)
         !$acc loop seq
         do m = 1, k_max-k_min+1
            if (k_min-1+m >= 1-ngc .and. k_min-1+m <= nk+ngc) then
               xcz(m) = z_cell_gpu(block_p,k_min-1+m+ngc)
            else
               xcz(m) = z_cell_gpu(block_p,1+ngc) + real(k_min-2+m, R8P)*dz
            endif
         enddo
         call bspline_closed_weights_dev(order=order, x_p=q_pic_gpu(n,3), x_cell=xcz, n=k_max-k_min+1, dx=dz, w=wz7, &
                                         pu_error=pu_error)
      endif

      i_min = max(i_min, 1-ngc) ; i_max = min(i_max, ni+ngc)
      j_min = max(j_min, 1-ngc) ; j_max = min(j_max, nj+ngc)
      k_min = max(k_min, 1-ngc) ; k_max = min(k_max, nk+ngc)

      !$acc loop seq
      do k = k_min, k_max
         if (closed) then
            wz = wz7(k-k_lo+1)
         else
            wz = effective_bspline_weight_dev(order=order, r=(q_pic_gpu(n,3) - z_cell_gpu(block_p,k+ngc)) / dz, &
                                              filter=self%filter_deposition)
         endif
         !$acc loop seq
         do j = j_min, j_max
            if (closed) then
               wy = wy7(j-j_lo+1)
            else
               wy = effective_bspline_weight_dev(order=order, r=(q_pic_gpu(n,2) - y_cell_gpu(block_p,j+ngc)) / dy, &
                                                 filter=self%filter_deposition)
            endif
            !$acc loop seq
            do i = i_min, i_max
               if (closed) then
                  wx = wx7(i-i_lo+1)
               else
                  wx = effective_bspline_weight_dev(order=order, r=(q_pic_gpu(n,1) - x_cell_gpu(block_p,i+ngc)) / dx, &
                                                    filter=self%filter_deposition)
               endif
               weight = wx * wy * wz
               !$acc atomic update
               !$omp atomic update
               q_gpu(block_p,i,j,k,nv) = q_gpu(block_p,i,j,k,nv) + charge_density * weight
            enddo
         enddo
      enddo
   enddo
   endsubroutine deposit_bspline_charge_dev

   subroutine deposit_gaussian_charge_dev(self, field_fnl, grid, q_gpu, q_pic_gpu, nv)
   !< Deposit particle charge density with Gaussian support.
   implicit none
   class(prism_fnl_pic_object), intent(in)    :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv
   integer(I4P)                               :: b, i, j, k, n
   integer(I4P)                               :: ngc, ni, nj, nk, blocks_number
   integer(I4P)                               :: block_p, i_p, j_p, k_p
   integer(I4P)                               :: i_min, i_max, j_min, j_max, k_min, k_max
   integer(I4P)                               :: ni_sigma, nj_sigma, nk_sigma
   real(R8P)                                  :: dx, dy, dz, sigma_x, sigma_y, sigma_z
   real(R8P)                                  :: inverse_cell_volume, charge_prefactor
   real(R8P)                                  :: rx, ry, rz, wx, wy, wz, weight, weight_sum
   real(R8P)                                  :: cutoff_limit
   real(R8P)                                  :: sx, sy, sz
   real(R8P),    pointer                      :: x_cell_gpu(:,:), y_cell_gpu(:,:), z_cell_gpu(:,:), dxyz_gpu(:,:)
   integer(I4P), pointer                      :: neighbour_list_gpu(:,:)

   if (.not.associated(self%q_pic_gpu)) return ! no particles in the whole run; a rank with none still zeroes and copies

   ngc = grid%ngc ; ni = grid%ni ; nj = grid%nj ; nk = grid%nk
   blocks_number = field_fnl%blocks_number
   x_cell_gpu => field_fnl%x_cell_gpu
   y_cell_gpu => field_fnl%y_cell_gpu
   z_cell_gpu => field_fnl%z_cell_gpu
   dxyz_gpu   => field_fnl%dxyz_gpu
   neighbour_list_gpu => self%neighbour_list_gpu

   !$acc parallel loop collapse(4) independent DEVICEVAR(q_gpu)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu)
   do k = 1-ngc, nk+ngc
      do j = 1-ngc, nj+ngc
         do i = 1-ngc, ni+ngc
            do b = 1, blocks_number
               q_gpu(b,i,j,k,nv) = 0.0_R8P
            enddo
         enddo
      enddo
   enddo

   !$acc parallel loop independent DEVICEVAR(q_gpu, q_pic_gpu, x_cell_gpu, y_cell_gpu, z_cell_gpu, dxyz_gpu, neighbour_list_gpu)&
   !$acc& private(block_p, i_p, j_p, k_p, i_min, i_max, j_min, j_max, k_min, k_max, ni_sigma, nj_sigma, nk_sigma, &
   !$acc&         dx,dy,dz,sigma_x,sigma_y,sigma_z,inverse_cell_volume,charge_prefactor, rx, ry, rz, wx, wy, wz, &
   !$acc&         weight, weight_sum, cutoff_limit, sx, sy, sz)
   !$omp OMPLOOP DEVICEPTR(q_gpu, q_pic_gpu, x_cell_gpu, y_cell_gpu, z_cell_gpu, dxyz_gpu, neighbour_list_gpu) &
   !$omp& private(block_p, i_p, j_p, k_p, i_min, i_max, j_min, j_max, k_min, k_max, ni_sigma, nj_sigma, nk_sigma, &
   !$omp&         dx,dy,dz,sigma_x,sigma_y,sigma_z,inverse_cell_volume,charge_prefactor, rx, ry, rz, wx, wy, wz, &
   !$omp&         weight, weight_sum, cutoff_limit, sx, sy, sz)
   do n = 1, self%particle_number
      block_p = neighbour_list_gpu(n,1)
      if (block_p <= 0_I4P) cycle
      i_p = neighbour_list_gpu(n,2)
      j_p = neighbour_list_gpu(n,3)
      k_p = neighbour_list_gpu(n,4)

      dx = dxyz_gpu(block_p,1)
      dy = dxyz_gpu(block_p,2)
      dz = dxyz_gpu(block_p,3)
      sigma_x = self%sigma
      sigma_y = self%sigma
      sigma_z = self%sigma
      cutoff_limit = self%cutoff_sigma + 64.0_R8P*epsilon(self%cutoff_sigma)*max(1.0_R8P, abs(self%cutoff_sigma))
      sx = dx / sigma_x
      sy = dy / sigma_y
      sz = dz / sigma_z
      inverse_cell_volume = 1.0_R8P / (dx * dy * dz)
      charge_prefactor = q_pic_gpu(n,7) * inverse_cell_volume

      ni_sigma = self%gaussian_support_cells
      nj_sigma = self%gaussian_support_cells
      nk_sigma = self%gaussian_support_cells
      if (self%filter_deposition) then
         ni_sigma = ni_sigma + 1_I4P
         nj_sigma = nj_sigma + 1_I4P
         nk_sigma = nk_sigma + 1_I4P
      endif

      i_min = max(i_p - ni_sigma, 1-ngc) ; i_max = min(i_p + ni_sigma, ni+ngc)
      j_min = max(j_p - nj_sigma, 1-ngc) ; j_max = min(j_p + nj_sigma, nj+ngc)
      k_min = max(k_p - nk_sigma, 1-ngc) ; k_max = min(k_p + nk_sigma, nk+ngc)

      weight_sum = 0.0_R8P
      !$acc loop seq
      do k = k_min, k_max
         rz = (q_pic_gpu(n,3) - z_cell_gpu(block_p,k+ngc)) / sigma_z
         wz = effective_gaussian_weight_dev(r=rz, shift=sz, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
         if (wz <= 0.0_R8P) cycle
         !$acc loop seq
         do j = j_min, j_max
            ry = (q_pic_gpu(n,2) - y_cell_gpu(block_p,j+ngc)) / sigma_y
            wy = effective_gaussian_weight_dev(r=ry, shift=sy, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
            if (wy <= 0.0_R8P) cycle
            !$acc loop seq
            do i = i_min, i_max
               rx = (q_pic_gpu(n,1) - x_cell_gpu(block_p,i+ngc)) / sigma_x
               wx = effective_gaussian_weight_dev(r=rx, shift=sx, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
               if (wx <= 0.0_R8P) cycle
               weight_sum = weight_sum + wx * wy * wz
            enddo
         enddo
      enddo

      if (weight_sum > tiny(1.0_R8P)) then
         !$acc loop seq
         do k = k_min, k_max
            rz = (q_pic_gpu(n,3) - z_cell_gpu(block_p,k+ngc)) / sigma_z
            wz = effective_gaussian_weight_dev(r=rz, shift=sz, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
            if (wz <= 0.0_R8P) cycle
            !$acc loop seq
            do j = j_min, j_max
               ry = (q_pic_gpu(n,2) - y_cell_gpu(block_p,j+ngc)) / sigma_y
               wy = effective_gaussian_weight_dev(r=ry, shift=sy, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
               if (wy <= 0.0_R8P) cycle
               !$acc loop seq
               do i = i_min, i_max
                  rx = (q_pic_gpu(n,1) - x_cell_gpu(block_p,i+ngc)) / sigma_x
                  wx = effective_gaussian_weight_dev(r=rx, shift=sx, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
                  if (wx <= 0.0_R8P) cycle
                  weight = wx * wy * wz / weight_sum
                  !$acc atomic update
                  !$omp atomic update
                  q_gpu(block_p,i,j,k,nv) = q_gpu(block_p,i,j,k,nv) + charge_prefactor * weight
               enddo
            enddo
         enddo
      endif
   enddo
   endsubroutine deposit_gaussian_charge_dev

   subroutine deposit_bspline_current_dev(self, field_fnl, grid, q_gpu, q_pic_gpu, nv, order)
   !< Deposit particle current density with centered cardinal B-splines.
   implicit none
   class(prism_fnl_pic_object), intent(in)    :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv
   integer(I4P),                intent(in)    :: order
   integer(I4P)                               :: b, i, j, k, n
   integer(I4P)                               :: ngc, ni, nj, nk, blocks_number
   integer(I4P)                               :: block_p, i_p, j_p, k_p
   integer(I4P)                               :: i_min, i_max, j_min, j_max, k_min, k_max
   real(R8P)                                  :: dx, dy, dz, prefactor
   real(R8P)                                  :: wx, wy, wz, weight
   real(R8P)                                  :: jx, jy, jz
   real(R8P),    pointer                      :: x_cell_gpu(:,:), y_cell_gpu(:,:), z_cell_gpu(:,:), dxyz_gpu(:,:)
   integer(I4P), pointer                      :: neighbour_list_gpu(:,:)

   if (.not.associated(self%q_pic_gpu)) return ! no particles in the whole run; a rank with none still zeroes and copies

   ngc = grid%ngc ; ni = grid%ni ; nj = grid%nj ; nk = grid%nk
   blocks_number = field_fnl%blocks_number
   x_cell_gpu => field_fnl%x_cell_gpu
   y_cell_gpu => field_fnl%y_cell_gpu
   z_cell_gpu => field_fnl%z_cell_gpu
   dxyz_gpu   => field_fnl%dxyz_gpu
   neighbour_list_gpu => self%neighbour_list_gpu

   !$acc parallel loop collapse(4) independent DEVICEVAR(q_gpu)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu)
   do k = 1-ngc, nk+ngc
      do j = 1-ngc, nj+ngc
         do i = 1-ngc, ni+ngc
            do b = 1, blocks_number
               q_gpu(b,i,j,k,nv-3) = 0.0_R8P
               q_gpu(b,i,j,k,nv-2) = 0.0_R8P
               q_gpu(b,i,j,k,nv-1) = 0.0_R8P
            enddo
         enddo
      enddo
   enddo

   !$acc parallel loop independent DEVICEVAR(q_gpu, q_pic_gpu, x_cell_gpu, y_cell_gpu, z_cell_gpu, dxyz_gpu, neighbour_list_gpu)&
   !$acc& private(block_p,i_p,j_p,k_p,i_min,i_max,j_min,j_max, k_min, k_max, dx, dy, dz, prefactor, wx, wy, wz, weight, jx, jy, jz)
   !$omp OMPLOOP DEVICEPTR(q_gpu, q_pic_gpu, x_cell_gpu, y_cell_gpu, z_cell_gpu, dxyz_gpu, neighbour_list_gpu) &
   !$omp& private(block_p,i_p,j_p,k_p,i_min,i_max,j_min, j_max, k_min, k_max, dx, dy, dz, prefactor, wx, wy, wz, weight, jx, jy, jz)
   do n = 1, self%particle_number
      block_p = neighbour_list_gpu(n,1)
      if (block_p <= 0_I4P) cycle
      i_p = neighbour_list_gpu(n,2)
      j_p = neighbour_list_gpu(n,3)
      k_p = neighbour_list_gpu(n,4)

      dx = dxyz_gpu(block_p,1)
      dy = dxyz_gpu(block_p,2)
      dz = dxyz_gpu(block_p,3)
      prefactor = q_pic_gpu(n,7) / (dx * dy * dz)
      jx = prefactor * q_pic_gpu(n,4)
      jy = prefactor * q_pic_gpu(n,5)
      jz = prefactor * q_pic_gpu(n,6)

      call set_bspline_stencil_dev(order=order, x_p=q_pic_gpu(n,1), &
                                   x_c=x_cell_gpu(block_p,i_p+ngc), i_p=i_p, &
                                   i_min=i_min, i_max=i_max)
      call set_bspline_stencil_dev(order=order, x_p=q_pic_gpu(n,2), &
                                   x_c=y_cell_gpu(block_p,j_p+ngc), i_p=j_p, &
                                   i_min=j_min, i_max=j_max)
      call set_bspline_stencil_dev(order=order, x_p=q_pic_gpu(n,3), &
                                   x_c=z_cell_gpu(block_p,k_p+ngc), i_p=k_p, &
                                   i_min=k_min, i_max=k_max)

      if (self%filter_deposition) then
         i_min = i_min - 1_I4P ; i_max = i_max + 1_I4P
         j_min = j_min - 1_I4P ; j_max = j_max + 1_I4P
         k_min = k_min - 1_I4P ; k_max = k_max + 1_I4P
      endif

      i_min = max(i_min, 1-ngc) ; i_max = min(i_max, ni+ngc)
      j_min = max(j_min, 1-ngc) ; j_max = min(j_max, nj+ngc)
      k_min = max(k_min, 1-ngc) ; k_max = min(k_max, nk+ngc)

      !$acc loop seq
      do k = k_min, k_max
         wz = effective_bspline_weight_dev(order=order, r=(q_pic_gpu(n,3) - z_cell_gpu(block_p,k+ngc)) / dz, &
                                           filter=self%filter_deposition)
         !$acc loop seq
         do j = j_min, j_max
            wy = effective_bspline_weight_dev(order=order, r=(q_pic_gpu(n,2) - y_cell_gpu(block_p,j+ngc)) / dy, &
                                              filter=self%filter_deposition)
            !$acc loop seq
            do i = i_min, i_max
               wx = effective_bspline_weight_dev(order=order, r=(q_pic_gpu(n,1) - x_cell_gpu(block_p,i+ngc)) / dx, &
                                                 filter=self%filter_deposition)
               weight = wx * wy * wz
               !$acc atomic update
               !$omp atomic update
               q_gpu(block_p,i,j,k,nv-3) = q_gpu(block_p,i,j,k,nv-3) + jx * weight
               !$acc atomic update
               !$omp atomic update
               q_gpu(block_p,i,j,k,nv-2) = q_gpu(block_p,i,j,k,nv-2) + jy * weight
               !$acc atomic update
               !$omp atomic update
               q_gpu(block_p,i,j,k,nv-1) = q_gpu(block_p,i,j,k,nv-1) + jz * weight
            enddo
         enddo
      enddo
   enddo
   endsubroutine deposit_bspline_current_dev

   subroutine deposit_gaussian_current_dev(self, field_fnl, grid, q_gpu, q_pic_gpu, nv)
   !< Deposit particle current density with Gaussian support.
   implicit none
   class(prism_fnl_pic_object), intent(in)    :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: nv
   integer(I4P)                               :: b, i, j, k, n
   integer(I4P)                               :: ngc, ni, nj, nk, blocks_number
   integer(I4P)                               :: block_p, i_p, j_p, k_p
   integer(I4P)                               :: i_min, i_max, j_min, j_max, k_min, k_max
   integer(I4P)                               :: ni_sigma, nj_sigma, nk_sigma
   real(R8P)                                  :: dx, dy, dz, sigma_x, sigma_y, sigma_z, inverse_cell_volume
   real(R8P)                                  :: rx, ry, rz, wx, wy, wz, weight, weight_sum
   real(R8P)                                  :: jx, jy, jz
   real(R8P)                                  :: cutoff_limit
   real(R8P)                                  :: sx, sy, sz
   real(R8P),    pointer                      :: x_cell_gpu(:,:), y_cell_gpu(:,:), z_cell_gpu(:,:), dxyz_gpu(:,:)
   integer(I4P), pointer                      :: neighbour_list_gpu(:,:)

   if (.not.associated(self%q_pic_gpu)) return ! no particles in the whole run; a rank with none still zeroes and copies

   ngc = grid%ngc ; ni = grid%ni ; nj = grid%nj ; nk = grid%nk
   blocks_number = field_fnl%blocks_number
   x_cell_gpu => field_fnl%x_cell_gpu
   y_cell_gpu => field_fnl%y_cell_gpu
   z_cell_gpu => field_fnl%z_cell_gpu
   dxyz_gpu   => field_fnl%dxyz_gpu
   neighbour_list_gpu => self%neighbour_list_gpu

   !$acc parallel loop collapse(4) independent DEVICEVAR(q_gpu)
   !$omp OMPLOOP collapse(4) DEVICEPTR(q_gpu)
   do k = 1-ngc, nk+ngc
      do j = 1-ngc, nj+ngc
         do i = 1-ngc, ni+ngc
            do b = 1, blocks_number
               q_gpu(b,i,j,k,nv-3) = 0.0_R8P
               q_gpu(b,i,j,k,nv-2) = 0.0_R8P
               q_gpu(b,i,j,k,nv-1) = 0.0_R8P
            enddo
         enddo
      enddo
   enddo

   !$acc parallel loop independent DEVICEVAR(q_gpu, q_pic_gpu, x_cell_gpu, y_cell_gpu, z_cell_gpu, dxyz_gpu, neighbour_list_gpu)&
   !$acc& private(block_p, i_p, j_p, k_p, i_min, i_max, j_min, j_max, k_min, k_max, ni_sigma, nj_sigma, nk_sigma, &
   !$acc&         dx,dy,dz,sigma_x, sigma_y, sigma_z, inverse_cell_volume, rx, ry, rz, wx, wy, wz, weight, weight_sum, &
   !$acc&         jx, jy, jz, cutoff_limit, sx, sy, sz)
   !$omp OMPLOOP DEVICEPTR(q_gpu, q_pic_gpu, x_cell_gpu, y_cell_gpu, z_cell_gpu, dxyz_gpu, neighbour_list_gpu) &
   !$omp& private(block_p, i_p, j_p, k_p, i_min, i_max, j_min, j_max, k_min, k_max, ni_sigma, nj_sigma, nk_sigma, &
   !$omp&         dx,dy,dz,sigma_x,sigma_y, sigma_z, inverse_cell_volume, rx, ry, rz, wx, wy, wz, weight, weight_sum, &
   !$omp&         jx, jy, jz, cutoff_limit, sx, sy, sz)
   do n = 1, self%particle_number
      block_p = neighbour_list_gpu(n,1)
      if (block_p <= 0_I4P) cycle
      i_p = neighbour_list_gpu(n,2)
      j_p = neighbour_list_gpu(n,3)
      k_p = neighbour_list_gpu(n,4)

      dx = dxyz_gpu(block_p,1)
      dy = dxyz_gpu(block_p,2)
      dz = dxyz_gpu(block_p,3)
      sigma_x = self%sigma
      sigma_y = self%sigma
      sigma_z = self%sigma
      cutoff_limit = self%cutoff_sigma + 64.0_R8P*epsilon(self%cutoff_sigma)*max(1.0_R8P, abs(self%cutoff_sigma))
      sx = dx / sigma_x
      sy = dy / sigma_y
      sz = dz / sigma_z
      inverse_cell_volume = 1.0_R8P / (dx * dy * dz)
      jx = q_pic_gpu(n,7) * q_pic_gpu(n,4) * inverse_cell_volume
      jy = q_pic_gpu(n,7) * q_pic_gpu(n,5) * inverse_cell_volume
      jz = q_pic_gpu(n,7) * q_pic_gpu(n,6) * inverse_cell_volume

      ni_sigma = self%gaussian_support_cells
      nj_sigma = self%gaussian_support_cells
      nk_sigma = self%gaussian_support_cells
      if (self%filter_deposition) then
         ni_sigma = ni_sigma + 1_I4P
         nj_sigma = nj_sigma + 1_I4P
         nk_sigma = nk_sigma + 1_I4P
      endif

      i_min = max(i_p - ni_sigma, 1-ngc) ; i_max = min(i_p + ni_sigma, ni+ngc)
      j_min = max(j_p - nj_sigma, 1-ngc) ; j_max = min(j_p + nj_sigma, nj+ngc)
      k_min = max(k_p - nk_sigma, 1-ngc) ; k_max = min(k_p + nk_sigma, nk+ngc)

      weight_sum = 0.0_R8P
      !$acc loop seq
      do k = k_min, k_max
         rz = (q_pic_gpu(n,3) - z_cell_gpu(block_p,k+ngc)) / sigma_z
         wz = effective_gaussian_weight_dev(r=rz, shift=sz, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
         if (wz <= 0.0_R8P) cycle
         !$acc loop seq
         do j = j_min, j_max
            ry = (q_pic_gpu(n,2) - y_cell_gpu(block_p,j+ngc)) / sigma_y
            wy = effective_gaussian_weight_dev(r=ry, shift=sy, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
            if (wy <= 0.0_R8P) cycle
            !$acc loop seq
            do i = i_min, i_max
               rx = (q_pic_gpu(n,1) - x_cell_gpu(block_p,i+ngc)) / sigma_x
               wx = effective_gaussian_weight_dev(r=rx, shift=sx, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
               if (wx <= 0.0_R8P) cycle
               weight_sum = weight_sum + wx * wy * wz
            enddo
         enddo
      enddo

      if (weight_sum > tiny(1.0_R8P)) then
         !$acc loop seq
         do k = k_min, k_max
            rz = (q_pic_gpu(n,3) - z_cell_gpu(block_p,k+ngc)) / sigma_z
            wz = effective_gaussian_weight_dev(r=rz, shift=sz, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
            if (wz <= 0.0_R8P) cycle
            !$acc loop seq
            do j = j_min, j_max
               ry = (q_pic_gpu(n,2) - y_cell_gpu(block_p,j+ngc)) / sigma_y
               wy = effective_gaussian_weight_dev(r=ry, shift=sy, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
               if (wy <= 0.0_R8P) cycle
               !$acc loop seq
               do i = i_min, i_max
                  rx = (q_pic_gpu(n,1) - x_cell_gpu(block_p,i+ngc)) / sigma_x
                  wx = effective_gaussian_weight_dev(r=rx, shift=sx, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
                  if (wx <= 0.0_R8P) cycle
                  weight = wx * wy * wz / weight_sum
                  !$acc atomic update
                  !$omp atomic update
                  q_gpu(block_p,i,j,k,nv-3) = q_gpu(block_p,i,j,k,nv-3) + jx * weight
                  !$acc atomic update
                  !$omp atomic update
                  q_gpu(block_p,i,j,k,nv-2) = q_gpu(block_p,i,j,k,nv-2) + jy * weight
                  !$acc atomic update
                  !$omp atomic update
                  q_gpu(block_p,i,j,k,nv-1) = q_gpu(block_p,i,j,k,nv-1) + jz * weight
               enddo
            enddo
         enddo
      endif
   enddo
   endsubroutine deposit_gaussian_current_dev

   subroutine gather_bspline_fields_dev(self, field_fnl, grid, pic_fields_gpu, q_gpu, q_pic_gpu, order)
   !< Gather cell-centered fields at particle locations with centered cardinal B-splines.
   implicit none
   class(prism_fnl_pic_object), intent(in)    :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: pic_fields_gpu(1:,1:)
   real(R8P),                   intent(in)    :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P),                intent(in)    :: order
   integer(I4P)                               :: i, j, k, n
   integer(I4P)                               :: ngc, ni, nj, nk
   integer(I4P)                               :: block_p, i_p, j_p, k_p
   integer(I4P)                               :: i_min, i_max, j_min, j_max, k_min, k_max
   real(R8P)                                  :: dx, dy, dz, wx, wy, wz, weight
   real(R8P)                                  :: f1, f2, f3, f4, f5, f6
   real(R8P),    pointer                      :: x_cell_gpu(:,:), y_cell_gpu(:,:), z_cell_gpu(:,:), dxyz_gpu(:,:)
   integer(I4P), pointer                      :: neighbour_list_gpu(:,:)
   ! phase R6: a particle reflected by a wall whose gather ghosts hold no images (inner plane of a PML face, a PEC face that
   ! also absorbs) reads the folded nodes with the vector parity (CPU twin: prism_pic_object%bspline_field_weighting)
   integer(I4P)                               :: gf, pm, wsel, ffaces, frefl, srefl, wl1, wh1, wl2, wh2, wl3, wh3
   integer(I4P)                               :: gi, gj, gk, fi, fj, fk, errs
   real(R8P)                                  :: em1, em2, em3, sx(6), sy(6), sz(6)

   if (self%particle_number == 0) return

   ngc = grid%ngc ; ni = grid%ni ; nj = grid%nj ; nk = grid%nk
   x_cell_gpu => field_fnl%x_cell_gpu
   y_cell_gpu => field_fnl%y_cell_gpu
   z_cell_gpu => field_fnl%z_cell_gpu
   dxyz_gpu   => field_fnl%dxyz_gpu
   neighbour_list_gpu => self%neighbour_list_gpu
   gf = self%gather_fold
   wsel = self%wall_fold(1) ; frefl = self%wall_fold(2) ; srefl = self%wall_fold(3) ; ffaces = self%fold_faces
   wl1 = self%wall_fold(4) ; wh1 = self%wall_fold(5) ; wl2 = self%wall_fold(6)
   wh2 = self%wall_fold(7) ; wl3 = self%wall_fold(8) ; wh3 = self%wall_fold(9)
   em1 = self%domain_emin(1) ; em2 = self%domain_emin(2) ; em3 = self%domain_emin(3)
   errs = 0_I4P

   !$acc parallel loop independent &
   !$acc& DEVICEVAR(pic_fields_gpu,q_gpu,q_pic_gpu,x_cell_gpu,y_cell_gpu,z_cell_gpu,dxyz_gpu,neighbour_list_gpu)&
   !$acc& private(block_p,i_p,j_p,k_p,i_min,i_max,j_min,j_max,k_min,k_max, dx, dy, dz, wx, wy, wz, weight, f1, f2, f3, f4, f5, f6)&
   !$acc& private(pm,gi,gj,gk,fi,fj,fk,sx,sy,sz) &
   !$acc& firstprivate(gf,wsel,ffaces,frefl,srefl,wl1,wh1,wl2,wh2,wl3,wh3,em1,em2,em3) reduction(+:errs)
   !$omp OMPLOOP DEVICEPTR(pic_fields_gpu, q_gpu, q_pic_gpu, x_cell_gpu, y_cell_gpu, z_cell_gpu, dxyz_gpu, neighbour_list_gpu) &
   !$omp& private(block_p,i_p,j_p,k_p,i_min,i_max,j_min,j_max,k_min,k_max, dx, dy, dz, wx, wy, wz, weight, f1, f2, f3, f4, f5, f6)&
   !$omp& private(pm,gi,gj,gk,fi,fj,fk,sx,sy,sz) &
   !$omp& firstprivate(gf,wsel,ffaces,frefl,srefl,wl1,wh1,wl2,wh2,wl3,wh3,em1,em2,em3) reduction(+:errs)
   do n = 1, self%particle_number
      block_p = neighbour_list_gpu(n,1)
      if (block_p <= 0_I4P) then
         pic_fields_gpu(n,1) = 0.0_R8P
         pic_fields_gpu(n,2) = 0.0_R8P
         pic_fields_gpu(n,3) = 0.0_R8P
         pic_fields_gpu(n,4) = 0.0_R8P
         pic_fields_gpu(n,5) = 0.0_R8P
         pic_fields_gpu(n,6) = 0.0_R8P
         cycle
      endif

      i_p = neighbour_list_gpu(n,2)
      j_p = neighbour_list_gpu(n,3)
      k_p = neighbour_list_gpu(n,4)

      dx = dxyz_gpu(block_p,1)
      dy = dxyz_gpu(block_p,2)
      dz = dxyz_gpu(block_p,3)

      call set_bspline_stencil_dev(order=order, x_p=q_pic_gpu(n,1), &
                                   x_c=x_cell_gpu(block_p,i_p+ngc), i_p=i_p, &
                                   i_min=i_min, i_max=i_max)
      call set_bspline_stencil_dev(order=order, x_p=q_pic_gpu(n,2), &
                                   x_c=y_cell_gpu(block_p,j_p+ngc), i_p=j_p, &
                                   i_min=j_min, i_max=j_max)
      call set_bspline_stencil_dev(order=order, x_p=q_pic_gpu(n,3), &
                                   x_c=z_cell_gpu(block_p,k_p+ngc), i_p=k_p, &
                                   i_min=k_min, i_max=k_max)

      if (self%filter_deposition) then
         i_min = i_min - 1_I4P ; i_max = i_max + 1_I4P
         j_min = j_min - 1_I4P ; j_max = j_max + 1_I4P
         k_min = k_min - 1_I4P ; k_max = k_max + 1_I4P
      endif

      i_min = max(i_min, 1-ngc) ; i_max = min(i_max, ni+ngc)
      j_min = max(j_min, 1-ngc) ; j_max = min(j_max, nj+ngc)
      k_min = max(k_min, 1-ngc) ; k_max = min(k_max, nk+ngc)

      f1 = 0.0_R8P ; f2 = 0.0_R8P ; f3 = 0.0_R8P
      f4 = 0.0_R8P ; f5 = 0.0_R8P ; f6 = 0.0_R8P

      pm = 0_I4P
      if (gf /= 0_I4P) pm = iand(gf, wall_fold_mask(wsel, q_pic_gpu(n,7), q_pic_gpu(n,PIC_VAR_WALL), ffaces, frefl, srefl))
      if (pm /= 0_I4P) then
         !$acc loop seq
         do k = k_min, k_max
            wz = effective_bspline_weight_dev(order=order, r=(q_pic_gpu(n,3) - z_cell_gpu(block_p,k+ngc)) / dz, &
                                              filter=self%filter_deposition)
            gk = nint((z_cell_gpu(block_p,k+ngc) - em3)/dz + 0.5_R8P)
            call fold_node_dev(gk, k, 3_I4P, btest(pm,4), btest(pm,5), wl3, wh3, fk, sz)
            !$acc loop seq
            do j = j_min, j_max
               wy = effective_bspline_weight_dev(order=order, r=(q_pic_gpu(n,2) - y_cell_gpu(block_p,j+ngc)) / dy, &
                                                 filter=self%filter_deposition)
               gj = nint((y_cell_gpu(block_p,j+ngc) - em2)/dy + 0.5_R8P)
               call fold_node_dev(gj, j, 2_I4P, btest(pm,2), btest(pm,3), wl2, wh2, fj, sy)
               !$acc loop seq
               do i = i_min, i_max
                  wx = effective_bspline_weight_dev(order=order, r=(q_pic_gpu(n,1) - x_cell_gpu(block_p,i+ngc)) / dx, &
                                                    filter=self%filter_deposition)
                  gi = nint((x_cell_gpu(block_p,i+ngc) - em1)/dx + 0.5_R8P)
                  call fold_node_dev(gi, i, 1_I4P, btest(pm,0), btest(pm,1), wl1, wh1, fi, sx)
                  if (fi < 1-ngc .or. fi > ni+ngc .or. fj < 1-ngc .or. fj > nj+ngc .or. fk < 1-ngc .or. fk > nk+ngc) then
                     errs = errs + 1_I4P
                  else
                     weight = wx * wy * wz
                     f1 = f1 + weight * sx(1)*sy(1)*sz(1) * q_gpu(block_p,fi,fj,fk,1)
                     f2 = f2 + weight * sx(2)*sy(2)*sz(2) * q_gpu(block_p,fi,fj,fk,2)
                     f3 = f3 + weight * sx(3)*sy(3)*sz(3) * q_gpu(block_p,fi,fj,fk,3)
                     f4 = f4 + weight * sx(4)*sy(4)*sz(4) * q_gpu(block_p,fi,fj,fk,4)
                     f5 = f5 + weight * sx(5)*sy(5)*sz(5) * q_gpu(block_p,fi,fj,fk,5)
                     f6 = f6 + weight * sx(6)*sy(6)*sz(6) * q_gpu(block_p,fi,fj,fk,6)
                  endif
               enddo
            enddo
         enddo
         pic_fields_gpu(n,1) = f1
         pic_fields_gpu(n,2) = f2
         pic_fields_gpu(n,3) = f3
         pic_fields_gpu(n,4) = f4
         pic_fields_gpu(n,5) = f5
         pic_fields_gpu(n,6) = f6
         cycle
      endif

      !$acc loop seq
      do k = k_min, k_max
         wz = effective_bspline_weight_dev(order=order, r=(q_pic_gpu(n,3) - z_cell_gpu(block_p,k+ngc)) / dz, &
                                           filter=self%filter_deposition)
         !$acc loop seq
         do j = j_min, j_max
            wy = effective_bspline_weight_dev(order=order, r=(q_pic_gpu(n,2) - y_cell_gpu(block_p,j+ngc)) / dy, &
                                              filter=self%filter_deposition)
            !$acc loop seq
            do i = i_min, i_max
               wx = effective_bspline_weight_dev(order=order, r=(q_pic_gpu(n,1) - x_cell_gpu(block_p,i+ngc)) / dx, &
                                                 filter=self%filter_deposition)
               weight = wx * wy * wz
               f1 = f1 + weight * q_gpu(block_p,i,j,k,1)
               f2 = f2 + weight * q_gpu(block_p,i,j,k,2)
               f3 = f3 + weight * q_gpu(block_p,i,j,k,3)
               f4 = f4 + weight * q_gpu(block_p,i,j,k,4)
               f5 = f5 + weight * q_gpu(block_p,i,j,k,5)
               f6 = f6 + weight * q_gpu(block_p,i,j,k,6)
            enddo
         enddo
      enddo

      pic_fields_gpu(n,1) = f1
      pic_fields_gpu(n,2) = f2
      pic_fields_gpu(n,3) = f3
      pic_fields_gpu(n,4) = f4
      pic_fields_gpu(n,5) = f5
      pic_fields_gpu(n,6) = f6
   enddo
   if (errs > 0_I4P) call mpih%error_stop(msg=': a folded gather node of a reflected PIC particle is outside its block '// &
                                            'and ghosts (more ghost cells needed)')
   endsubroutine gather_bspline_fields_dev

   subroutine gather_gaussian_fields_dev(self, field_fnl, grid, pic_fields_gpu, q_gpu, q_pic_gpu)
   !< Gather cell-centered fields at particle locations with Gaussian support.
   implicit none
   class(prism_fnl_pic_object), intent(in)    :: self
   type(field_fnl_object),      intent(in)    :: field_fnl
   type(grid_object),           intent(in)    :: grid
   real(R8P),                   intent(inout) :: pic_fields_gpu(1:,1:)
   real(R8P),                   intent(in)    :: q_gpu(1:,1-grid%ngc:,1-grid%ngc:,1-grid%ngc:,1:)
   real(R8P),                   intent(in)    :: q_pic_gpu(1:,1:)
   integer(I4P)                               :: i, j, k, n
   integer(I4P)                               :: ngc, ni, nj, nk
   integer(I4P)                               :: block_p, i_p, j_p, k_p
   integer(I4P)                               :: i_min, i_max, j_min, j_max, k_min, k_max
   integer(I4P)                               :: ni_sigma, nj_sigma, nk_sigma
   real(R8P)                                  :: dx, dy, dz, sigma_x, sigma_y, sigma_z
   real(R8P)                                  :: rx, ry, rz, wx, wy, wz, weight, weight_sum
   real(R8P)                                  :: f1, f2, f3, f4, f5, f6
   real(R8P)                                  :: cutoff_limit
   real(R8P)                                  :: sx, sy, sz
   real(R8P),    pointer                      :: x_cell_gpu(:,:), y_cell_gpu(:,:), z_cell_gpu(:,:), dxyz_gpu(:,:)
   integer(I4P), pointer                      :: neighbour_list_gpu(:,:)

   if (self%particle_number == 0) return

   ngc = grid%ngc ; ni = grid%ni ; nj = grid%nj ; nk = grid%nk
   x_cell_gpu => field_fnl%x_cell_gpu
   y_cell_gpu => field_fnl%y_cell_gpu
   z_cell_gpu => field_fnl%z_cell_gpu
   dxyz_gpu   => field_fnl%dxyz_gpu
   neighbour_list_gpu => self%neighbour_list_gpu

   !$acc parallel loop independent &
   !$acc& DEVICEVAR(pic_fields_gpu, q_gpu, q_pic_gpu, x_cell_gpu, y_cell_gpu, z_cell_gpu, dxyz_gpu, neighbour_list_gpu)&
   !$acc& private(block_p,i_p, j_p, k_p, i_min, i_max, j_min, j_max, k_min, k_max, ni_sigma, nj_sigma, nk_sigma, &
   !$acc&         dx, dy, dz, sigma_x, sigma_y, sigma_z, rx, ry, rz, wx, wy, wz, weight, weight_sum, &
   !$acc&         f1, f2, f3, f4, f5, f6, cutoff_limit, sx, sy, sz)
   !$omp OMPLOOP DEVICEPTR(pic_fields_gpu, q_gpu, q_pic_gpu, x_cell_gpu, y_cell_gpu, z_cell_gpu, dxyz_gpu, neighbour_list_gpu) &
   !$omp& private(block_p, i_p, j_p, k_p, i_min, i_max, j_min, j_max, k_min, k_max, ni_sigma, nj_sigma, nk_sigma, &
   !$omp&         dx, dy, dz, sigma_x, sigma_y, sigma_z, rx, ry, rz, wx, wy, wz, weight, weight_sum, &
   !$omp&         f1, f2, f3, f4, f5, f6, cutoff_limit, sx, sy, sz)
   do n = 1, self%particle_number
      block_p = neighbour_list_gpu(n,1)
      if (block_p <= 0_I4P) then
         pic_fields_gpu(n,1) = 0.0_R8P
         pic_fields_gpu(n,2) = 0.0_R8P
         pic_fields_gpu(n,3) = 0.0_R8P
         pic_fields_gpu(n,4) = 0.0_R8P
         pic_fields_gpu(n,5) = 0.0_R8P
         pic_fields_gpu(n,6) = 0.0_R8P
         cycle
      endif

      i_p = neighbour_list_gpu(n,2)
      j_p = neighbour_list_gpu(n,3)
      k_p = neighbour_list_gpu(n,4)

      dx = dxyz_gpu(block_p,1)
      dy = dxyz_gpu(block_p,2)
      dz = dxyz_gpu(block_p,3)
      sigma_x = self%sigma
      sigma_y = self%sigma
      sigma_z = self%sigma
      cutoff_limit = self%cutoff_sigma + 64.0_R8P*epsilon(self%cutoff_sigma)*max(1.0_R8P, abs(self%cutoff_sigma))
      sx = dx / sigma_x
      sy = dy / sigma_y
      sz = dz / sigma_z

      ni_sigma = self%gaussian_support_cells
      nj_sigma = self%gaussian_support_cells
      nk_sigma = self%gaussian_support_cells
      if (self%filter_deposition) then
         ni_sigma = ni_sigma + 1_I4P
         nj_sigma = nj_sigma + 1_I4P
         nk_sigma = nk_sigma + 1_I4P
      endif

      i_min = max(i_p - ni_sigma, 1-ngc) ; i_max = min(i_p + ni_sigma, ni+ngc)
      j_min = max(j_p - nj_sigma, 1-ngc) ; j_max = min(j_p + nj_sigma, nj+ngc)
      k_min = max(k_p - nk_sigma, 1-ngc) ; k_max = min(k_p + nk_sigma, nk+ngc)

      weight_sum = 0.0_R8P
      !$acc loop seq
      do k = k_min, k_max
         rz = (q_pic_gpu(n,3) - z_cell_gpu(block_p,k+ngc)) / sigma_z
         wz = effective_gaussian_weight_dev(r=rz, shift=sz, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
         if (wz <= 0.0_R8P) cycle
         !$acc loop seq
         do j = j_min, j_max
            ry = (q_pic_gpu(n,2) - y_cell_gpu(block_p,j+ngc)) / sigma_y
            wy = effective_gaussian_weight_dev(r=ry, shift=sy, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
            if (wy <= 0.0_R8P) cycle
            !$acc loop seq
            do i = i_min, i_max
               rx = (q_pic_gpu(n,1) - x_cell_gpu(block_p,i+ngc)) / sigma_x
               wx = effective_gaussian_weight_dev(r=rx, shift=sx, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
               if (wx <= 0.0_R8P) cycle
               weight_sum = weight_sum + wx * wy * wz
            enddo
         enddo
      enddo

      f1 = 0.0_R8P ; f2 = 0.0_R8P ; f3 = 0.0_R8P
      f4 = 0.0_R8P ; f5 = 0.0_R8P ; f6 = 0.0_R8P

      if (weight_sum > tiny(1.0_R8P)) then
         !$acc loop seq
         do k = k_min, k_max
            rz = (q_pic_gpu(n,3) - z_cell_gpu(block_p,k+ngc)) / sigma_z
            wz = effective_gaussian_weight_dev(r=rz, shift=sz, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
            if (wz <= 0.0_R8P) cycle
            !$acc loop seq
            do j = j_min, j_max
               ry = (q_pic_gpu(n,2) - y_cell_gpu(block_p,j+ngc)) / sigma_y
               wy = effective_gaussian_weight_dev(r=ry, shift=sy, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
               if (wy <= 0.0_R8P) cycle
               !$acc loop seq
               do i = i_min, i_max
                  rx = (q_pic_gpu(n,1) - x_cell_gpu(block_p,i+ngc)) / sigma_x
                  wx = effective_gaussian_weight_dev(r=rx, shift=sx, cutoff_limit=cutoff_limit, filter=self%filter_deposition)
                  if (wx <= 0.0_R8P) cycle
                  weight = wx * wy * wz / weight_sum
                  f1 = f1 + weight * q_gpu(block_p,i,j,k,1)
                  f2 = f2 + weight * q_gpu(block_p,i,j,k,2)
                  f3 = f3 + weight * q_gpu(block_p,i,j,k,3)
                  f4 = f4 + weight * q_gpu(block_p,i,j,k,4)
                  f5 = f5 + weight * q_gpu(block_p,i,j,k,5)
                  f6 = f6 + weight * q_gpu(block_p,i,j,k,6)
               enddo
            enddo
         enddo
      endif

      pic_fields_gpu(n,1) = f1
      pic_fields_gpu(n,2) = f2
      pic_fields_gpu(n,3) = f3
      pic_fields_gpu(n,4) = f4
      pic_fields_gpu(n,5) = f5
      pic_fields_gpu(n,6) = f6
   enddo
   endsubroutine gather_gaussian_fields_dev

   pure subroutine bspline_closed_weights_dev(order, x_p, x_cell, n, dx, w, pu_error)
   !< Close the n (<=7) unfiltered B-spline weights of one stencil to sum to 1 by changing only the largest one.
   !< CPU twin: bspline_closed_weights (same evaluation and summation order).
   !$acc routine seq
   !$omp declare target
   implicit none
   integer(I4P), intent(in)  :: order     !< B-spline order (0=NGP ... 6=sextic).
   real(R8P),    intent(in)  :: x_p       !< Particle coordinate.
   real(R8P),    intent(in)  :: x_cell(7) !< Cell centers of the stencil (1:n used).
   integer(I4P), intent(in)  :: n         !< Stencil cells.
   real(R8P),    intent(in)  :: dx        !< Cell size.
   real(R8P),    intent(out) :: w(7)      !< Closed weights (1:n set, the rest 0).
   real(R8P),    intent(out) :: pu_error  !< |raw sum - 1| before the closure.
   real(R8P)                 :: sum_other
   integer(I4P)              :: i, largest

   do i=1,7
      w(i) = 0._R8P
   enddo
   do i=1,n
      w(i) = bspline_weight_dev(order=order,r=(x_p-x_cell(i))/dx)
   enddo
   largest = 1
   do i=2,n
      if (w(i) > w(largest)) largest = i
   enddo
   sum_other = 0._R8P
   do i=1,n
      if (i /= largest) sum_other = sum_other + w(i)
   enddo
   pu_error = abs(sum_other + w(largest) - 1._R8P)
   w(largest) = 1._R8P - sum_other
   endsubroutine bspline_closed_weights_dev

   pure subroutine set_bspline_stencil_dev(order, x_p, x_c, i_p, i_min, i_max)
   !< Compute the one-dimensional B-spline stencil.
   !$acc routine seq
   !$omp declare target
   implicit none
   integer(I4P), intent(in)  :: order
   real(R8P),    intent(in)  :: x_p, x_c
   integer(I4P), intent(in)  :: i_p
   integer(I4P), intent(out) :: i_min, i_max

   select case(order)
   case(0_I4P)
      i_min = i_p
      i_max = i_p
   case(1_I4P)
      if (x_p <= x_c) then
         i_min = i_p - 1_I4P
         i_max = i_p
      else
         i_min = i_p
         i_max = i_p + 1_I4P
      endif
   case(2_I4P)
      i_min = i_p - 1_I4P
      i_max = i_p + 1_I4P
   case(3_I4P)
      if (x_p <= x_c) then
         i_min = i_p - 2_I4P
         i_max = i_p + 1_I4P
      else
         i_min = i_p - 1_I4P
         i_max = i_p + 2_I4P
      endif
   case(4_I4P)
      i_min = i_p - 2_I4P
      i_max = i_p + 2_I4P
   case(5_I4P)
      if (x_p <= x_c) then
         i_min = i_p - 3_I4P
         i_max = i_p + 2_I4P
      else
         i_min = i_p - 2_I4P
         i_max = i_p + 3_I4P
      endif
   case(6_I4P)
      i_min = i_p - 3_I4P
      i_max = i_p + 3_I4P
   case default
      i_min = i_p
      i_max = i_p
   endselect
   endsubroutine set_bspline_stencil_dev

   pure function effective_bspline_weight_dev(order, r, filter) result(weight)
   !< Return the optionally binomial-filtered one-dimensional B-spline weight.
   !$acc routine seq
   !$omp declare target
   implicit none
   integer(I4P), intent(in) :: order
   real(R8P),    intent(in) :: r
   logical,      intent(in) :: filter
   real(R8P)                :: weight
   real(R8P), parameter     :: tol = 64.0_R8P * epsilon(1.0_R8P)

   if (filter) then
      if (order == 0_I4P) then
         if (r > -0.5_R8P + tol .and. r <= 0.5_R8P + tol) then
            weight = 0.50_R8P
         elseif ((r > 0.5_R8P - tol .and. r <= 1.5_R8P + tol) .or. &
                 (r > -1.5_R8P - tol .and. r <= -0.5_R8P + tol)) then
            weight = 0.25_R8P
         else
            weight = 0.0_R8P
         endif
      else
         weight = 0.25_R8P*bspline_weight_dev(order=order, r=r + 1.0_R8P) &
                + 0.50_R8P*bspline_weight_dev(order=order, r=r)           &
                + 0.25_R8P*bspline_weight_dev(order=order, r=r - 1.0_R8P)
      endif
   else
      weight = bspline_weight_dev(order=order, r=r)
   endif
   endfunction effective_bspline_weight_dev

   pure function gaussian_weight_dev(r, cutoff_limit) result(weight)
   !< Return an unnormalized one-dimensional Gaussian weight with compact cutoff.
   !$acc routine seq
   !$omp declare target
   implicit none
   real(R8P), intent(in) :: r
   real(R8P), intent(in) :: cutoff_limit
   real(R8P)             :: weight

   if (abs(r) <= cutoff_limit) then
      weight = exp(-0.5_R8P*r*r)
   else
      weight = 0.0_R8P
   endif
   endfunction gaussian_weight_dev

   pure function effective_gaussian_weight_dev(r, shift, cutoff_limit, filter) result(weight)
   !< Return the optionally binomial-filtered one-dimensional Gaussian weight.
   !$acc routine seq
   !$omp declare target
   implicit none
   real(R8P), intent(in) :: r
   real(R8P), intent(in) :: shift
   real(R8P), intent(in) :: cutoff_limit
   logical,   intent(in) :: filter
   real(R8P)             :: weight

   if (filter) then
      weight = 0.25_R8P*gaussian_weight_dev(r=r + shift, cutoff_limit=cutoff_limit) &
             + 0.50_R8P*gaussian_weight_dev(r=r,         cutoff_limit=cutoff_limit) &
             + 0.25_R8P*gaussian_weight_dev(r=r - shift, cutoff_limit=cutoff_limit)
   else
      weight = gaussian_weight_dev(r=r, cutoff_limit=cutoff_limit)
   endif
   endfunction effective_gaussian_weight_dev

   pure function bspline_weight_dev(order, r) result(weight)
   !< Return the centered cardinal B-spline weight.
   !$acc routine seq
   !$omp declare target
   implicit none
   integer(I4P), intent(in) :: order
   real(R8P),    intent(in) :: r
   real(R8P)                :: weight
   real(R8P)                :: a

   a = abs(r)

   select case(order)
   case(0_I4P)
      if (r > -0.5_R8P .and. r <= 0.5_R8P) then
         weight = 1.0_R8P
      else
         weight = 0.0_R8P
      endif
   case(1_I4P)
      if (a <= 1.0_R8P) then
         weight = 1.0_R8P - a
      else
         weight = 0.0_R8P
      endif
   case(2_I4P)
      if (a <= 0.5_R8P) then
         weight = 0.75_R8P - a * a
      elseif (a <= 1.5_R8P) then
         weight = 0.5_R8P * (1.5_R8P - a)**2
      else
         weight = 0.0_R8P
      endif
   case(3_I4P)
      if (a <= 1.0_R8P) then
         weight = (4.0_R8P - 6.0_R8P * a * a + 3.0_R8P * a**3) / 6.0_R8P
      elseif (a <= 2.0_R8P) then
         weight = (2.0_R8P - a)**3 / 6.0_R8P
      else
         weight = 0.0_R8P
      endif
   case(4_I4P)
      if (a <= 0.5_R8P) then
         weight = ((2.5_R8P - a)**4                                      &
                  - 5.0_R8P  * (1.5_R8P - a)**4                          &
                  + 10.0_R8P * (0.5_R8P - a)**4) / 24.0_R8P
      elseif (a <= 1.5_R8P) then
         weight = ((2.5_R8P - a)**4 - 5.0_R8P * (1.5_R8P - a)**4) / 24.0_R8P
      elseif (a <= 2.5_R8P) then
         weight = (2.5_R8P - a)**4 / 24.0_R8P
      else
         weight = 0.0_R8P
      endif
   case(5_I4P)
      if (a <= 1.0_R8P) then
         weight = ((3.0_R8P - a)**5                                      &
                  - 6.0_R8P  * (2.0_R8P - a)**5                          &
                  + 15.0_R8P * (1.0_R8P - a)**5) / 120.0_R8P
      elseif (a <= 2.0_R8P) then
         weight = ((3.0_R8P - a)**5 - 6.0_R8P * (2.0_R8P - a)**5) / 120.0_R8P
      elseif (a <= 3.0_R8P) then
         weight = (3.0_R8P - a)**5 / 120.0_R8P
      else
         weight = 0.0_R8P
      endif
   case(6_I4P)
      ! Sextic B-spline: support |r| <= 7/2.
      if (a <= 0.5_R8P) then
         weight = ((3.5_R8P - a)**6                         &
                  - 7.0_R8P  * (2.5_R8P - a)**6             &
                  + 21.0_R8P * (1.5_R8P - a)**6             &
                  - 35.0_R8P * (0.5_R8P - a)**6) / 720.0_R8P
      elseif (a <= 1.5_R8P) then
         weight = ((3.5_R8P - a)**6                         &
                  - 7.0_R8P  * (2.5_R8P - a)**6             &
                  + 21.0_R8P * (1.5_R8P - a)**6) / 720.0_R8P
      elseif (a <= 2.5_R8P) then
         weight = ((3.5_R8P - a)**6                         &
                  - 7.0_R8P * (2.5_R8P - a)**6) / 720.0_R8P
      elseif (a <= 3.5_R8P) then
         weight = (3.5_R8P - a)**6 / 720.0_R8P
      else
         weight = 0.0_R8P
      endif
   case default
      weight = 0.0_R8P
   endselect
   endfunction bspline_weight_dev
   pure subroutine fold_node_dev(g, l, a, flo, fhi, plo, phi, lf, sg)
   !< Fold a gather node (global index g, local l along axis a) about the walls of axis a that fold the particle (flo, fhi;
   !< global face indices plo, phi): centers beyond p go to 2p+1-g; lf the folded local index, sg the vector parity of the
   !< fold on (D, B): D_a odd, D_t even, B_a even, B_t odd (1 if not folded).
   !$acc routine seq
   !$omp declare target
   integer(I4P), intent(in)  :: g, l, a, plo, phi
   logical,      intent(in)  :: flo, fhi
   integer(I4P), intent(out) :: lf
   real(R8P),    intent(out) :: sg(6)
   integer(I4P)              :: gf, c

   gf = g
   sg = 1._R8P
   if (flo .and. gf <= plo) gf = 2_I4P*plo + 1_I4P - gf
   if (fhi .and. gf > phi) gf = 2_I4P*phi + 1_I4P - gf
   if (gf /= g) then
      do c=1, 3
         if (c == a) then
            sg(c) = -1._R8P
         else
            sg(3+c) = -1._R8P
         endif
      enddo
   endif
   lf = l + (gf - g)
   endsubroutine fold_node_dev
endmodule adam_prism_fnl_pic_object
