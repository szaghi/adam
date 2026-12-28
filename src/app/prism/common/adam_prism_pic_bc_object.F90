!< ADAM, PRISM PIC particle boundary conditions (particle closure at the domain faces).
module adam_prism_pic_bc_object
!< ADAM, PRISM PIC particle boundary conditions (particle closure at the domain faces).
!<
!< The particle closure of a face is derived from the field BC of that face (`[bc_*] type`, no input key of its own), by
!< a total map: every field BC kind maps to a particle closure, an unknown kind is fatal, so a new field BC has to state
!< its particle closure here too.
!<
!<+ `periodic` -> PIC_BC_PERIODIC: a particle leaving the domain across the face re-enters from the opposite face. The
!<  deposits and gathers of a particle near the face need no special treatment: the periodic ghosts are images of the
!<  opposite interior (library periodicity), so a particle beyond the face is located in the ghost halo of the block on
!<  that face, exactly as a particle beyond the blocks of its rank. Its position is wrapped at the end of a time step
!<  (never inside the RK stages, whose positions are combined linearly).
!<+ `PEC`, with a matched conserving current (totorica, esirkepov_Q6/Q8/Q10, B-spline shape, no tail cleanup) ->
!<  PIC_BC_ABSORB: a grounded perfect conductor absorbs the particles (particle_outflow plan, CLAUDE_WORKS). The part of a
!<  particle beyond the face is dropped (gone to ground) and the field ghosts are the PEC mirror, i.e. the odd image of the
!<  charge inside: the deposits keep the interior part of the base shape, the normal Esirkepov flux crossing the face is
!<  the charge leaving, the P filters close odd and the Q filters even across the face. A particle is removed at the end
!<  of a step, when its base shape is entirely beyond the face (removal_depth).
!<+ `PEC` with `[PIC] wall_model` (or `wall_model_<face>`) `specular`, `diffuse` or `diffuse_elastic`, same deposit
!<  requirements -> PIC_BC_REFLECT: the particle is reflected by the face (particle_outflow plan, phase R). Within a step
!<  the trajectory goes on beyond the face (the particle "unfolded"); its deposit is the sum of two sinks, the unfolded
!<  particle going into the wall and its mirror image coming out of it: the raw weights folded back even across the face
!<  (rho and the tangential current even, the normal current odd: no net flux through the face, the charge stays in the
!<  domain), the filters closed as at an absorbing face (the PEC images); the gather of a particle beyond the face reads
!<  the interior fields mirrored with the vector parity (E_n odd, E_t even, B_n even, B_t odd, mirror_signs), and at the
!<  end of the step the position is mirrored back (the deposited one) and the velocity is set by the
!<  wall model: specular (v_n -> -v_n), diffuse (resampled from the flux-weighted Maxwellian of the wall at
!<  wall_temperature, drift wall_drift) or diffuse_elastic (|v| kept, direction by the cosine law).
!<+ a PEC face with a PML layer ([PML] layer flag of the face): the particles that the face reflects are reflected by a
!<  plane INSIDE the domain, the layer interface moved inwards by [PIC] wall_margin cells (particle_outflow plan, phase
!<  R6), so that they never enter the layer; the others go through the layer and are absorbed by the grounded PEC behind
!<  it (PIC_BC_ABSORB, unchanged). The plane is no conductor: the fields ignore it, the filters stay open there (one buffer,
!<  no images), only the raw weights of a reflected particle are folded about it (the same even fold as at a reflecting
!<  PEC face) and its gather reads the folded nodes with the vector parity (the adjoint).
!<+ which particles a wall reflects: `[PIC] wall_selector` = face (the wall_model of the face, the default), species (a
!<  model per class: wall_model_electrons, wall_model_ions, wall_model_neutrals, by the sign of the charge) or barrier (a
!<  fixed potential barrier per face, wall_barrier[_<face>] in V: the particle is reflected, with wall_model_reflect, if
!<  q*barrier > m v_n^2 / 2 at the moment the fate is decided, else absorbed). The barrier fate is decided once, before the
!<  raw shape of the particle reaches the wall (centre within decide_distance of it), and kept in the wall marker of the
!<  particle (q_pic row PIC_VAR_WALL) until the particle is back beyond reset_distance: a fold switched on or off while the
!<  shape crosses the wall would break the continuity of the deposits. Face and species fates are fixed by the input.
!<  With `[PIC] wall_barrier_model` = coulomb the barrier is not an input: the potential of the particles in the domain in
!<  open space, phi = sum q_n/(4 pi eps0 |x - x_n|) over all the other ones (0 at infinity, where the charge that has left
!<  is taken to be), is summed directly at every particle that decides, and the particle is reflected if its total energy
!<  m v^2/2 + q phi is negative: it could not reach infinity (cf. Li et al. 2019, Iannarelli et al. 2026, whose capacitor at
!<  infinity is a point charge). No mesh, no fields, nothing to restart; few particles decide at a step.
!<+ every other kind -> PIC_BC_LEGACY, with a warning: no particle closure, a particle must stay far from the face (a
!<  particle outside the domain stops the run, a conserving current whose support reaches the face stops the run, the
!<  standard deposit drops what spills into the boundary ghosts).

! ADAM modules
use :: adam_grid_object,      only : grid_object
use :: adam_parameters,       only : BC_PERIODIC
! ADAM singleton objects
use :: adam_mpih_global,      only : mpih
! PRISM modules
use :: adam_prism_bc_object,  only : BC_EXTRAPOLATION, BC_NEUMANN, BC_DIRICHLET, BC_Silver_Muller, BC_radiative, BC_PEC
use :: adam_prism_parameters, only : EPS0, K_B, PIC_VAR_ID, PIC_VAR_WALL
use :: adam_prism_pic_wall_sampling, only : wall_thermal_velocity, wall_elastic_velocity, WALL_REJECTION_TRIES
! third party modules
use :: mpi
use :: penf,                  only : I4P, I8P, R8P, str

implicit none
private
public :: prism_pic_bc_object
public :: PIC_BC_LEGACY
public :: PIC_BC_PERIODIC
public :: PIC_BC_ABSORB
public :: PIC_BC_REFLECT
public :: WALL_MODEL_ABSORB
public :: WALL_MODEL_SPECULAR
public :: WALL_MODEL_DIFFUSE
public :: WALL_MODEL_DIFFUSE_ELASTIC
public :: wall_model_from_name
public :: WALL_MODEL_NAMES
public :: FACE_NAMES
public :: pic_periodic_axes
public :: WALL_SELECTOR_FACE
public :: WALL_SELECTOR_SPECIES
public :: WALL_SELECTOR_BARRIER
public :: WALL_SELECTOR_NAMES
public :: SPECIES_NAMES
public :: wall_fold_mask
public :: bound_in_potential
public :: FATE_PENDING

integer(I4P), parameter :: PIC_BC_LEGACY   = 0_I4P !< No particle closure: particles must stay far from the face.
integer(I4P), parameter :: PIC_BC_PERIODIC = 1_I4P !< Periodic particle closure.
integer(I4P), parameter :: PIC_BC_ABSORB   = 2_I4P !< Absorbing particle closure (grounded PEC face).
integer(I4P), parameter :: PIC_BC_REFLECT  = 3_I4P !< Reflecting particle closure (PEC face, wall_model of the face).

integer(I4P), parameter :: WALL_MODEL_ABSORB          = 0_I4P !< The particle is absorbed (grounded wall).
integer(I4P), parameter :: WALL_MODEL_SPECULAR        = 1_I4P !< Specular reflection, v_n -> -v_n.
integer(I4P), parameter :: WALL_MODEL_DIFFUSE         = 2_I4P !< Diffuse reflection, thermal at wall_temperature.
integer(I4P), parameter :: WALL_MODEL_DIFFUSE_ELASTIC = 3_I4P !< Diffuse reflection, |v| kept, cosine-law direction.

integer(I4P), parameter :: WALL_SELECTOR_FACE    = 0_I4P !< The wall model of the face reflects or absorbs every particle.
integer(I4P), parameter :: WALL_SELECTOR_SPECIES = 1_I4P !< A wall model per class of species (sign of the charge).
integer(I4P), parameter :: WALL_SELECTOR_BARRIER = 2_I4P !< A fixed potential barrier per face.
character(len=7), parameter :: WALL_SELECTOR_NAMES(0:2) = ["face   ", "species", "barrier"] !< Input names of the selectors.
character(len=9), parameter :: SPECIES_NAMES(3) = ["electrons", "ions     ", "neutrals "] !< Classes (q < 0, q > 0, q = 0).
character(len=15), parameter :: WALL_MODEL_NAMES(0:3) = ["absorb         ", "specular       ", "diffuse        ", &
                                                         "diffuse_elastic"] !< Input names of the wall models.

integer(I4P), parameter :: FATE_PENDING = 12_I4P !< Wall marker, bit FATE_PENDING+f-1: the fate of face f waits for the potential.

character(len=8), parameter :: FACE_NAMES(6) = ["bc_x_min", "bc_x_max", "bc_y_min", "bc_y_max", "bc_z_min", "bc_z_max"]

type :: prism_pic_bc_object
   !< PIC particle boundary conditions.
   integer(I4P) :: pic_bc_type(6) = PIC_BC_LEGACY !< Particle closure of each face.
   logical      :: is_periodic(3) = .false.       !< Periodic particle closure along each axis.
   logical      :: is_absorbing(6) = .false.      !< Absorbing particle closure of each face.
   logical      :: is_reflecting(6) = .false.     !< Reflecting particle closure of each face.
   logical      :: is_wall(6) = .false.           !< Absorbing or reflecting closure of each face.
   integer(I4P) :: wall_model(6) = WALL_MODEL_ABSORB !< Wall model of each PEC face (input, [PIC] wall_model*).
   logical      :: wall_model_set(6) = .false.    !< The wall model of the face is set explicitly (wall_model_<face>).
   real(R8P)    :: wall_temperature = 0._R8P      !< Temperature of the diffuse walls, K.
   real(R8P)    :: wall_drift(3) = 0._R8P         !< Mean velocity of the diffuse re-emission, m/s.
   integer(I4P) :: wall_seed = 20261218_I4P       !< Seed of the counter-based random numbers of the diffuse walls.
   integer(I4P) :: wall_selector = WALL_SELECTOR_FACE !< Which particles a wall reflects.
   integer(I4P) :: species_model(3) = WALL_MODEL_ABSORB !< Wall model of each class of species (selector species).
   real(R8P)    :: wall_barrier(6) = 0._R8P       !< Potential barrier of each face, V (selector barrier).
   integer(I4P) :: barrier_model = WALL_MODEL_SPECULAR !< Wall model of the particles reflected by a barrier.
   logical      :: barrier_coulomb = .false.      !< Barrier from the potential of the particles (else wall_barrier).
   real(R8P)    :: softening = 0._R8P             !< Softening length of that potential, m: the cell size.
   real(R8P)    :: wall_margin = 0._R8P           !< Cells from the PML interface inwards to the reflection plane.
   logical      :: removal_magnetic = .true.      !< [PIC] wall_removal_magnetic: the field B of the removed particles
                                                  !< taken away with their D (absorb_at_plane).
   logical      :: static_t0 = .true.             !< [PIC] pml_static_t0: with CFS layers the t0 field of the charge is the
                                                  !< static equilibrium of the layers, where it exists (static_t0_applies).
   logical      :: absorb_at_plane = .false.      !< EXPERIMENTAL ([PIC] wall_absorb = plane, outflow R1s): the particles
                                                  !< a PML face absorbs are removed at its plane, with the static correction.
   logical      :: may_reflect(6) = .false.       !< Some particle can be reflected by the face.
   logical      :: may_absorb(6) = .false.        !< Some particle can be absorbed by the wall of the face.
   logical      :: has_plane(6) = .false.         !< The face reflects at a plane inside the domain (PML face).
   integer(I4P) :: wall_index(6) = 0_I4P          !< Global face index (along the normal) of the reflecting wall.
   real(R8P)    :: wall_x(6) = 0._R8P             !< Coordinate of the reflecting wall (domain face or inner plane).
   integer(I4P) :: fold_faces = 0_I4P             !< Faces whose wall can fold (bit f-1): reflecting PEC faces, planes.
   integer(I4P) :: face_reflects = 0_I4P          !< Faces whose wall model reflects (bit f-1, selector face).
   integer(I4P) :: species_reflects = 0_I4P       !< Classes reflected (bit c-1, selector species).
   real(R8P)    :: decide_distance(3) = 0._R8P    !< Distance from a wall within which a barrier fate is decided.
   real(R8P)    :: reset_distance(3) = 0._R8P     !< Distance from a wall beyond which a barrier fate is reset.
   integer(I4P) :: reflected_number = 0_I4P       !< Reflections by the faces since the start of the run (or restart).
   real(R8P)    :: absorbed_charge = 0._R8P       !< Charge absorbed by the faces since the start of the run (or restart).
   integer(I4P) :: absorbed_number = 0_I4P        !< Particles absorbed by the faces since the start of the run (or restart).
   real(R8P)    :: domain_emin(3) = 0._R8P        !< Domain minimum coordinates.
   real(R8P)    :: domain_emax(3) = 0._R8P        !< Domain maximum coordinates.
   real(R8P)    :: domain_length(3) = 0._R8P      !< Domain lengths.
   contains
      ! public methods
      procedure, pass(self) :: description             !< Return pretty-printed object description.
      procedure, pass(self) :: initialize              !< Initialize the particle closures from the field BCs.
      procedure, pass(self) :: is_outside              !< True if a position is outside the domain across a face without closure.
      procedure, pass(self) :: is_absorbed             !< True if a position is beyond an absorbing face by a depth.
      procedure, pass(self) :: any_absorbing           !< True if a face has the absorbing closure.
      procedure, pass(self) :: any_reflecting          !< True if a face has the reflecting closure.
      procedure, pass(self) :: any_wall                !< True if a face has the absorbing or the reflecting closure.
      procedure, pass(self) :: mirror_signs            !< Mirror signs of the D and B components at a reflecting face.
      procedure, pass(self) :: reflect_particles       !< Mirror the particles beyond a reflecting face back (end of step).
      procedure, pass(self) :: set_walls               !< Reflecting walls: PEC faces and inner planes of the PML faces.
      procedure, pass(self) :: set_masks               !< Bit masks of wall_fold_mask.
      procedure, pass(self) :: particle_reflects       !< True if a particle is reflected by the wall of a face.
      procedure, pass(self) :: particle_folds          !< Faces whose wall folds the deposit and gather of a particle.
      procedure, pass(self) :: reflection_model        !< Wall model reflecting a particle at a face.
      procedure, nopass     :: gather_deciding         !< Positions of the deciding particles of all the ranks (coulomb).
      procedure, pass(self) :: decide_fates            !< Decide (barrier) and reset the wall fates of the particles.
      procedure, pass(self) :: any_plane               !< True if a face reflects at an inner plane.
      procedure, pass(self) :: removed_at_plane        !< True if a particle is removed at the plane of a PML face.
      procedure, pass(self) :: beyond_absorbing_plane  !< True if a particle is on or beyond an absorbing PML plane.
      procedure, pass(self) :: images_in_ghosts        !< True if the gather ghosts of a face hold the mirror images.
      procedure, pass(self) :: wrap_periodic_positions !< Bring the particles that crossed a periodic face back in the domain.
endtype prism_pic_bc_object

contains
   pure function pic_periodic_axes(bc_type) result(periodic)
   !< Axes with the periodic particle closure, from the field BC types of the six faces: a periodic field face. The one
   !< rule, read by initialize and by the FNL memory budget before the grid exists (issue #130).
   integer(I4P), intent(in) :: bc_type(6)  !< Field BC types of the faces (x-, x+, y-, y+, z-, z+).
   logical                  :: periodic(3) !< Periodic closure along each axis.
   integer(I4P)             :: d           !< Counter.

   do d=1, 3
      periodic(d) = bc_type(2*d-1) == BC_PERIODIC
   enddo
   endfunction pic_periodic_axes

   pure function wall_model_from_name(name) result(model)
   !< Wall model of an input name, -1 if unknown.
   character(*), intent(in) :: name  !< Input name.
   integer(I4P)             :: model !< Wall model.
   integer(I4P)             :: m     !< Counter.

   model = -1_I4P
   do m=lbound(WALL_MODEL_NAMES,1), ubound(WALL_MODEL_NAMES,1)
      if (trim(adjustl(name)) == trim(WALL_MODEL_NAMES(m))) model = m
   enddo
   endfunction wall_model_from_name

   pure function wall_fold_mask(selector, charge, marker, fold_faces, face_reflects, species_reflects) result(mask)
   !< Faces (bit f-1) whose wall reflects a particle, so folds its raw deposit and its gather: among the faces whose wall
   !< can fold (fold_faces: reflecting PEC faces and inner planes), those of its fate: by the face (face_reflects, wall
   !< model not absorb), by its class (species_reflects, bit c-1, species_class), or by its wall marker (barrier, bits
   !< 5+f). Host and device (one rule for the CPU and FNL deposits, gathers and reflections).
   !$acc routine seq
   !$omp declare target
   integer(I4P), intent(in) :: selector         !< Wall selector.
   real(R8P),    intent(in) :: charge           !< Charge of the particle.
   real(R8P),    intent(in) :: marker           !< Wall marker of the particle (q_pic row PIC_VAR_WALL).
   integer(I4P), intent(in) :: fold_faces       !< Faces whose wall can fold.
   integer(I4P), intent(in) :: face_reflects    !< Faces whose wall model reflects (selector face).
   integer(I4P), intent(in) :: species_reflects !< Classes reflected (selector species).
   integer(I4P)             :: mask             !< Faces folding the particle.

   select case(selector)
   case(WALL_SELECTOR_SPECIES)
      mask = 0_I4P
      if (btest(species_reflects, species_class(charge)-1_I4P)) mask = fold_faces
   case(WALL_SELECTOR_BARRIER)
      mask = iand(fold_faces, ishft(nint(marker, I4P), -6))
   case default
      mask = iand(fold_faces, face_reflects)
   endselect
   endfunction wall_fold_mask

   pure function bound_in_potential(v1, v2, v3, charge, mass, potential) result(bound)
   !< True if a particle cannot reach infinity, where the potential is 0: m v^2/2 + q potential < 0. Host and device.
   !$acc routine seq
   !$omp declare target
   real(R8P), intent(in) :: v1, v2, v3   !< Velocity.
   real(R8P), intent(in) :: charge, mass !< Charge and mass of the (macro)particle.
   real(R8P), intent(in) :: potential    !< Potential of the other particles at the particle, V.
   logical               :: bound        !< Bound.

   bound = 0.5_R8P*mass*(v1*v1 + v2*v2 + v3*v3) + charge*potential < 0._R8P
   endfunction bound_in_potential

   elemental function species_class(charge) result(class_)
   !< Class of a species for the species selector: 1 electrons (q < 0), 2 ions (q > 0), 3 neutrals (q = 0).
   !$acc routine seq
   !$omp declare target
   real(R8P), intent(in) :: charge !< Charge of the particle.
   integer(I4P)          :: class_ !< Class.

   if (charge < 0._R8P) then
      class_ = 1_I4P
   elseif (charge > 0._R8P) then
      class_ = 2_I4P
   else
      class_ = 3_I4P
   endif
   endfunction species_class

   ! public methods
   pure function description(self, prefix) result(desc)
   !< Return a pretty-formatted object description.
   class(prism_pic_bc_object), intent(in)           :: self             !< PIC BC object.
   character(*),               intent(in), optional :: prefix           !< Prefixing string.
   character(len=:), allocatable                    :: prefix_          !< Prefixing string, local variable.
   character(len=:), allocatable                    :: desc             !< Description.
   character(len=1), parameter                      :: NL=new_line('a') !< New line character.
   integer(I4P)                                     :: f                !< Counter.

   prefix_ = '' ; if (present(prefix)) prefix_ = prefix
   desc = prefix_//'PIC particle boundary conditions:'
   do f=1, 6
      select case(self%pic_bc_type(f))
      case(PIC_BC_PERIODIC)
         desc = desc//NL//prefix_//'  '//FACE_NAMES(f)//': periodic'
      case(PIC_BC_ABSORB)
         desc = desc//NL//prefix_//'  '//FACE_NAMES(f)//': absorbing (grounded PEC)'
      case(PIC_BC_REFLECT)
         desc = desc//NL//prefix_//'  '//FACE_NAMES(f)//': reflecting (PEC), '//trim(WALL_MODEL_NAMES(self%wall_model(f)))
         if (self%wall_model(f) == WALL_MODEL_DIFFUSE) &
            desc = desc//', T_w '//trim(str(self%wall_temperature))//' K, drift ['//trim(str(self%wall_drift(1)))//', '// &
                   trim(str(self%wall_drift(2)))//', '//trim(str(self%wall_drift(3)))//'] m/s'
      case default
         desc = desc//NL//prefix_//'  '//FACE_NAMES(f)//': legacy (no particle closure)'
      endselect
   enddo
   endfunction description

   subroutine initialize(self, grid, absorb)
   !< Initialize the particle closures from the field BCs of the grid (grid%set_bc_type already called) and the wall
   !< models of the input (wall_model, set by prism_pic_object%load_from_file). absorb: the deposit supports the wall
   !< closures (matched conserving current, B-spline shape, no tail cleanup), absorbing and reflecting.
   class(prism_pic_bc_object), intent(inout) :: self   !< PIC BC object.
   type(grid_object),          intent(in)    :: grid   !< Grid (sibling realm component, threaded in).
   logical,                    intent(in)    :: absorb !< Absorbing closure available for the PEC faces.
   integer(I4P)                              :: f      !< Counter.

   ! which particles each PEC face may reflect and absorb, by the selector
   do f=1, 6
      select case(self%wall_selector)
      case(WALL_SELECTOR_SPECIES)
         self%may_reflect(f) = any(self%species_model /= WALL_MODEL_ABSORB)
         self%may_absorb(f) = any(self%species_model == WALL_MODEL_ABSORB)
      case(WALL_SELECTOR_BARRIER)
         self%may_reflect(f) = self%wall_barrier(f) /= 0._R8P .or. self%barrier_coulomb
         self%may_absorb(f) = .true.
      case default
         self%may_reflect(f) = self%wall_model(f) /= WALL_MODEL_ABSORB
         self%may_absorb(f) = self%wall_model(f) == WALL_MODEL_ABSORB
      endselect
      if (grid%bc_type(f) /= BC_PEC) then
         if (self%wall_selector == WALL_SELECTOR_BARRIER .and. self%wall_barrier(f) /= 0._R8P) &
            call mpih%error_stop(msg=': ['//FACE_NAMES(f)//'] wall barrier set on a face that is not PEC')
         self%may_reflect(f) = .false. ; self%may_absorb(f) = .false.
      endif
   enddo
   do f=1, 6
      select case(grid%bc_type(f))
      case(BC_PERIODIC)
         self%pic_bc_type(f) = PIC_BC_PERIODIC
      case(BC_PEC)
         if (absorb) then
            if (self%may_reflect(f)) then
               self%pic_bc_type(f) = PIC_BC_REFLECT
            else
               self%pic_bc_type(f) = PIC_BC_ABSORB
            endif
         elseif (self%may_reflect(f)) then
            call mpih%error_stop(msg=': ['//FACE_NAMES(f)//'] reflecting wall ('//trim(WALL_SELECTOR_NAMES(self%wall_selector))// &
                                     ' selector) needs totorica or esirkepov_Q6/Q8/Q10 with a B-spline shape and no tail '// &
                                     'cleanup')
         else
            self%pic_bc_type(f) = PIC_BC_LEGACY
            if (mpih%myrank == 0) &
               call mpih%print_message('WARNING: ['//FACE_NAMES(f)//'] PEC face without particle closure: the absorbing '// &
                                       'closure needs totorica or esirkepov_Q6/Q8/Q10 with a B-spline shape and no tail '// &
                                       'cleanup; particles are assumed to stay far from the face (legacy closure)')
         endif
      case(BC_EXTRAPOLATION, BC_NEUMANN, BC_DIRICHLET, BC_Silver_Muller, BC_radiative)
         if (self%wall_model_set(f) .and. self%wall_model(f) /= WALL_MODEL_ABSORB) &
            call mpih%error_stop(msg=': ['//FACE_NAMES(f)//'] wall model '//trim(WALL_MODEL_NAMES(self%wall_model(f)))// &
                                     ' set on a face that is not PEC')
         self%pic_bc_type(f) = PIC_BC_LEGACY
         if (mpih%myrank == 0) &
            call mpih%print_message('WARNING: ['//FACE_NAMES(f)//'] has no particle closure yet: particles are assumed to '// &
                                    'stay far from the face (legacy closure)')
      case default
         call mpih%error_stop(msg=': no particle closure for the field BC '//trim(str(grid%bc_type(f)))//' of ['// &
                                  FACE_NAMES(f)//']')
      endselect
   enddo
   self%is_periodic = pic_periodic_axes(grid%bc_type)
   self%is_reflecting = self%pic_bc_type == PIC_BC_REFLECT
   self%is_absorbing = self%pic_bc_type == PIC_BC_ABSORB .or. (self%is_reflecting .and. self%may_absorb)
   self%is_wall = self%is_absorbing .or. self%is_reflecting
   do f=1, 6
      if (self%pic_bc_type(f) /= PIC_BC_REFLECT) cycle
      if (.not.uses_model(WALL_MODEL_DIFFUSE)) cycle
      if (self%wall_temperature <= 0._R8P) &
         call mpih%error_stop(msg=': ['//FACE_NAMES(f)//'] diffuse wall needs [PIC].(wall_temperature) > 0 K')
      ! the mean re-emission velocity must not point out of the domain across the face
      if (mod(f,2_I4P) == 1_I4P .and. self%wall_drift((f+1)/2) < 0._R8P .or. &
          mod(f,2_I4P) == 0_I4P .and. self%wall_drift((f+1)/2) > 0._R8P) &
         call mpih%error_stop(msg=': ['//FACE_NAMES(f)//'] [PIC].(wall_drift) points out of the domain across the face')
   enddo
   self%domain_emin = grid%domain_emin
   self%domain_emax = grid%domain_emax
   self%domain_length = grid%domain_emax - grid%domain_emin
   ! the walls of the PEC faces (set_walls moves those of the PML faces inside the domain)
   self%has_plane = .false.
   do f=1, 6
      if (mod(f, 2_I4P) == 1_I4P) then
         self%wall_x(f) = self%domain_emin((f+1)/2)
      else
         self%wall_x(f) = self%domain_emax((f+1)/2)
      endif
      self%wall_index(f) = 0_I4P ! set_walls (the cells of the axis are not known here)
   enddo
   call self%set_masks
   contains
      pure function uses_model(model) result(uses)
      !< True if the reflections of face f may use a wall model.
      integer(I4P), intent(in) :: model !< Wall model.
      logical                  :: uses  !< Used.

      select case(self%wall_selector)
      case(WALL_SELECTOR_SPECIES)
         uses = any(self%species_model == model)
      case(WALL_SELECTOR_BARRIER)
         uses = self%barrier_model == model
      case default
         uses = self%wall_model(f) == model
      endselect
      endfunction uses_model
   endsubroutine initialize

   subroutine set_walls(self, layer, width, dxyz, shape_cells)
   !< The reflecting walls of the faces (after initialize and the PML input; again after every change of the block set): a
   !< PEC face reflects at the face itself (global face index 0 or N along its normal); a PEC face with a PML layer that
   !< may reflect gets a plane inside the domain, its interface (ceiling(width/dx) cells from the face, as the layer's own
   !< range) moved inwards by wall_margin cells, and its outer PEC absorbs only the particles that go through the layer.
   !< The fates of the barrier selector are decided within decide_distance of a wall, the raw shape (shape_cells half width)
   !< plus one cell, a particle moving less than a cell per step, and reset beyond one more cell.
   class(prism_pic_bc_object), intent(inout) :: self        !< PIC BC object.
   logical,                    intent(in)    :: layer(6)    !< The face has a PML layer.
   real(R8P),                  intent(in)    :: width       !< PML width.
   real(R8P),                  intent(in)    :: dxyz(3)     !< Cell sizes (single refinement level).
   real(R8P),                  intent(in)    :: shape_cells !< Half width of the raw particle shape, cells.
   integer(I4P)                              :: f, d, n, w  !< Counters, cells.

   do f=1, 6
      d = (f + 1_I4P) / 2_I4P
      n = nint(self%domain_length(d) / dxyz(d))
      self%has_plane(f) = layer(f) .and. (self%may_reflect(f) .or. (self%absorb_at_plane .and. self%may_absorb(f))) &
                          .and. self%pic_bc_type(f) /= PIC_BC_PERIODIC .and. self%pic_bc_type(f) /= PIC_BC_LEGACY
      if (self%has_plane(f)) then
         w = ceiling(width/dxyz(d) - 1.e-9_R8P, I4P) + nint(self%wall_margin, I4P)
         if (2_I4P*w >= n) call mpih%error_stop(msg=': ['//FACE_NAMES(f)//'] the reflection plane (PML width + '// &
                                                    'wall_margin) is beyond the middle of the domain')
         ! the outer PEC behind the layer absorbs the particles that go through it
         self%pic_bc_type(f) = PIC_BC_ABSORB
         self%is_reflecting(f) = .false. ; self%is_absorbing(f) = .true. ; self%is_wall(f) = .true.
      else
         w = 0_I4P
      endif
      if (mod(f, 2_I4P) == 1_I4P) then
         self%wall_index(f) = w
         self%wall_x(f) = self%domain_emin(d) + real(w, R8P)*dxyz(d)
      else
         self%wall_index(f) = n - w
         self%wall_x(f) = self%domain_emax(d) - real(w, R8P)*dxyz(d)
      endif
   enddo
   self%decide_distance = (shape_cells + 1._R8P)*dxyz
   self%reset_distance = (shape_cells + 2._R8P)*dxyz
   self%softening = product(dxyz)**(1._R8P/3._R8P)
   call self%set_masks
   endsubroutine set_walls

   subroutine set_masks(self)
   !< The bit masks of wall_fold_mask from the closures and the input.
   class(prism_pic_bc_object), intent(inout) :: self !< PIC BC object.
   integer(I4P)                              :: f    !< Counter.

   self%fold_faces = 0_I4P ; self%face_reflects = 0_I4P ; self%species_reflects = 0_I4P
   do f=1, 6
      if (self%is_reflecting(f) .or. self%has_plane(f)) self%fold_faces = ibset(self%fold_faces, f-1_I4P)
      if (self%wall_model(f) /= WALL_MODEL_ABSORB) self%face_reflects = ibset(self%face_reflects, f-1_I4P)
   enddo
   do f=1, 3
      if (self%species_model(f) /= WALL_MODEL_ABSORB) self%species_reflects = ibset(self%species_reflects, f-1_I4P)
   enddo
   endsubroutine set_masks

   pure function is_outside(self, x) result(outside)
   !< True if a position is outside the domain (emin, emax] across a face without particle closure (neither periodic nor
   !< a wall: absorbing or reflecting).
   class(prism_pic_bc_object), intent(in) :: self    !< PIC BC object.
   real(R8P),                  intent(in) :: x(3)    !< Position.
   logical                                :: outside !< Outside the domain across a face without closure.
   integer(I4P)                           :: d       !< Counter.

   outside = .false.
   do d=1, 3
      if (self%is_periodic(d)) cycle
      if (x(d) <= self%domain_emin(d) .and. .not.self%is_wall(2*d-1)) outside = .true.
      if (x(d) >  self%domain_emax(d) .and. .not.self%is_wall(2*d  )) outside = .true.
   enddo
   endfunction is_outside

   pure function is_absorbed(self, x, depth) result(absorbed)
   !< True if a position is beyond an absorbing face by at least depth(d) along the face normal d: a particle there has its
   !< whole base shape beyond the face (no weight left on the interior nodes).
   class(prism_pic_bc_object), intent(in) :: self     !< PIC BC object.
   real(R8P),                  intent(in) :: x(3)     !< Position (of the base shape).
   real(R8P),                  intent(in) :: depth(3) !< Depth beyond the face of an empty interior.
   logical                                :: absorbed !< Absorbed.
   integer(I4P)                           :: d        !< Counter.

   absorbed = .false.
   do d=1, 3
      if (self%is_absorbing(2*d-1) .and. x(d) <= self%domain_emin(d) - depth(d)) absorbed = .true.
      if (self%is_absorbing(2*d  ) .and. x(d) >= self%domain_emax(d) + depth(d)) absorbed = .true.
   enddo
   endfunction is_absorbed

   pure function removed_at_plane(self, qp) result(removed)
   !< True if a particle is removed at the plane of a PML face (absorb_at_plane): its position is on or beyond the plane
   !< and the face does not reflect it.
   class(prism_pic_bc_object), intent(in) :: self    !< PIC BC object.
   real(R8P),                  intent(in) :: qp(1:)  !< Particle state (q_pic column).
   logical                                :: removed !< Removed.
   integer(I4P)                           :: f, d    !< Face, axis.

   removed = .false.
   if (.not.self%absorb_at_plane) return
   do f=1, 6
      if (.not.self%has_plane(f)) cycle
      d = (f + 1_I4P) / 2_I4P
      if (mod(f, 2_I4P) == 1_I4P) then
         if (qp(d) > self%wall_x(f)) cycle
      else
         if (qp(d) < self%wall_x(f)) cycle
      endif
      if (.not.self%particle_reflects(qp, f)) removed = .true.
   enddo
   endfunction removed_at_plane

   pure function beyond_absorbing_plane(self, qp) result(beyond)
   !< True if a particle is on or beyond the plane of a PML face that removes particles there (absorb_at_plane), whatever
   !< its fate: the region between the plane and the outer PEC, the layer included, must hold no charge at t0 (the static
   !< correction of the removal assumes the layer's fields are those of charges outside it).
   class(prism_pic_bc_object), intent(in) :: self    !< PIC BC object.
   real(R8P),                  intent(in) :: qp(1:)  !< Particle state (q_pic column).
   logical                                :: beyond  !< On or beyond a plane.
   integer(I4P)                           :: f, d    !< Face, axis.

   beyond = .false.
   if (.not.self%absorb_at_plane) return
   do f=1, 6
      if (.not.self%has_plane(f)) cycle
      d = (f + 1_I4P) / 2_I4P
      if (mod(f, 2_I4P) == 1_I4P) then
         if (qp(d) <= self%wall_x(f)) beyond = .true.
      else
         if (qp(d) >= self%wall_x(f)) beyond = .true.
      endif
   enddo
   endfunction beyond_absorbing_plane

   pure function any_absorbing(self) result(absorbing)
   !< True if a face has the absorbing closure.
   class(prism_pic_bc_object), intent(in) :: self      !< PIC BC object.
   logical                                :: absorbing !< Some face absorbs.

   absorbing = any(self%is_absorbing)
   endfunction any_absorbing

   pure function any_reflecting(self) result(reflecting)
   !< True if a face has the reflecting closure.
   class(prism_pic_bc_object), intent(in) :: self       !< PIC BC object.
   logical                                :: reflecting !< Some face reflects.

   reflecting = any(self%is_reflecting) .or. any(self%has_plane)
   endfunction any_reflecting

   pure function any_plane(self) result(plane)
   !< True if a face reflects at a plane inside the domain (PML face).
   class(prism_pic_bc_object), intent(in) :: self  !< PIC BC object.
   logical                                :: plane !< Some face has an inner plane.

   plane = any(self%has_plane)
   endfunction any_plane

   pure function images_in_ghosts(self, face) result(images)
   !< True if the gather ghosts beyond a reflecting PEC face hold the mirror images of the interior (phase R): only when
   !< every particle at the face is reflected; a face that also absorbs keeps zero ghosts (an absorbed particle beyond it
   !< gathers only with its interior nodes) and its reflected particles fold their gather nodes (particle_folds).
   class(prism_pic_bc_object), intent(in) :: self   !< PIC BC object.
   integer(I4P),               intent(in) :: face   !< Face.
   logical                                :: images !< Images in the ghosts.

   images = self%is_reflecting(face) .and. .not.self%may_absorb(face)
   endfunction images_in_ghosts

   pure function particle_reflects(self, qp, face) result(reflects)
   !< True if the wall of a face reflects a particle: by the wall model of the face, of the class of the particle, or by
   !< the fate kept in its wall marker (barrier, decide_fates).
   class(prism_pic_bc_object), intent(in) :: self     !< PIC BC object.
   real(R8P),                  intent(in) :: qp(1:)   !< Particle state (q_pic column).
   integer(I4P),               intent(in) :: face     !< Face.
   logical                                :: reflects !< Reflected.

   reflects = .false.
   if (.not.self%may_reflect(face)) return
   reflects = btest(wall_fold_mask(selector=self%wall_selector, charge=qp(7), marker=qp(PIC_VAR_WALL), &
                                   fold_faces=ibset(0_I4P, face-1_I4P), face_reflects=self%face_reflects, &
                                   species_reflects=self%species_reflects), face-1_I4P)
   endfunction particle_reflects

   pure subroutine particle_folds(self, qp, fold, index)
   !< Faces whose wall folds the raw deposit and the gather of a particle (the particle is reflected there), and the global
   !< face index of each wall along its normal (0 or N at a PEC face, the inner plane at a PML face).
   class(prism_pic_bc_object), intent(in)  :: self     !< PIC BC object.
   real(R8P),                  intent(in)  :: qp(1:)   !< Particle state (q_pic column).
   logical,                    intent(out) :: fold(6)  !< The wall of the face folds the particle.
   integer(I4P),               intent(out) :: index(6) !< Global face index of the walls.
   integer(I4P)                            :: f, mask  !< Counter, faces folding the particle.

   mask = wall_fold_mask(selector=self%wall_selector, charge=qp(7), marker=qp(PIC_VAR_WALL), fold_faces=self%fold_faces, &
                         face_reflects=self%face_reflects, species_reflects=self%species_reflects)
   do f=1, 6
      fold(f) = btest(mask, f-1_I4P)
   enddo
   index = self%wall_index
   endsubroutine particle_folds

   pure function reflection_model(self, qp, face) result(model)
   !< Wall model reflecting a particle at a face.
   class(prism_pic_bc_object), intent(in) :: self   !< PIC BC object.
   real(R8P),                  intent(in) :: qp(1:) !< Particle state (q_pic column).
   integer(I4P),               intent(in) :: face   !< Face.
   integer(I4P)                           :: model  !< Wall model.

   select case(self%wall_selector)
   case(WALL_SELECTOR_SPECIES)
      model = self%species_model(species_class(qp(7)))
   case(WALL_SELECTOR_BARRIER)
      model = self%barrier_model
   case default
      model = self%wall_model(face)
   endselect
   endfunction reflection_model

   subroutine gather_deciding(x, x_all, first)
   !< Positions of the particles deciding their fate at this step, all the ranks in rank order (wall_barrier_model
   !< coulomb). Collective.
   real(R8P),                 intent(in)  :: x(1:,1:)     !< Positions of this rank [3, n].
   real(R8P),    allocatable, intent(out) :: x_all(:,:)   !< Positions of all ranks [3, n_all].
   integer(I4P),              intent(out) :: first        !< Particles of the lower ranks.
   integer(I4P), allocatable              :: n(:), disp(:) !< Coordinates of each rank, offsets.
   integer(I4P)                           :: r            !< Counter.

   allocate(n(0:mpih%procs_number-1), disp(0:mpih%procs_number-1))
   call MPI_ALLGATHER(3_I4P*size(x, dim=2, kind=I4P), 1, MPI_INTEGER, n, 1, MPI_INTEGER, MPI_COMM_WORLD, mpih%error)
   disp(0) = 0_I4P
   do r=1, mpih%procs_number-1
      disp(r) = disp(r-1) + n(r-1)
   enddo
   first = disp(mpih%myrank) / 3_I4P
   allocate(x_all(3,sum(n)/3_I4P))
   if (size(x_all, dim=2) > 0) call MPI_ALLGATHERV(x, 3*size(x, dim=2), MPI_REAL8, x_all, n, disp, MPI_REAL8, MPI_COMM_WORLD, &
                                                   mpih%error)
   endsubroutine gather_deciding

   subroutine decide_fates(self, q_pic, particle_number)
   !< Barrier selector: decide the fate of a particle at a wall once, when its centre comes within decide_distance of it
   !< (before its raw shape reaches the wall, the deposit then folds or not for the whole crossing), and reset it when the
   !< particle is back beyond reset_distance (a later contact is a new collision). Reflected if q*barrier > m v_n^2/2,
   !< v_n the velocity towards the wall (0 moving away). Marker bits: f-1 decided, 5+f reflected. Other selectors: nothing
   !< to decide. At t0 (before the first deposit) and at the end of every step (after the reflections).
   !< wall_barrier_model coulomb: the deciding particles are marked (bits FATE_PENDING+f-1), the potential of all the others is
   !< summed at each of them (pairs softened over a cell), and those bound in it are reflected. Collective then.
   class(prism_pic_bc_object), intent(inout) :: self            !< PIC BC object.
   real(R8P),                  intent(inout) :: q_pic(1:,1:)    !< PIC variables [variable, particle].
   integer(I4P),               intent(in)    :: particle_number !< Number of particles.
   integer(I4P)                              :: n, f, d, m      !< Counters, marker.
   real(R8P)                                 :: dist, v_out     !< Distance inwards from the wall, velocity towards it.
   real(R8P), allocatable                    :: x(:,:)          !< Positions of the deciding particles of this rank.
   real(R8P), allocatable                    :: x_all(:,:)      !< Positions of the deciding particles of all ranks.
   real(R8P), allocatable                    :: phi(:)          !< Potential at the deciding particles of all ranks, V.
   integer(I4P), allocatable                 :: deciding(:)     !< Deciding particles of this rank.
   integer(I4P)                              :: nd, j, first    !< Deciding particles, counter, offset of this rank.

   if (self%wall_selector /= WALL_SELECTOR_BARRIER) return
   nd = 0_I4P
   do n=1, particle_number
      m = nint(q_pic(PIC_VAR_WALL,n), I4P)
      do f=1, 6
         if (.not.self%may_reflect(f)) cycle
         d = (f + 1_I4P) / 2_I4P
         if (mod(f, 2_I4P) == 1_I4P) then
            dist = q_pic(d,n) - self%wall_x(f) ; v_out = -q_pic(3+d,n)
         else
            dist = self%wall_x(f) - q_pic(d,n) ; v_out = q_pic(3+d,n)
         endif
         if (btest(m, f-1_I4P)) then
            if (dist > self%reset_distance(d)) m = ibclr(ibclr(m, f-1_I4P), 5_I4P+f)
         elseif (dist <= self%decide_distance(d)) then
            m = ibset(m, f-1_I4P)
            if (self%barrier_coulomb) then
               m = ibset(m, FATE_PENDING+f-1_I4P)
            elseif (q_pic(7,n)*self%wall_barrier(f) > 0.5_R8P*q_pic(8,n)*max(v_out, 0._R8P)**2) then
               m = ibset(m, 5_I4P+f)
            endif
         endif
      enddo
      if (ishft(m, -FATE_PENDING) /= 0_I4P) nd = nd + 1_I4P
      q_pic(PIC_VAR_WALL,n) = real(m, R8P)
   enddo
   if (.not.self%barrier_coulomb) return
   allocate(x(3,nd), deciding(nd))
   j = 0_I4P
   do n=1, particle_number
      if (ishft(nint(q_pic(PIC_VAR_WALL,n), I4P), -FATE_PENDING) == 0_I4P) cycle
      j = j + 1_I4P
      deciding(j) = n ; x(:,j) = q_pic(1:3,n)
   enddo
   call self%gather_deciding(x=x, x_all=x_all, first=first)
   if (size(x_all, dim=2) == 0) return
   allocate(phi(size(x_all, dim=2))) ; phi = 0._R8P
   do j=1, size(x_all, dim=2)
      do n=1, particle_number
         phi(j) = phi(j) + q_pic(7,n)/sqrt((q_pic(1,n)-x_all(1,j))**2 + (q_pic(2,n)-x_all(2,j))**2 + &
                                           (q_pic(3,n)-x_all(3,j))**2 + self%softening**2)
      enddo
   enddo
   call MPI_ALLREDUCE(MPI_IN_PLACE, phi, size(phi), MPI_REAL8, MPI_SUM, MPI_COMM_WORLD, mpih%error)
   do j=1, nd
      n = deciding(j)
      ! the sum holds the particle itself, at distance 0
      call settle_fate(potential=(phi(first+j) - q_pic(7,n)/self%softening)/(4._R8P*acos(-1._R8P)*EPS0), qp=q_pic(:,n))
   enddo
   contains
      pure subroutine settle_fate(potential, qp)
      !< Pending faces of a particle: reflected if it is bound in the potential, else absorbed.
      real(R8P), intent(in)    :: potential !< Potential, V.
      real(R8P), intent(inout) :: qp(1:)    !< Particle state (q_pic column).
      integer(I4P)             :: marker    !< Wall marker.
      integer(I4P)             :: pending   !< Faces pending (bit f-1).

      marker = nint(qp(PIC_VAR_WALL), I4P)
      pending = ishft(marker, -FATE_PENDING)
      marker = ibits(marker, 0_I4P, FATE_PENDING)
      if (bound_in_potential(qp(4), qp(5), qp(6), qp(7), qp(8), potential)) marker = ior(marker, ishft(pending, 6_I4P))
      qp(PIC_VAR_WALL) = real(marker, R8P)
      endsubroutine settle_fate
   endsubroutine decide_fates

   pure function any_wall(self) result(wall)
   !< True if a face has the absorbing or the reflecting closure.
   class(prism_pic_bc_object), intent(in) :: self !< PIC BC object.
   logical                                :: wall !< Some face is a wall.

   wall = any(self%is_wall)
   endfunction any_wall

   pure function mirror_signs(self, face) result(sgn)
   !< Signs of the mirror images of (Dx, Dy, Dz, Bx, By, Bz) across a reflecting face, zero elsewhere: the vector parity
   !< of the reflection about the face, normal axis d: D_d odd, the tangential D even, B_d even (pseudovector), the
   !< tangential B odd. They make the force read by a particle beyond the face (unfolded) the mirror of the force on the
   !< reflected particle, and the odd D_n is the transpose of the odd normal current of the even fold.
   class(prism_pic_bc_object), intent(in) :: self   !< PIC BC object.
   integer(I4P),               intent(in) :: face   !< Face (1..6: x-, x+, y-, y+, z-, z+).
   real(R8P)                              :: sgn(6) !< Mirror signs.
   integer(I4P)                           :: d      !< Normal axis.

   sgn = 0._R8P
   if (.not.self%is_reflecting(face)) return
   d = (face + 1_I4P) / 2_I4P
   sgn(1:3) = 1._R8P ; sgn(4:6) = -1._R8P
   sgn(d) = -1._R8P ; sgn(3+d) = 1._R8P
   endfunction mirror_signs

   subroutine reflect_particles(self, q_pic, particle_number, step)
   !< Mirror back the particles beyond a reflecting face (end of a step, after the end-of-step deposit, before the
   !< migration and the periodic wrap): within the step the trajectory went on beyond the face (unfolded) and its deposit
   !< was folded back, so the mirrored position is the deposited one (the continuity is untouched). The velocity is set by
   !< the wall model of the face, in the frame of the face (normal axis d, tangential axes t1, t2 cyclic):
   !<+ specular: v_n -> -v_n;
   !<+ diffuse: resampled from the flux-weighted Maxwellian of the wall (wall_temperature, wall_drift; mass in q_pic(8));
   !<+ diffuse_elastic: |v| kept, direction by the cosine law about the inward normal.
   !< The random numbers are counter-based (adam_prism_pic_wall_sampling): seed, particle identifier, step and the draw
   !< 8 (d-1) + 1 .. of the face's axis, so the result does not depend on ranks, order or backend. Each axis on its own;
   !< at an edge or a corner a later diffuse face resamples the whole velocity, then (only if a diffuse face was crossed)
   !< every crossed axis keeps its normal component inward; a specular reflection alone is the exact mirror (a particle
   !< beyond the face moving back towards it keeps moving towards it once mirrored). A position exactly on the face
   !< (outside, (emin, emax]) is moved to the next double inside.
   class(prism_pic_bc_object), intent(inout) :: self            !< PIC BC object.
   real(R8P),                  intent(inout) :: q_pic(1:,1:)    !< PIC variables [variable, particle].
   integer(I4P),               intent(in)    :: particle_number !< Number of particles.
   integer(I4P),               intent(in)    :: step            !< Time step (counter of the random numbers).
   integer(I4P)                              :: n, d            !< Counters.
   logical                                   :: hit             !< The particle crossed a reflecting face.
   logical                                   :: resampled       !< A diffuse face resampled the velocity.
   real(R8P)                                 :: inward(3)       !< Inward sign of the crossed axes (0: not crossed).
   logical                                   :: fold(6)         !< The wall of the face reflects the particle.
   integer(I4P)                              :: index(6)        !< Global face index of the walls.

   if (.not.self%any_reflecting()) return
   do n=1, particle_number
      hit = .false. ; resampled = .false.
      inward = 0._R8P
      call self%particle_folds(qp=q_pic(:,n), fold=fold, index=index)
      do d=1, 3
         if (fold(2*d-1) .and. q_pic(d,n) <= self%wall_x(2*d-1)) then
            q_pic(d,n) = 2._R8P*self%wall_x(2*d-1) - q_pic(d,n)
            if (q_pic(d,n) <= self%wall_x(2*d-1)) q_pic(d,n) = nearest(self%wall_x(2*d-1), 1._R8P)
            inward(d) = 1._R8P
            call set_velocity(face=2_I4P*d-1_I4P, d=d)
         elseif (fold(2*d) .and. q_pic(d,n) > self%wall_x(2*d)) then
            q_pic(d,n) = 2._R8P*self%wall_x(2*d) - q_pic(d,n)
            inward(d) = -1._R8P
            call set_velocity(face=2_I4P*d, d=d)
         endif
         if (q_pic(d,n) <= self%wall_x(2*d-1) .and. fold(2*d-1) .or. &
             q_pic(d,n) >  self%wall_x(2*d) .and. fold(2*d)) &
            call mpih%error_stop(msg=': PIC particle '//trim(str(n,.true.))//' beyond a reflecting face by more than the '// &
                                     'domain length in a step')
      enddo
      if (hit) self%reflected_number = self%reflected_number + 1_I4P
      if (resampled) then
         ! edges and corners with a diffuse face: every crossed axis keeps its normal component inward
         do d=1, 3
            if (inward(d) /= 0._R8P) q_pic(3+d,n) = inward(d)*abs(q_pic(3+d,n))
         enddo
      endif
   enddo
   contains
      subroutine set_velocity(face, d)
      !< Velocity after the reflection by a face of normal axis d.
      integer(I4P), intent(in) :: face   !< Face.
      integer(I4P), intent(in) :: d      !< Normal axis.
      integer(I4P)             :: t1, t2 !< Tangential axes.
      integer(I8P)             :: id     !< Particle identifier.
      integer(I4P)             :: ierr   !< Error flag.
      real(R8P)                :: v_n, v_t1, v_t2, sgn

      hit = .true.
      t1 = mod(d, 3_I4P) + 1_I4P ; t2 = mod(d+1_I4P, 3_I4P) + 1_I4P
      sgn = merge(1._R8P, -1._R8P, mod(face, 2_I4P) == 1_I4P) ! inward normal: +1 at a low face
      id = nint(q_pic(PIC_VAR_ID,n), I8P)
      select case(self%reflection_model(q_pic(:,n), face))
      case(WALL_MODEL_SPECULAR)
         q_pic(3+d,n) = -q_pic(3+d,n)
      case(WALL_MODEL_DIFFUSE)
         call wall_thermal_velocity(seed=self%wall_seed, id=id, step=step, k0=8_I4P*(d-1_I4P)+1_I4P,                 &
                                    sigma=sqrt(K_B*self%wall_temperature/q_pic(8,n)), drift_n=abs(self%wall_drift(d)), &
                                    drift_t1=self%wall_drift(t1), drift_t2=self%wall_drift(t2),                       &
                                    v_n=v_n, v_t1=v_t1, v_t2=v_t2, ierr=ierr)
         if (ierr /= 0_I4P) call mpih%error_stop(msg=': diffuse wall: the drifting flux sampling did not accept in '// &
                                                     trim(str(WALL_REJECTION_TRIES,.true.))//' tries')
         q_pic(3+d,n) = sgn*v_n ; q_pic(3+t1,n) = v_t1 ; q_pic(3+t2,n) = v_t2
         resampled = .true.
      case(WALL_MODEL_DIFFUSE_ELASTIC)
         call wall_elastic_velocity(seed=self%wall_seed, id=id, step=step, k0=8_I4P*(d-1_I4P)+1_I4P, &
                                    speed=sqrt(q_pic(4,n)**2 + q_pic(5,n)**2 + q_pic(6,n)**2), v_n=v_n, v_t1=v_t1, v_t2=v_t2)
         q_pic(3+d,n) = sgn*v_n ; q_pic(3+t1,n) = v_t1 ; q_pic(3+t2,n) = v_t2
         resampled = .true.
      case default
         call mpih%error_stop(msg=': wall model '//trim(WALL_MODEL_NAMES(self%reflection_model(q_pic(:,n), face)))// &
                                  ' of ['//FACE_NAMES(face)//'] is not a reflection')
      endselect
      endsubroutine set_velocity
   endsubroutine reflect_particles

   subroutine wrap_periodic_positions(self, q_pic, particle_number)
   !< Bring the particles that crossed a periodic face back in the domain (emin, emax], by one domain length (a particle
   !< moves less than a cell in a step). Particles inside the domain are not touched (bitwise).
   class(prism_pic_bc_object), intent(in)    :: self            !< PIC BC object.
   real(R8P),                  intent(inout) :: q_pic(1:,1:)    !< PIC variables [variable, particle].
   integer(I4P),               intent(in)    :: particle_number !< Number of particles.
   integer(I4P)                              :: n, d            !< Counters.

   if (.not.any(self%is_periodic)) return
   do n=1, particle_number
      do d=1, 3
         if (.not.self%is_periodic(d)) cycle
         if (q_pic(d,n) > self%domain_emax(d)) then
            q_pic(d,n) = q_pic(d,n) - self%domain_length(d)
         elseif (q_pic(d,n) <= self%domain_emin(d)) then
            q_pic(d,n) = q_pic(d,n) + self%domain_length(d)
         endif
         if (q_pic(d,n) > self%domain_emax(d) .or. q_pic(d,n) <= self%domain_emin(d)) &
            call mpih%error_stop(msg=': PIC particle '//trim(str(n,.true.))//' moved more than one domain length in a step')
      enddo
   enddo
   endsubroutine wrap_periodic_positions
endmodule adam_prism_pic_bc_object
