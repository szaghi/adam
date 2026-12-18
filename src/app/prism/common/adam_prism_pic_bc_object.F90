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
use :: adam_prism_parameters, only : K_B, PIC_VAR_ID
use :: adam_prism_pic_wall_sampling, only : wall_thermal_velocity, wall_elastic_velocity, WALL_REJECTION_TRIES
! third party modules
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

integer(I4P), parameter :: PIC_BC_LEGACY   = 0_I4P !< No particle closure: particles must stay far from the face.
integer(I4P), parameter :: PIC_BC_PERIODIC = 1_I4P !< Periodic particle closure.
integer(I4P), parameter :: PIC_BC_ABSORB   = 2_I4P !< Absorbing particle closure (grounded PEC face).
integer(I4P), parameter :: PIC_BC_REFLECT  = 3_I4P !< Reflecting particle closure (PEC face, wall_model of the face).

integer(I4P), parameter :: WALL_MODEL_ABSORB          = 0_I4P !< The particle is absorbed (grounded wall).
integer(I4P), parameter :: WALL_MODEL_SPECULAR        = 1_I4P !< Specular reflection, v_n -> -v_n.
integer(I4P), parameter :: WALL_MODEL_DIFFUSE         = 2_I4P !< Diffuse reflection, thermal at wall_temperature.
integer(I4P), parameter :: WALL_MODEL_DIFFUSE_ELASTIC = 3_I4P !< Diffuse reflection, |v| kept, cosine-law direction.
character(len=15), parameter :: WALL_MODEL_NAMES(0:3) = ["absorb         ", "specular       ", "diffuse        ", &
                                                         "diffuse_elastic"] !< Input names of the wall models.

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

   do f=1, 6
      select case(grid%bc_type(f))
      case(BC_PERIODIC)
         self%pic_bc_type(f) = PIC_BC_PERIODIC
      case(BC_PEC)
         if (absorb) then
            if (self%wall_model(f) == WALL_MODEL_ABSORB) then
               self%pic_bc_type(f) = PIC_BC_ABSORB
            else
               self%pic_bc_type(f) = PIC_BC_REFLECT
            endif
         elseif (self%wall_model(f) /= WALL_MODEL_ABSORB) then
            call mpih%error_stop(msg=': ['//FACE_NAMES(f)//'] wall model '//trim(WALL_MODEL_NAMES(self%wall_model(f)))// &
                                     ' needs totorica or esirkepov_Q6/Q8/Q10 with a B-spline shape and no tail cleanup')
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
   self%is_absorbing = self%pic_bc_type == PIC_BC_ABSORB
   self%is_reflecting = self%pic_bc_type == PIC_BC_REFLECT
   self%is_wall = self%is_absorbing .or. self%is_reflecting
   do f=1, 6
      if (self%pic_bc_type(f) /= PIC_BC_REFLECT) cycle
      if (self%wall_model(f) /= WALL_MODEL_DIFFUSE) cycle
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
   endsubroutine initialize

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

   reflecting = any(self%is_reflecting)
   endfunction any_reflecting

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

   if (.not.self%any_reflecting()) return
   do n=1, particle_number
      hit = .false. ; resampled = .false.
      inward = 0._R8P
      do d=1, 3
         if (self%is_reflecting(2*d-1) .and. q_pic(d,n) <= self%domain_emin(d)) then
            q_pic(d,n) = 2._R8P*self%domain_emin(d) - q_pic(d,n)
            if (q_pic(d,n) <= self%domain_emin(d)) q_pic(d,n) = nearest(self%domain_emin(d), 1._R8P)
            inward(d) = 1._R8P
            call set_velocity(face=2_I4P*d-1_I4P, d=d)
         elseif (self%is_reflecting(2*d) .and. q_pic(d,n) > self%domain_emax(d)) then
            q_pic(d,n) = 2._R8P*self%domain_emax(d) - q_pic(d,n)
            inward(d) = -1._R8P
            call set_velocity(face=2_I4P*d, d=d)
         endif
         if (q_pic(d,n) <= self%domain_emin(d) .and. self%is_reflecting(2*d-1) .or. &
             q_pic(d,n) >  self%domain_emax(d) .and. self%is_reflecting(2*d)) &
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
      select case(self%wall_model(face))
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
         call mpih%error_stop(msg=': wall model '//trim(WALL_MODEL_NAMES(self%wall_model(face)))//' of ['// &
                                  FACE_NAMES(face)//'] is not a reflection')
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
