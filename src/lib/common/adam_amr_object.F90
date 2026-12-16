!< ADAM, AMR markers class definition, CPU backend.
module adam_amr_object
!< ADAM, AMR markers class definition, CPU backend.

! ADAM classes, libraries, parameters
use :: adam_parameters, only : AMR_PROLONGATION_LINEAR, AMR_PROLONGATION_CONSERVATIVE, AMR_PROLONGATION_CONSERVATIVE_STATE
! ADAM singleton objects
use :: adam_ini_library, only : ini_check, ini_count_sections, ini_get
use :: adam_mpih_global, only : mpih
use :: adam_grid_object, only : grid_object
! third party modules
use :: finer
use :: penf

implicit none
private
public :: amr_object
public :: amr_marker_object
public :: prolongation_name
public :: kolmogorov_tolerances_admissible
public :: AMR_GEO
public :: AMR_GRAD
public :: AMR_TV
public :: AMR_LOHNER
public :: AMR_JEANS
public :: AMR_USER
public :: AMR_KOLMOGOROV
public :: AMR_GEO_SOLID
public :: AMR_GEO_PRIMITIVE_BOX
public :: AMR_GEO_STL
public :: AMR_DELTA_T_X
public :: AMR_DELTA_T_Y
public :: AMR_DELTA_T_Z
public :: AMR_DELTA_T_MAX

character(len=3), parameter :: INI_SECTION_NAME="amr" !< INI (config) file section name containing AMR markers configs.

! AMR_GEO geometry kinds. Offset to 100+ so they never numerically collide with the marker
! modes (AMR_GEO/AMR_GRAD/AMR_TV = 1/2/3) — the two enums occupy distinct integer ranges.
integer(I4P), parameter :: AMR_GEO               = 1_I4P   !< Geometrical marker.
integer(I4P), parameter :: AMR_GRAD              = 2_I4P   !< Field gradient marker.
integer(I4P), parameter :: AMR_TV                = 3_I4P   !< Field total variation marker.
integer(I4P), parameter :: AMR_LOHNER            = 4_I4P   !< Loehner normalized second derivative marker (issue #74).
integer(I4P), parameter :: AMR_JEANS             = 5_I4P   !< Jeans length resolution marker (issue #91).
integer(I4P), parameter :: AMR_USER              = 6_I4P   !< A criterion the program registers, by name (issue #110).
integer(I4P), parameter :: AMR_KOLMOGOROV        = 7_I4P   !< Local Kolmogorov resolution r = h/eta marker (issue #133).
integer(I4P), parameter :: AMR_GEO_SOLID         = 101_I4P !< AMR_GEO geometry kind: solid/IB index (legacy default).
integer(I4P), parameter :: AMR_GEO_PRIMITIVE_BOX = 102_I4P !< AMR_GEO geometry kind: primitive axis-aligned box.
integer(I4P), parameter :: AMR_GEO_STL           = 103_I4P !< AMR_GEO geometry kind: STL surface file.
character(1), parameter :: AMR_DELTA_T_X         = 'x'     !< Delta criterion type, dx.
character(1), parameter :: AMR_DELTA_T_Y         = 'y'     !< Delta criterion type, dy.
character(1), parameter :: AMR_DELTA_T_Z         = 'z'     !< Delta criterion type, dz.
character(3), parameter :: AMR_DELTA_T_MAX       = 'max'   !< Delta criterion type, max(dx,dy,dz).

type :: amr_marker_object
   !< AMR marker object.
   integer(I4P)              :: mode=AMR_GRAD          !< Marker mode.
   character(:), allocatable :: delta_type             !< Type of delta criterion: 'x','y','z','max' (max=> max(x,y,z)).
   real(R8P)                 :: delta_fine             !< Fine cell space step.
   real(R8P)                 :: delta_coarse           !< Coarse cell space step.
   integer(I4P)              :: field=1_I4P            !< Field array containing the marker variable, 1=q, 2=q_aux.
   integer(I4P)              :: ivar=1_I4P             !< Array index of variable used by refinement criterion.
   real(R8P)                 :: tol=0.5_R8P            !< Tolerance.
   integer(I4P)              :: solid=1_I4P            !< Solid number (AMR_GEO + AMR_GEO_SOLID, AMR_GEO_STL).
   integer(I4P)              :: geo_type=AMR_GEO_SOLID !< AMR_GEO geometry kind: solid|primitive|stl (default solid => legacy).
   real(R8P)                 :: box_emin(3)=0._R8P     !< Primitive box minimum corner (AMR_GEO + AMR_GEO_PRIMITIVE_BOX).
   real(R8P)                 :: box_emax(3)=0._R8P     !< Primitive box maximum corner (AMR_GEO + AMR_GEO_PRIMITIVE_BOX).
   integer(I4P)              :: target_level=1_I4P     !< Refine blocks below this level (AMR_GEO + AMR_GEO_PRIMITIVE_BOX).
   real(R8P)                 :: band=0._R8P            !< Wall band: blocks within it of the wall (AMR_GEO + AMR_GEO_STL).
   real(R8P)                 :: feature_band=0._R8P    !< Feature band: blocks within it of a sharp feature (AMR_GEO_STL).
   real(R8P)                 :: feature_angle=30._R8P  !< Sharp-feature threshold, degrees (AMR_GEO + AMR_GEO_STL).
   real(R8P)                 :: refine_tol=0.8_R8P     !< Refine above this estimator value (AMR_LOHNER, AMR_KOLMOGOROV).
   real(R8P)                 :: derefine_tol=0.2_R8P   !< Derefine below this estimator value (AMR_LOHNER, AMR_KOLMOGOROV).
   real(R8P)                 :: epsilon=0.01_R8P       !< Noise filter of the estimator (AMR_LOHNER).
   real(R8P)                 :: floor=0._R8P           !< Absolute variation counted as noise (AMR_LOHNER).
   integer(I4P)              :: buffer=1_I4P           !< Ghost layers the estimator reads (AMR_LOHNER).
   real(R8P)                 :: jeans_cells=8._R8P     !< Refine below this many cells per Jeans length (AMR_JEANS).
   real(R8P)                 :: jeans_cells_derefine=16._R8P !< Derefine above this many cells per Jeans length (AMR_JEANS).
   character(:), allocatable :: criterion              !< Name of the registered criterion (AMR_USER, issue #110).
endtype amr_marker_object

type :: amr_object
   !< AMR markers class definition, CPU backend.
   integer(I4P)                         :: iters=5_I4P          !< AMR updates iterations number.
   integer(I4P)                         :: frequency=100_I4P    !< AMR update time step frequency.
   integer(I4P)                         :: markers_number=0_I4P !< AMR number of markers.
   integer(I4P)                         :: regrid_prolongation=AMR_PROLONGATION_LINEAR !< Refined blocks filling.
   logical                              :: regrid_prolongation_given=.false. !< `regrid_prolongation` set by the input.
   logical                              :: balance_static=.true.!< Balance a static grid by block count after the AMR (#123).
   type(amr_marker_object), allocatable :: markers(:)           !< AMR array of marker objects.
   contains
      ! public methods
      procedure, pass(self) :: description    !< Return pretty-printed object description.
      procedure, pass(self) :: initialize     !< Initialize IC.
      procedure, pass(self) :: load_from_file !< Load config from file.
endtype amr_object

contains
   ! public methods
   pure function description(self) result(desc)
   !< Return a pretty-formatted object description.
   class(amr_object), intent(in) :: self             !< The tree.
   character(len=:), allocatable :: desc             !< Description.
   character(len=1), parameter   :: NL=new_line('a') !< New line character.
   integer(I4P)                  :: m                !< Counter.

   desc =       mpih%myrankstr//'amr main data'                                    //NL
   desc = desc//mpih%myrankstr//'  iters:          '//trim(str(self%iters         ))//NL
   desc = desc//mpih%myrankstr//'  frequency:      '//trim(str(self%frequency     ))//NL
   desc = desc//mpih%myrankstr//'  balance_static: '//trim(str(self%balance_static))//NL
   desc = desc//mpih%myrankstr//'  prolongation:   '//prolongation_name(self%regrid_prolongation)//NL
   desc = desc//mpih%myrankstr//'  markers number: '//trim(str(self%markers_number))
   if (self%markers_number>0) then
   do m=1, self%markers_number
   desc = desc//NL//mpih%myrankstr//'    delta type:      '//trim(    self%markers(m)%delta_type   )
   desc = desc//NL//mpih%myrankstr//'    delta fine:      '//trim(str(self%markers(m)%delta_fine)  )
   desc = desc//NL//mpih%myrankstr//'    delta coarse:    '//trim(str(self%markers(m)%delta_coarse))
   desc = desc//NL//mpih%myrankstr//'    ivar:            '//trim(str(self%markers(m)%ivar        ))
   desc = desc//NL//mpih%myrankstr//'    tol:             '//trim(str(self%markers(m)%tol         ))
   desc = desc//NL//mpih%myrankstr//'    solid:           '//trim(str(self%markers(m)%solid       ))
   desc = desc//NL//mpih%myrankstr//'    geo_type:        '//trim(str(self%markers(m)%geo_type    ))
   enddo
   endif
   endfunction description

   subroutine initialize(self, file_parameters)
   !< Initialize the equation.
   class(amr_object), intent(inout) :: self            !< AMR.
   type(file_ini),    intent(in)    :: file_parameters !< Simulation parameters ini file handler.

   call mpih%print_message('amr_object%initialize start')
   call self%load_from_file(file_parameters=file_parameters)
   print '(A)', self%description()
   call mpih%print_message('amr_object%initialize finish')
   endsubroutine initialize

   subroutine load_from_file(self, file_parameters)
   !< Load config from file.
   class(amr_object), intent(inout)        :: self            !< AMR.
   type(file_ini),    intent(in)           :: file_parameters !< Simulation parameters ini file handler.
   character(:), allocatable               :: sname           !< Section name.
   character(99)                           :: buff_c          !< Character buffer.
   integer(I4P)                            :: i_marker        !< Counter.
   integer(I4P)                            :: error           !< Error status.

   ! no runtime regrid and one marking sweep unless the input asks otherwise (issue #80)
   call ini_get(file_parameters, INI_SECTION_NAME, 'frequency', self%frequency, default=0_I4P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'iters', self%iters, default=1_I4P)
   call ini_get(file_parameters, INI_SECTION_NAME, 'markers_number', self%markers_number, &
               default=ini_count_sections(file_parameters, INI_SECTION_NAME//'_marker_'))
   ! optional: how a refined block's children are filled; an app may choose its own default when it is absent
   buff_c = ''
   call ini_check()
   call file_parameters%get(section_name=INI_SECTION_NAME, option_name='regrid_prolongation', val=buff_c, error=error)
   self%regrid_prolongation_given = error == 0
   if (self%regrid_prolongation_given) then
      select case(trim(adjustl(buff_c)))
      case('linear')       ; self%regrid_prolongation = AMR_PROLONGATION_LINEAR
      case('conservative') ; self%regrid_prolongation = AMR_PROLONGATION_CONSERVATIVE
      case('conservative-state') ; self%regrid_prolongation = AMR_PROLONGATION_CONSERVATIVE_STATE
      case default
         call mpih%error_stop(msg=': unknown ['//INI_SECTION_NAME//'].(regrid_prolongation) "'//trim(adjustl(buff_c))//&
                                  '" (expected: linear | conservative | conservative-state)')
      endselect
   endif

   ! optional: a grid that is never regridded at runtime (the apps decide which: FLUME `frequency = 0`, PRISM always) is balanced
   ! by block count after the initial AMR, complete sibling sets split (issue #123); `.false.` keeps the sibling-preserving layout
   call ini_get(file_parameters, INI_SECTION_NAME, 'balance_static', self%balance_static, default=.true.)

   call ini_check()
   allocate(self%markers(self%markers_number))
   do i_marker=1, self%markers_number
      sname = INI_SECTION_NAME//'_marker_'//trim(str(i_marker,.true.))
      call ini_get(file_parameters, sname, 'mode', self%markers(i_marker)%mode)
      call ini_get(file_parameters, sname, 'delta_type', buff_c)
      self%markers(i_marker)%delta_type = trim(adjustl(buff_c))
      call ini_get(file_parameters, sname, 'delta_fine', self%markers(i_marker)%delta_fine)
      call ini_get(file_parameters, sname, 'delta_coarse', self%markers(i_marker)%delta_coarse)
      call ini_check()
      select case(self%markers(i_marker)%mode)
      case(AMR_GEO)
         call ini_get(file_parameters, sname, 'geo_type', buff_c)
         call ini_check()
         select case(trim(adjustl(buff_c)))
         case('solid')         ; self%markers(i_marker)%geo_type = AMR_GEO_SOLID
         case('primitive-box') ; self%markers(i_marker)%geo_type = AMR_GEO_PRIMITIVE_BOX
         case('stl', 'fossil') ; self%markers(i_marker)%geo_type = AMR_GEO_STL
         case default
            call mpih%error_stop(msg=': unknown AMR_GEO geo_type "'//trim(adjustl(buff_c))// &
                                     '" in ['//sname//'] (expected: solid | primitive-box | stl (fossil))')
         endselect
         select case(self%markers(i_marker)%geo_type)
         case(AMR_GEO_SOLID)
            call ini_get(file_parameters, sname, 'solid', self%markers(i_marker)%solid)
            ! issue #178 1.3: also the blocks within `band` of the surface (the band of the sharp closure, decision D3)
            call ini_get(file_parameters, sname, 'band', self%markers(i_marker)%band, default=0._R8P)
            call ini_check()
            if (self%markers(i_marker)%band < 0._R8P) call mpih%error_stop(msg=': ['//sname//'].(band) must not be negative')
         case(AMR_GEO_PRIMITIVE_BOX)
            call ini_get(file_parameters, sname, 'box_xmin', self%markers(i_marker)%box_emin(1))
            call ini_get(file_parameters, sname, 'box_ymin', self%markers(i_marker)%box_emin(2))
            call ini_get(file_parameters, sname, 'box_zmin', self%markers(i_marker)%box_emin(3))
            call ini_get(file_parameters, sname, 'box_xmax', self%markers(i_marker)%box_emax(1))
            call ini_get(file_parameters, sname, 'box_ymax', self%markers(i_marker)%box_emax(2))
            call ini_get(file_parameters, sname, 'box_zmax', self%markers(i_marker)%box_emax(3))
            call ini_get(file_parameters, sname, 'target_level', self%markers(i_marker)%target_level)
            call ini_check()
         case(AMR_GEO_STL) ! the geometry of a FOSSIL solid (issue #170): its wall band and its sharp features
            call ini_get(file_parameters, sname, 'solid', self%markers(i_marker)%solid)
            call ini_get(file_parameters, sname, 'band', self%markers(i_marker)%band, default=0._R8P)
            call ini_get(file_parameters, sname, 'feature_band', self%markers(i_marker)%feature_band, default=0._R8P)
            call ini_get(file_parameters, sname, 'feature_angle', self%markers(i_marker)%feature_angle, default=30._R8P)
            call ini_check()
            if (self%markers(i_marker)%band < 0._R8P .or. self%markers(i_marker)%feature_band < 0._R8P) &
               call mpih%error_stop(msg=': ['//sname//'].(band) and (feature_band) must not be negative')
         endselect
      case(AMR_GRAD,AMR_TV)
         call ini_get(file_parameters, sname, 'field', self%markers(i_marker)%field)
         call ini_get(file_parameters, sname, 'var', self%markers(i_marker)%ivar)
         call ini_get(file_parameters, sname, 'tol', self%markers(i_marker)%tol)
         call ini_check()
      case(AMR_LOHNER)
         ! Loehner (1987) normalized second derivative, E in [0, 1]: refine above refine_tol, derefine below
         ! derefine_tol, keep between (the hysteresis band); epsilon filters small ripples relative to the variable,
         ! floor (absolute, default 0) the variations of a variable that vanishes in quiet regions (issue #74 P4: the
         ! relative filter alone reads E ~ 1 on round-off noise); buffer is the number of ghost layers the estimator
         ! reads, so a feature at a neighbour's edge marks this block too
         call ini_get(file_parameters, sname, 'field', self%markers(i_marker)%field)
         call ini_get(file_parameters, sname, 'var', self%markers(i_marker)%ivar)
         call ini_get(file_parameters, sname, 'refine_tol', self%markers(i_marker)%refine_tol)
         call ini_get(file_parameters, sname, 'derefine_tol', self%markers(i_marker)%derefine_tol)
         ! optional, defaults kept when absent
         call ini_check()
         call file_parameters%get(section_name=sname, option_name='epsilon', val=self%markers(i_marker)%epsilon, error=error)
         call file_parameters%get(section_name=sname, option_name='buffer', val=self%markers(i_marker)%buffer, error=error)
         call file_parameters%get(section_name=sname, option_name='floor', val=self%markers(i_marker)%floor, error=error)
         associate(m=>self%markers(i_marker))
         if (.not.(0._R8P <= m%derefine_tol .and. m%derefine_tol < m%refine_tol .and. m%refine_tol <= 1._R8P)) &
            call mpih%error_stop(msg=': ['//sname//'] needs 0 <= derefine_tol < refine_tol <= 1, got '// &
                                     trim(str(m%derefine_tol))//' and '//trim(str(m%refine_tol)))
         if (m%epsilon < 0._R8P) call mpih%error_stop(msg=': ['//sname//'].(epsilon) must be >= 0')
         if (m%floor < 0._R8P) call mpih%error_stop(msg=': ['//sname//'].(floor) must be >= 0')
         if (m%buffer < 0_I4P) call mpih%error_stop(msg=': ['//sname//'].(buffer) must be >= 0')
         endassociate
      case(AMR_USER)
         ! a criterion the program registered with its realm (adam_amr_criterion_object, issue #110): the app finds it
         ! by name when it marks, and stops on a name nobody registered
         buff_c = ''
         call file_parameters%get(section_name=sname, option_name='name', val=buff_c, error=error)
         if (error > 0 .or. len_trim(buff_c) == 0) call mpih%error_stop(msg=': ['//sname//'] mode = 6 (a registered '// &
                                                                       'criterion) needs a name')
         self%markers(i_marker)%criterion = trim(adjustl(buff_c))
      case(AMR_JEANS)
         ! Jeans length resolution (Truelove et al. 1997): refine where a block resolves the local Jeans length with
         ! fewer than jeans_cells cells, derefine where every cell has more than jeans_cells_derefine (the hysteresis
         ! band, Federrath et al. 2010); both optional, the derefine threshold defaulting to twice the refine one
         call file_parameters%get(section_name=sname, option_name='jeans_cells', val=self%markers(i_marker)%jeans_cells, &
                                  error=error)
         self%markers(i_marker)%jeans_cells_derefine = 2._R8P * self%markers(i_marker)%jeans_cells
         call file_parameters%get(section_name=sname, option_name='jeans_cells_derefine', &
                                  val=self%markers(i_marker)%jeans_cells_derefine, error=error)
         associate(m=>self%markers(i_marker))
         if (.not.(0._R8P < m%jeans_cells .and. m%jeans_cells < m%jeans_cells_derefine)) &
            call mpih%error_stop(msg=': ['//sname//'] needs 0 < jeans_cells < jeans_cells_derefine, got '// &
                                     trim(str(m%jeans_cells))//' and '//trim(str(m%jeans_cells_derefine)))
         endassociate
      case(AMR_KOLMOGOROV)
         ! local Kolmogorov resolution r = h/eta (issue #133, phase 2): refine where a block's largest r exceeds refine_tol,
         ! derefine where it is below derefine_tol, keep between. r has an absolute meaning (a spacing over a length), so
         ! the thresholds are not capped at 1 as Loehner's; the band must be wider than a factor 2, the jump of r across
         ! one level (r is proportional to h), or a block derefined at one regrid would vote to refine at the next
         call ini_get(file_parameters, sname, 'refine_tol', self%markers(i_marker)%refine_tol)
         call ini_get(file_parameters, sname, 'derefine_tol', self%markers(i_marker)%derefine_tol)
         call ini_check()
         associate(m=>self%markers(i_marker))
         if (.not.kolmogorov_tolerances_admissible(refine_tol=m%refine_tol, derefine_tol=m%derefine_tol)) &
            call mpih%error_stop(msg=': ['//sname//'] (mode 7) needs 0 < derefine_tol < refine_tol / 2, got '// &
                                     trim(str(m%derefine_tol))//' and '//trim(str(m%refine_tol)))
         endassociate
      endselect
   enddo
   call ini_check() ! report every option of this parser that failed to load (#80 P2)
   endsubroutine load_from_file

   ! non TBP
   pure function kolmogorov_tolerances_admissible(refine_tol, derefine_tol) result(admissible)
   !< Return true if the thresholds of a Kolmogorov marker (`AMR_KOLMOGOROV`) are admissible, `0 < derefine_tol <
   !< refine_tol / 2`: r halves across one refinement level, so a narrower band would let a block derefined at one regrid
   !< vote to refine at the next (no upper cap: r is not normalised).
   real(R8P), intent(in) :: refine_tol   !< Refine above this r.
   real(R8P), intent(in) :: derefine_tol !< Derefine below this r.
   logical               :: admissible   !< The pair is admissible.

   admissible = derefine_tol > 0._R8P .and. derefine_tol < 0.5_R8P * refine_tol
   endfunction kolmogorov_tolerances_admissible

   pure function prolongation_name(prolongation) result(name)
   !< Return the input spelling of a prolongation kind.
   integer(I4P), intent(in)  :: prolongation !< Prolongation kind, AMR_PROLONGATION_*.
   character(:), allocatable :: name         !< Its input spelling.

   select case(prolongation)
   case(AMR_PROLONGATION_LINEAR)       ; name = 'linear'
   case(AMR_PROLONGATION_CONSERVATIVE) ; name = 'conservative'
   case(AMR_PROLONGATION_CONSERVATIVE_STATE) ; name = 'conservative-state'
   case default                        ; name = 'unknown'
   endselect
   endfunction prolongation_name
endmodule adam_amr_object
