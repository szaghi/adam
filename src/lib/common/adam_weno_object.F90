!< ADAM, WENO configuration and the run-time dispatchers over SETH's WENO kernels.
module adam_weno_object
!< ADAM, WENO configuration and the run-time dispatchers over SETH's WENO kernels.
!<
!< [SETH](https://github.com/szaghi/SETH) is the only source of WENO, TENO and hybrid operators in ADAM (issue #139):
!< every coefficient table, smoothness indicator and nonlinear weight is SETH's, in kernels with compile-time
!< coefficients (`pure`, `acc routine seq`, `omp declare target`: nothing to mirror on a device). ADAM keeps the policy:
!< `weno_object` holds the `[weno]` configuration (the scheme, its half-width `S`, the weights `js` or `si` and their
!< descaler switch `sigma`, the regulariser `eps`), and the module holds three run-time dispatchers that select SETH's
!< kernel of the width `S` for the callers whose `S` is a run-time value per call (RIPPLE, the tutorial application).
!< FLUME and PRISM call SETH's kernel of each width directly, from kernels compiled with `S` a named constant.
!<
!< SETH's stencil convention: cells by offset from the face i+1/2 (cell 0 left of it), `vp(1-S:S)` the values
!< reconstructed with a left bias, `vm(1-S:S)` those reconstructed with a right bias, both unshifted (`vp(S)` and
!< `vm(1-S)` are not read). The upwind schemes `weno-u-1` to `weno-u-9` (S = 1 ... 5, order 2S-1) are accepted; the
!< centred names `weno-c-*` are refused until an application calls SETH's centred kernels (#139, D6).

! ADAM singleton objects
use :: adam_ini_library, only : ini_check, ini_stop
use :: adam_mpih_global, only : mpih
! third party modules
use :: finer
use :: penf
use :: seth, only : SETH_SENSOR_TENO_CT, SETH_TENO5_CT, SETH_TENO6_CT, SETH_TENO_EPS, SETH_WENO_JS_EPS,                    &
                    seth_sensor_teno, seth_teno5, seth_teno5_interp, seth_teno6, seth_teno6_interp,                        &
                    seth_weno1_js, seth_weno3_js, seth_weno5_js, seth_weno7_js, seth_weno9_js,                             &
                    seth_weno1_js_wr, seth_weno3_js_wr, seth_weno5_js_wr, seth_weno7_js_wr, seth_weno9_js_wr,              &
                    seth_weno1_js_interp_wr, seth_weno3_js_interp_wr, seth_weno5_js_interp_wr, seth_weno7_js_interp_wr,    &
                    seth_weno9_js_interp_wr

implicit none
save
private
public :: weno_object
public :: weno_reconstruct
public :: weno_reconstruct_wr
public :: weno_reconstruct_interp_wr
public :: weno_teno5_split
public :: weno_teno6_split
public :: weno_teno5_interp_wr
public :: weno_teno6_interp_wr
public :: WENO_WEIGHTS_JS
public :: WENO_WEIGHTS_SI
public :: S_MAX
public :: S_MAX_M1
public :: WENO_U_1
public :: WENO_U_3
public :: WENO_U_5
public :: WENO_U_7
public :: WENO_U_9
public :: WENO_TENO_5
public :: WENO_TENO_6
public :: WENO_C_2
public :: WENO_C_4
public :: WENO_C_6
public :: WENO_C_8
public :: WENO_KERNEL_WENO1
public :: WENO_KERNEL_WENO3
public :: WENO_KERNEL_WENO5
public :: WENO_KERNEL_WENO7
public :: WENO_KERNEL_WENO9
public :: WENO_KERNEL_TENO5
public :: WENO_KERNEL_TENO6

integer(I4P), parameter :: S_MAX=5    !< Maximum number/dimensions of stencils.
integer(I4P), parameter :: S_MAX_M1=4 !< Maximum number/dimensions of stencils minus 1.

integer(I4P), parameter :: WENO_KERNEL_WENO1=1_I4P !< Kernel selector: SETH WENO-1 (S=1).
integer(I4P), parameter :: WENO_KERNEL_WENO3=2_I4P !< Kernel selector: SETH WENO-3 (S=2).
integer(I4P), parameter :: WENO_KERNEL_WENO5=3_I4P !< Kernel selector: SETH WENO-5 (S=3).
integer(I4P), parameter :: WENO_KERNEL_WENO7=4_I4P !< Kernel selector: SETH WENO-7 (S=4).
integer(I4P), parameter :: WENO_KERNEL_WENO9=5_I4P !< Kernel selector: SETH WENO-9 (S=5).
integer(I4P), parameter :: WENO_KERNEL_TENO5=6_I4P !< Kernel selector: SETH TENO5 (S=3, 5-point upwind).
integer(I4P), parameter :: WENO_KERNEL_TENO6=7_I4P !< Kernel selector: SETH TENO6 (S=3, 6-point targeted ENO).

character(len=8), parameter :: WENO_U_1="weno-u-1"   !< Parameter of WENO scheme, upwind   S=1, order 1.
character(len=8), parameter :: WENO_U_3="weno-u-3"   !< Parameter of WENO scheme, upwind   S=2, order 3.
character(len=8), parameter :: WENO_U_5="weno-u-5"   !< Parameter of WENO scheme, upwind   S=3, order 5.
character(len=8), parameter :: WENO_U_7="weno-u-7"   !< Parameter of WENO scheme, upwind   S=4, order 7.
character(len=8), parameter :: WENO_U_9="weno-u-9"   !< Parameter of WENO scheme, upwind   S=5, order 9.
character(len=6), parameter :: WENO_TENO_5="teno-5"  !< Targeted ENO scheme, S=3, 5th order (Fu, Hu & Adams 2016; #186 2.3).
character(len=6), parameter :: WENO_TENO_6="teno-6"  !< Targeted ENO scheme, S=3, 6th order (Fu, Hu & Adams 2016; #186 2.3).
character(len=8), parameter :: WENO_C_2="weno-c-2"   !< Centred WENO name, S=1, order 2: refused (#139 D6).
character(len=8), parameter :: WENO_C_4="weno-c-4"   !< Centred WENO name, S=2, order 4: refused (#139 D6).
character(len=8), parameter :: WENO_C_6="weno-c-6"   !< Centred WENO name, S=3, order 6: refused (#139 D6).
character(len=8), parameter :: WENO_C_8="weno-c-8"   !< Centred WENO name, S=4, order 8: refused (#139 D6).

character(len=2), parameter :: WENO_WEIGHTS_JS="js" !< Nonlinear weights of Jiang & Shu, absolute `eps` (default).
character(len=2), parameter :: WENO_WEIGHTS_SI="si" !< Scale-invariant weights, `eps` relative to the data (#49).

character(len=4), parameter :: INI_SECTION_NAME="weno" !< INI (config) file section name containing time configs.

type :: weno_object
   !< WENO configuration: the scheme of `[weno]`, the kernels are SETH's.
   character(:), allocatable :: scheme                    !< WENO scheme.
   integer(I4P)              :: S=0_I4P                   !< Stencils number/dimensions (half-width).
   integer(I4P)              :: kernel_id=0_I4P           !< Host kernel selector (`1..5` WENO-JS, `6` TENO5, `7` TENO6).
   character(:), allocatable :: weights                   !< Nonlinear weights, WENO_WEIGHTS_JS or WENO_WEIGHTS_SI.
   real(R8P)                 :: sigma=0._R8P              !< Descaler switch of the weights: 0 Jiang-Shu, 1 scale-invariant.
   real(R8P)                 :: eps=SETH_WENO_JS_EPS      !< Regulariser of the smoothness indicators of SETH's WENO-JS kernels.
   contains
      ! public methods
      procedure, pass(self) :: description    !< Return pretty-printed object description.
      procedure, pass(self) :: initialize     !< Initialize class.
      procedure, pass(self) :: load_from_file !< Load config from file.
endtype weno_object

contains
   ! public methods
   pure function description(self) result(desc)
   !< Return a pretty-formatted object description.
   class(weno_object), intent(in) :: self             !< WENO object.
   character(len=:), allocatable  :: desc             !< Description.
   character(len=1), parameter    :: NL=new_line('a') !< New line character.

   desc =       mpih%myrankstr//'WENO scheme main data'//NL
   desc = desc//mpih%myrankstr//'  scheme:                         '//trim(    self%scheme              )//NL
   desc = desc//mpih%myrankstr//'  S:                              '//trim(str(self%S                  ))//NL
   desc = desc//mpih%myrankstr//'  eps:                            '//trim(str(self%eps                ))//NL
   if (allocated(self%weights)) &
   desc = desc//mpih%myrankstr//'  weights:                        '//trim(    self%weights             )//NL
   select case(self%kernel_id)
   case(WENO_KERNEL_TENO5)
      desc = desc//mpih%myrankstr//'  kernels:                        SETH (seth_teno5*, C_T=1e-5, eps=1e-40)'
   case(WENO_KERNEL_TENO6)
      desc = desc//mpih%myrankstr//'  kernels:                        SETH (seth_teno6*, C_T=1e-7, eps=1e-40)'
   case default
      desc = desc//mpih%myrankstr//'  kernels:                        SETH (seth_weno'//trim(str(2*self%S-1, .true.))//'_js*)'
   endselect
   endfunction description

   subroutine initialize(self, file_parameters, scheme)
   !< Initialize class: the configuration of `[weno]` (or the scheme alone, the Jiang-Shu weights).
   class(weno_object), intent(inout)        :: self            !< WENO object.
   type(file_ini),     intent(in), optional :: file_parameters !< Simulation parameters ini file handler.
   character(*),       intent(in), optional :: scheme          !< WENO scheme.

   call mpih%print_message('weno_object%initialize start')
   if (present(file_parameters)) then
      call self%load_from_file(file_parameters=file_parameters)
   elseif (present(scheme)) then
      self%scheme = trim(adjustl(scheme))
      self%weights = WENO_WEIGHTS_JS
   else
      call mpih%error_stop(msg=': failed to initialize weno object, file parameters or scheme type must be passed')
   endif
   select case(self%scheme)
   case(WENO_U_1)
      self%S = 1
      self%kernel_id = WENO_KERNEL_WENO1
   case(WENO_U_3)
      self%S = 2
      self%kernel_id = WENO_KERNEL_WENO3
   case(WENO_U_5)
      self%S = 3
      self%kernel_id = WENO_KERNEL_WENO5
   case(WENO_U_7)
      self%S = 4
      self%kernel_id = WENO_KERNEL_WENO7
   case(WENO_U_9)
      self%S = 5
      self%kernel_id = WENO_KERNEL_WENO9
   case(WENO_TENO_5, 'teno5')
      self%scheme = WENO_TENO_5
      self%S = 3
      self%kernel_id = WENO_KERNEL_TENO5
   case(WENO_TENO_6, 'teno6')
      self%scheme = WENO_TENO_6
      self%S = 3
      self%kernel_id = WENO_KERNEL_TENO6
   case(WENO_C_2, WENO_C_4, WENO_C_6, WENO_C_8)
      ! refused until an application calls SETH's centred kernels seth_weno{4,6,8}_c (issue #139, D6): PRISM used to run
      ! the upwind primitive at that S under a centred name (F3), and no input names a centred scheme
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(scheme)="'//self%scheme//'": the centred WENO schemes are '// &
                               'refused (issue #139); accepted: '//WENO_U_1//', '//WENO_U_3//', '//WENO_U_5//', '//      &
                               WENO_U_7//', '//WENO_U_9//', '//WENO_TENO_5//', '//WENO_TENO_6)
   case default
      call mpih%error_stop(msg=': failed to initialize weno object, WENO scheme "'//self%scheme//'" unknown; accepted: '// &
                               WENO_U_1//', '//WENO_U_3//', '//WENO_U_5//', '//WENO_U_7//', '//WENO_U_9//', '//           &
                               WENO_TENO_5//', '//WENO_TENO_6)
   endselect
   self%eps = SETH_WENO_JS_EPS
   select case(self%weights)
   case(WENO_WEIGHTS_JS)
      self%sigma = 0._R8P
   case(WENO_WEIGHTS_SI)
      self%sigma = 1._R8P
   case default
      call mpih%error_stop(msg=': ['//INI_SECTION_NAME//'].(weights)="'//self%weights//'" unknown: accepted "'// &
                               WENO_WEIGHTS_JS//'" (Jiang-Shu, default) and "'//WENO_WEIGHTS_SI//'" (scale-invariant)')
   endselect
   print '(A)', self%description()
   call mpih%print_message('weno_object%initialize finish')
   endsubroutine initialize

   subroutine load_from_file(self, file_parameters)
   !< Load config from file.
   class(weno_object), intent(inout)        :: self            !< WENO object.
   type(file_ini),     intent(in)           :: file_parameters !< Simulation parameters ini file handler.
   character(99)                            :: buff_c          !< Character buffer.
   character(:), allocatable                :: sname           !< Section name.
   integer(I4P)                             :: error           !< Error status.
   logical                                  :: mirror          !< Deprecated `[weno] mirror`, read and ignored.

   sname = INI_SECTION_NAME
   call file_parameters%get(section_name=sname, option_name='scheme', val=buff_c, error=error)
   if (error>0) call ini_stop(msg='failed to load ['//INI_SECTION_NAME//'].(scheme)')
   self%scheme = trim(adjustl(buff_c))
   ! optional: the Jiang-Shu weights unless the scale-invariant ones are asked for
   buff_c = WENO_WEIGHTS_JS
   call file_parameters%get(section_name=sname, option_name='weights', val=buff_c, error=error)
   self%weights = trim(adjustl(buff_c))
   ! deprecated, no effect: SETH's WENO-JS kernels evaluate every face in the mirror order since SETH#8's fold, so a face
   ! and its mirror image get the same weights bit for bit without a switch (issue #138); the key is read so that inputs
   ! that still set it are not refused as unread, and it will be removed with SETH's `_sym` aliases
   mirror = .false.
   call file_parameters%get(section_name=sname, option_name='mirror', val=mirror, error=error)
   if (error == 0) call mpih%warning(msg='['//INI_SECTION_NAME//'].(mirror) is deprecated and has no effect: SETH''s '// &
                                     'WENO-JS kernels are mirror-symmetric by default (issue #138)', root_only=.true.)
   ! The order reduction (ROR) and the IB order reduction keys are no longer read (issue #80; their state left with
   ! ADAM's WENO kernels, #139 S6): an input that sets them reports them unread.
   call ini_check()
   endsubroutine load_from_file

   pure subroutine weno_reconstruct(S, vp, vm, eps, rmu, rp, rm)
   !< WENO-JS reconstruction of one face by SETH's kernel of width `S` (issue #139): the run-time dispatcher of the callers
   !< whose `S` is a run-time value per call (RIPPLE, the tutorial application); FLUME and PRISM call SETH's kernel of each
   !< width directly from a kernel compiled with `S` a named constant. SETH's stencil convention: cells by offset from the
   !< face (cell 0 left of it), `vp` the left-biased values, `vm` the right-biased ones, both unshifted.
   integer(I4P), intent(in)  :: S         !< Candidates of the scheme, WENO-(2S-1).
   real(R8P),    intent(in)  :: vp(1-S:S) !< Values reconstructed with a left bias.
   real(R8P),    intent(in)  :: vm(1-S:S) !< Values reconstructed with a right bias.
   real(R8P),    intent(in)  :: eps       !< Regulariser of the smoothness indicators.
   real(R8P),    intent(in)  :: rmu       !< Inverse descaler (1: Jiang-Shu weights).
   real(R8P),    intent(out) :: rp        !< Left state at the face.
   real(R8P),    intent(out) :: rm        !< Right state at the face.
   !$acc routine seq
   !$omp declare target

   select case(S)
   case(1) ; call seth_weno1_js(vp=vp, vm=vm, eps=eps, rmu=rmu, rp=rp, rm=rm)
   case(2) ; call seth_weno3_js(vp=vp, vm=vm, eps=eps, rmu=rmu, rp=rp, rm=rm)
   case(3) ; call seth_weno5_js(vp=vp, vm=vm, eps=eps, rmu=rmu, rp=rp, rm=rm)
   case(4) ; call seth_weno7_js(vp=vp, vm=vm, eps=eps, rmu=rmu, rp=rp, rm=rm)
   case(5) ; call seth_weno9_js(vp=vp, vm=vm, eps=eps, rmu=rmu, rp=rp, rm=rm)
   endselect
   endsubroutine weno_reconstruct

   pure subroutine weno_reconstruct_wr(S, vp, vm, eps, rmu, rp, rm, wrp, wrm)
   !< `weno_reconstruct` with the weights ratios `min_k w_k/d_k` of the two states.
   integer(I4P), intent(in)  :: S         !< Candidates of the scheme, WENO-(2S-1).
   real(R8P),    intent(in)  :: vp(1-S:S) !< Values reconstructed with a left bias.
   real(R8P),    intent(in)  :: vm(1-S:S) !< Values reconstructed with a right bias.
   real(R8P),    intent(in)  :: eps       !< Regulariser of the smoothness indicators.
   real(R8P),    intent(in)  :: rmu       !< Inverse descaler (1: Jiang-Shu weights).
   real(R8P),    intent(out) :: rp        !< Left state at the face.
   real(R8P),    intent(out) :: rm        !< Right state at the face.
   real(R8P),    intent(out) :: wrp       !< Weights ratio of the left state.
   real(R8P),    intent(out) :: wrm       !< Weights ratio of the right state.
   !$acc routine seq
   !$omp declare target

   select case(S)
   case(1) ; call seth_weno1_js_wr(vp=vp, vm=vm, eps=eps, rmu=rmu, rp=rp, rm=rm, wrp=wrp, wrm=wrm)
   case(2) ; call seth_weno3_js_wr(vp=vp, vm=vm, eps=eps, rmu=rmu, rp=rp, rm=rm, wrp=wrp, wrm=wrm)
   case(3) ; call seth_weno5_js_wr(vp=vp, vm=vm, eps=eps, rmu=rmu, rp=rp, rm=rm, wrp=wrp, wrm=wrm)
   case(4) ; call seth_weno7_js_wr(vp=vp, vm=vm, eps=eps, rmu=rmu, rp=rp, rm=rm, wrp=wrp, wrm=wrm)
   case(5) ; call seth_weno9_js_wr(vp=vp, vm=vm, eps=eps, rmu=rmu, rp=rp, rm=rm, wrp=wrp, wrm=wrm)
   endselect
   endsubroutine weno_reconstruct_wr

   pure subroutine weno_reconstruct_interp_wr(S, vp, vm, eps, rmu, rp, rm, wrp, wrm)
   !< `weno_reconstruct_wr` from point values (the interpolation coefficients of SETH's `_interp` kernels).
   integer(I4P), intent(in)  :: S         !< Candidates of the scheme, WENO-(2S-1).
   real(R8P),    intent(in)  :: vp(1-S:S) !< Values interpolated with a left bias.
   real(R8P),    intent(in)  :: vm(1-S:S) !< Values interpolated with a right bias.
   real(R8P),    intent(in)  :: eps       !< Regulariser of the smoothness indicators.
   real(R8P),    intent(in)  :: rmu       !< Inverse descaler (1: Jiang-Shu weights).
   real(R8P),    intent(out) :: rp        !< Left state at the face.
   real(R8P),    intent(out) :: rm        !< Right state at the face.
   real(R8P),    intent(out) :: wrp       !< Weights ratio of the left state.
   real(R8P),    intent(out) :: wrm       !< Weights ratio of the right state.
   !$acc routine seq
   !$omp declare target

   select case(S)
   case(1) ; call seth_weno1_js_interp_wr(vp=vp, vm=vm, eps=eps, rmu=rmu, rp=rp, rm=rm, wrp=wrp, wrm=wrm)
   case(2) ; call seth_weno3_js_interp_wr(vp=vp, vm=vm, eps=eps, rmu=rmu, rp=rp, rm=rm, wrp=wrp, wrm=wrm)
   case(3) ; call seth_weno5_js_interp_wr(vp=vp, vm=vm, eps=eps, rmu=rmu, rp=rp, rm=rm, wrp=wrp, wrm=wrm)
   case(4) ; call seth_weno7_js_interp_wr(vp=vp, vm=vm, eps=eps, rmu=rmu, rp=rp, rm=rm, wrp=wrp, wrm=wrm)
   case(5) ; call seth_weno9_js_interp_wr(vp=vp, vm=vm, eps=eps, rmu=rmu, rp=rp, rm=rm, wrp=wrp, wrm=wrm)
   endselect
   endsubroutine weno_reconstruct_interp_wr

   pure subroutine weno_teno5_split(vp, vm, eps, rmu, rp, rm)
   !< SETH `seth_teno5` reconstruction of one face behind the `(vp, vm, eps, rmu, rp, rm)` signature of the shared
   !< FLUME split-flux bodies (issue #186, 2.3). Uses SETH's compile-time `SETH_TENO_EPS` (`1e-40`) and `SETH_TENO5_CT`
   !< (`1e-5`); when `rmu /= 1` (`[weno] weights = si`), scales and unscales the stencil so the regulariser is
   !< scale-invariant while keeping `weno_object%eps` at `SETH_WENO_JS_EPS` for companion passive-scalar WENO-5 kernels.
   real(R8P), intent(in)  :: vp(-2:3)            !< Values reconstructed with a left bias (`-2:2` read).
   real(R8P), intent(in)  :: vm(-2:3)            !< Values reconstructed with a right bias (`-1:3` read).
   real(R8P), intent(in)  :: eps                 !< Unused WENO-JS regulariser dummy (signature match).
   real(R8P), intent(in)  :: rmu                 !< Inverse descaler (`1` for `weights = js`).
   real(R8P), intent(out) :: rp                  !< Left state at the face.
   real(R8P), intent(out) :: rm                  !< Right state at the face.
   real(R8P)              :: vps(-2:3), vms(-2:3)!< Scaled stencils (`weights = si`).
   integer(I4P)           :: m                   !< Counter.
   !$acc routine seq
   !$omp declare target

   if (rmu == 1._R8P) then
      call seth_teno5(vp=vp, vm=vm, eps=SETH_TENO_EPS, ct=SETH_TENO5_CT, rp=rp, rm=rm)
   else
      do m=-2, 3
         vps(m) = rmu * vp(m)
         vms(m) = rmu * vm(m)
      enddo
      call seth_teno5(vp=vps, vm=vms, eps=SETH_TENO_EPS, ct=SETH_TENO5_CT, rp=rp, rm=rm)
      rp = rp / rmu
      rm = rm / rmu
   endif
   endsubroutine weno_teno5_split

   pure subroutine weno_teno6_split(vp, vm, eps, rmu, rp, rm)
   !< SETH `seth_teno6` reconstruction of one face behind the `(vp, vm, eps, rmu, rp, rm)` signature of FLUME's 6-point
   !< split-flux bodies (issue #186, 2.3): `SETH_TENO_EPS` (`1e-40`) and `SETH_TENO6_CT` (`1e-7`), reading all six
   !< values `-2:3` on both biases.
   real(R8P), intent(in)  :: vp(-2:3)            !< Values reconstructed with a left bias (`-2:3` read).
   real(R8P), intent(in)  :: vm(-2:3)            !< Values reconstructed with a right bias (`-2:3` read).
   real(R8P), intent(in)  :: eps                 !< Unused WENO-JS regulariser dummy (signature match).
   real(R8P), intent(in)  :: rmu                 !< Inverse descaler (`1` for `weights = js`).
   real(R8P), intent(out) :: rp                  !< Left state at the face.
   real(R8P), intent(out) :: rm                  !< Right state at the face.
   real(R8P)              :: vps(-2:3), vms(-2:3)!< Scaled stencils (`weights = si`).
   integer(I4P)           :: m                   !< Counter.
   !$acc routine seq
   !$omp declare target

   if (rmu == 1._R8P) then
      call seth_teno6(vp=vp, vm=vm, eps=SETH_TENO_EPS, ct=SETH_TENO6_CT, rp=rp, rm=rm)
   else
      do m=-2, 3
         vps(m) = rmu * vp(m)
         vms(m) = rmu * vm(m)
      enddo
      call seth_teno6(vp=vps, vm=vms, eps=SETH_TENO_EPS, ct=SETH_TENO6_CT, rp=rp, rm=rm)
      rp = rp / rmu
      rm = rm / rmu
   endif
   endsubroutine weno_teno6_split

   pure subroutine weno_teno5_interp_wr(vp, vm, eps, rmu, rp, rm, wrp, wrm)
   !< SETH `seth_teno5_interp` point-value face interpolation + mirror-symmetric Fu (2019) `seth_sensor_teno` smoothness
   !< flags (`1` smooth, `0` non-smooth) behind the signature of `seth_weno*_js_interp_wr` for FLUME `weno-riemann`
   !< (issue #186, 2.3). Evaluating `seth_sensor_teno` on `vp(-2:3)` and on the mirrored stencil `vm(1-m)` makes
   !< `min(wrp, wrm)` 0-ULP mirror-symmetric under `(m <-> 1-m)`.
   real(R8P), intent(in)  :: vp(-2:3)                     !< Values interpolated with a left bias.
   real(R8P), intent(in)  :: vm(-2:3)                     !< Values interpolated with a right bias.
   real(R8P), intent(in)  :: eps                          !< Unused WENO-JS regulariser dummy (signature match).
   real(R8P), intent(in)  :: rmu                          !< Inverse descaler (`1` for `weights = js`).
   real(R8P), intent(out) :: rp                           !< Left state at the face.
   real(R8P), intent(out) :: rm                           !< Right state at the face.
   real(R8P), intent(out) :: wrp                          !< Smoothness switch (`1` or `0`) of the left-oriented stencil.
   real(R8P), intent(out) :: wrm                          !< Smoothness switch (`1` or `0`) of the right-oriented stencil.
   real(R8P)              :: vps(-2:3), vms(-2:3)         !< Scaled stencils (`weights = si`).
   real(R8P)              :: vm_mir(-2:3)                 !< Mirrored right-oriented stencil `vm(1-m)`.
   real(R8P)              :: sp, sm                       !< Sensor outputs in `[0, 1]`.
   integer(I4P)           :: m                            !< Counter.
   !$acc routine seq
   !$omp declare target

   if (rmu == 1._R8P) then
      call seth_teno5_interp(vp=vp, vm=vm, eps=SETH_TENO_EPS, ct=SETH_TENO5_CT, rp=rp, rm=rm)
   else
      do m=-2, 3
         vps(m) = rmu * vp(m)
         vms(m) = rmu * vm(m)
      enddo
      call seth_teno5_interp(vp=vps, vm=vms, eps=SETH_TENO_EPS, ct=SETH_TENO5_CT, rp=rp, rm=rm)
      rp = rp / rmu
      rm = rm / rmu
   endif
   do m=-2, 3
      vm_mir(m) = vm(1 - m)
   enddo
   call seth_sensor_teno(v=vp, rmu=rmu, thr=SETH_SENSOR_TENO_CT, s=sp)
   call seth_sensor_teno(v=vm_mir, rmu=rmu, thr=SETH_SENSOR_TENO_CT, s=sm)
   wrp = merge(1._R8P, 0._R8P, sp >= 1._R8P)
   wrm = merge(1._R8P, 0._R8P, sm >= 1._R8P)
   endsubroutine weno_teno5_interp_wr

   pure subroutine weno_teno6_interp_wr(vp, vm, eps, rmu, rp, rm, wrp, wrm)
   !< SETH `seth_teno6_interp` 6-point face interpolation + mirror-symmetric Fu (2019) `seth_sensor_teno` smoothness
   !< flags (`1` smooth, `0` non-smooth) behind the signature of `seth_weno*_js_interp_wr` for FLUME `weno-riemann`
   !< (issue #186, 2.3).
   real(R8P), intent(in)  :: vp(-2:3)                     !< Values interpolated with a left bias (`-2:3` read).
   real(R8P), intent(in)  :: vm(-2:3)                     !< Values interpolated with a right bias (`-2:3` read).
   real(R8P), intent(in)  :: eps                          !< Unused WENO-JS regulariser dummy (signature match).
   real(R8P), intent(in)  :: rmu                          !< Inverse descaler (`1` for `weights = js`).
   real(R8P), intent(out) :: rp                           !< Left state at the face.
   real(R8P), intent(out) :: rm                           !< Right state at the face.
   real(R8P), intent(out) :: wrp                          !< Smoothness switch (`1` or `0`) of the left-oriented stencil.
   real(R8P), intent(out) :: wrm                          !< Smoothness switch (`1` or `0`) of the right-oriented stencil.
   real(R8P)              :: vps(-2:3), vms(-2:3)         !< Scaled stencils (`weights = si`).
   real(R8P)              :: vm_mir(-2:3)                 !< Mirrored right-oriented stencil `vm(1-m)`.
   real(R8P)              :: sp, sm                       !< Sensor outputs in `[0, 1]`.
   integer(I4P)           :: m                            !< Counter.
   !$acc routine seq
   !$omp declare target

   if (rmu == 1._R8P) then
      call seth_teno6_interp(vp=vp, vm=vm, eps=SETH_TENO_EPS, ct=SETH_TENO6_CT, rp=rp, rm=rm)
   else
      do m=-2, 3
         vps(m) = rmu * vp(m)
         vms(m) = rmu * vm(m)
      enddo
      call seth_teno6_interp(vp=vps, vm=vms, eps=SETH_TENO_EPS, ct=SETH_TENO6_CT, rp=rp, rm=rm)
      rp = rp / rmu
      rm = rm / rmu
   endif
   do m=-2, 3
      vm_mir(m) = vm(1 - m)
   enddo
   call seth_sensor_teno(v=vp, rmu=rmu, thr=SETH_SENSOR_TENO_CT, s=sp)
   call seth_sensor_teno(v=vm_mir, rmu=rmu, thr=SETH_SENSOR_TENO_CT, s=sm)
   wrp = merge(1._R8P, 0._R8P, sp >= 1._R8P)
   wrm = merge(1._R8P, 0._R8P, sm >= 1._R8P)
   endsubroutine weno_teno6_interp_wr
endmodule adam_weno_object
