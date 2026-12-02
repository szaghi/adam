!< Unit test of the mirror symmetry, bit for bit, of the FLUME MHD Riemann solvers (issues #138, #166).
program test_flume_mirror_riemann
!< Unit test of the mirror symmetry, bit for bit, of the FLUME MHD Riemann solvers (issues #138, #166).
!<
!< **Why this test exists.** A face and its mirror image must get fluxes equal bit for bit, or the WENO sensor of the flux
!< correction can decide differently at the two, and one flipped face turns a round-off seed into a 1e-4 defect (the
!< rotor, #154). No tolerance-based test sees an ulp; this one compares `F(P qR, P qL)` with `-P F(qL, qR)` with `==`
!< (`P` the mirror), on random states.
!<
!< **What it pins**, on N pairs, for LLF, HLL and HLLD of the MHD, GLM and EGLM variants and of the isothermal MHD and GLM
!< libraries, under the four mirrors of ideal MHD: the inversion (`u -> -u`, `B -> B`, `psi -> -psi`), the reflection of
!< the face normal (`u_n -> -u_n`, `B_t -> -B_t`, `psi -> -psi`), and both with `B -> -B` too (`psi` then keeps its sign).
!< Default: 2-D states (`w = B_z = 0`), x and y faces. `--3d`: every component non-zero, the three directions: the
!< three-term sums (`mhd_sum3`) then carry terms of either sign, and the test passes only if they are odd under negation.

use :: adam_flume_mhd_iso_library,     only : iso_glm_hll=>mhd_glm_riemann_hll, iso_glm_hlld=>mhd_glm_riemann_hlld, &
                                              iso_glm_llf=>mhd_glm_riemann_llf, iso_hll=>mhd_riemann_hll,           &
                                              iso_hlld=>mhd_riemann_hlld, iso_llf=>mhd_riemann_llf,                 &
                                              iso_p2c=>mhd_primitive_to_conservative
use :: adam_flume_mhd_library,         only : mhd_primitive_to_conservative
use :: adam_flume_mhd_riemann_library, only : mhd_eglm_riemann_hll, mhd_eglm_riemann_hlld, mhd_eglm_riemann_llf, &
                                              mhd_glm_riemann_hll, mhd_glm_riemann_hlld, mhd_glm_riemann_llf,    &
                                              mhd_riemann_hll, mhd_riemann_hlld, mhd_riemann_llf
use :: adam_flume_parameters,          only : IQ_BX, IQ_PSI, IQ_RE, IQ_RU, NV_MHD, NV_MHD_GLM
use :: penf,                           only : I4P, R8P, str

implicit none

integer(I4P), parameter :: N=200000_I4P        !< Random pairs number.
integer(I4P), parameter :: NM=5_I4P            !< Models number: MHD, GLM, EGLM, isothermal MHD, isothermal GLM.
integer(I4P), parameter :: NS=3_I4P            !< Solvers number: LLF, HLL, HLLD.
integer(I4P), parameter :: NP=4_I4P            !< Mirrors number.
real(R8P),    parameter :: GAMMA=5._R8P/3._R8P !< Specific heats ratio.
real(R8P),    parameter :: CH=2._R8P           !< Cleaning speed.
character(len=8)        :: model_name(NM)      !< Models names.
character(len=4)        :: solver_name(NS)     !< Solvers names.
integer(I4P)            :: miss(NP,NS,NM)      !< Pairs whose flux is not mirrored bit for bit.
integer(I4P)            :: seed(64)            !< Random generator seed.
integer(I4P)            :: i, d, m, s, p, nsd  !< Counters, seed size.
logical                 :: is_3d               !< 3-D states.
character(len=16)       :: arg                 !< Command line argument.
real(R8P)               :: pL(8), pR(8)        !< Primitive states.
real(R8P)               :: psi(2)              !< Cleaning scalars.
real(R8P)               :: x                   !< Random number.

model_name  = ['mhd     ', 'glm     ', 'eglm    ', 'iso     ', 'iso-glm ']
solver_name = ['LLF ', 'HLL ', 'HLLD']
is_3d = .false.
if (command_argument_count() >= 1) then
   call get_command_argument(1, arg)
   if (trim(arg) /= '--3d') error stop 'usage: test_flume_mirror_riemann [--3d]'
   is_3d = .true.
endif
call random_seed(size=nsd)
if (nsd > size(seed)) error stop 'random seed larger than expected'
seed = [(20261201_I4P + i, i=1, size(seed))]
call random_seed(put=seed(1:nsd))
miss = 0
do i=1, N
   call random_number(x)
   d = 1 + int(x * merge(3._R8P, 2._R8P, is_3d), I4P)
   call random_prim(prim=pL)
   call random_prim(prim=pR)
   call random_number(psi)
   psi = psi - 0.5_R8P
   do m=1, NM
      do s=1, NS
         do p=1, NP
            if (.not.is_mirrored(m=m, s=s, p=p, d=d, pL=pL, pR=pR, psi=psi)) miss(p,s,m) = miss(p,s,m) + 1
         enddo
      enddo
   enddo
enddo
print '(A)', 'mirror mismatches per '//trim(str(N))//' pairs, '//merge('3-D states', '2-D states', is_3d)// &
             ' (inversion, reflection, both with B -> -B)'
do m=1, NM
   do s=1, NS
      print '(A,4I8)', '   '//model_name(m)//solver_name(s), miss(:,s,m)
   enddo
enddo
if (all(miss == 0)) then
   print '(A)', 'TEST PASSED: flume mirror riemann'
else
   print '(A)', 'TEST FAILED: flume mirror riemann, mismatches '//trim(str(sum(miss)))
   error stop 1
endif

contains
   subroutine random_prim(prim)
   !< Return a random admissible primitive state `(r, u, v, w, p, bx, by, bz)`, `w = bz = 0` unless `--3d`.
   real(R8P), intent(out) :: prim(8) !< Primitive state.
   real(R8P)              :: u(8)    !< Random numbers.

   call random_number(u)
   prim(1) = 10._R8P**(-1._R8P + 2._R8P * u(1))
   prim(5) = 10._R8P**(-1._R8P + 2._R8P * u(5))
   prim(2:4) = 2._R8P * u(2:4) - 1._R8P
   prim(6:8) = 2._R8P * u(6:8) - 1._R8P
   if (.not.is_3d) then
      prim(4) = 0._R8P
      prim(8) = 0._R8P
   endif
   endsubroutine random_prim

   pure subroutine mirror_signs(p, d, sg)
   !< Return the signs of mirror `p` at a face of direction `d` on the conservative state.
   integer(I4P), intent(in)  :: p              !< Mirror.
   integer(I4P), intent(in)  :: d              !< Direction.
   real(R8P),    intent(out) :: sg(NV_MHD_GLM) !< Signs.

   sg = 1._R8P
   select case(p)
   case(1, 3) ! inversion
      sg(IQ_RU:IQ_RU+2) = -1._R8P
      sg(IQ_PSI) = -1._R8P
   case(2, 4) ! reflection of the face normal
      sg(IQ_RU+d-1) = -1._R8P
      sg(IQ_BX:IQ_BX+2) = -1._R8P
      sg(IQ_BX+d-1) = 1._R8P
      sg(IQ_PSI) = -1._R8P
   endselect
   if (p >= 3) then ! with B -> -B
      sg(IQ_BX:IQ_BX+2) = -sg(IQ_BX:IQ_BX+2)
      sg(IQ_PSI) = -sg(IQ_PSI)
   endif
   endsubroutine mirror_signs

   function is_mirrored(m, s, p, d, pL, pR, psi) result(ok)
   !< Return true if the flux of the mirrored pair is the mirrored flux, bit for bit.
   integer(I4P), intent(in) :: m, s, p, d     !< Model, solver, mirror, direction.
   real(R8P),    intent(in) :: pL(8), pR(8)   !< Primitive states.
   real(R8P),    intent(in) :: psi(2)         !< Cleaning scalars.
   logical                  :: ok             !< Result.
   real(R8P)                :: qL(NV_MHD_GLM) !< Left state.
   real(R8P)                :: qR(NV_MHD_GLM) !< Right state.
   real(R8P)                :: f(NV_MHD_GLM)  !< Flux.
   real(R8P)                :: fm(NV_MHD_GLM) !< Flux of the mirrored pair.
   real(R8P)                :: sg(NV_MHD_GLM) !< Mirror signs.
   integer(I4P)             :: nv             !< Variables number of the model.

   nv = merge(NV_MHD, NV_MHD_GLM, m == 1 .or. m == 4)
   call to_conservative(m=m, prim=pL, psi=psi(1), q=qL)
   call to_conservative(m=m, prim=pR, psi=psi(2), q=qR)
   call mirror_signs(p=p, d=d, sg=sg)
   f = 0._R8P ; fm = 0._R8P
   call solver(m=m, s=s, d=d, qL=qL, qR=qR, f=f)
   call solver(m=m, s=s, d=d, qL=sg*qR, qR=sg*qL, f=fm)
   ok = all(fm(1:nv) == -sg(1:nv) * f(1:nv))
   endfunction is_mirrored

   subroutine to_conservative(m, prim, psi, q)
   !< Return the conservative state of model `m`.
   integer(I4P), intent(in)  :: m             !< Model.
   real(R8P),    intent(in)  :: prim(8)       !< Primitive state.
   real(R8P),    intent(in)  :: psi           !< Cleaning scalar.
   real(R8P),    intent(out) :: q(NV_MHD_GLM) !< Conservative state.

   q = 0._R8P
   if (m <= 3) then
      call mhd_primitive_to_conservative(gamma=GAMMA, r=prim(1), u=prim(2), v=prim(3), w=prim(4), p=prim(5), bx=prim(6), &
                                         by=prim(7), bz=prim(8), q=q(1:NV_MHD))
   else
      call iso_p2c(gamma=1._R8P, r=prim(1), u=prim(2), v=prim(3), w=prim(4), p=0._R8P, bx=prim(6), by=prim(7), &
                   bz=prim(8), q=q(1:NV_MHD))
   endif
   q(IQ_PSI) = psi
   if (m == 3) q(IQ_RE) = q(IQ_RE) + 0.5_R8P * psi**2
   endsubroutine to_conservative

   subroutine solver(m, s, d, qL, qR, f)
   !< Compute the flux of model `m` with solver `s`.
   integer(I4P), intent(in)    :: m, s, d        !< Model, solver, direction.
   real(R8P),    intent(in)    :: qL(NV_MHD_GLM) !< Left state.
   real(R8P),    intent(in)    :: qR(NV_MHD_GLM) !< Right state.
   real(R8P),    intent(inout) :: f(NV_MHD_GLM)  !< Flux.
   logical                     :: fallback       !< HLLD fallback flag.

   select case(10 * m + s)
   case(11) ; call mhd_riemann_llf(gamma=GAMMA, d=d, qL=qL(1:NV_MHD), qR=qR(1:NV_MHD), f=f(1:NV_MHD))
   case(12) ; call mhd_riemann_hll(gamma=GAMMA, d=d, qL=qL(1:NV_MHD), qR=qR(1:NV_MHD), f=f(1:NV_MHD))
   case(13) ; call mhd_riemann_hlld(gamma=GAMMA, d=d, qL=qL(1:NV_MHD), qR=qR(1:NV_MHD), f=f(1:NV_MHD), fallback=fallback)
   case(21) ; call mhd_glm_riemann_llf(ch=CH, gamma=GAMMA, d=d, qL=qL, qR=qR, f=f)
   case(22) ; call mhd_glm_riemann_hll(ch=CH, gamma=GAMMA, d=d, qL=qL, qR=qR, f=f)
   case(23) ; call mhd_glm_riemann_hlld(ch=CH, gamma=GAMMA, d=d, qL=qL, qR=qR, f=f, fallback=fallback)
   case(31) ; call mhd_eglm_riemann_llf(ch=CH, gamma=GAMMA, d=d, qL=qL, qR=qR, f=f)
   case(32) ; call mhd_eglm_riemann_hll(ch=CH, gamma=GAMMA, d=d, qL=qL, qR=qR, f=f)
   case(33) ; call mhd_eglm_riemann_hlld(ch=CH, gamma=GAMMA, d=d, qL=qL, qR=qR, f=f, fallback=fallback)
   case(41) ; call iso_llf(gamma=1._R8P, d=d, qL=qL(1:NV_MHD), qR=qR(1:NV_MHD), f=f(1:NV_MHD))
   case(42) ; call iso_hll(gamma=1._R8P, d=d, qL=qL(1:NV_MHD), qR=qR(1:NV_MHD), f=f(1:NV_MHD))
   case(43) ; call iso_hlld(gamma=1._R8P, d=d, qL=qL(1:NV_MHD), qR=qR(1:NV_MHD), f=f(1:NV_MHD), fallback=fallback)
   case(51) ; call iso_glm_llf(ch=CH, gamma=1._R8P, d=d, qL=qL, qR=qR, f=f)
   case(52) ; call iso_glm_hll(ch=CH, gamma=1._R8P, d=d, qL=qL, qR=qR, f=f)
   case(53) ; call iso_glm_hlld(ch=CH, gamma=1._R8P, d=d, qL=qL, qR=qR, f=f, fallback=fallback)
   endselect
   endsubroutine solver
endprogram test_flume_mirror_riemann
