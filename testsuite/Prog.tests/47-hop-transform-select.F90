! Selection of the hopping propagator in Hop_mod (ALF_HOP_TRANSFORM) and the Hop_mod
! routines on the element it selects.
!
! Op_T has two operators per flavour: a translation-invariant one-body operator plus a
! diagonal (Op_T(1, nf)), scattered into a larger argument by its projector, and a
! small complex operator on three sites (Op_T(2, nf)) that never opts in. Flavours come
! in pairs, the first declaring the cell geometry of Op_T(1, nf), the second identical
! without it:
!   1, 2  complex hopping, uniform diagonal, Op%N below the auto threshold;
!   3, 4  real hopping, random diagonal, below the threshold;
!   5, 6  complex hopping, uniform diagonal, Op%N at the threshold;
!   7, 8  not translation invariant (refused by the element); not in the "fft" case.
! The first argument names the expected mode:
!   dense   nothing selected; every routine bitwise equal across each pair;
!   fft     the element on every opted-in operator; pairs 1-2 and 5-6 agree to round-off,
!           flavour 3 matches the split composed densely and differs from flavour 4;
!   auto    dense below the threshold; at it the element only on DFTI builds (and the
!           rule itself at the threshold for both kinds of build);
!   refuse  run with ALF_HOP_TRANSFORM=fft and flavours 7-8: must stop (separate ctest).
! Routines: mmthr, mmthr_m1, mmthl, mmthlc, mmthl_m1 on square and rectangular
! arguments, and Symm; the record handed to Control is checked as well.

Program HopTransformSelect

   Use Hamiltonian_main
   Use Operator_mod
   Use Fields_mod
   Use Hop_mod
   Use BlochExpOpT_mod, only: bloch_dfti_compiled
   Use Control, only: Control_get_hop_transform

   Implicit None

   Integer, parameter :: dp = kind(0.d0), nroutine = 6, mrect = 5
   Integer, parameter :: Ndim_t = 140
   Real (dp), parameter :: tol = 1.d-12, gval = -0.1d0
   Complex (dp), parameter :: one = (1.d0, 0.d0), zero = (0.d0, 0.d0)
   Character (len=10), parameter :: rname(nroutine) = [character(len=10) :: &
        'mmthr', 'mmthr_m1', 'mmthl', 'mmthlc', 'mmthl_m1', 'Symm']

   Character (len=16) :: mode
   Integer :: nfail, nf, nflav, n_bloch, n_opted
   Logical :: big_bloch
   Character (len=64) :: transform, source
   Character (len=256) :: note
   Complex (dp), allocatable :: Xsq(:,:), Xcol(:,:), Xrow(:,:)

   nfail = 0
   Call get_command_argument(1, mode)
   select case (trim(mode))
   case ('dense', 'fft', 'auto', 'refuse')
   case default
      Write (*, *) 'usage: 47-hop-transform-select dense|fft|auto|refuse'
      Stop 2
   end select
   Call Fields_init()

   nflav = 8
   If (trim(mode) == 'fft') nflav = 6
   Call build_op_t(nflav)
   Call make_args()

   Call Hop_mod_init
   If (trim(mode) == 'refuse') Then
      Write (*, *) 'refuse: Hop_mod_init did not stop on a refused operator under fft'
      Stop 3
   End If

   ! Which element each operator got.
   big_bloch = .false.
   select case (trim(mode))
   case ('fft')
      big_bloch = .true.
   case ('auto')
      big_bloch = bloch_dfti_compiled()
   end select
   Do nf = 1, nflav
      Call expect_bloch(2, nf, .false.)
      select case (nf)
      case (1, 3)
         Call expect_bloch(1, nf, trim(mode) == 'fft')
      case (5)
         Call expect_bloch(1, nf, big_bloch)
      case default
         Call expect_bloch(1, nf, .false.)
      end select
   End Do

   ! The routines.
   select case (trim(mode))
   case ('dense')
      Do nf = 1, nflav, 2
         Call compare_flavours(nf, nf + 1, 0.d0)
      End Do
   case ('auto')
      Call compare_flavours(1, 2, 0.d0)
      Call compare_flavours(3, 4, 0.d0)
      Call compare_flavours(7, 8, 0.d0)
      If (big_bloch) Then
         Call compare_flavours(5, 6, tol)
      Else
         Call compare_flavours(5, 6, 0.d0)
      End If
   case ('fft')
      Call compare_flavours(1, 2, tol)
      Call compare_flavours(5, 6, tol)
      Call compare_split(3)
   end select

   ! What reaches the info file.
   Call Control_get_hop_transform(transform, source, n_bloch, n_opted, note)
   select case (trim(mode))
   case ('dense')
      Call expect_record('dense', 'ALF_HOP_TRANSFORM=dense', 0, 4, '')
   case ('fft')
      If (bloch_dfti_compiled()) Then
         Call expect_record('Bloch (DFTI)', 'ALF_HOP_TRANSFORM=fft', 3, 3, '')
      Else
         Call expect_record('Bloch (portable)', 'ALF_HOP_TRANSFORM=fft', 3, 3, '')
      End If
   case ('auto')
      If (bloch_dfti_compiled()) Then
         Call expect_record('Bloch (DFTI)', 'auto', 1, 4, 'operator dimension below the auto threshold')
      Else
         Call expect_record('dense', 'auto', 0, 4, 'operator dimension below the auto threshold')
      End If
      ! The auto rule at the threshold, for either kind of build.
      Call expect_candidate(hop_transform_min_n - 1, .true., .false.)
      Call expect_candidate(hop_transform_min_n, .true., .true.)
      Call expect_candidate(hop_transform_min_n, .false., .false.)
      Call expect_candidate(4*hop_transform_min_n, .false., .false.)
   end select

   If (nfail > 0) Then
      Write (*, *) 'FAILED checks:', nfail
      Stop 1
   End If
   Write (*, *) 'hop transform selection (', trim(mode), '): all checks passed'

Contains

   ! Op_T(2, Nflav): see the header. Ndim and the flavour bookkeeping Hop_mod reads
   ! from Hamiltonian_main are set here too.
   Subroutine build_op_t(nflav)
      Integer, intent(in) :: nflav
      Integer :: nf, kind_
      N_FL = nflav
      N_FL_eff = nflav
      Symm = .false.
      Allocate (Calc_Fl_map(nflav))
      Calc_Fl_map = [(nf, nf = 1, nflav)]
      Allocate (Op_T(2, nflav))
      Do nf = 1, nflav
         kind_ = (nf + 1)/2
         select case (kind_)
         case (1)
            Call hopping(Op_T(1, nf), 4, 3, 2, .true., .false., .false.)
         case (2)
            Call hopping(Op_T(1, nf), 4, 3, 2, .false., .true., .false.)
         case (3)
            Call hopping(Op_T(1, nf), 8, 8, 2, .true., .false., .false.)
         case (4)
            Call hopping(Op_T(1, nf), 4, 3, 2, .true., .false., .true.)
         end select
         Call small_op(Op_T(2, nf))
      End Do
      ! The odd flavours opt in.
      Do nf = 1, nflav, 2
         select case ((nf + 1)/2)
         case (3)
            Call Op_set_cell_geometry(Op_T(1, nf), 8, 8, 2)
         case default
            Call Op_set_cell_geometry(Op_T(1, nf), 4, 3, 2)
         end select
      End Do
      Do nf = 2, nflav, 2
         If (Op_has_cell_geometry(Op_T(1, nf))) Then
            Write (*, *) 'setup: flavour', nf, 'should not have opted in'
            Stop 2
         End If
      End Do
   End Subroutine build_op_t

   ! O = K + D on an L1 x L2 torus, orbital index slowest (o-major), scattered into
   ! 1..Ndim_t by a fixed permutation. K: intra-cell and two displacements, complex or
   ! real; D uniform or random; broken adds a defect bond that breaks translation.
   Subroutine hopping(Op, L1, L2, Norb, cmplx_hop, random_d, broken)
      Type (Operator), intent(inout) :: Op
      Integer, intent(in) :: L1, L2, Norb
      Logical, intent(in) :: cmplx_hop, random_d, broken
      Integer :: N, Nc, p1, p2, o, ob, id, c, cp, i
      Integer, parameter :: disp(2, 2) = reshape([1, 0, 1, 1], [2, 2])
      Complex (dp) :: a
      N = L1*L2*Norb
      Nc = L1*L2
      Call Op_make(Op, N)
      Do i = 1, N
         Op%P(i) = modulo(37*(i - 1) + 5, Ndim_t) + 1
      End Do
      Do p2 = 0, L2 - 1
         Do p1 = 0, L1 - 1
            Do o = 1, Norb
               Do ob = 1, Norb
                  cp = 1 + p1 + L1*p2 + Nc*(ob - 1)
                  ! intra-cell
                  If (o < ob) Then
                     a = amp(o, ob, 0, cmplx_hop)
                     c = 1 + p1 + L1*p2 + Nc*(o - 1)
                     Op%O(c, cp) = Op%O(c, cp) + a
                     Op%O(cp, c) = Op%O(cp, c) + conjg(a)
                  End If
                  Do id = 1, 2
                     a = amp(o, ob, id, cmplx_hop)
                     c = 1 + modulo(p1 + disp(1, id), L1) + L1*modulo(p2 + disp(2, id), L2) + Nc*(o - 1)
                     Op%O(c, cp) = Op%O(c, cp) + a
                     Op%O(cp, c) = Op%O(cp, c) + conjg(a)
                  End Do
               End Do
            End Do
         End Do
      End Do
      If (broken) Then
         Op%O(1, 2) = Op%O(1, 2) + (0.25d0, 0.d0)
         Op%O(2, 1) = Op%O(2, 1) + (0.25d0, 0.d0)
      End If
      Do i = 1, N
         If (random_d) Then
            Op%O(i, i) = cmplx(sin(2.3d0*i) + 0.5d0*cos(7.1d0*i), 0.d0, dp)
         Else
            Op%O(i, i) = cmplx(0.3d0, 0.d0, dp)
         End If
      End Do
      Op%g = cmplx(gval, 0.d0, dp)
      Call Op_set(Op)
   End Subroutine hopping

   Complex (dp) function amp(o, op, id, cmplx_hop)
      Integer, intent(in) :: o, op, id
      Logical, intent(in) :: cmplx_hop
      Real (dp) :: re, im
      re = -1.d0 + 0.3d0*sin(1.7d0*o + 2.9d0*op + 0.7d0*id)
      im = 0.d0
      If (cmplx_hop) im = 0.4d0*cos(0.9d0*o - 1.3d0*op + 1.1d0*id)
      amp = cmplx(re, im, dp)
   End Function amp

   Subroutine small_op(Op)
      Type (Operator), intent(inout) :: Op
      Call Op_make(Op, 3)
      Op%P = [2, 61, 117]
      Op%O(1, 1) = (0.2d0, 0.d0)
      Op%O(2, 2) = (-0.4d0, 0.d0)
      Op%O(3, 3) = (0.1d0, 0.d0)
      Op%O(1, 2) = (0.5d0, 0.2d0)
      Op%O(2, 1) = conjg(Op%O(1, 2))
      Op%O(2, 3) = (-0.3d0, 0.6d0)
      Op%O(3, 2) = conjg(Op%O(2, 3))
      Op%g = cmplx(gval, 0.d0, dp)
      Call Op_set(Op)
   End Subroutine small_op

   Subroutine make_args()
      Integer :: i, j
      Allocate (Xsq(Ndim_t, Ndim_t), Xcol(Ndim_t, mrect), Xrow(mrect, Ndim_t))
      Do j = 1, Ndim_t
         Do i = 1, Ndim_t
            Xsq(i, j) = cmplx(sin(0.31d0*i + 1.7d0*j), cos(0.53d0*i - 0.29d0*j), dp)
         End Do
      End Do
      Xcol = Xsq(:, 3:2 + mrect)
      Xrow = Xsq(7:6 + mrect, :)
   End Subroutine make_args

   Subroutine expect_bloch(nc, nf, want)
      Integer, intent(in) :: nc, nf
      Logical, intent(in) :: want
      If (Hop_mod_is_bloch(nc, nf) .neqv. want) Then
         Write (*, *) 'selection: Op_T(', nc, ',', nf, ') Bloch element =', Hop_mod_is_bloch(nc, nf), ', expected', want
         nfail = nfail + 1
      End If
   End Subroutine expect_bloch

   Subroutine expect_record(t, s, nb, no, n)
      Character (len=*), intent(in) :: t, s, n
      Integer, intent(in) :: nb, no
      If (trim(transform) /= t .or. trim(source) /= s .or. n_bloch /= nb .or. n_opted /= no .or. trim(note) /= n) Then
         Write (*, *) 'record: got "', trim(transform), '" "', trim(source), '"', n_bloch, n_opted, ' "', trim(note), '"'
         Write (*, *) '   expected "', t, '" "', s, '"', nb, no, ' "', n, '"'
         nfail = nfail + 1
      End If
   End Subroutine expect_record

   Subroutine expect_candidate(n, dfti, want)
      Integer, intent(in) :: n
      Logical, intent(in) :: dfti, want
      Character (len=128) :: why
      If (Hop_mod_auto_candidate(n, dfti, why) .neqv. want) Then
         Write (*, *) 'auto rule: n =', n, 'dfti =', dfti, 'expected', want, ' (', trim(why), ')'
         nfail = nfail + 1
      End If
   End Subroutine expect_candidate

   ! Routine r applied through Hop_mod on flavour nf to Xsq, Xcol (left routines) or
   ! Xrow (right routines); Symm only on Xsq.
   Subroutine run_routine(r, nf, sq, rect)
      Integer, intent(in) :: r, nf
      Complex (dp), allocatable, intent(out) :: sq(:,:), rect(:,:)
      Complex (dp), allocatable :: In3(:,:,:), Out3(:,:,:)
      sq = Xsq
      select case (r)
      case (1, 2, 4)
         rect = Xcol
      case (3, 5)
         rect = Xrow
      case default
         rect = Xcol
      end select
      select case (r)
      case (1)
         Call Hop_mod_mmthr(sq, nf, 1)
         Call Hop_mod_mmthr(rect, nf, 1)
      case (2)
         Call Hop_mod_mmthr_m1(sq, nf, 1)
         Call Hop_mod_mmthr_m1(rect, nf, 1)
      case (3)
         Call Hop_mod_mmthl(sq, nf, 1)
         Call Hop_mod_mmthl(rect, nf, 1)
      case (4)
         Call Hop_mod_mmthlc(sq, nf, 1)
         Call Hop_mod_mmthlc(rect, nf, 1)
      case (5)
         Call Hop_mod_mmthl_m1(sq, nf, 1)
         Call Hop_mod_mmthl_m1(rect, nf, 1)
      case (6)
         Allocate (In3(Ndim_t, Ndim_t, N_FL), Out3(Ndim_t, Ndim_t, N_FL))
         In3 = zero
         In3(:, :, nf) = Xsq
         Call Hop_mod_Symm(Out3, In3, 1)
         sq = Out3(:, :, nf)
         rect = Xcol
      end select
   End Subroutine run_routine

   ! Every routine on flavours a and b; t = 0 demands bitwise equality.
   Subroutine compare_flavours(a, b, t)
      Integer, intent(in) :: a, b
      Real (dp), intent(in) :: t
      Complex (dp), allocatable :: sa(:,:), ra(:,:), sb(:,:), rb(:,:)
      Integer :: r
      Do r = 1, nroutine
         Call run_routine(r, a, sa, ra)
         Call run_routine(r, b, sb, rb)
         Call check(sa, sb, t, r, a, b, 'square')
         Call check(ra, rb, t, r, a, b, 'rectangular')
      End Do
   End Subroutine compare_flavours

   Subroutine check(A, B, t, r, fa, fb, what)
      Complex (dp), intent(in) :: A(:,:), B(:,:)
      Real (dp), intent(in) :: t
      Integer, intent(in) :: r, fa, fb
      Character (len=*), intent(in) :: what
      Real (dp) :: err
      If (t == 0.d0) Then
         If (any(A /= B)) Then
            Write (*, *) trim(rname(r)), ' ', what, ': flavours', fa, fb, 'not bitwise equal'
            nfail = nfail + 1
         End If
      Else
         err = maxval(abs(A - B))/max(maxval(abs(B)), tiny(1.d0))
         If (.not. (err <= t)) Then
            Write (*, *) trim(rname(r)), ' ', what, ': flavours', fa, fb, 'relative difference', err
            nfail = nfail + 1
         End If
      End If
   End Subroutine check

   ! Flavour f (the element on Op_T(1, f), random diagonal) against the split
   ! e^{g D/2} e^{g K} e^{g D/2} composed densely with Op_T(2, f), and visibly
   ! different from flavour f + 1, which uses the exact e^{g O}.
   Subroutine compare_split(f)
      Integer, intent(in) :: f
      Complex (dp), allocatable :: B1(:,:), B1i(:,:), S1(:,:), S1i(:,:), B2(:,:), B2i(:,:), S2(:,:), S2i(:,:)
      Complex (dp), allocatable :: sq(:,:), rect(:,:), refs(:,:), refr(:,:), so(:,:), ro(:,:)
      Real (dp) :: gap
      Integer :: r
      Call split_factors(Op_T(1, f), B1, B1i, S1, S1i)
      Call dense_factors(Op_T(2, f), B2, B2i, S2, S2i)
      Do r = 1, nroutine
         Call run_routine(r, f, sq, rect)
         select case (r)
         case (1)
            refs = matmul(B1, matmul(B2, Xsq))
            refr = matmul(B1, matmul(B2, Xcol))
         case (2)
            refs = matmul(B2i, matmul(B1i, Xsq))
            refr = matmul(B2i, matmul(B1i, Xcol))
         case (3)
            refs = matmul(matmul(Xsq, B1), B2)
            refr = matmul(matmul(Xrow, B1), B2)
         case (4)
            refs = matmul(B2, matmul(B1, Xsq))
            refr = matmul(B2, matmul(B1, Xcol))
         case (5)
            refs = matmul(matmul(Xsq, B2i), B1i)
            refr = matmul(matmul(Xrow, B2i), B1i)
         case (6)
            refs = matmul(S1, matmul(S2, matmul(Xsq, matmul(S2i, S1i))))
            refr = Xcol
         end select
         Call check(sq, refs, tol, r, f, 0, 'square vs dense split')
         Call check(rect, refr, tol, r, f, 0, 'rectangular vs dense split')
         Call run_routine(r, f + 1, so, ro)
         gap = maxval(abs(sq - so))/maxval(abs(so))
         If (.not. (gap > 1.d-6)) Then
            Write (*, *) trim(rname(r)), ': split indistinguishable from the exact exponential, gap', gap
            nfail = nfail + 1
         End If
      End Do
   End Subroutine compare_split

   ! Ndim_t x Ndim_t embeddings of e^{+-g O} and of the half steps e^{+-g O/2}.
   Subroutine dense_factors(Op, B, Bi, S, Si)
      Type (Operator), intent(in) :: Op
      Complex (dp), allocatable, intent(out) :: B(:,:), Bi(:,:), S(:,:), Si(:,:)
      Complex (dp), allocatable :: M(:,:)
      Allocate (M(Op%N, Op%N))
      Call Op_exp(Op%g, Op, M)
      Call embed(M, Op%P, B)
      Call Op_exp(-Op%g, Op, M)
      Call embed(M, Op%P, Bi)
      Call Op_exp(Op%g/2.d0, Op, M)
      Call embed(M, Op%P, S)
      Call Op_exp(-Op%g/2.d0, Op, M)
      Call embed(M, Op%P, Si)
   End Subroutine dense_factors

   ! The same for E = e^{g D/2} e^{g K} e^{g D/2} and S = e^{g K/2} e^{g D/2}.
   Subroutine split_factors(Op, B, Bi, S, Si)
      Type (Operator), intent(in) :: Op
      Complex (dp), allocatable, intent(out) :: B(:,:), Bi(:,:), S(:,:), Si(:,:)
      Type (Operator) :: Kop
      Complex (dp), allocatable :: Ek(:,:), Eki(:,:), Ekh(:,:), Ekhi(:,:), M(:,:)
      Real (dp), allocatable :: d(:)
      Real (dp) :: g
      Integer :: i, N
      N = Op%N
      g = dble(Op%g)
      Call Op_make(Kop, N)
      Kop%P = Op%P
      Kop%O = Op%O
      Allocate (d(N))
      Do i = 1, N
         d(i) = dble(Op%O(i, i))
         Kop%O(i, i) = zero
      End Do
      Kop%g = Op%g
      Call Op_set(Kop)
      Allocate (Ek(N, N), Eki(N, N), Ekh(N, N), Ekhi(N, N), M(N, N))
      Call Op_exp(Op%g, Kop, Ek)
      Call Op_exp(-Op%g, Kop, Eki)
      Call Op_exp(Op%g/2.d0, Kop, Ekh)
      Call Op_exp(-Op%g/2.d0, Kop, Ekhi)
      Do i = 1, N
         M(i, :) = exp(0.5d0*g*d(i))*Ek(i, :)*exp(0.5d0*g*d)
      End Do
      Call embed(M, Op%P, B)
      Do i = 1, N
         M(i, :) = exp(-0.5d0*g*d(i))*Eki(i, :)*exp(-0.5d0*g*d)
      End Do
      Call embed(M, Op%P, Bi)
      Do i = 1, N
         M(i, :) = Ekh(i, :)*exp(0.5d0*g*d)
      End Do
      Call embed(M, Op%P, S)
      Do i = 1, N
         M(i, :) = exp(-0.5d0*g*d(i))*Ekhi(i, :)
      End Do
      Call embed(M, Op%P, Si)
      Call Op_clear(Kop, N)
   End Subroutine split_factors

   Subroutine embed(M, P, F)
      Complex (dp), intent(in) :: M(:,:)
      Integer, intent(in) :: P(:)
      Complex (dp), allocatable, intent(out) :: F(:,:)
      Integer :: i
      Allocate (F(Ndim_t, Ndim_t))
      F = zero
      Do i = 1, Ndim_t
         F(i, i) = one
      End Do
      F(P, P) = M
   End Subroutine embed

End Program HopTransformSelect
