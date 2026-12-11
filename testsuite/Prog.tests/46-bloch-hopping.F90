! The Bloch-space propagator element (BlochExpOpT) against dense references.
!
! O = K + D with K a random Hermitian, long-range, translation-invariant one-body
! operator (the same random Norb x Norb block at every displacement on the torus) and
! D diagonal. The element applies E = e^{g D/2} e^{g K} e^{g D/2}.
!
! Per geometry (odd, even and non-square L1 x L2; Norb = 1, 2, 3; cell orders as
! Make_lattice produces them and as cyclic shifts of the canonical order; orbital index
! fastest or slowest; identity and scattered projectors) and per compiled backend:
!   * uniform D, where the split is exact: every method against CmplxExpOpT;
!   * random D: every method against the split composed densely from Op_exp, and E
!     visibly different from the exact e^{g O};
!   * square, N x m, m x N and single-vector arguments;
!   * E E^-1 = 1 from both sides, E Hermitian, adjointaction(1) = 1.
! Then the refusals: init must report not-applicable, without aborting.

Program BlochHopping

   Use Operator_mod
   Use Fields_mod
   Use OpTTypes_mod
   Use BlochExpOpT_mod
   Use Lattices_v3

   Implicit None

   Integer, parameter :: dp = kind(0.d0), ncase = 7, mcols = 3
   Real (dp), parameter :: tol = 1.d-12, gval = -0.3d0
   ! L1, L2, Norb, cell order (1 Make_lattice, 2 shifted canonical), orbital fastest (1) or slowest (2),
   ! projector (0 identity, 1 scattered into a larger argument).
   Integer, parameter :: cases(6, ncase) = reshape([ &
        3, 3, 2, 1, 1, 0, &
        4, 4, 2, 1, 1, 0, &
        4, 6, 2, 1, 1, 0, &
        5, 3, 1, 2, 1, 0, &
        3, 4, 3, 2, 2, 1, &
        4, 4, 2, 1, 1, 1, &
        6, 1, 2, 2, 1, 0], [6, ncase])
   Character (len=12), parameter :: mname(5) = [character(len=12) :: 'lmult', 'lmultinv', 'rmult', 'rmultinv', 'adjoint']
   Complex (dp), parameter :: one = (1.d0, 0.d0), zero = (0.d0, 0.d0)

   Real (dp) :: worst_u(5), worst_r(5), worst_id, split_gap_min
   Integer :: nfail, ic, ib, nb, backends(2)
   Logical :: ok
   Character (len=200) :: reason

   nfail = 0
   worst_u = 0.d0
   worst_r = 0.d0
   worst_id = 0.d0
   split_gap_min = huge(1.d0)
   Call Fields_init()
   Call random_seed(put=[(4711 + 13*ic, ic = 1, 64)])

   nb = 1
   backends(1) = BLOCH_BACKEND_PORTABLE
   If (bloch_dfti_compiled()) Then
      nb = 2
      backends(2) = BLOCH_BACKEND_DFTI
   End If

   Do ic = 1, ncase
      Do ib = 1, nb
         Call run_case(cases(:, ic), backends(ib), .true.)
         Call run_case(cases(:, ic), backends(ib), .false.)
      End Do
   End Do
   Call refusals()

   Do ic = 1, 5
      Write (*, '(a, a12, a, es10.2, a, es10.2)') ' worst rel. error ', mname(ic), &
           & ': uniform D vs CmplxExpOpT', worst_u(ic), ';  random D vs dense split', worst_r(ic)
   End Do
   Write (*, '(a, es10.2)') ' worst identity / Hermiticity error ', worst_id
   Write (*, '(a, es10.2)') ' smallest |E - e^{gO}| / |E| with random D ', split_gap_min

   If (nfail > 0) Then
      Write (*, *) 'FAILURES:', nfail
      Stop 2
   End If
   Write (*, *) 'SUCCESS'

Contains

   Subroutine run_case(cs, backend, uniform)
      Integer, Intent(In) :: cs(6), backend
      Logical, Intent(In) :: uniform
      Integer :: L1, L2, Norb, Nc, N, Ndim, i, im, is
      Integer, allocatable :: site(:,:), x(:,:), P(:)
      Complex (dp), allocatable :: O(:,:), K(:,:), Ef(:,:), Ei(:,:), S(:,:), Si(:,:), Eex(:,:), M(:,:), Mh(:,:)
      Complex (dp), allocatable :: X0(:,:), X1(:,:), X2(:,:), Id(:,:)
      Real (dp), allocatable :: Dg(:)
      Type (Operator) :: Op, OpK
      Type (CmplxExpOpT) :: dense
      Type (BlochExpOpT) :: bl
      Character (len=64) :: tag
      Integer :: shapes(2, 4), axes(3), cax(2)

      L1 = cs(1); L2 = cs(2); Norb = cs(3)
      Nc = L1*L2
      N = Nc*Norb
      write (tag, '(i0, a, i0, a, i0, a, i0, a, l1)') L1, 'x', L2, ' Norb ', Norb, ' backend ', backend, ' uniform ', uniform
      Call geometry(cs, site, x)
      Ndim = N + 3*cs(6)
      Allocate (P(N))
      Do i = 1, N
         P(i) = i
      End Do
      If (cs(6) == 1) Then
         ! Reversed over Ndim with three holes, then swapped in pairs: neither contiguous nor monotone.
         is = 0
         Do i = Ndim, 1, -1
            If (i == 2 .or. i == N/2 + 2 .or. i == Ndim) Cycle
            is = is + 1
            P(is) = i
         End Do
         Do i = 1, N - 1, 2
            is = P(i); P(i) = P(i+1); P(i+1) = is
         End Do
      End If

      Call random_operator(L1, L2, Norb, site, x, K)
      Allocate (Dg(N))
      If (uniform) Then
         Dg = 0.37d0
      Else
         Call random_number(Dg)
         Dg = 4.d0*(Dg - 0.5d0)
      End If
      O = K
      Do i = 1, N
         O(i,i) = cmplx(Dg(i), 0.d0, dp)
      End Do

      Call Op_make(Op, N)
      Op%O = O
      Op%P = P
      Op%g = cmplx(gval, 0.d0, dp)
      Op%type = 0
      Call Op_set(Op)

      Call bl%init(Op, L1, L2, Norb, ok, reason, backend)
      If (.not. ok) Then
         Write (*, *) 'init refused a valid operator: ', trim(tag), ': ', trim(reason)
         nfail = nfail + 1
         Call Op_clear(Op, N)
         Return
      End If
      ! The proved order must be the built one where it is unique (a square torus also admits the swapped cell axes).
      If (Norb > 1 .and. L1 > 1 .and. L2 > 1 .and. L1 /= L2) Then
         cax = merge([3, 2], [2, 3], cs(4) == 1)
         axes = merge([1, cax(1), cax(2)], [cax(1), cax(2), 1], cs(5) == 1)
         If (any(bl%axes /= axes)) Then
            Write (*, *) 'FAIL index order ', trim(tag), ': found', bl%axes, ' built', axes
            nfail = nfail + 1
         End If
      End If

      ! Dense references in the Ndim space, identity off P.
      Allocate (Ef(Ndim,Ndim), Ei(Ndim,Ndim), S(Ndim,Ndim), Si(Ndim,Ndim), Eex(Ndim,Ndim), M(N,N), Mh(N,N))
      Call Op_exp(Op%g, Op, M)
      Call embed(M, P, Eex)
      If (uniform) Then
         Call dense%init(Op)
      Else
         Call Op_make(OpK, N)
         OpK%O = K
         OpK%P = P
         OpK%g = Op%g
         Call Op_set(OpK)
         Call Op_exp(Op%g, OpK, M)
         Call embed(dscale(M, exp(0.5d0*gval*Dg), exp(0.5d0*gval*Dg)), P, Ef)
         Call Op_exp(-Op%g, OpK, M)
         Call embed(dscale(M, exp(-0.5d0*gval*Dg), exp(-0.5d0*gval*Dg)), P, Ei)
         Call Op_exp(0.5d0*Op%g, OpK, Mh)
         Call embed(dscale(Mh, [(1.d0, i = 1, N)], exp(0.5d0*gval*Dg)), P, S)
         Call Op_exp(-0.5d0*Op%g, OpK, Mh)
         Call embed(dscale(Mh, exp(-0.5d0*gval*Dg), [(1.d0, i = 1, N)]), P, Si)
         Call Op_clear(OpK, N)
         ! The test must see the split, not the exact exponential.
         split_gap_min = min(split_gap_min, maxval(abs(Ef - Eex))/maxval(abs(Ef)))
         If (maxval(abs(Ef - Eex))/maxval(abs(Ef)) < 1.d-4) Then
            Write (*, *) 'split indistinguishable from the exact exponential: ', trim(tag)
            nfail = nfail + 1
         End If
      End If

      ! Left methods on Ndim x {Ndim, m, 1}, right methods on {Ndim, m, 1} x Ndim.
      shapes = reshape([Ndim, Ndim, Ndim, mcols, Ndim, 1, Ndim, 2], [2, 4])
      Do is = 1, 4
         Do im = 1, 5
            If (im == 5 .and. is > 1) Cycle
            If (im <= 2) Then
               Call random_matrix(shapes(1, is), shapes(2, is), X0)
            Else
               Call random_matrix(shapes(2, is), shapes(1, is), X0)
            End If
            X1 = X0
            X2 = X0
            Select Case (im)
            Case (1)
               Call bl%lmult(X2, 1)
               If (uniform) Then
                  Call dense%lmult(X1, 1)
               Else
                  X1 = matmul(Ef, X0)
               End If
            Case (2)
               Call bl%lmultinv(X2, 1)
               If (uniform) Then
                  Call dense%lmultinv(X1, 1)
               Else
                  X1 = matmul(Ei, X0)
               End If
            Case (3)
               Call bl%rmult(X2, 1)
               If (uniform) Then
                  Call dense%rmult(X1, 1)
               Else
                  X1 = matmul(X0, Ef)
               End If
            Case (4)
               Call bl%rmultinv(X2, 1)
               If (uniform) Then
                  Call dense%rmultinv(X1, 1)
               Else
                  X1 = matmul(X0, Ei)
               End If
            Case (5)
               Call bl%adjointaction(X2, 1)
               If (uniform) Then
                  Call dense%adjointaction(X1, 1)
               Else
                  X1 = matmul(S, matmul(X0, Si))
               End If
            End Select
            If (uniform) Then
               Call check(trim(mname(im))//' vs CmplxExpOpT '//trim(tag), X1, X2, X0, worst_u(im))
            Else
               Call check(trim(mname(im))//' vs dense split '//trim(tag), X1, X2, X0, worst_r(im))
            End If
         End Do
      End Do

      ! E E^-1 = 1 from both sides; E Hermitian; adjointaction(1) = 1.
      Call random_matrix(Ndim, mcols, X0)
      X1 = X0
      Call bl%lmult(X1, 1)
      Call bl%lmultinv(X1, 1)
      Call ident("lmultinv(lmult) "//trim(tag), X1, X0)
      Call random_matrix(mcols, Ndim, X0)
      X1 = X0
      Call bl%rmultinv(X1, 1)
      Call bl%rmult(X1, 1)
      Call ident("rmult(rmultinv) "//trim(tag), X1, X0)
      Allocate (Id(Ndim, Ndim))
      Id = zero
      Do i = 1, Ndim
         Id(i,i) = one
      End Do
      X1 = Id
      Call bl%lmult(X1, 1)
      Call ident("E Hermitian "//trim(tag), X1, conjg(transpose(X1)))
      X1 = Id
      Call bl%adjointaction(X1, 1)
      Call ident("adjointaction(1) "//trim(tag), X1, Id)

      ! The DFTI backend agrees with the portable one.
      If (backend == BLOCH_BACKEND_DFTI) Then
         Call bl%dealloc()
         Call bl%init(Op, L1, L2, Norb, ok, reason, BLOCH_BACKEND_PORTABLE)
         X2 = Id
         Call bl%lmult(X2, 1)
         Call bl%dealloc()
         Call bl%init(Op, L1, L2, Norb, ok, reason, BLOCH_BACKEND_DFTI)
         X1 = Id
         Call bl%lmult(X1, 1)
         Call ident("DFTI vs portable "//trim(tag), X1, X2)
      End If

      Call bl%dealloc()
      If (uniform) Call dense%dealloc()
      Call Op_clear(Op, N)
   End Subroutine run_case

   ! site(I, o): Op index of orbital o in cell I; x(I, :): the cell's coordinates mod (L1, L2).
   Subroutine geometry(cs, site, x)
      Integer, Intent(In) :: cs(6)
      Integer, allocatable, Intent(Out) :: site(:,:), x(:,:)
      Integer :: L1, L2, Norb, Nc, I, o, s1, s2
      Type (Lattice) :: Latt
      L1 = cs(1); L2 = cs(2); Norb = cs(3)
      Nc = L1*L2
      Allocate (site(Nc, Norb), x(Nc, 2))
      If (cs(4) == 1) Then
         ! The Wigner-Seitz scan of a rectangular lattice: a cyclic shift per axis.
         Call Make_lattice([dble(L1), 0.d0], [0.d0, dble(L2)], [1.d0, 0.d0], [0.d0, 1.d0], Latt)
         If (Latt%N /= Nc) Then
            Write (*, *) 'unexpected lattice size', Latt%N, Nc
            Stop 3
         End If
         Do I = 1, Nc
            x(I, 1) = modulo(Latt%list(I, 1), L1)
            x(I, 2) = modulo(Latt%list(I, 2), L2)
         End Do
         Call Clear_Lattice(Latt)
      Else
         ! Canonical order (L1 fastest) shifted cyclically along each axis.
         s1 = 1 + L1/2
         s2 = 2 + L2/3
         Do I = 1, Nc
            x(I, 1) = modulo(modulo(I-1, L1) + s1, L1)
            x(I, 2) = modulo((I-1)/L1 + s2, L2)
         End Do
      End If
      Do o = 1, Norb
         Do I = 1, Nc
            If (cs(5) == 1) Then
               site(I, o) = (I-1)*Norb + o
            Else
               site(I, o) = (o-1)*Nc + I
            End If
         End Do
      End Do
   End Subroutine geometry

   ! K(site(I,o), site(J,o')) = k_{oo'}(x_I - x_J): a random Hermitian block per displacement,
   ! zero on the diagonal.
   Subroutine random_operator(L1, L2, Norb, site, x, K)
      Integer, Intent(In) :: L1, L2, Norb, site(:,:), x(:,:)
      Complex (dp), allocatable, Intent(Out) :: K(:,:)
      Real (dp) :: re(Norb, Norb, 0:L1-1, 0:L2-1), im(Norb, Norb, 0:L1-1, 0:L2-1)
      Complex (dp) :: R(Norb, Norb, 0:L1-1, 0:L2-1), kb(Norb, Norb, 0:L1-1, 0:L2-1)
      Integer :: d1, d2, o, op, I, J, Nc
      Call random_number(re)
      Call random_number(im)
      R = cmplx(re - 0.5d0, im - 0.5d0, dp)
      Do d2 = 0, L2-1
         Do d1 = 0, L1-1
            Do op = 1, Norb
               Do o = 1, Norb
                  kb(o, op, d1, d2) = R(o, op, d1, d2) + conjg(R(op, o, modulo(-d1, L1), modulo(-d2, L2)))
               End Do
            End Do
         End Do
      End Do
      Do o = 1, Norb
         kb(o, o, 0, 0) = zero
      End Do
      Nc = L1*L2
      Allocate (K(Nc*Norb, Nc*Norb))
      Do J = 1, Nc
         Do I = 1, Nc
            d1 = modulo(x(I,1) - x(J,1), L1)
            d2 = modulo(x(I,2) - x(J,2), L2)
            Do op = 1, Norb
               Do o = 1, Norb
                  K(site(I,o), site(J,op)) = kb(o, op, d1, d2)
               End Do
            End Do
         End Do
      End Do
   End Subroutine random_operator

   Function dscale(M, l, r) Result(A)
      Complex (dp), Intent(In) :: M(:,:)
      Real (dp), Intent(In) :: l(:), r(:)
      Complex (dp) :: A(size(M,1), size(M,2))
      Integer :: i, j
      Do j = 1, size(M,2)
         Do i = 1, size(M,1)
            A(i,j) = l(i)*M(i,j)*r(j)
         End Do
      End Do
   End Function dscale

   Subroutine embed(M, P, A)
      Complex (dp), Intent(In) :: M(:,:)
      Integer, Intent(In) :: P(:)
      Complex (dp), Intent(Out) :: A(:,:)
      Integer :: i
      A = zero
      Do i = 1, size(A,1)
         A(i,i) = one
      End Do
      A(P, P) = M
   End Subroutine embed

   Subroutine random_matrix(n1, n2, A)
      Integer, Intent(In) :: n1, n2
      Complex (dp), allocatable, Intent(Out) :: A(:,:)
      Real (dp) :: re(n1, n2), im(n1, n2)
      Call random_number(re)
      Call random_number(im)
      A = cmplx(re - 0.5d0, im - 0.5d0, dp)
   End Subroutine random_matrix

   ! Relative agreement, and that the operation moved the matrix at all.
   Subroutine check(label, ref, cand, before, worst)
      Character (len=*), Intent(In) :: label
      Complex (dp), Intent(In) :: ref(:,:), cand(:,:), before(:,:)
      Real (dp), Intent(InOut) :: worst
      Real (dp) :: e, moved
      e = maxval(abs(cand - ref))/maxval(abs(ref))
      moved = maxval(abs(ref - before))/maxval(abs(ref))
      worst = max(worst, e)
      If (.not. (e <= tol) .or. moved < 1.d-3) Then
         Write (*, '(a, a, es10.2, a, es10.2)') ' FAIL ', label, e, ' moved', moved
         nfail = nfail + 1
      End If
   End Subroutine check

   Subroutine ident(label, A, B)
      Character (len=*), Intent(In) :: label
      Complex (dp), Intent(In) :: A(:,:), B(:,:)
      Real (dp) :: e
      e = maxval(abs(A - B))/maxval(abs(B))
      worst_id = max(worst_id, e)
      If (.not. (e <= tol)) Then
         Write (*, '(a, a, es10.2)') ' FAIL ', label, e
         nfail = nfail + 1
      End If
   End Subroutine ident

   ! init must report not-applicable for each of these, and return.
   Subroutine refusals()
      Integer, parameter :: cs(6) = [4, 6, 2, 1, 1, 0]
      Integer, allocatable :: site(:,:), x(:,:)
      Complex (dp), allocatable :: K(:,:)
      Type (Operator) :: Op
      Type (BlochExpOpT) :: bl
      Integer :: N, i
      Call geometry(cs, site, x)
      Call random_operator(cs(1), cs(2), cs(3), site, x, K)
      N = size(K, 1)
      Call Op_make(Op, N)
      Do i = 1, N
         Op%P(i) = i
         K(i,i) = cmplx(0.1d0*i, 0.d0, dp)
      End Do
      Op%g = cmplx(gval, 0.d0, dp)

      ! The baseline is accepted, so each refusal below is down to its one change.
      Op%O = K
      Call bl%init(Op, cs(1), cs(2), cs(3), ok, reason)
      Call expect("baseline", .true.)
      Call bl%dealloc()

      Op%O(3, 17) = Op%O(3, 17) + 0.05d0
      Op%O(17, 3) = conjg(Op%O(3, 17))
      Call bl%init(Op, cs(1), cs(2), cs(3), ok, reason)
      Call expect("K not translation invariant", .false.)
      Op%O = K

      Op%g = cmplx(gval, 0.01d0, dp)
      Call bl%init(Op, cs(1), cs(2), cs(3), ok, reason)
      Call expect("complex g", .false.)
      Op%g = cmplx(gval, 0.d0, dp)

      Call bl%init(Op, cs(1) + 1, cs(2), cs(3), ok, reason)
      Call expect("Op%N /= L1*L2*Norb", .false.)
      Call bl%init(Op, 8, 3, cs(3), ok, reason)
      Call expect("wrong factorisation 8 x 3", .false.)
      Call bl%init(Op, cs(1), cs(2)*cs(3), 1, ok, reason)
      Call expect("wrong Norb", .false.)

      Op%O(5, 9) = Op%O(5, 9) + cmplx(0.d0, 0.2d0, dp)
      Call bl%init(Op, cs(1), cs(2), cs(3), ok, reason)
      Call expect("O not Hermitian", .false.)
      Op%O = K

      Allocate (Op%g_t(4))
      Op%g_t = Op%g
      Call bl%init(Op, cs(1), cs(2), cs(3), ok, reason)
      Call expect("time-dependent g", .false.)
      Deallocate (Op%g_t)

      If (.not. bloch_dfti_compiled()) Then
         Call bl%init(Op, cs(1), cs(2), cs(3), ok, reason, BLOCH_BACKEND_DFTI)
         Call expect("DFTI not compiled in", .false.)
      End If
      Call bl%dealloc()
      Deallocate (Op%O, Op%P)
   End Subroutine refusals

   Subroutine expect(label, want)
      Character (len=*), Intent(In) :: label
      Logical, Intent(In) :: want
      If (ok .neqv. want) Then
         Write (*, *) 'FAIL refusal case ', label, ': applicable =', ok, ' ', trim(reason)
         nfail = nfail + 1
      Else If (.not. ok) Then
         If (len_trim(reason) == 0) Then
            Write (*, *) 'FAIL refusal case ', label, ': no reason given'
            nfail = nfail + 1
         Else
            Write (*, *) 'refused as expected (', label, '): ', trim(reason)
         End If
      End If
   End Subroutine expect

End Program BlochHopping
