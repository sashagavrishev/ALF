! Test Op_V_is_symmetric and Op_V_product against the dense products
! of the embedded (I + g*V) matrices, computed here.
! Cases: palindromic non-commuting, commuting on-site, non-commuting
! non-palindromic, overlapping supports of different sizes with complex g and
! complex Hermitian O, two flavors of which only one is symmetric, and a
! repeated index in P.
! Should exit successfully (return code 0).
!
Program Test_Op_V_symm_support
  Use Operator_mod
  Implicit None

  Type (Operator), allocatable :: Op_V(:,:)
  Integer :: Ndim, I, nf
  Integer, parameter :: sizes(6) = [3, 1, 2, 4, 2, 1]
  Integer, parameter :: starts(6) = [1, 5, 2, 3, 6, 4]

  ! --- Case 1: palindromic, non-commuting, two flavors ---
  Ndim = 5
  allocate(Op_V(5, 2))
  do nf = 1, 2
     do I = 1, 3
        Call Set_op(Op_V(I, nf), 2, I, I + 10*nf)
        Op_V(6 - I, nf) = Op_V(I, nf)
     enddo
  enddo
  Call Check('palindromic non-commuting', Op_V, Ndim, .true.)
  deallocate(Op_V)

  ! --- Case 2: commuting on-site operators, non-palindromic ---
  Ndim = 6
  allocate(Op_V(6, 1))
  do I = 1, 6
     Call Op_make(Op_V(I, 1), 1)
     Op_V(I, 1)%P(1) = mod(3*I, 6) + 1
     Op_V(I, 1)%O(1,1) = cmplx(1.d0, 0.d0, kind(0.d0))
     Op_V(I, 1)%g = cmplx(0.1d0*I, 0.05d0*I, kind(0.d0))
  enddo
  Call Check('commuting on-site', Op_V, Ndim, .true.)
  deallocate(Op_V)

  ! --- Case 3: non-commuting, non-palindromic ---
  Ndim = 5
  allocate(Op_V(3, 1))
  do I = 1, 3
     Call Set_op(Op_V(I, 1), 2, I, I)
  enddo
  Call Check('non-commuting non-palindromic', Op_V, Ndim, .false.)
  deallocate(Op_V)

  ! --- Case 4: overlapping supports of sizes 1 to 4, complex g and O ---
  Ndim = 7
  allocate(Op_V(6, 2))
  do nf = 1, 2
     do I = 1, 6
        Call Set_op(Op_V(I, nf), sizes(I), starts(I), I + 7*nf)
     enddo
  enddo
  Call Check('overlapping supports', Op_V, Ndim, .false.)
  deallocate(Op_V)

  ! Same supports arranged palindromically
  allocate(Op_V(11, 2))
  do nf = 1, 2
     do I = 1, 6
        Call Set_op(Op_V(I, nf), sizes(I), starts(I), I + 7*nf)
        Op_V(12 - I, nf) = Op_V(I, nf)
     enddo
  enddo
  Call Check('overlapping supports, palindromic', Op_V, Ndim, .true.)

  ! --- Case 5: flavor 1 palindromic, flavor 2 not ---
  Call Set_op(Op_V(2, 2), 3, 4, 99)
  Call Check('second flavor not symmetric', Op_V, Ndim, .false.)
  deallocate(Op_V)

  ! --- Case 6: repeated index in P accumulates as in the embedding ---
  Ndim = 4
  allocate(Op_V(3, 1))
  do I = 1, 3
     Call Set_op(Op_V(I, 1), 3, I, I + 3)
  enddo
  Op_V(2, 1)%P(3) = Op_V(2, 1)%P(1)
  Call Check('repeated index', Op_V, Ndim, .false.)
  deallocate(Op_V)

  write(*,*) 'success'

contains

  ! Operator of size N on sites start, start+1, ... (mod Ndim) with a
  ! complex Hermitian O and complex g, both fixed by seed.
  subroutine Set_op(Op, N, start, seed)
    Type (Operator), intent(inout) :: Op
    Integer, intent(in) :: N, start, seed
    Integer :: i, j
    Real (Kind=Kind(0.d0)) :: x

    Call Op_make(Op, N)
    do i = 1, N
       Op%P(i) = mod(start + i - 2, Ndim) + 1
    enddo
    do j = 1, N
       do i = 1, j
          x = dble(seed + 3*i + 5*j)
          if (i == j) then
             Op%O(i, j) = cmplx(cos(x), 0.d0, kind(0.d0))
          else
             Op%O(i, j) = cmplx(cos(x), sin(1.7d0*x), kind(0.d0))
             Op%O(j, i) = conjg(Op%O(i, j))
          endif
       enddo
    enddo
    Op%g = cmplx(0.3d0*cos(dble(seed)), 0.2d0*sin(dble(seed)), kind(0.d0))
    Op%alpha = cmplx(0.d0, 0.d0, kind(0.d0))
    Op%type = 2
  end subroutine Set_op

  ! Dense product of (I + g_n*V_n), V_n(P(i),P(j)) += O(i,j).
  subroutine Dense_product(Ops, nf, Ndim, reverse, M)
    Type (Operator), intent(in) :: Ops(:,:)
    Integer, intent(in) :: nf, Ndim
    Logical, intent(in) :: reverse
    Complex (Kind=Kind(0.d0)), intent(out) :: M(Ndim, Ndim)
    Complex (Kind=Kind(0.d0)) :: M_op(Ndim, Ndim)
    Integer :: k, n, i, j, n_op

    n_op = size(Ops, 1)
    M = cmplx(0.d0, 0.d0, kind(0.d0))
    do i = 1, Ndim
       M(i, i) = cmplx(1.d0, 0.d0, kind(0.d0))
    enddo
    do k = 1, n_op
       n = k
       if (reverse) n = n_op + 1 - k
       M_op = cmplx(0.d0, 0.d0, kind(0.d0))
       do i = 1, Ndim
          M_op(i, i) = cmplx(1.d0, 0.d0, kind(0.d0))
       enddo
       do j = 1, Ops(n, nf)%N
          do i = 1, Ops(n, nf)%N
             M_op(Ops(n, nf)%P(i), Ops(n, nf)%P(j)) = M_op(Ops(n, nf)%P(i), Ops(n, nf)%P(j)) &
                  & + Ops(n, nf)%g * Ops(n, nf)%O(i, j)
          enddo
       enddo
       M = matmul(M, M_op)
    enddo
  end subroutine Dense_product

  ! Compare both products per flavor with the dense ones at round-off, and
  ! the verdict with the dense one and with the expected value.
  subroutine Check(label, Ops, Ndim, expected)
    Character (len=*), intent(in) :: label
    Type (Operator), intent(in) :: Ops(:,:)
    Integer, intent(in) :: Ndim
    Logical, intent(in) :: expected
    Complex (Kind=Kind(0.d0)) :: M(Ndim, Ndim), M_ref(Ndim, Ndim), M_rev_ref(Ndim, Ndim)
    Logical :: dense_symmetric, reverse
    Integer :: f, r
    Real (Kind=Kind(0.d0)) :: diff, scale

    dense_symmetric = .true.
    do f = 1, size(Ops, 2)
       do r = 0, 1
          reverse = (r == 1)
          Call Dense_product(Ops, f, Ndim, reverse, M_ref)
          Call Op_V_product(Ops, f, Ndim, reverse, M)
          diff = maxval(abs(M - M_ref))
          scale = max(1.d0, maxval(abs(M_ref)))
          if (diff > 1.d-13 * scale) then
             write(*,*) 'FAIL: ', label, ': product differs from dense, flavor ', f, &
                  & ' reverse ', reverse, ' diff ', diff
             STOP 2
          endif
          if (reverse) M_rev_ref = M_ref
       enddo
       Call Dense_product(Ops, f, Ndim, .false., M_ref)
       diff = maxval(abs(M_ref - M_rev_ref))
       scale = max(1.d0, maxval(abs(M_ref)), maxval(abs(M_rev_ref)))
       if (diff > 1.d-10 * scale) dense_symmetric = .false.
    enddo

    if (dense_symmetric .neqv. expected) then
       write(*,*) 'FAIL: ', label, ': dense verdict ', dense_symmetric, ' expected ', expected
       STOP 2
    endif
    if (Op_V_is_symmetric(Ops, size(Ops, 2), Ndim) .neqv. expected) then
       write(*,*) 'FAIL: ', label, ': Op_V_is_symmetric differs from expected ', expected
       STOP 2
    endif
    write(*,*) 'PASS: ', label
  end subroutine Check

end Program Test_Op_V_symm_support
