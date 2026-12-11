!  Copyright (C) 2026 The ALF project
!
!     The ALF project is free software: you can redistribute it and/or modify
!     it under the terms of the GNU General Public License as published by
!     the Free Software Foundation, either version 3 of the License, or
!     (at your option) any later version.
!
!     The ALF project is distributed in the hope that it will be useful,
!     but WITHOUT ANY WARRANTY; without even the implied warranty of
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!     GNU General Public License for more details.
!
!     You should have received a copy of the GNU General Public License
!     along with ALF.  If not, see http://www.gnu.org/licenses/.
!
!     Under Section 7 of GPL version 3 we require you to fulfill the following additional terms:
!
!     - It is our hope that this program makes a contribution to the scientific community. Being
!       part of that community we feel that it is reasonable to require you to give an attribution
!       back to the original authors if you have benefitted from this program.
!       Guidelines for a proper citation can be found on the project's homepage
!       https://alf.physik.uni-wuerzburg.de .
!
!     - We require the preservation of the above copyright notice and this license in all original files.
!
!     - We prohibit the misrepresentation of the origin of the original source files. To obtain
!       the original source files please visit the homepage https://alf.physik.uni-wuerzburg.de .
!
!     - If you make substantial changes to the program we require you to either consider contributing
!       to the ALF project or to mark your material in a reasonable way as different from the original version.


!--------------------------------------------------------------------
!> @author
!> ALF-project
!> @brief
!> Propagator element for a one-body operator O = K + D on an L1 x L2 torus with Norb
!> orbitals per cell, where D is the diagonal of O and K, the rest, is translation
!> invariant. It applies E = e^{g D/2} e^{g K} e^{g D/2} with Bloch transforms:
!> one transform round trip per application, the Norb x Norb blocks e^{g h(k)} in
!> between, and two diagonal scalings. E is Hermitian for real g, and equals the
!> dense e^{g O} of CmplxExpOpT only when D is uniform.
!>
!> init derives h(k) from Op%O, proves the index order under which K is block
!> circulant, and checks itself against a dense reference. It never aborts on an
!> operator it cannot handle: it reports applicable = .false. with a reason, so the
!> caller can fall back to the dense element.
!--------------------------------------------------------------------
module BlochExpOpT_mod
#ifdef ALF_MKL_DFTI
    use MKL_DFTI
#endif
    use ContainerElementBase_mod
    use Operator_mod, only: Operator
    use Natural_Constants, only: Eps_machine
    use runtime_error_mod
    use iso_fortran_env, only: error_unit
    implicit none

    private
    public :: BlochExpOpT, bloch_dfti_compiled
    public :: BLOCH_BACKEND_AUTO, BLOCH_BACKEND_PORTABLE, BLOCH_BACKEND_DFTI

    integer, parameter :: dp = kind(0.d0)
    !> AUTO picks DFTI where compiled in, else the portable ZGEMM transform.
    integer, parameter :: BLOCH_BACKEND_AUTO = 0, BLOCH_BACKEND_PORTABLE = 1, BLOCH_BACKEND_DFTI = 2
    !> Relative tolerance on Hermiticity and block circulance of Op%O (to max|O|).
    real(dp), parameter :: struct_tol = 1.d-12
    !> Relative tolerance of the init self-check (to max|reference|).
    real(dp), parameter :: check_tol = 1.d-10
    complex(dp), parameter :: cone = (1.d0, 0.d0), czero = (0.d0, 0.d0)

#ifdef ALF_MKL_DFTI
    type :: BlochDftiPlan
        integer :: m = 0
        type(DFTI_DESCRIPTOR), pointer :: h => null()
    end type BlochDftiPlan
#endif

    !> Workspace reached through a pointer, so the intent(in) methods can grow it.
    type :: BlochWork
        complex(dp), allocatable :: w1(:), w2(:)
#ifdef ALF_MKL_DFTI
        type(BlochDftiPlan), allocatable :: plans(:)
        integer :: nplans = 0
#endif
    end type BlochWork

    !--------------------------------------------------------------------
    !> @brief
    !> Bloch-space propagator for a translation-invariant one-body operator plus a diagonal.
    !> Internally the argument's rows (or columns) are gathered into the canonical order
    !> c = o + Norb*(q1 + L1*q2), o the orbital and (q1, q2) the cell.
    !--------------------------------------------------------------------
    type, extends(ContainerElementBase) :: BlochExpOpT
        integer :: L1 = 0, L2 = 0, Norb = 0, Nc = 0, N = 0, Pmax = 0
        integer :: backend = BLOCH_BACKEND_PORTABLE
        !> Axis order of Op%O's index, fastest first: 1 orbital, 2 cell along L1, 3 along L2.
        integer :: axes(3) = 0
        logical :: ready = .false., trivial = .true.
        real(dp) :: g = 0.d0
        integer, allocatable :: perm(:)                  !> canonical c -> row/column P(i) of the argument
        real(dp), allocatable :: dh(:), dhi(:), one(:)   !> e^{+-g D/2} in canonical order, and ones
        complex(dp), allocatable :: bf(:,:,:), bi(:,:,:), bh(:,:,:), bhi(:,:,:) !> e^{g h(k) s}/Nc, s = 1, -1, 1/2, -1/2
        complex(dp), allocatable :: tw1p(:,:), tw1m(:,:), tw2p(:,:), tw2m(:,:)  !> twiddles e^{+-2 pi i q k / L}
        type(BlochWork), pointer :: ws => null()
    contains
        procedure :: init => BlochExpOpT_init
        procedure :: dealloc => BlochExpOpT_dealloc
        procedure :: rmult => BlochExpOpT_rmult
        procedure :: lmult => BlochExpOpT_lmult
        procedure :: rmultinv => BlochExpOpT_rmultinv
        procedure :: lmultinv => BlochExpOpT_lmultinv
        procedure :: adjointaction => BlochExpOpT_adjointaction
        procedure :: dump => BlochExpOpT_dump
    end type BlochExpOpT

contains

    !> Whether this build has the MKL DFTI backend.
    logical function bloch_dfti_compiled()
#ifdef ALF_MKL_DFTI
        bloch_dfti_compiled = .true.
#else
        bloch_dfti_compiled = .false.
#endif
    end function bloch_dfti_compiled

!--------------------------------------------------------------------
!> @brief
!> Set up the element for Op_T on an L1 x L2 lattice with Norb orbitals per cell.
!
!> @param[in] Op_T  the one-body operator; E approximates exp(Op_T%g * Op_T%O)
!> @param[in] L1, L2, Norb  cell geometry, Op_T%N = L1*L2*Norb
!> @param[out] applicable  .false. if the element cannot represent Op_T; nothing is allocated then
!> @param[out] reason  why not, or empty
!> @param[in] backend  BLOCH_BACKEND_AUTO (default), _PORTABLE or _DFTI
!--------------------------------------------------------------------
    subroutine BlochExpOpT_init(this, Op_T, L1, L2, Norb, applicable, reason, backend)
        class(BlochExpOpT), intent(inout) :: this
        type(Operator), intent(in) :: Op_T
        integer, intent(in) :: L1, L2, Norb
        logical, intent(out) :: applicable
        character(len=*), intent(out) :: reason
        integer, intent(in), optional :: backend

        integer, parameter :: orders(3,6) = reshape([1,2,3, 1,3,2, 2,1,3, 2,3,1, 3,1,2, 3,2,1], [3,6])
        integer, allocatable :: idx(:)
        logical, allocatable :: seen(:)
        complex(dp), allocatable :: kd(:,:,:), hk(:,:,:)
        real(dp), allocatable :: D(:)
        real(dp) :: scale, dev, err
        integer :: b, N, Nc, i, j, iord
        character(len=160) :: msg

        call this%dealloc()
        applicable = .false.
        reason = ''

        b = BLOCH_BACKEND_AUTO
        if (present(backend)) b = backend
        select case (b)
        case (BLOCH_BACKEND_AUTO)
            b = merge(BLOCH_BACKEND_DFTI, BLOCH_BACKEND_PORTABLE, bloch_dfti_compiled())
        case (BLOCH_BACKEND_PORTABLE)
        case (BLOCH_BACKEND_DFTI)
            if (.not. bloch_dfti_compiled()) then
                reason = 'MKL DFTI backend not compiled in'
                return
            endif
        case default
            reason = 'unknown backend'
            return
        end select

        if (allocated(Op_T%g_t)) then
            reason = 'time-dependent coupling (Op%g_t allocated)'
            return
        endif
        if (aimag(Op_T%g) /= 0.d0) then
            reason = 'complex coupling g: E would not be Hermitian'
            return
        endif
        if (L1 < 1 .or. L2 < 1 .or. Norb < 1) then
            reason = 'invalid geometry'
            return
        endif
        N = Op_T%N
        Nc = L1*L2
        if (N /= Nc*Norb) then
            reason = 'Op%N /= L1*L2*Norb'
            return
        endif
        if (.not. associated(Op_T%O) .or. .not. associated(Op_T%P)) then
            reason = 'operator storage not allocated'
            return
        endif
        if (size(Op_T%O,1) /= N .or. size(Op_T%O,2) /= N .or. size(Op_T%P) /= N) then
            reason = 'operator storage does not match Op%N'
            return
        endif
        if (minval(Op_T%P) < 1) then
            reason = 'projector entries must be positive'
            return
        endif
        allocate(seen(maxval(Op_T%P)))
        seen = .false.
        do i = 1, N
            if (seen(Op_T%P(i))) then
                reason = 'projector entries must be distinct'
                return
            endif
            seen(Op_T%P(i)) = .true.
        enddo

        scale = maxval(abs(Op_T%O))
        if (scale == 0.d0) scale = 1.d0
        dev = 0.d0
        do j = 1, N
            do i = 1, j
                dev = max(dev, abs(Op_T%O(i,j) - conjg(Op_T%O(j,i))))
            enddo
        enddo
        if (dev > struct_tol*scale) then
            reason = 'Op%O is not Hermitian'
            return
        endif

        ! Prove the index order: K must be block circulant under one of the six axis orders.
        allocate(idx(N), kd(Norb, Norb, 0:Nc-1))
        do iord = 1, 6
            call index_map(orders(:,iord), L1, L2, Norb, idx)
            dev = circulant_deviation(Op_T%O, idx, L1, L2, Norb, kd)
            if (dev <= struct_tol*scale) exit
        enddo
        if (iord > 6) then
            reason = 'off-diagonal part of Op%O is not block circulant under any (orbital, cell) index order'
            return
        endif

        this%L1 = L1
        this%L2 = L2
        this%Norb = Norb
        this%Nc = Nc
        this%N = N
        this%axes = orders(:,iord)
        this%backend = b
        this%g = dble(Op_T%g)
        this%trivial = .not. (this%g*this%g > Eps_machine)
        this%Pmax = maxval(Op_T%P)

        allocate(this%perm(N), D(N), this%dh(N), this%dhi(N), this%one(N))
        do i = 1, N
            this%perm(i) = Op_T%P(idx(i))
            D(i) = dble(Op_T%O(idx(i), idx(i)))
        enddo
        this%dh = exp(0.5d0*this%g*D)
        this%dhi = exp(-0.5d0*this%g*D)
        this%one = 1.d0

        allocate(hk(Norb, Norb, 0:Nc-1))
        call bloch_blocks(kd, L1, L2, Norb, hk)
        allocate(this%bf(Norb,Norb,0:Nc-1), this%bi(Norb,Norb,0:Nc-1))
        allocate(this%bh(Norb,Norb,0:Nc-1), this%bhi(Norb,Norb,0:Nc-1))
        call exp_blocks(hk, Norb, Nc, this%g, this%bf, this%bi, this%bh, this%bhi)

        call twiddles(L1, this%tw1p, this%tw1m)
        call twiddles(L2, this%tw2p, this%tw2m)
        allocate(this%ws)
        this%ready = .true.

        call self_check(this, Op_T, idx, hk, err, msg)
        if (len_trim(msg) > 0) then
            reason = msg
            call this%dealloc()
            return
        endif
        applicable = .true.
    end subroutine BlochExpOpT_init

    !> idx(c) = Op index of canonical position c, for the axis order ord (fastest first).
    subroutine index_map(ord, L1, L2, Norb, idx)
        integer, intent(in) :: ord(3), L1, L2, Norb
        integer, intent(out) :: idx(:)
        integer :: rad(3), s(3), o, q1, q2, c
        rad = [Norb, L1, L2]
        s(ord(1)) = 1
        s(ord(2)) = rad(ord(1))
        s(ord(3)) = rad(ord(1))*rad(ord(2))
        c = 0
        do q2 = 0, L2-1
            do q1 = 0, L1-1
                do o = 0, Norb-1
                    c = c + 1
                    idx(c) = 1 + s(1)*o + s(2)*q1 + s(3)*q2
                enddo
            enddo
        enddo
    end subroutine index_map

    !> Largest deviation of the off-diagonal part of Om from the block-circulant form under
    !> idx; kd(o, o', d) receives K's blocks read off cell 0's columns.
    real(dp) function circulant_deviation(Om, idx, L1, L2, Norb, kd) result(dev)
        complex(dp), intent(in) :: Om(:,:)
        integer, intent(in) :: idx(:), L1, L2, Norb
        complex(dp), intent(out) :: kd(Norb, Norb, 0:L1*L2-1)
        integer :: o, op, q1, q2, p1, p2, d, c, cp
        complex(dp) :: z
        do d = 0, L1*L2-1
            do op = 1, Norb
                do o = 1, Norb
                    kd(o, op, d) = Om(idx(o + Norb*d), idx(op))
                enddo
            enddo
        enddo
        do o = 1, Norb
            kd(o, o, 0) = czero
        enddo
        dev = 0.d0
        do p2 = 0, L2-1
            do p1 = 0, L1-1
                do op = 1, Norb
                    cp = op + Norb*(p1 + L1*p2)
                    do q2 = 0, L2-1
                        do q1 = 0, L1-1
                            d = modulo(q1 - p1, L1) + L1*modulo(q2 - p2, L2)
                            do o = 1, Norb
                                c = o + Norb*(q1 + L1*q2)
                                if (c == cp) cycle
                                z = Om(idx(c), idx(cp)) - kd(o, op, d)
                                dev = max(dev, abs(z))
                            enddo
                        enddo
                    enddo
                enddo
            enddo
        enddo
    end function circulant_deviation

    !> h(k) = sum_d e^{-i k.d} kd(d), made exactly Hermitian.
    subroutine bloch_blocks(kd, L1, L2, Norb, hk)
        integer, intent(in) :: L1, L2, Norb
        complex(dp), intent(in) :: kd(Norb, Norb, 0:L1*L2-1)
        complex(dp), intent(out) :: hk(Norb, Norb, 0:L1*L2-1)
        complex(dp) :: e1(0:L1-1), e2(0:L2-1), ph
        real(dp) :: tp
        integer :: k1, k2, d1, d2, j
        tp = 8.d0*atan(1.d0)
        do j = 0, L1-1
            e1(j) = exp(cmplx(0.d0, -tp*dble(j)/dble(L1), dp))
        enddo
        do j = 0, L2-1
            e2(j) = exp(cmplx(0.d0, -tp*dble(j)/dble(L2), dp))
        enddo
        hk = czero
        do k2 = 0, L2-1
            do k1 = 0, L1-1
                do d2 = 0, L2-1
                    do d1 = 0, L1-1
                        ph = e1(modulo(k1*d1, L1))*e2(modulo(k2*d2, L2))
                        hk(:, :, k1 + L1*k2) = hk(:, :, k1 + L1*k2) + ph*kd(:, :, d1 + L1*d2)
                    enddo
                enddo
                hk(:, :, k1 + L1*k2) = 0.5d0*(hk(:, :, k1 + L1*k2) + conjg(transpose(hk(:, :, k1 + L1*k2))))
            enddo
        enddo
    end subroutine bloch_blocks

    !> Per k, e^{s g h(k)}/Nc for s = 1, -1, 1/2, -1/2 from one eigendecomposition.
    subroutine exp_blocks(hk, Norb, Nc, g, bf, bi, bh, bhi)
        integer, intent(in) :: Norb, Nc
        complex(dp), intent(in) :: hk(Norb, Norb, 0:Nc-1)
        real(dp), intent(in) :: g
        complex(dp), intent(out), dimension(Norb, Norb, 0:Nc-1) :: bf, bi, bh, bhi
        complex(dp) :: V(Norb, Norb), work(max(1, 4*Norb))
        real(dp) :: lam(Norb), rwork(max(1, 3*Norb-2))
        integer :: k, info
        do k = 0, Nc-1
            V = hk(:, :, k)
            call ZHEEV('V', 'U', Norb, V, Norb, lam, work, size(work), rwork, info)
            if (info /= 0) then
                write(error_unit, *) 'BlochExpOpT: ZHEEV failed, info =', info
                call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
            endif
            call vfv(V, exp(g*lam)/dble(Nc), bf(:, :, k))
            call vfv(V, exp(-g*lam)/dble(Nc), bi(:, :, k))
            call vfv(V, exp(0.5d0*g*lam)/dble(Nc), bh(:, :, k))
            call vfv(V, exp(-0.5d0*g*lam)/dble(Nc), bhi(:, :, k))
        enddo
    contains
        subroutine vfv(V, f, B)
            complex(dp), intent(in) :: V(:,:)
            real(dp), intent(in) :: f(:)
            complex(dp), intent(out) :: B(:,:)
            integer :: a, c, n
            B = czero
            do n = 1, size(f)
                do c = 1, size(V,1)
                    do a = 1, size(V,1)
                        B(a, c) = B(a, c) + V(a, n)*f(n)*conjg(V(c, n))
                    enddo
                enddo
            enddo
        end subroutine vfv
    end subroutine exp_blocks

    subroutine twiddles(L, tp, tm)
        integer, intent(in) :: L
        complex(dp), allocatable, intent(out) :: tp(:,:), tm(:,:)
        integer :: q, k
        real(dp) :: a
        allocate(tp(L, L), tm(L, L))
        do k = 0, L-1
            do q = 0, L-1
                a = 8.d0*atan(1.d0)*dble(modulo(q*k, L))/dble(L)
                tp(q+1, k+1) = cmplx(cos(a), sin(a), dp)
                tm(q+1, k+1) = cmplx(cos(a), -sin(a), dp)
            enddo
        enddo
    end subroutine twiddles

    !> Init's check of one forward and one inverse application, left and right, against a
    !> dense reference built from the same factors, of the transforms against K itself, and
    !> of the factors against each other. On DFTI builds the backend is also compared with
    !> the portable one.
    subroutine self_check(this, Op_T, idx, hk, err, msg)
        class(BlochExpOpT), intent(in) :: this
        type(Operator), intent(in) :: Op_T
        integer, intent(in) :: idx(:)
        complex(dp), intent(in) :: hk(:,:,0:)
        real(dp), intent(out) :: err
        character(len=*), intent(out) :: msg
        complex(dp), allocatable :: Kd(:,:), Ef(:,:), Ei(:,:), X(:,:), Y(:,:), R(:,:), Z(:,:), Xt(:,:), Yt(:,:), hkn(:,:,:)
        integer :: N, m0, nr, i, j
        real(dp) :: e

        msg = ''
        err = 0.d0
        N = this%N
        nr = this%Pmax
        m0 = min(N, 3)
        allocate(X(nr, m0), Xt(m0, nr))
        do j = 1, m0
            do i = 1, nr
                X(i, j) = cmplx(sin(1.3d0*i + 0.7d0*j), cos(0.9d0*i - 1.1d0*j), dp)
                Xt(j, i) = cmplx(cos(0.4d0*i + 1.7d0*j), sin(1.1d0*i - 0.3d0*j), dp)
            enddo
        enddo

        ! The transforms against K = O - diag(O), unexponentiated.
        allocate(Kd(N, N), hkn(this%Norb, this%Norb, 0:this%Nc-1))
        Kd = Op_T%O
        do i = 1, N
            Kd(i, i) = czero
        enddo
        hkn = hk/dble(this%Nc)
        Y = X
        call apply_left(this, Y, hkn, this%one, this%one, this%backend)
        call dense_left(Kd, Op_T%P, X, R)
        call relerr(Y, R, e, err)
        deallocate(Kd)

        if (.not. this%trivial) then
            allocate(Ef(N, N), Ei(N, N))
            call dense_factor(this, idx, this%bf, this%dh, Ef)
            call dense_factor(this, idx, this%bi, this%dhi, Ei)
            Y = X
            call apply_left(this, Y, this%bf, this%dh, this%dh, this%backend)
            call dense_left(Ef, Op_T%P, X, R)
            call relerr(Y, R, e, err)
            Z = X
            call apply_left(this, Z, this%bi, this%dhi, this%dhi, this%backend)
            call dense_left(Ei, Op_T%P, X, R)
            call relerr(Z, R, e, err)
            Yt = Xt
            call apply_right(this, Yt, this%bf, this%dh, this%dh, this%backend)
            R = Xt
            R(:, Op_T%P) = matmul(Xt(:, Op_T%P), Ef)
            call relerr(Yt, R, e, err)
            ! The factors among themselves: E^-1 E = 1, (e^{g K/2})^2 = e^{g K}, e^{-g K/2} e^{g K/2} = 1.
            Z = Y
            call apply_left(this, Z, this%bi, this%dhi, this%dhi, this%backend)
            call relerr(Z, X, e, err)
            Z = X
            call apply_left(this, Z, this%bh, this%one, this%one, this%backend)
            R = Z
            call apply_left(this, Z, this%bh, this%one, this%one, this%backend)
            call apply_left(this, R, this%bhi, this%one, this%one, this%backend)
            call relerr(R, X, e, err)
            R = X
            call apply_left(this, R, this%bf, this%one, this%one, this%backend)
            call relerr(Z, R, e, err)
            if (this%backend /= BLOCH_BACKEND_PORTABLE) then
                R = X
                call apply_left(this, R, this%bf, this%dh, this%dh, BLOCH_BACKEND_PORTABLE)
                call relerr(Y, R, e, err)
                R = Xt
                call apply_right(this, R, this%bf, this%dh, this%dh, BLOCH_BACKEND_PORTABLE)
                call relerr(Yt, R, e, err)
            endif
        endif
        if (.not. (err <= check_tol)) then
            write(msg, '(a, es10.3)') 'self-check against the dense reference failed, relative error ', err
        endif
    contains
        subroutine relerr(A, B, e, emax)
            complex(dp), intent(in) :: A(:,:), B(:,:)
            real(dp), intent(out) :: e
            real(dp), intent(inout) :: emax
            e = maxval(abs(A - B))/max(maxval(abs(B)), tiny(1.d0))
            if (.not. (e <= emax)) emax = e
        end subroutine relerr
    end subroutine self_check

    !> R = X with rows P replaced by M X(P, :).
    subroutine dense_left(M, P, X, R)
        complex(dp), intent(in) :: M(:,:), X(:,:)
        integer, intent(in) :: P(:)
        complex(dp), allocatable, intent(out) :: R(:,:)
        R = X
        R(P, :) = matmul(M, X(P, :))
    end subroutine dense_left

    !> F = diag(s) Kx diag(s) in Op index order, Kx from the blocks B by a direct inverse DFT.
    subroutine dense_factor(this, idx, B, s, F)
        class(BlochExpOpT), intent(in) :: this
        integer, intent(in) :: idx(:)
        complex(dp), intent(in) :: B(:,:,0:)
        real(dp), intent(in) :: s(:)
        complex(dp), intent(out) :: F(:,:)
        complex(dp), allocatable :: kx(:,:,:)
        complex(dp) :: ph
        integer :: L1, L2, Norb, d1, d2, k1, k2, o, op, q1, q2, p1, p2, c, cp
        L1 = this%L1
        L2 = this%L2
        Norb = this%Norb
        allocate(kx(Norb, Norb, 0:this%Nc-1))
        kx = czero
        do d2 = 0, L2-1
            do d1 = 0, L1-1
                do k2 = 0, L2-1
                    do k1 = 0, L1-1
                        ph = this%tw1p(d1+1, k1+1)*this%tw2p(d2+1, k2+1)
                        kx(:, :, d1 + L1*d2) = kx(:, :, d1 + L1*d2) + ph*B(:, :, k1 + L1*k2)
                    enddo
                enddo
            enddo
        enddo
        do p2 = 0, L2-1
            do p1 = 0, L1-1
                do op = 1, Norb
                    cp = op + Norb*(p1 + L1*p2)
                    do q2 = 0, L2-1
                        do q1 = 0, L1-1
                            do o = 1, Norb
                                c = o + Norb*(q1 + L1*q2)
                                F(idx(c), idx(cp)) = s(c)*kx(o, op, modulo(q1-p1, L1) + L1*modulo(q2-p2, L2))*s(cp)
                            enddo
                        enddo
                    enddo
                enddo
            enddo
        enddo
    end subroutine dense_factor

    !> Grow the two transform buffers to at least n entries.
    subroutine reserve(ws, n)
        type(BlochWork), intent(inout) :: ws
        integer, intent(in) :: n
        if (allocated(ws%w1)) then
            if (size(ws%w1) >= n) return
            deallocate(ws%w1, ws%w2)
        endif
        allocate(ws%w1(n), ws%w2(n))
    end subroutine reserve

    subroutine require_ready(this, nfix, what)
        class(BlochExpOpT), intent(in) :: this
        integer, intent(in) :: nfix
        character(len=*), intent(in) :: what
        if (.not. this%ready) then
            write(error_unit, *) 'BlochExpOpT: ', what, ' called on an element that is not initialised'
            call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
        endif
        if (nfix < this%Pmax) then
            write(error_unit, *) 'BlochExpOpT: ', what, ': argument dimension', nfix, '< largest projector index', this%Pmax
            call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
        endif
    end subroutine require_ready

    !> arg(P, :) <- diag(dout) Kx diag(din) arg(P, :), with Kx = F^-1 blockdiag(B) F Hermitian:
    !> computed as (W Kx)^dag with W = (diag(din) arg(P, :))^dag, so the transforms run along rows.
    subroutine apply_left(this, arg, B, din, dout, backend)
        class(BlochExpOpT), intent(in) :: this
        complex(dp), intent(inout) :: arg(:,:)
        complex(dp), intent(in) :: B(:,:,0:)
        real(dp), intent(in) :: din(:), dout(:)
        integer, intent(in) :: backend
        integer :: m
        m = size(arg, 2)
        if (m == 0) return
        call reserve(this%ws, m*this%N)
        call gather_left(arg, this%ws%w1, m, this%N, this%perm, din)
        call bloch_kernel(this, this%ws%w1, this%ws%w2, m, B, backend)
        call scatter_left(arg, this%ws%w1, m, this%N, this%perm, dout)
    end subroutine apply_left

    !> arg(:, P) <- arg(:, P) diag(din) Kx diag(dout).
    subroutine apply_right(this, arg, B, din, dout, backend)
        class(BlochExpOpT), intent(in) :: this
        complex(dp), intent(inout) :: arg(:,:)
        complex(dp), intent(in) :: B(:,:,0:)
        real(dp), intent(in) :: din(:), dout(:)
        integer, intent(in) :: backend
        integer :: m
        m = size(arg, 1)
        if (m == 0) return
        call reserve(this%ws, m*this%N)
        call gather_right(arg, this%ws%w1, m, this%N, this%perm, din)
        call bloch_kernel(this, this%ws%w1, this%ws%w2, m, B, backend)
        call scatter_right(arg, this%ws%w1, m, this%N, this%perm, dout)
    end subroutine apply_right

    subroutine gather_left(arg, W, m, N, perm, d)
        complex(dp), intent(in) :: arg(:,:)
        integer, intent(in) :: m, N, perm(N)
        complex(dp), intent(out) :: W(m, N)
        real(dp), intent(in) :: d(N)
        integer :: c, j, r
        do c = 1, N
            r = perm(c)
            do j = 1, m
                W(j, c) = conjg(arg(r, j))*d(c)
            enddo
        enddo
    end subroutine gather_left

    subroutine scatter_left(arg, W, m, N, perm, d)
        complex(dp), intent(inout) :: arg(:,:)
        integer, intent(in) :: m, N, perm(N)
        complex(dp), intent(in) :: W(m, N)
        real(dp), intent(in) :: d(N)
        integer :: c, j, r
        do c = 1, N
            r = perm(c)
            do j = 1, m
                arg(r, j) = conjg(W(j, c))*d(c)
            enddo
        enddo
    end subroutine scatter_left

    subroutine gather_right(arg, W, m, N, perm, d)
        complex(dp), intent(in) :: arg(:,:)
        integer, intent(in) :: m, N, perm(N)
        complex(dp), intent(out) :: W(m, N)
        real(dp), intent(in) :: d(N)
        integer :: c
        do c = 1, N
            W(:, c) = arg(:, perm(c))*d(c)
        enddo
    end subroutine gather_right

    subroutine scatter_right(arg, W, m, N, perm, d)
        complex(dp), intent(inout) :: arg(:,:)
        integer, intent(in) :: m, N, perm(N)
        complex(dp), intent(in) :: W(m, N)
        real(dp), intent(in) :: d(N)
        integer :: c
        do c = 1, N
            arg(:, perm(c)) = W(:, c)*d(c)
        enddo
    end subroutine scatter_right

    !> W <- W F^-1 blockdiag(B) F on m rows in canonical order: backward transform along each
    !> row, the Norb x Norb block per k (B carries the 1/Nc), forward transform.
    subroutine bloch_kernel(this, W, W2, m, B, backend)
        class(BlochExpOpT), intent(in) :: this
        integer, intent(in) :: m, backend
        complex(dp), intent(inout), contiguous :: W(:), W2(:)
        complex(dp), intent(in) :: B(:,:,0:)
        call transform(this, W, W2, m, +1, backend)
        call apply_blocks(W, W2, m, this%Norb, this%Nc, B)
        call transform(this, W, W2, m, -1, backend)
    end subroutine bloch_kernel

    subroutine apply_blocks(W, T, m, Norb, Nc, B)
        integer, intent(in) :: m, Norb, Nc
        complex(dp), intent(inout) :: W(m, Norb*Nc), T(m, Norb)
        complex(dp), intent(in) :: B(Norb, Norb, 0:Nc-1)
        integer :: k, c0, o, op
        do k = 0, Nc-1
            c0 = Norb*k
            T = W(:, c0+1:c0+Norb)
            do op = 1, Norb
                W(:, c0+op) = T(:, 1)*B(1, op, k)
                do o = 2, Norb
                    W(:, c0+op) = W(:, c0+op) + T(:, o)*B(o, op, k)
                enddo
            enddo
        enddo
    end subroutine apply_blocks

    !> Unscaled 2D transform along each row of W (m x N, canonical order), sign +1 (e^{+i k.q})
    !> or -1. W2 is scratch for the portable backend.
    subroutine transform(this, W, W2, m, sgn, backend)
        class(BlochExpOpT), intent(in) :: this
        complex(dp), intent(inout), contiguous :: W(:), W2(:)
        integer, intent(in) :: m, sgn, backend
        if (this%Nc == 1) return
        if (backend == BLOCH_BACKEND_DFTI) then
#ifdef ALF_MKL_DFTI
            call transform_dfti(this%ws, W, m, this%Norb, this%L1, this%L2, sgn)
#else
            write(error_unit, *) 'BlochExpOpT: DFTI backend requested but not compiled in'
            call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
#endif
        elseif (sgn > 0) then
            call transform_portable(W, W2, m*this%Norb, this%L1, this%L2, this%tw1p, this%tw2p)
        else
            call transform_portable(W, W2, m*this%Norb, this%L1, this%L2, this%tw1m, this%tw2m)
        endif
    end subroutine transform

    !> Separable DFT by ZGEMM: W viewed as (mn, L1, L2), first along L1 into Y, then along L2 back into W.
    subroutine transform_portable(W, Y, mn, L1, L2, t1, t2)
        integer, intent(in) :: mn, L1, L2
        complex(dp), intent(inout) :: W(mn*L1, L2), Y(mn*L1, L2)
        complex(dp), intent(in) :: t1(L1, L1), t2(L2, L2)
        integer :: q2
        do q2 = 1, L2
            call ZGEMM('N', 'N', mn, L1, L1, cone, W(1, q2), mn, t1, L1, czero, Y(1, q2), mn)
        enddo
        call ZGEMM('N', 'N', mn*L1, L2, L2, cone, Y, mn*L1, t2, L2, czero, W, mn*L1)
    end subroutine transform_portable

#ifdef ALF_MKL_DFTI
    !> In place over the m*Norb interleaved (row, orbital) sequences of W: distance 1,
    !> strides m*Norb along L1 and m*Norb*L1 along L2. One committed descriptor per m.
    subroutine transform_dfti(ws, W, m, Norb, L1, L2, sgn)
        type(BlochWork), intent(inout) :: ws
        complex(dp), intent(inout), contiguous :: W(:)
        integer, intent(in) :: m, Norb, L1, L2, sgn
        integer :: ip, st
        ip = dfti_plan(ws, m, Norb, L1, L2)
        if (sgn > 0) then
            st = DftiComputeBackward(ws%plans(ip)%h, W)
        else
            st = DftiComputeForward(ws%plans(ip)%h, W)
        endif
        if (st /= 0) then
            write(error_unit, *) 'BlochExpOpT: DFTI compute failed: ', trim(DftiErrorMessage(st))
            call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
        endif
    end subroutine transform_dfti

    integer function dfti_plan(ws, m, Norb, L1, L2) result(ip)
        type(BlochWork), intent(inout) :: ws
        integer, intent(in) :: m, Norb, L1, L2
        type(BlochDftiPlan), allocatable :: tmp(:)
        integer :: st, mn
        do ip = 1, ws%nplans
            if (ws%plans(ip)%m == m) return
        enddo
        if (.not. allocated(ws%plans)) allocate(ws%plans(4))
        if (ws%nplans == size(ws%plans)) then
            allocate(tmp(2*size(ws%plans)))
            tmp(1:ws%nplans) = ws%plans(1:ws%nplans)
            call move_alloc(tmp, ws%plans)
        endif
        ip = ws%nplans + 1
        mn = m*Norb
        ! A length-1 axis is dropped; the remaining axis then has stride mn either way.
        if (L1 > 1 .and. L2 > 1) then
            st = DftiCreateDescriptor(ws%plans(ip)%h, DFTI_DOUBLE, DFTI_COMPLEX, 2, [L1, L2])
            if (st == 0) st = DftiSetValue(ws%plans(ip)%h, DFTI_INPUT_STRIDES, [0, mn, mn*L1])
            if (st == 0) st = DftiSetValue(ws%plans(ip)%h, DFTI_OUTPUT_STRIDES, [0, mn, mn*L1])
        else
            st = DftiCreateDescriptor(ws%plans(ip)%h, DFTI_DOUBLE, DFTI_COMPLEX, 1, max(L1, L2))
            if (st == 0) st = DftiSetValue(ws%plans(ip)%h, DFTI_INPUT_STRIDES, [0, mn])
            if (st == 0) st = DftiSetValue(ws%plans(ip)%h, DFTI_OUTPUT_STRIDES, [0, mn])
        endif
        if (st == 0) st = DftiSetValue(ws%plans(ip)%h, DFTI_NUMBER_OF_TRANSFORMS, mn)
        if (st == 0) st = DftiSetValue(ws%plans(ip)%h, DFTI_INPUT_DISTANCE, 1)
        if (st == 0) st = DftiSetValue(ws%plans(ip)%h, DFTI_OUTPUT_DISTANCE, 1)
        if (st == 0) st = DftiCommitDescriptor(ws%plans(ip)%h)
        if (st /= 0) then
            write(error_unit, *) 'BlochExpOpT: DFTI descriptor setup failed: ', trim(DftiErrorMessage(st))
            call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
        endif
        ws%plans(ip)%m = m
        ws%nplans = ip
    end function dfti_plan
#endif

    subroutine BlochExpOpT_lmult(this, arg, t)
        class(BlochExpOpT), intent(in) :: this
        complex(dp), intent(inout), dimension(:,:) :: arg
        integer, intent(in) :: t
        call require_ready(this, size(arg, 1), 'lmult')
        if (this%trivial) return
        call apply_left(this, arg, this%bf, this%dh, this%dh, this%backend)
    end subroutine BlochExpOpT_lmult

    subroutine BlochExpOpT_lmultinv(this, arg, t)
        class(BlochExpOpT), intent(in) :: this
        complex(dp), intent(inout), dimension(:,:) :: arg
        integer, intent(in) :: t
        call require_ready(this, size(arg, 1), 'lmultinv')
        if (this%trivial) return
        call apply_left(this, arg, this%bi, this%dhi, this%dhi, this%backend)
    end subroutine BlochExpOpT_lmultinv

    subroutine BlochExpOpT_rmult(this, arg, t)
        class(BlochExpOpT), intent(in) :: this
        complex(dp), intent(inout), dimension(:,:) :: arg
        integer, intent(in) :: t
        call require_ready(this, size(arg, 2), 'rmult')
        if (this%trivial) return
        call apply_right(this, arg, this%bf, this%dh, this%dh, this%backend)
    end subroutine BlochExpOpT_rmult

    subroutine BlochExpOpT_rmultinv(this, arg, t)
        class(BlochExpOpT), intent(in) :: this
        complex(dp), intent(inout), dimension(:,:) :: arg
        integer, intent(in) :: t
        call require_ready(this, size(arg, 2), 'rmultinv')
        if (this%trivial) return
        call apply_right(this, arg, this%bi, this%dhi, this%dhi, this%backend)
    end subroutine BlochExpOpT_rmultinv

    !> arg <- S arg S^-1 with the half step S = e^{g K/2} e^{g D/2}, so that S^dag S = E.
    subroutine BlochExpOpT_adjointaction(this, arg, t1, t2)
        class(BlochExpOpT), intent(in) :: this
        complex(dp), intent(inout), dimension(:,:) :: arg
        integer, intent(in) :: t1
        integer, optional, intent(in) :: t2
        call require_ready(this, min(size(arg, 1), size(arg, 2)), 'adjointaction')
        if (this%trivial) return
        call apply_left(this, arg, this%bh, this%dh, this%one, this%backend)
        call apply_right(this, arg, this%bhi, this%dhi, this%one, this%backend)
    end subroutine BlochExpOpT_adjointaction

    subroutine BlochExpOpT_dump(this)
        class(BlochExpOpT), intent(in) :: this
        write(*, '(a, 3i6, a, 3i2, a, i2, a, es12.4)') ' BlochExpOpT: L1 L2 Norb', this%L1, this%L2, this%Norb, &
            & '  axes', this%axes, '  backend', this%backend, '  g', this%g
    end subroutine BlochExpOpT_dump

    subroutine BlochExpOpT_dealloc(this)
        class(BlochExpOpT), intent(inout) :: this
#ifdef ALF_MKL_DFTI
        integer :: ip, st
#endif
        if (associated(this%ws)) then
#ifdef ALF_MKL_DFTI
            do ip = 1, this%ws%nplans
                st = DftiFreeDescriptor(this%ws%plans(ip)%h)
            enddo
#endif
            deallocate(this%ws)
        endif
        this%ws => null()
        if (allocated(this%perm)) deallocate(this%perm)
        if (allocated(this%dh)) deallocate(this%dh, this%dhi, this%one)
        if (allocated(this%bf)) deallocate(this%bf, this%bi, this%bh, this%bhi)
        if (allocated(this%tw1p)) deallocate(this%tw1p, this%tw1m, this%tw2p, this%tw2m)
        this%ready = .false.
        this%trivial = .true.
    end subroutine BlochExpOpT_dealloc

end module BlochExpOpT_mod
