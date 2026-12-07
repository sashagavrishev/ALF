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

!--------------------------------------------------------------------
!> @brief
!> Opt-in dump of the operators a Hamiltonian sets up, to operators.h5.
!>
!> @details
!> Enabled by the environment variable ALF_OPERATOR_DUMP: a positive integer
!> or "true" (any case) turns it on; unset, empty, 0 or a negative integer
!> leaves it off; any other value stops the run.
!> It lets an external tool rebuild the simulated Hamiltonian, Op_T, Op_V and
!> the trial wave functions, exactly as Ham_set left them. It reads the
!> operators only and draws no random numbers, so the Markov chain is
!> unchanged. Needs an HDF5 build; without one the switch prints a notice.
!>
!> Layout (format_version 1). Indices in names and in P are 1-based, as in
!> the Fortran arrays. A complex array is stored as doubles with a trailing
!> axis of length 2 (real, imaginary), and matrices are written so that a
!> row-major reader (h5py) sees M[i, j] = M(i+1, j+1), no transpose needed.
!>   /                     attributes format_version, Ndim, N_FL, N_SUN,
!>                         Ltrot, Thtrot, Projector, Symm (integers)
!>   /Op_T, /Op_V          attribute N_op = size(Op, 1)
!>   /Op_X/<nf>/<n>        operator Op_X(n, nf); attributes N, Type,
!>                         Flip_protocol (integers), g, alpha (2 doubles)
!>     P                   integer (N)
!>     O                   double (N, N, 2)
!>     g_t                 double (Ltrot, 2), only where g_t is allocated
!>   /WF_L/<nf>, /WF_R/<nf>  only if Projector, and only where WF%P is
!>                         allocated; attribute Degen (double)
!>     P                   double (Ndim, N_part, 2)
!--------------------------------------------------------------------
Module Operator_dump_mod

  Use Operator_mod,     only: Operator
  Use WaveFunction_mod, only: WaveFunction
  Use runtime_error_mod, only: Terminate_on_error, ERROR_GENERIC
  use iso_fortran_env,  only: output_unit, error_unit
#ifdef HDF5
  Use hdf5
  Use h5lt
  Use alf_hdf5,         only: write_attribute
#endif

  Implicit none

  private
  public :: Operator_dump

  Integer, parameter :: DUMP_FORMAT_VERSION = 1

Contains

!--------------------------------------------------------------------
!> @brief
!> Writes operators.h5 if ALF_OPERATOR_DUMP asks for it (see dump_requested).
!>
!> @details
!> Under MPI rank 0 of Group_Comm writes; with TEMPERING each parameter set
!> writes into its own Temp_<igroup> directory, as data.h5 and info do.
!--------------------------------------------------------------------
  Subroutine Operator_dump(Op_V, Op_T, WF_L, WF_R, Ndim, N_FL, N_SUN, Ltrot, Thtrot, &
       &                   Projector, Symm, Group_Comm)
#ifdef MPI
    Use mpi
#endif
    Implicit none
    Type (Operator),     Intent(In) :: Op_V(:,:), Op_T(:,:)
    Type (WaveFunction), allocatable, Intent(In) :: WF_L(:), WF_R(:)
    Integer,             Intent(In) :: Ndim, N_FL, N_SUN, Ltrot, Thtrot, Group_Comm
    Logical,             Intent(In) :: Projector, Symm

    Character (len=64) :: filename
    Integer :: rank_g
#ifdef MPI
    Integer :: ierr
#endif
#ifdef HDF5
    INTEGER(HID_T) :: file_id
    Integer        :: hdferr
#endif
#if defined(MPI) && defined(TEMPERING)
    Integer :: rank_w, size_g
#endif

    if (.not. dump_requested()) return

    rank_g = 0
#ifdef MPI
    call MPI_Comm_rank(Group_Comm, rank_g, ierr)
#endif
    if (rank_g /= 0) return

#if defined(MPI) && defined(TEMPERING)
    call MPI_Comm_rank(MPI_COMM_WORLD, rank_w, ierr)
    call MPI_Comm_size(Group_Comm, size_g, ierr)
    write(filename, '(A,I0,A)') "Temp_", rank_w/size_g, "/operators.h5"
#else
    filename = "operators.h5"
#endif

#ifdef HDF5
    CALL h5open_f(hdferr)
    CALL h5fcreate_f(filename, H5F_ACC_TRUNC_F, file_id, hdferr)
    call write_attribute(file_id, '.', 'format_version', DUMP_FORMAT_VERSION, hdferr)
    call write_attribute(file_id, '.', 'Ndim',      Ndim,      hdferr)
    call write_attribute(file_id, '.', 'N_FL',      N_FL,      hdferr)
    call write_attribute(file_id, '.', 'N_SUN',     N_SUN,     hdferr)
    call write_attribute(file_id, '.', 'Ltrot',     Ltrot,     hdferr)
    call write_attribute(file_id, '.', 'Thtrot',    Thtrot,    hdferr)
    call write_attribute(file_id, '.', 'Projector', Projector, hdferr)
    call write_attribute(file_id, '.', 'Symm',      Symm,      hdferr)

    call dump_op_list(file_id, 'Op_T', Op_T)
    call dump_op_list(file_id, 'Op_V', Op_V)
    if (Projector) then
       call dump_wf_list(file_id, 'WF_L', WF_L)
       call dump_wf_list(file_id, 'WF_R', WF_R)
    endif

    CALL h5fclose_f(file_id, hdferr)
    write(output_unit, '(A,A)') ' ALF_OPERATOR_DUMP: operators written to ', trim(filename)
#else
    write(output_unit, '(A)') ' ALF_OPERATOR_DUMP is set, but this build has no HDF5: no operator dump written.'
#endif

  end Subroutine Operator_dump

!--------------------------------------------------------------------
!> @brief
!> Reads ALF_OPERATOR_DUMP: on for a positive integer or "true", off when
!> unset, empty, 0 or negative. Case and surrounding blanks are ignored;
!> any other value terminates the run rather than silently skip the dump.
!--------------------------------------------------------------------
  Logical function dump_requested()
    Implicit none
    Character (len=32) :: text, raw
    Integer :: length, status, value, ios, i, c, first, last

    dump_requested = .false.
    call get_environment_variable("ALF_OPERATOR_DUMP", text, length, status)
    if (status == -1) then
       ! Longer than text holds: no valid value is that long.
       write(error_unit, '(A)') ' ALF_OPERATOR_DUMP must be an integer (positive: on) or "true", got "' &
            & // text // '..."'
       Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    endif
    if (status /= 0 .or. length == 0) return

    text = adjustl(text(1:length))
    raw  = text
    last = len_trim(text)
    if (last == 0) return
    do i = 1, last
       c = iachar(text(i:i))
       if (c >= iachar('A') .and. c <= iachar('Z')) text(i:i) = achar(c + 32)
    enddo
    if (text(1:last) == 'true') then
       dump_requested = .true.
       return
    endif

    ! An optional sign, then digits only: list-directed input alone would
    ! accept "1 2" or "1,x" as 1.
    first = 1
    if (text(1:1) == '+' .or. text(1:1) == '-') first = 2
    ios = 1
    if (last >= first) then
       if (verify(text(first:last), '0123456789') == 0) read(text(1:last), *, iostat=ios) value
    endif
    if (ios /= 0) then
       write(error_unit, '(A)') ' ALF_OPERATOR_DUMP must be an integer (positive: on) or "true", got "' &
            & // raw(1:last) // '"'
       Call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    endif
    dump_requested = value > 0
  end function dump_requested

#ifdef HDF5
!> One group per flavour, one subgroup per operator, as in the module header.
  Subroutine dump_op_list(file_id, name, Op)
    Implicit none
    INTEGER(HID_T),   Intent(In) :: file_id
    Character(len=*), Intent(In) :: name
    Type (Operator),  Intent(In) :: Op(:,:)

    INTEGER(HID_T)   :: list_id, fl_id, op_id
    INTEGER(HSIZE_T) :: dims(3)
    Integer          :: hdferr, n, nf, i, j, N_op
    Character(len=16) :: label
    Real (Kind=Kind(0.d0)), allocatable :: buf(:,:,:)

    N_op = size(Op, 1)
    call h5gcreate_f(file_id, name, list_id, hdferr)
    call write_attribute(list_id, '.', 'N_op', N_op, hdferr)
    do nf = 1, size(Op, 2)
       write(label, '(I0)') nf
       call h5gcreate_f(list_id, trim(label), fl_id, hdferr)
       do n = 1, N_op
          write(label, '(I0)') n
          call h5gcreate_f(fl_id, trim(label), op_id, hdferr)
          call write_attribute(op_id, '.', 'N',             Op(n,nf)%N,             hdferr)
          call write_attribute(op_id, '.', 'Type',          Op(n,nf)%Type,          hdferr)
          call write_attribute(op_id, '.', 'Flip_protocol', Op(n,nf)%Flip_protocol, hdferr)
          call write_complex_attribute(op_id, 'g',     Op(n,nf)%g)
          call write_complex_attribute(op_id, 'alpha', Op(n,nf)%alpha)

          dims(1) = Op(n,nf)%N
          call h5ltmake_dataset_int_f(op_id, 'P', 1, dims(1:1), Op(n,nf)%P(1:Op(n,nf)%N), hdferr)

          ! buf(:, j, i) = O(i, j): a row-major reader then sees O[i, j] directly.
          allocate(buf(2, Op(n,nf)%N, Op(n,nf)%N))
          do i = 1, Op(n,nf)%N
             do j = 1, Op(n,nf)%N
                buf(1, j, i) = dble (Op(n,nf)%O(i, j))
                buf(2, j, i) = aimag(Op(n,nf)%O(i, j))
             enddo
          enddo
          dims = (/ 2_HSIZE_T, int(Op(n,nf)%N, HSIZE_T), int(Op(n,nf)%N, HSIZE_T) /)
          call h5ltmake_dataset_double_f(op_id, 'O', 3, dims, buf, hdferr)
          deallocate(buf)

          if (allocated(Op(n,nf)%g_t)) call write_complex_vector(op_id, 'g_t', Op(n,nf)%g_t)
          call h5gclose_f(op_id, hdferr)
       enddo
       call h5gclose_f(fl_id, hdferr)
    enddo
    call h5gclose_f(list_id, hdferr)
  end Subroutine dump_op_list

!> One group per flavour holding P and Degen; flavours without P are skipped.
  Subroutine dump_wf_list(file_id, name, WF)
    Implicit none
    INTEGER(HID_T),      Intent(In) :: file_id
    Character(len=*),    Intent(In) :: name
    Type (WaveFunction), allocatable, Intent(In) :: WF(:)

    INTEGER(HID_T)   :: list_id, fl_id
    INTEGER(HSIZE_T) :: dims(3)
    Integer          :: hdferr, nf, i, m
    Character(len=16) :: label
    Real (Kind=Kind(0.d0)), allocatable :: buf(:,:,:)

    call h5gcreate_f(file_id, name, list_id, hdferr)
    if (allocated(WF)) then
       do nf = 1, size(WF)
          if (.not. allocated(WF(nf)%P)) cycle
          write(label, '(I0)') nf
          call h5gcreate_f(list_id, trim(label), fl_id, hdferr)
          call write_attribute(fl_id, '.', 'Degen', WF(nf)%Degen, hdferr)
          allocate(buf(2, size(WF(nf)%P, 2), size(WF(nf)%P, 1)))
          do i = 1, size(WF(nf)%P, 1)
             do m = 1, size(WF(nf)%P, 2)
                buf(1, m, i) = dble (WF(nf)%P(i, m))
                buf(2, m, i) = aimag(WF(nf)%P(i, m))
             enddo
          enddo
          dims = (/ 2_HSIZE_T, int(size(WF(nf)%P, 2), HSIZE_T), int(size(WF(nf)%P, 1), HSIZE_T) /)
          call h5ltmake_dataset_double_f(fl_id, 'P', 3, dims, buf, hdferr)
          deallocate(buf)
          call h5gclose_f(fl_id, hdferr)
       enddo
    endif
    call h5gclose_f(list_id, hdferr)
  end Subroutine dump_wf_list

!> A complex scalar as a 2-element double attribute (real, imaginary).
  Subroutine write_complex_attribute(obj_id, name, z)
    Implicit none
    INTEGER(HID_T),            Intent(In) :: obj_id
    Character(len=*),          Intent(In) :: name
    Complex (Kind=Kind(0.d0)), Intent(In) :: z

    Real (Kind=Kind(0.d0)) :: buf(2)
    Integer :: hdferr

    buf = (/ dble(z), aimag(z) /)
    call h5ltset_attribute_double_f(obj_id, '.', name, buf, 2_SIZE_T, hdferr)
  end Subroutine write_complex_attribute

!> A complex vector as a double dataset of shape (size(z), 2) to a row-major reader.
  Subroutine write_complex_vector(obj_id, name, z)
    Implicit none
    INTEGER(HID_T),            Intent(In) :: obj_id
    Character(len=*),          Intent(In) :: name
    Complex (Kind=Kind(0.d0)), Intent(In) :: z(:)

    Real (Kind=Kind(0.d0)), allocatable :: buf(:,:)
    INTEGER(HSIZE_T) :: dims(2)
    Integer :: hdferr

    allocate(buf(2, size(z)))
    buf(1, :) = dble (z)
    buf(2, :) = aimag(z)
    dims = (/ 2_HSIZE_T, int(size(z), HSIZE_T) /)
    call h5ltmake_dataset_double_f(obj_id, name, 2, dims, buf, hdferr)
    deallocate(buf)
  end Subroutine write_complex_vector
#endif

end Module Operator_dump_mod
