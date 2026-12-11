!  Copyright (C) 2016 - 2020 The ALF project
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
!       http://alf.physik.uni-wuerzburg.de .
!
!     - We require the preservation of the above copyright notice and this license in all original files.
!
!     - We prohibit the misrepresentation of the origin of the original source files. To obtain
!       the original source files please visit the homepage http://alf.physik.uni-wuerzburg.de .
!
!     - If you make substantial changes to the program we require you to either consider contributing
!       to the ALF project or to mark your material in a reasonable way as different from the original version.

!--------------------------------------------------------------------
!> @author
!> ALF-project
!>
!> @brief
!> This module computes and stores the exponential of the hopping matrix.  It also provide routines to carry out multiplications  with
!> \f$  e^{ - \Delta \tau  H_t  }   = \prod_{n=1}^{N} e^{ - \Delta \tau_n  H_t(n) }   \f$,
!> \f$  e^{   \Delta \tau  H_t  }   = \prod_{n=N}^{1} e^{   \Delta \tau_n  H_t(n) }   \f$,
!> \f$  e^{ - \Delta \tau  H_t/2  }   = \prod_{n=1}^{N} e^{ - \Delta \tau_n  H_t(n)/2 }   \f$, and
!> \f$  e^{   \Delta \tau  H_t/2  }   = \prod_{n=N}^{1} e^{   \Delta \tau_n  H_t(n)/2 }   \f$.
!> The last equality are important for the symmetric Trotter option. (See variable: Symm in the Hamiltonian module)
!
!>
!--------------------------------------------------------------------


    Module Hop_mod

      Use Hamiltonian_main
      Use Operator_mod
      Use Instrument_mod, only: instrument_on, instrument_env
      Use Random_wrap
      Use DynamicMatrixArray_mod
      Use ContainerElementBase_mod
      Use OpTTypes_mod
      Use OpT_time_dependent_mod
      Use BlochExpOpT_mod
      Use Control
      use iso_fortran_env, only: output_unit, error_unit

      ! Private variables
      Type(DynamicMatrixArray), private, allocatable :: ExpOpT_vec(:) ! for now we have for simplicity for each flavour a vector
      Integer, private, save ::  Ncheck

      ! Wall-clock accounting for the hopping propagator; see Control_hop.
      !
      ! Deliberately *not* sampled, unlike the Green's-function update timer.
      ! There are a handful of applications per time slice against O(Ndim)
      ! accepted updates, and each one propagates a whole Ndim-row matrix, so a
      ! clock read is negligible here where it was not in upgrade_mod. Copying
      ! the sampling machinery would buy nothing and add a stride that could
      ! alias. ALF_HOP_TIMER=0 disables the timing outright, for a run that
      ! wants the counters untouched.
      !
      ! The bracket covers the loop over Op_T and nothing else, so it measures
      ! exactly what a different propagator representation would replace -- a
      ! checkerboard decomposition, or a momentum-space transform. Hop_mod_Symm's
      ! Out = In copy stays outside it, because that copy survives any such
      ! change and charging it here would inflate the share a change can win.
      !
      ! One saved start time, so the bracket must not nest or run concurrently.
      ! Neither happens today: these routines are leaves, and no caller wraps
      ! them in an OpenMP region (the -fopenmp here is for threaded BLAS, which
      ! is inside the bracket rather than around it). A future parallel sweep
      ! would need this per thread.
      Integer, private, save :: hop_timer = -1
      Integer (Kind=Kind(0.d0)), private, save :: hop_c0

      ! ALF_HOP_TRANSFORM, for operators that declared a cell geometry
      ! (Op_set_cell_geometry); every other operator takes the dense elements in
      ! every mode. Values, case-insensitive:
      !   dense  never the Bloch element;
      !   fft    the Bloch element for every such operator (DFTI backend where compiled,
      !          else portable); an operator it refuses stops the run;
      !   auto   (unset or empty) the Bloch element only on DFTI builds and for
      !          Op%N >= hop_transform_min_n, dense otherwise or when refused.
      Integer, parameter, public :: HOP_TRANSFORM_DENSE = 0, HOP_TRANSFORM_FFT = 1, HOP_TRANSFORM_AUTO = 2
      Integer, private, save :: hop_transform_mode = -1
      ! Below this operator dimension the dense multiply is faster, so auto keeps it.
      Integer, parameter, public :: hop_transform_min_n = 128
      ! Selection tally of the current Hop_mod_init, for the info file.
      Integer, private, save :: n_opted = 0, n_bloch = 0, n_dfti = 0, n_portable = 0
      Character (len=256), private, save :: hop_note = ''

      Contains

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> This function serves as a central entry point to collect the 
!> processing that occurs in mapping an OpT input matrix to the internal
!> matrix-like data structure.
!
!> @param ExpOpT_vec[inout] a DynamicMatrixArray structure to which we append new elements.
!> @param op[in] an Operator that describes an OpT hopping matrix.
!
!--------------------------------------------------------------------
        subroutine OpT_postprocess(ExpOpT_vec, op)
            use Operator_mod
            implicit none
            
            Type(DynamicMatrixArray), intent(inout) :: ExpOpT_vec
            Type(Operator), intent(in) :: op
            
            Class(CmplxExpOpT), pointer :: cmplxexp => null()
            Class(RealExpOpT), pointer :: realexp => null()
            Class(OpT_time_dependent), pointer :: time_dependent => null()
            
            if (Op_has_cell_geometry(op)) then
                if (bloch_selected(ExpOpT_vec, op)) return
            endif
            if (op%get_g_t_alloc()) then
                allocate(time_dependent)
                call time_dependent%init(op,symm)
                call ExpOpT_vec%pushback(time_dependent)
            else
                if (Op_is_real(op)) then
                    ! branch for real operators
                        allocate(realexp) ! Yep, this is a manifest memory leak. Using the ptr we can allocate onto the same variable
                        call realexp%init(op)
                        call ExpOpT_vec%pushback(realexp)
                    else
                    ! branch for complex operators
                        allocate(cmplxexp)
                        call cmplxexp%init(op)
                        call ExpOpT_vec%pushback(cmplxexp)
                    endif
            endif
        end subroutine

!--------------------------------------------------------------------
!> @brief
!> For an operator that declared its cell geometry: push a BlochExpOpT and return
!> .true. if ALF_HOP_TRANSFORM and the operator allow it, else return .false. for
!> the dense branches. A refusal under fft stops the run; under auto it is noted.
!--------------------------------------------------------------------
        logical function bloch_selected(ExpOpT_vec, op)
            use runtime_error_mod
            implicit none
            Type(DynamicMatrixArray), intent(inout) :: ExpOpT_vec
            Type(Operator), intent(in) :: op

            Class(BlochExpOpT), pointer :: bloch => null()
            logical :: applicable
            character(len=200) :: reason
            integer :: backend

            bloch_selected = .false.
            n_opted = n_opted + 1
            select case (hop_transform_mode)
            case (HOP_TRANSFORM_FFT)
                backend = BLOCH_BACKEND_AUTO
            case (HOP_TRANSFORM_AUTO)
                if (.not. Hop_mod_auto_candidate(op%N, bloch_dfti_compiled(), reason)) then
                    call note(trim(reason))
                    return
                endif
                ! The portable backend is used only when forced, so ask for DFTI outright.
                backend = BLOCH_BACKEND_DFTI
            case default
                return
            end select

            allocate(bloch)
            call bloch%init(op, op%cell_L1, op%cell_L2, op%cell_Norb, applicable, reason, backend)
            if (.not. applicable) then
                deallocate(bloch)
                if (hop_transform_mode == HOP_TRANSFORM_FFT) then
                    write(error_unit, '(A)') ' Hop_mod_init: ALF_HOP_TRANSFORM=fft, but an operator that declared its '// &
                         & 'cell geometry cannot use the Bloch transform: '//trim(reason)
                    call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
                endif
                call note('refused: '//trim(reason))
                return
            endif
            if (len_trim(reason) > 0) call note(trim(reason))
            call ExpOpT_vec%pushback(bloch)
            n_bloch = n_bloch + 1
            if (bloch%backend == BLOCH_BACKEND_DFTI) then
                n_dfti = n_dfti + 1
            else
                n_portable = n_portable + 1
            endif
            bloch_selected = .true.
        contains
            !> Keeps the first reason only.
            subroutine note(text)
                character(len=*), intent(in) :: text
                if (len_trim(hop_note) == 0) hop_note = text
            end subroutine note
        end function bloch_selected

!--------------------------------------------------------------------
!> @brief
!> Whether auto tries the Bloch element on an opted-in operator of dimension n,
!> given whether DFTI is compiled in; reason says why not.
!--------------------------------------------------------------------
        logical function Hop_mod_auto_candidate(n, dfti, reason)
            implicit none
            integer, intent(in) :: n
            logical, intent(in) :: dfti
            character(len=*), intent(out) :: reason
            reason = ''
            Hop_mod_auto_candidate = .false.
            if (n < hop_transform_min_n) then
                reason = 'operator dimension below the auto threshold'
            elseif (.not. dfti) then
                reason = 'no MKL DFTI backend in this build'
            else
                Hop_mod_auto_candidate = .true.
            endif
        end function Hop_mod_auto_candidate

!--------------------------------------------------------------------
!> @brief
!> ALF_HOP_TRANSFORM as a mode, read once. Unset or empty is auto; any value
!> other than dense, fft or auto (in any case) stops the run.
!--------------------------------------------------------------------
        subroutine hop_transform_read_env()
            use runtime_error_mod
            implicit none
            character(len=32) :: text
            integer :: length, status

            if (hop_transform_mode >= 0) return
            hop_transform_mode = HOP_TRANSFORM_AUTO
            call get_environment_variable("ALF_HOP_TRANSFORM", text, length, status)
            if (status == 1 .or. length == 0) return
            if (status == 0) then
                select case (str_to_lower(trim(adjustl(text(1:length)))))
                case ('dense')
                    hop_transform_mode = HOP_TRANSFORM_DENSE
                case ('fft')
                    hop_transform_mode = HOP_TRANSFORM_FFT
                case ('auto')
                    hop_transform_mode = HOP_TRANSFORM_AUTO
                case default
                    status = -2
                end select
            endif
            if (status /= 0) then
                write(error_unit, '(A)') ' ALF_HOP_TRANSFORM must be one of dense, fft or auto, got "'//trim(text)//'"'
                call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
            endif
        contains
            pure function str_to_lower(t) result(low)
                character(len=*), intent(in) :: t
                character(len=len(t)) :: low
                integer :: i, c
                low = t
                do i = 1, len(t)
                    c = iachar(t(i:i))
                    if (c >= iachar('A') .and. c <= iachar('Z')) low(i:i) = achar(c + 32)
                enddo
            end function str_to_lower
        end subroutine hop_transform_read_env

!--------------------------------------------------------------------
!> @brief
!> Whether Op_T(nc, nf) is propagated by the Bloch element (after Hop_mod_init).
!--------------------------------------------------------------------
        logical function Hop_mod_is_bloch(nc, nf)
            implicit none
            integer, intent(in) :: nc, nf
            class(ContainerElementBase), pointer :: el
            el => ExpOpT_vec(nf)%at(nc)
            select type (el)
            class is (BlochExpOpT)
                Hop_mod_is_bloch = .true.
            class default
                Hop_mod_is_bloch = .false.
            end select
        end function Hop_mod_is_bloch

!> Hand the selection tally to Control for the info file, when any operator opted in.
        subroutine hop_transform_report()
            implicit none
            character(len=32) :: what, source
            if (n_opted == 0) return
            if (n_bloch == 0) then
                what = 'dense'
            elseif (n_portable == 0) then
                what = 'Bloch (DFTI)'
            elseif (n_dfti == 0) then
                what = 'Bloch (portable)'
            else
                what = 'Bloch (DFTI and portable)'
            endif
            select case (hop_transform_mode)
            case (HOP_TRANSFORM_DENSE)
                source = 'ALF_HOP_TRANSFORM=dense'
            case (HOP_TRANSFORM_FFT)
                source = 'ALF_HOP_TRANSFORM=fft'
            case default
                source = 'auto'
            end select
            call Control_set_hop_transform(trim(what), trim(source), n_bloch, n_opted, trim(hop_note))
        end subroutine hop_transform_report
        
      
!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> This functions sets up the exponentiated matrices.
!> We symmetrize the upper part of those matrices.
!
!--------------------------------------------------------------------
        subroutine Hop_mod_init
          use runtime_error_mod
          Implicit none

          Integer :: nc, nf

          Ncheck = size(Op_T,1)
          If ( size(Op_T,2) /= N_FL ) then
             Write(error_unit,*) 'Hop_mod_init: Error in the number of flavors.'
             CALL Terminate_on_error(ERROR_GENERIC,__FILE__,__LINE__)
          Endif

          call hop_transform_read_env()
          n_opted = 0
          n_bloch = 0
          n_dfti = 0
          n_portable = 0
          hop_note = ''

          allocate(ExpOpT_vec(N_FL))

          do nf = 1,N_FL
             call ExpOpT_vec(nf)%init()
             do nc = 1,Ncheck
                call OpT_postprocess(ExpOpT_vec(nf), Op_T(nc, nf))
             enddo
          enddo

          call hop_transform_report()

        end subroutine Hop_mod_init

!--------------------------------------------------------------------
!> @brief
!> Whether the hopping propagator is timed. Off unless ALF_INSTRUMENT is
!> on; ALF_HOP_TIMER=0 then disables it independently.
!--------------------------------------------------------------------
        Logical function hop_timing()
          Implicit none
          if (hop_timer < 0) then
             hop_timer = 0
             if (instrument_on()) hop_timer = instrument_env("ALF_HOP_TIMER", 1, 0)
          endif
          hop_timing = hop_timer > 0
        end function hop_timing

!--------------------------------------------------------------------

        Subroutine hop_tic()
          Implicit none
          if (hop_timing()) call system_clock(hop_c0)
        end Subroutine hop_tic

!--------------------------------------------------------------------
!> @brief
!> Close the bracket opened by hop_tic and book the interval.
!> @details
!> A wrapped counter would add a spurious huge sample; the application is still
!> counted but without a time, exactly as upgrade_mod handles the same case, so
!> the scale-up in Control stays consistent rather than being skewed by one
!> corrupt interval.
!--------------------------------------------------------------------
        Subroutine hop_toc()
          Implicit none
          Integer (Kind=Kind(0.d0)) :: c1, rate
          if (.not. hop_timing()) return
          call system_clock(c1, rate)
          if (c1 >= hop_c0) then
             call Control_hop(.true., dble(c1 - hop_c0)/dble(rate))
          else
             call Control_hop(.false., 0.d0)
          endif
        end Subroutine hop_toc

!--------------------------------------------------------------------

        Subroutine Hop_mod_mmthr(In,nf, t)


          ! InOut:  In = e^{ -dtau T }.IN
          Implicit none

          Complex (Kind=Kind(0.d0)), intent(INOUT)  :: IN(:,:)
          Integer, intent(IN) :: nf, t

          !Local
          Integer :: nc
          class(ContainerElementBase), pointer :: dummy

          call hop_tic()
          do nc =  Ncheck,1,-1
            dummy => ExpOpT_vec(nf)%at(nc)
            call dummy%lmult(In, t)
          Enddo
          call hop_toc()
        end Subroutine Hop_mod_mmthr

        Subroutine Hop_mod_mmthr_m1(In,nf,t)


          ! InOut:  In = e^{  dtau T }.IN
          Implicit none

          Complex (Kind=Kind(0.d0)), intent(INOUT)  :: IN(:,:)
          Integer :: nf
          integer, intent(in) :: t

          !Local
          Integer :: nc
          class(ContainerElementBase), pointer :: dummy

          call hop_tic()
          do nc =  1,Ncheck
            dummy => ExpOpT_vec(nf)%at(nc)
            call dummy%lmultinv(In, t)
          Enddo
          call hop_toc()

        end Subroutine Hop_mod_mmthr_m1

!--------------------------------------------------------------------

        Subroutine Hop_mod_mmthl (In,nf,t)


          ! InOut:  In = IN * e^{ -dtau T }
          Implicit none

          Complex (Kind=Kind(0.d0)), intent(INOUT)  :: IN(:,:)
          Integer :: nf
          integer, intent(in) :: t

          !Local
          Integer :: nc
          class(ContainerElementBase), pointer :: dummy

          call hop_tic()
          do nc = 1, Ncheck
            dummy => ExpOpT_vec(nf)%at(nc)
            call dummy%rmult(In, t)
          Enddo
          call hop_toc()

        end Subroutine Hop_mod_mmthl

!--------------------------------------------------------------------

        Subroutine Hop_mod_mmthlc (In,nf,t)


          ! InOut:  In = IN * e^{ -dtau T }
          Implicit none

          Complex (Kind=Kind(0.d0)), intent(INOUT)  :: IN(:,:)
          Integer :: nf
          integer, intent(in) :: t

          !Local
          Integer :: nc
          class(ContainerElementBase), pointer :: dummy

          call hop_tic()
          do nc =  1, Ncheck
            dummy => ExpOpT_vec(nf)%at(nc)
            call dummy%lmult(In, t)
          Enddo
          call hop_toc()

        end Subroutine Hop_mod_mmthlc

!--------------------------------------------------------------------

        Subroutine Hop_mod_mmthl_m1 (In, nf,t)


          ! InOut:  In = IN * e^{ dtau T }
          Implicit none

          Complex (Kind=Kind(0.d0)), intent(INOUT)  :: IN(:,:)
          Integer :: nf
          integer, intent(in) :: t

          !Local
          Integer :: nc
          class(ContainerElementBase), pointer :: dummy

          call hop_tic()
          do nc =  Ncheck,1,-1
            dummy => ExpOpT_vec(nf)%at(nc)
            call dummy%rmultinv(In, t)
          Enddo
          call hop_toc()

        end Subroutine Hop_mod_mmthl_m1

!!$        Subroutine  Hop_mod_test
!!$
!!$          Implicit none
!!$
!!$          Complex (Kind=Kind(0.d0)) ::  IN(Ndim,Ndim),Out(Ndim,Ndim)
!!$          Complex (Kind=Kind(0.d0)) ::  Test(Ndim,Ndim)
!!$
!!$          Integer :: I,J
!!$
!!$          DO I = 1,Ndim
!!$             DO J = 1,Ndim
!!$                IN(J,I) = cmplx(Ranf(),Ranf())
!!$             ENDDO
!!$          ENDDO
!!$
!!$          !Write(6,*) IN
!!$        end Subroutine Hop_mod_test

!--------------------------------------------------------------------
!> @author
!> ALF-project
!
!> @brief
!> Out = exp(-Delta tau /2 T) In exp( Delta tau /2 T)
!>
!
!--------------------------------------------------------------------
        Subroutine Hop_mod_Symm(Out,In,t1,t2)

          Implicit none
          COMPLEX (Kind=Kind(0.d0)), Dimension(:,:,:), Intent(Out):: Out
          COMPLEX (Kind=Kind(0.d0)), Dimension(:,:,:), Intent(IN):: In
          integer, intent(in) :: t1
          integer, optional, intent(in) :: t2

          Integer :: nf, nc, nf_eff
          class(ContainerElementBase), pointer :: dummy

          Out = In
          Do nf_eff = 1, N_FL_eff !size(In,3)
             nf=Calc_Fl_map(nf_eff)
             call hop_tic()
             do nc =  Ncheck,1,-1
                dummy => ExpOpT_vec(nf)%at(nc)
                call dummy%adjointaction(Out(:, :, nf), t1,t2)
             enddo
             call hop_toc()
          enddo

        End Subroutine Hop_mod_Symm
      end Module Hop_mod
