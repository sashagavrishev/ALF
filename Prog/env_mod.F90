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
!> Readers for the ALF_* runtime switches, sharing one grammar.
!>
!> @details
!> A value is compared with its surrounding blanks removed and in lower case;
!> unset or blank means the default. A boolean is one of 0/off/false/no or
!> 1/on/true/yes; an integer is an optional sign and decimal digits within the
!> default integer range; a keyword is one of a fixed list. Any other value,
!> or one longer than ENV_LEN characters, terminates the run with a message
!> naming the variable. The readers keep no state and draw no random numbers;
!> callers cache the result where they read it often.
!--------------------------------------------------------------------
Module env_mod

  use runtime_error_mod
  use iso_fortran_env, only: error_unit, int64

  Implicit none

  private
  public :: ENV_LEN, env_logical, env_integer, env_keyword, &
       &    env_parse_logical, env_parse_integer, env_match

  Integer, parameter :: ENV_LEN = 64

Contains

!> The variable as a boolean, default when unset or blank.
  Logical function env_logical(name, default)
    Implicit none
    Character (len=*), Intent(In) :: name
    Logical,           Intent(In) :: default
    Character (len=ENV_LEN) :: raw, word
    Logical :: ok

    env_logical = default
    if (.not. env_get(name, raw, word)) return
    call env_parse_logical(word, env_logical, ok)
    if (.not. ok) call env_bad(name, 'one of 0/off/false/no or 1/on/true/yes', raw)
  end function env_logical

!> The variable as an integer >= minimum, default when unset or blank.
  Integer function env_integer(name, default, minimum)
    Implicit none
    Character (len=*), Intent(In) :: name
    Integer,           Intent(In) :: default, minimum
    Character (len=ENV_LEN) :: raw, word, bound
    Logical :: ok

    env_integer = default
    if (.not. env_get(name, raw, word)) return
    call env_parse_integer(word, env_integer, ok)
    if (ok .and. env_integer >= minimum) return
    write(bound, '(I0)') minimum
    call env_bad(name, 'an integer >= ' // trim(bound), raw)
  end function env_integer

!> The variable as the 1-based index of one of keywords (lower case), default
!> when unset or blank. Given value and minimum, an integer >= minimum is also
!> accepted: the result is then 0 and value holds it.
  Integer function env_keyword(name, keywords, default, value, minimum)
    Implicit none
    Character (len=*), Intent(In)            :: name
    Character (len=*), Intent(In)            :: keywords(:)
    Integer,           Intent(In)            :: default
    Integer,           Intent(Out), Optional :: value
    Integer,           Intent(In),  Optional :: minimum
    Character (len=ENV_LEN) :: raw, word, bound
    Character (len=:), allocatable :: expected
    Integer :: i, number
    Logical :: ok

    env_keyword = default
    if (.not. env_get(name, raw, word)) return
    env_keyword = env_match(word, keywords)
    if (env_keyword > 0) return
    if (present(value) .and. present(minimum)) then
       call env_parse_integer(word, number, ok)
       if (ok .and. number >= minimum) then
          value = number
          return
       endif
    endif

    expected = trim(keywords(1))
    do i = 2, size(keywords)
       if (i == size(keywords)) then
          expected = expected // ' or ' // trim(keywords(i))
       else
          expected = expected // ', ' // trim(keywords(i))
       endif
    enddo
    if (size(keywords) > 1) expected = 'one of ' // expected
    if (present(value) .and. present(minimum)) then
       write(bound, '(I0)') minimum
       expected = expected // ', or an integer >= ' // trim(bound)
    endif
    call env_bad(name, expected, raw)
  end function env_keyword

!> ok when text is a boolean word, and value which; case and blanks are ignored.
  Pure Subroutine env_parse_logical(text, value, ok)
    Implicit none
    Character (len=*), Intent(In)  :: text
    Logical,           Intent(Out) :: value, ok

    value = .false.
    ok    = .true.
    select case (lower(text))
    case ('0', 'off', 'false', 'no')
       value = .false.
    case ('1', 'on', 'true', 'yes')
       value = .true.
    case default
       ok = .false.
    end select
  end Subroutine env_parse_logical

!> ok when text is an optional sign and decimal digits within the default
!> integer range, and value its value; surrounding blanks are ignored.
  Pure Subroutine env_parse_integer(text, value, ok)
    Implicit none
    Character (len=*), Intent(In)  :: text
    Integer,           Intent(Out) :: value
    Logical,           Intent(Out) :: ok
    Character (len=len(text)) :: word
    Integer (kind=int64) :: acc
    Integer :: first, last, i

    value = 0
    ok    = .false.
    word  = adjustl(text)
    last  = len_trim(word)
    first = 1
    if (last == 0) return
    if (word(1:1) == '+' .or. word(1:1) == '-') first = 2
    if (last < first) return
    if (verify(word(first:last), '0123456789') /= 0) return
    acc = 0
    do i = first, last
       acc = 10_int64*acc + int(iachar(word(i:i)) - iachar('0'), int64)
       if (acc > int(huge(0), int64)) return
    enddo
    if (word(1:1) == '-') acc = -acc
    value = int(acc)
    ok    = .true.
  end Subroutine env_parse_integer

!> The 1-based index of text among keywords (lower case), 0 if none; case and
!> blanks are ignored.
  Pure Integer function env_match(text, keywords)
    Implicit none
    Character (len=*), Intent(In) :: text
    Character (len=*), Intent(In) :: keywords(:)
    Integer :: i

    env_match = 0
    do i = 1, size(keywords)
       if (lower(text) == trim(keywords(i))) then
          env_match = i
          return
       endif
    enddo
  end function env_match

!> Reads name: raw is the value without surrounding blanks, word the same in
!> lower case. False when unset or blank; a value too long terminates.
  Logical function env_get(name, raw, word)
    Implicit none
    Character (len=*),       Intent(In)  :: name
    Character (len=ENV_LEN), Intent(Out) :: raw, word
    Character (len=ENV_LEN) :: text
    Integer :: length, status

    raw  = ''
    word = ''
    call get_environment_variable(name, text, length, status, .false.)
    if (status == -1) then
       write(error_unit, '(A,I0,A)') ' ' // name // ' must be at most ', ENV_LEN, ' characters'
       call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
    endif
    env_get = .false.
    if (status /= 0 .or. length == 0) return
    raw  = adjustl(text)
    word = lower(raw)
    env_get = len_trim(word) > 0
  end function env_get

  Subroutine env_bad(name, expected, raw)
    Implicit none
    Character (len=*), Intent(In) :: name, expected, raw

    write(error_unit, '(A)') ' ' // name // ' must be ' // expected // ', got "' // trim(raw) // '"'
    call Terminate_on_error(ERROR_GENERIC, __FILE__, __LINE__)
  end Subroutine env_bad

!> text without surrounding blanks, in lower case.
  Pure Function lower(text) result(low)
    Implicit none
    Character (len=*), Intent(In) :: text
    Character (len=len_trim(adjustl(text))) :: low
    Integer :: i, c

    low = adjustl(text)
    do i = 1, len(low)
       c = iachar(low(i:i))
       if (c >= iachar('A') .and. c <= iachar('Z')) low(i:i) = achar(c + 32)
    enddo
  end Function lower

end Module env_mod
