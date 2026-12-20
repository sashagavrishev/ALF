!  Copyright (C) 2016 - 2026 The ALF project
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
!> One switch for this fork's measurement instrumentation.
!>
!> @details
!> The timers and counters exist to measure F and F_hop for the delayed
!> update; they are provenance, not physics. ALF_INSTRUMENT gates all of
!> them, so a stock build writes nothing extra to info.
!>
!> Two levels, deliberately: the environment variable governs cost and
!> output, the ALF_INSTRUMENT *macro* governs bitwise identity. Only the
!> preprocessor can remove the near-tie hoist from the accept/reject line
!> in upgrade_mod, which a runtime test cannot.
!--------------------------------------------------------------------
Module Instrument_mod

  use env_mod, only: env_logical

  Implicit none

  private
  public :: instrument_on

  ! -1 until first read; 0/1 thereafter.
  Integer, private, save :: master = -1

Contains

!--------------------------------------------------------------------
!> @brief
!> Whether the instrumentation is enabled. Reads ALF_INSTRUMENT, a boolean
!> (default off), once.
!--------------------------------------------------------------------
  Logical function instrument_on()
    Implicit none

    if (master < 0) then
       master = 0
       if (env_logical("ALF_INSTRUMENT", .false.)) master = 1
    endif
    instrument_on = master > 0

  end function instrument_on

end Module Instrument_mod
