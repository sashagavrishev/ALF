! The shared grammar of the ALF_* environment switches (env_mod).
!
! Without arguments: tables for the pure parsers env_parse_logical,
! env_parse_integer and env_match. With arguments, one reader against the
! environment CMake sets (bad values pass on the message, not the exit code):
!
!   logical <default 0|1> <expected 0|1>        ALF_ENV_TEST_FLAG
!   integer <default> <minimum> <expected>      ALF_ENV_TEST_INT
!   keyword <expected index>                    ALF_ENV_TEST_WORD, alpha/beta/gamma, default 2
!   keyint <expected index> <expected value>    the same, also an integer >= 0
!   instrument <expected 0|1>                   ALF_INSTRUMENT through instrument_on

Program EnvParse

   Use env_mod
   Use Instrument_mod, only: instrument_on

   Implicit None

   Character (Len=5), Parameter :: words(3) = [character(5) :: 'alpha', 'beta', 'gamma']
   Character (Len=64) :: mode
   Integer :: nfail

   nfail = 0
   If (command_argument_count() == 0) Then
      Call tables()
   Else
      Call get_command_argument(1, mode)
      Select Case (trim(mode))
      Case ('logical')
         Call expect_int('env_logical', merge(1, 0, env_logical("ALF_ENV_TEST_FLAG", arg(2) == 1)), arg(3))
      Case ('integer')
         Call expect_int('env_integer', env_integer("ALF_ENV_TEST_INT", arg(2), arg(3)), arg(4))
      Case ('keyword')
         Call expect_int('env_keyword', env_keyword("ALF_ENV_TEST_WORD", words, 2), arg(2))
      Case ('keyint')
         Call keyint()
      Case ('instrument')
         Call expect_int('instrument_on', merge(1, 0, instrument_on()), arg(2))
      Case Default
         Write (*,*) "ERROR: unknown mode ", trim(mode)
         Stop 2
      End Select
   End If

   If (nfail > 0) Then
      Write (*,*) "FAILURES:", nfail
      Stop 2
   End If
   Write (*,*) "SUCCESS"

Contains

   Integer Function arg(i)
      Integer, Intent(In) :: i
      Character (Len=64) :: text
      Call get_command_argument(i, text)
      Read (text, *) arg
   End Function arg

   Subroutine expect_int(label, got, expected)
      Character (Len=*), Intent(In) :: label
      Integer, Intent(In) :: got, expected
      If (got /= expected) Then
         Write (*,*) "ERROR: ", label, " gave", got, " expected", expected
         nfail = nfail + 1
      End If
   End Subroutine expect_int

   Subroutine keyint()
      Integer :: value, index
      value = -1
      index = env_keyword("ALF_ENV_TEST_WORD", words, 2, value, 0)
      Call expect_int('env_keyword index', index, arg(2))
      If (index == 0) Call expect_int('env_keyword value', value, arg(3))
   End Subroutine keyint

   Subroutine tables()
      Call logical_case("0", 0);     Call logical_case(" OFF ", 0); Call logical_case("False", 0)
      Call logical_case("no", 0);    Call logical_case("1", 1);     Call logical_case("On", 1)
      Call logical_case(" TRUE", 1); Call logical_case("yes ", 1)
      Call logical_case("2", -1);    Call logical_case("-1", -1);   Call logical_case("of", -1)
      Call logical_case("0.0", -1);  Call logical_case("", -1);     Call logical_case("1 2", -1)
      Call logical_case("yes please", -1)

      Call integer_ok("0", 0);       Call integer_ok("7", 7);       Call integer_ok(" +7 ", 7)
      Call integer_ok("-12", -12);   Call integer_ok("007", 7);     Call integer_ok("2147483647", huge(0))
      Call integer_bad("");          Call integer_bad("+");         Call integer_bad("-")
      Call integer_bad("1 2");       Call integer_bad("1,x");       Call integer_bad("8x")
      Call integer_bad("1e3");       Call integer_bad("0x10");      Call integer_bad("1.5")
      Call integer_bad("2147483648"); Call integer_bad("1111111111111111111111111111111111111111")
      Call integer_bad("- 1")

      Call match_case("alpha", 1);   Call match_case("Beta", 2);    Call match_case(" GAMMA ", 3)
      Call match_case("alph", 0);    Call match_case("delta", 0);   Call match_case("", 0)
      Call match_case("alpha beta", 0)
   End Subroutine tables

   Subroutine logical_case(text, expected)
      Character (Len=*), Intent(In) :: text
      Integer, Intent(In) :: expected
      Logical :: value, ok
      Integer :: got
      got = -1
      Call env_parse_logical(text, value, ok)
      If (ok) got = merge(1, 0, value)
      If (got /= expected) Then
         Write (*,*) "ERROR: env_parse_logical('", text, "') gave", got, " expected", expected
         nfail = nfail + 1
      End If
   End Subroutine logical_case

   Subroutine integer_ok(text, expected)
      Character (Len=*), Intent(In) :: text
      Integer, Intent(In) :: expected
      Integer :: value
      Logical :: ok
      Call env_parse_integer(text, value, ok)
      If (.not. ok) Then
         Write (*,*) "ERROR: env_parse_integer('", text, "') rejected"
         nfail = nfail + 1
      Else If (value /= expected) Then
         Write (*,*) "ERROR: env_parse_integer('", text, "') gave", value, " expected", expected
         nfail = nfail + 1
      End If
   End Subroutine integer_ok

   Subroutine integer_bad(text)
      Character (Len=*), Intent(In) :: text
      Integer :: value
      Logical :: ok
      Call env_parse_integer(text, value, ok)
      If (ok) Then
         Write (*,*) "ERROR: env_parse_integer('", text, "') accepted as", value
         nfail = nfail + 1
      End If
   End Subroutine integer_bad

   Subroutine match_case(text, expected)
      Character (Len=*), Intent(In) :: text
      Integer, Intent(In) :: expected
      If (env_match(text, words) /= expected) Then
         Write (*,*) "ERROR: env_match('", text, "') gave", env_match(text, words), " expected", expected
         nfail = nfail + 1
      End If
   End Subroutine match_case

End Program EnvParse
