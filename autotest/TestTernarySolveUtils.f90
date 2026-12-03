module TestTernarySolveUtils
  use KindModule, only: I4B, DP
  use ConstantsModule, only: DZERO, DONE
  use testdrive, only: check, error_type, new_unittest, test_failed, &
                       to_string, unittest_type
  use TernarySolveUtils, only: canonical, traverse_triangle, step_analytical
  implicit none
  private
  public :: collect_ternarysolveutils

  real(DP), parameter :: V = 0.5_DP !< velocity scale
  real(DP), parameter :: ALPSTART = 0.3_DP, BETSTART = 0.6_DP !< start point
  real(DP), parameter :: ATOL = 1e-13_DP !< absolute tolerance
  !> gradients relative to V, around and above the scale of roundoff
  real(DP), parameter :: RS(6) = [1e-12_DP, 1e-10_DP, 2e-10_DP, &
                                  5e-10_DP, 1e-8_DP, 1e-6_DP]

contains

  subroutine collect_ternarysolveutils(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)
    testsuite = [ &
                new_unittest("small_gradients_equal", &
                             test_small_gradients_equal), &
                new_unittest("small_gradients_unequal", &
                             test_small_gradients_unequal), &
                new_unittest("small_gradients_waa_zero", &
                             test_small_gradients_waa_zero), &
                new_unittest("small_gradients_wbb_zero", &
                             test_small_gradients_wbb_zero), &
                new_unittest("large_gradients", test_large_gradients) &
                ]
  end subroutine collect_ternarysolveutils

  !> @brief Check the exit and a midway point against a Taylor expansion.
  !!
  !! The canonical triangle has vertices (0, 0), (1, 0) and (0, 1), so
  !! canonical and physical coordinates coincide. The velocity at vertex 0
  !! is (V, -V), and the gradients are (ga, gb, gab) * r * V. The particle
  !! starts at (ALPSTART, BETSTART) and leaves through face 0 (beta = 0). For small
  !! gradients the third-order Taylor expansion of the solution is exact
  !! to roundoff, so the solution should match it to ATOL.
  !<
  subroutine check_small_gradients(error, ga, gb, gab)
    type(error_type), allocatable, intent(out) :: error
    real(DP), intent(in) :: ga, gb, gab
    real(DP) :: r, waa, wbb, wab
    real(DP) :: rxx, rxy, ryx, ryy, sxx, sxy, syy
    real(DP) :: alp0, bet0, alp1, bet1, alp2, bet2, alpi, beti
    real(DP) :: texit, alpexit, betexit, alp, bet, aref, bref, tref
    integer(I4B) :: i, itrifaceexit

    do i = 1, size(RS)
      r = RS(i)
      waa = ga * r * V
      wbb = gb * r * V
      wab = gab * r * V
      call canonical(DZERO, DZERO, DONE, DZERO, DZERO, DONE, &
                     V, -V, V + waa, -V, V + wab, -V + wbb, &
                     ALPSTART, BETSTART, rxx, rxy, ryx, ryy, sxx, sxy, syy, &
                     alp0, bet0, alp1, bet1, alp2, bet2, alpi, beti)
      call traverse_triangle(1, 1e-12_DP, texit, alpexit, betexit, &
                             999, itrifaceexit, &
                             alp1, bet1, alp2, bet2, alpi, beti)
      tref = taylor_exit_time(waa, wbb, wab)
      call taylor(tref, waa, wbb, wab, aref, bref)
      call check(error, itrifaceexit == 1, &
                 "r = "//to_string(r)//": exit face "// &
                 to_string(itrifaceexit))
      if (allocated(error)) return
      call check(error, abs(texit - tref) < ATOL, &
                 "r = "//to_string(r)//": exit time error "// &
                 to_string(texit - tref))
      if (allocated(error)) return
      call check(error, abs(alpexit - aref) < ATOL, &
                 "r = "//to_string(r)//": exit alpha error "// &
                 to_string(alpexit - aref))
      if (allocated(error)) return

      call step_analytical(0.5_DP * tref, alp, bet)
      call taylor(0.5_DP * tref, waa, wbb, wab, aref, bref)
      call check(error, abs(alp - aref) < ATOL, &
                 "r = "//to_string(r)//": alpha error "// &
                 to_string(alp - aref))
      if (allocated(error)) return
      call check(error, abs(bet - bref) < ATOL, &
                 "r = "//to_string(r)//": beta error "// &
                 to_string(bet - bref))
      if (allocated(error)) return
    end do
  end subroutine check_small_gradients

  !> @brief Third-order Taylor expansion of alpha and beta about t = 0
  subroutine taylor(t, waa, wbb, wab, alp, bet)
    real(DP), intent(in) :: t, waa, wbb, wab
    real(DP), intent(out) :: alp, bet
    real(DP) :: ua, ub, a2, a3

    ua = V + waa * ALPSTART + wab * BETSTART
    ub = -V + wbb * BETSTART
    a2 = waa * ua + wab * ub
    a3 = waa * a2 + wab * wbb * ub
    alp = ALPSTART + t * (ua + t * (a2 / 2 + t * a3 / 6))
    bet = BETSTART + t * ub * (DONE + t * (wbb / 2 + t * wbb * wbb / 6))
  end subroutine taylor

  !> @brief Time at which the Taylor expansion of beta reaches 0
  function taylor_exit_time(waa, wbb, wab) result(t)
    real(DP), intent(in) :: waa, wbb, wab
    real(DP) :: t, alp, bet, ub
    integer(I4B) :: k

    ub = -V + wbb * BETSTART
    t = -BETSTART / ub
    do k = 1, 10
      call taylor(t, waa, wbb, wab, alp, bet)
      t = t - bet / (ub * (DONE + t * (wbb + t * wbb * wbb / 2)))
    end do
  end function taylor_exit_time

  subroutine test_small_gradients_equal(error)
    type(error_type), allocatable, intent(out) :: error
    call check_small_gradients(error, DONE, DONE, DONE)
  end subroutine test_small_gradients_equal

  subroutine test_small_gradients_unequal(error)
    type(error_type), allocatable, intent(out) :: error
    call check_small_gradients(error, 0.5_DP, DONE, DONE)
  end subroutine test_small_gradients_unequal

  subroutine test_small_gradients_waa_zero(error)
    type(error_type), allocatable, intent(out) :: error
    call check_small_gradients(error, DZERO, DONE, DONE)
  end subroutine test_small_gradients_waa_zero

  subroutine test_small_gradients_wbb_zero(error)
    type(error_type), allocatable, intent(out) :: error
    call check_small_gradients(error, DONE, DZERO, DONE)
  end subroutine test_small_gradients_wbb_zero

  !> @brief Check positions against the exponential closed forms.
  !!
  !! With gradients of order 1 the closed forms in exponentials are
  !! accurate, and give independent reference values. The gradient pairs
  !! and times cover arguments w*t from small to several units, of both
  !! signs, equal and unequal.
  !<
  subroutine test_large_gradients(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: WAB = 2.0_DP
    real(DP), parameter :: GS(2, 6) = reshape([ &
                                              -10.0_DP, 10.0_DP, &
                                              8.0_DP, 8.5_DP, &
                                              -6.0_DP, -6.0_DP, &
                                              3.0_DP, 3.0_DP, &
                                              3.0_DP, -2.0_DP, &
                                              -9.0_DP, -8.7_DP], [2, 6])
    real(DP), parameter :: TS(3) = [0.05_DP, 0.2_DP, 0.5_DP]
    real(DP) :: waa, wbb, c1, c2, acoef, bcoef, afact, bfact, e
    real(DP) :: rxx, rxy, ryx, ryy, sxx, sxy, syy
    real(DP) :: alp0, bet0, alp1, bet1, alp2, bet2, alpi, beti
    real(DP) :: texit, alpexit, betexit, alp, bet, aref, bref, t
    integer(I4B) :: i, j, itrifaceexit

    c1 = V
    c2 = -V
    do i = 1, size(GS, 2)
      waa = GS(1, i)
      wbb = GS(2, i)
      call canonical(DZERO, DZERO, DONE, DZERO, DZERO, DONE, &
                     c1, c2, c1 + waa, c2, c1 + WAB, c2 + wbb, &
                     ALPSTART, BETSTART, rxx, rxy, ryx, ryy, sxx, sxy, syy, &
                     alp0, bet0, alp1, bet1, alp2, bet2, alpi, beti)
      call traverse_triangle(1, 1e-12_DP, texit, alpexit, betexit, &
                             999, itrifaceexit, &
                             alp1, bet1, alp2, bet2, alpi, beti)
      acoef = c1 - WAB / wbb * c2
      bcoef = WAB / wbb * c2 + WAB * BETSTART
      afact = acoef / waa
      do j = 1, size(TS)
        t = TS(j)
        bref = -c2 / wbb + (BETSTART + c2 / wbb) * exp(wbb * t)
        if (waa == wbb) then
          aref = -afact + (ALPSTART + afact + bcoef * t) * exp(waa * t)
        else
          bfact = bcoef / (wbb - waa)
          aref = -afact + (ALPSTART + afact - bfact) * exp(waa * t) &
                 + bfact * exp(wbb * t)
        end if
        call step_analytical(t, alp, bet)
        e = 1e-12_DP * max(DONE, abs(aref), abs(bref))
        call check(error, abs(alp - aref) < e .and. abs(bet - bref) < e, &
                   "waa = "//to_string(waa)//", wbb = "//to_string(wbb)// &
                   ", t = "//to_string(t)//": alpha error "// &
                   to_string(alp - aref)//", beta error "// &
                   to_string(bet - bref))
        if (allocated(error)) return
      end do
    end do
  end subroutine test_large_gradients

end module TestTernarySolveUtils
