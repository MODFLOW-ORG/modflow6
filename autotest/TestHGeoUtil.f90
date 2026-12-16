module TestHGeoUtil
  use KindModule, only: I4B, DP
  use ConstantsModule, only: DZERO, DONE
  use testdrive, only: check, error_type, new_unittest, test_failed, &
                       to_string, unittest_type
  use MathUtilModule, only: is_close
  use HGeoUtilModule, only: pseudo_skin
  implicit none
  private
  public :: collect_hgeoutil

contains

  subroutine collect_hgeoutil(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)
    testsuite = [ &
                new_unittest("pseudo_skin_full_screen", &
                             test_pseudo_skin_full_screen), &
                new_unittest("pseudo_skin_series", test_pseudo_skin_series), &
                new_unittest("pseudo_skin_symmetry", test_pseudo_skin_symmetry), &
                new_unittest("pseudo_skin_trends", test_pseudo_skin_trends), &
                new_unittest("pseudo_skin_yeh_reynolds", &
                             test_pseudo_skin_yeh_reynolds), &
                new_unittest("pseudo_skin_farokhi_gerami", &
                             test_pseudo_skin_farokhi_gerami), &
                new_unittest("pseudo_skin_guerra_yildiz", &
                             test_pseudo_skin_guerra_yildiz), &
                new_unittest("pseudo_skin_order", test_pseudo_skin_order), &
                new_unittest("pseudo_skin_split", test_pseudo_skin_split) &
                ]
  end subroutine collect_hgeoutil

  !> @brief One-interval pseudo-skin
  !<
  function sp1(hwd, hbd, hpd) result(sp)
    real(DP), intent(in) :: hwd
    real(DP), intent(in) :: hbd
    real(DP), intent(in) :: hpd
    real(DP) :: sp
    real(DP), dimension(1) :: b, p, s, q
    b(1) = hbd
    p(1) = hpd
    s(1) = DZERO
    call pseudo_skin(hwd, b, p, s, sp, q)
  end function sp1

  !> @brief A screen that fills the layer has no pseudo-skin
  !<
  subroutine test_pseudo_skin_full_screen(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: sp
    sp = sp1(1000.0_DP, DZERO, DONE)
    call check(error, abs(sp) < 1.0e-10_DP, 'sp = '//to_string(sp))
  end subroutine test_pseudo_skin_full_screen

  !> @brief One interval against the series summed to 4e7 terms outside
  !! MODFLOW, within the 1e-6 truncation bound
  !<
  subroutine test_pseudo_skin_series(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: hwd(4) = [50.0_DP, 1000.0_DP, 50000.0_DP, 5.0_DP]
    real(DP), parameter :: hbd(4) = [0.9_DP, 0.9_DP, 0.9_DP, 0.4_DP]
    real(DP), parameter :: hpd(4) = [0.1_DP, 0.1_DP, 0.1_DP, 0.2_DP]
    real(DP), parameter :: ref(4) = [17.0652884126_DP, 42.3067889118_DP, &
                                     77.4101997625_DP, 1.5910975094_DP]
    real(DP) :: sp
    integer(I4B) :: i
    do i = 1, size(hwd)
      sp = sp1(hwd(i), hbd(i), hpd(i))
      call check(error, abs(sp - ref(i)) < 1.0e-6_DP, &
                 'hwd '//to_string(hwd(i))//': '//to_string(sp))
      if (allocated(error)) return
    end do
  end subroutine test_pseudo_skin_series

  !> @brief A screen at the top and one at the bottom have the same pseudo-skin
  !<
  subroutine test_pseudo_skin_symmetry(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: top, bot
    top = sp1(500.0_DP, 0.8_DP, 0.2_DP)
    bot = sp1(500.0_DP, DZERO, 0.2_DP)
    call check(error, is_close(top, bot, rtol=1.0e-12_DP), &
               to_string(top)//' /= '//to_string(bot))
  end subroutine test_pseudo_skin_symmetry

  !> @brief The pseudo-skin falls as the open fraction rises, and rises with
  !! hwd (as kz / kh falls)
  !<
  subroutine test_pseudo_skin_trends(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: fracs(5) = [0.1_DP, 0.2_DP, 0.3_DP, 0.5_DP, 0.7_DP]
    real(DP), parameter :: hwds(3) = [100.0_DP, 1000.0_DP, 10000.0_DP]
    real(DP) :: last, sp
    integer(I4B) :: i
    last = huge(DONE)
    do i = 1, size(fracs)
      sp = sp1(1000.0_DP, DONE - fracs(i), fracs(i))
      call check(error, sp < last, 'open fraction '//to_string(fracs(i)))
      if (allocated(error)) return
      last = sp
    end do
    last = DZERO
    do i = 1, size(hwds)
      sp = sp1(hwds(i), 0.9_DP, 0.1_DP)
      call check(error, sp > last, 'hwd '//to_string(hwds(i)))
      if (allocated(error)) return
      last = sp
    end do
  end subroutine test_pseudo_skin_trends

  !> @brief Yeh and Reynolds (1989), Table 1: open fraction 0.1 at the top.
  !! Their finite-difference model has one head on the screen; the series
  !! averages the head over a uniform-flux screen, so it is 0.29 to 0.87
  !! higher.
  !<
  subroutine test_pseudo_skin_yeh_reynolds(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: hds(10) = [ &
                           50.0_DP, 100.0_DP, 250.0_DP, 500.0_DP, 1000.0_DP, &
                           2500.0_DP, 5000.0_DP, 10000.0_DP, 25000.0_DP, &
                           50000.0_DP]
    real(DP), parameter :: sn(10) = [ &
                           16.406_DP, 21.649_DP, 29.268_DP, 35.337_DP, &
                           41.541_DP, 49.837_DP, 56.135_DP, 62.432_DP, &
                           70.755_DP, 77.114_DP]
    real(DP) :: d
    integer(I4B) :: i
    do i = 1, size(hds)
      d = sp1(hds(i), 0.9_DP, 0.1_DP) - sn(i)
      call check(error, d > 0.29_DP .and. d < 0.87_DP, &
                 'hd '//to_string(hds(i))//': difference '//to_string(d))
      if (allocated(error)) return
    end do
  end subroutine test_pseudo_skin_yeh_reynolds

  !> @brief Farokhi and Gerami (2012), Table 5, ECLIPSE column, within
  !! 2 percent; cases 7 and 9 open at the top, 8 and 10 centered, 9 and 10
  !! with kz / kh = 0.1
  !<
  subroutine test_pseudo_skin_farokhi_gerami(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: fracs(5) = [0.1_DP, 0.2_DP, 0.3_DP, 0.4_DP, 0.5_DP]
    ! -- ECLIPSE pseudo-skin by case (columns) and open fraction (rows)
    real(DP), parameter :: ecl(5, 4) = reshape([ &
                                               28.38_DP, 14.52_DP, 9.01_DP, &
                                               5.97_DP, 4.03_DP, &
                                               22.9_DP, 11.92_DP, 7.47_DP, &
                                               4.98_DP, 3.39_DP, &
                                               38.67_DP, 19.12_DP, 11.73_DP, &
                                               7.75_DP, 5.24_DP, &
                                               32.81_DP, 16.46_DP, 10.13_DP, &
                                               6.72_DP, 4.55_DP], [5, 4])
    real(DP) :: hwd, hbd, sp
    integer(I4B) :: i, k
    do k = 1, 4
      hwd = 75.0_DP / 0.35_DP
      if (k > 2) hwd = hwd * sqrt(10.0_DP)
      do i = 1, size(fracs)
        if (k == 1 .or. k == 3) then
          hbd = DONE - fracs(i)
        else
          hbd = 0.5_DP * (DONE - fracs(i))
        end if
        sp = sp1(hwd, hbd, fracs(i))
        call check(error, is_close(sp, ecl(i, k), rtol=0.02_DP), &
                   'case '//to_string(k + 6)//', open fraction '// &
                   to_string(fracs(i))//': '//to_string(sp))
        if (allocated(error)) return
      end do
    end do
  end subroutine test_pseudo_skin_farokhi_gerami

  !> @brief Guerra and Yildiz (2004), Table 1, 2D analytical column: three
  !! intervals, without and with interval skins
  !<
  subroutine test_pseudo_skin_guerra_yildiz(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: hwd = 100.0_DP / 0.25_DP
    real(DP), parameter :: hbd(3) = [0.1_DP, 0.5_DP, 0.95_DP]
    real(DP), parameter :: hpd(3) = [0.1_DP, 0.3_DP, 0.05_DP]
    real(DP), parameter :: sd(3, 2) = reshape([ &
                                              0.0_DP, 0.0_DP, 0.0_DP, &
                                              6.0_DP, 4.0_DP, 0.0_DP], [3, 2])
    real(DP), parameter :: st(2) = [3.849_DP, 11.443_DP]
    real(DP), parameter :: qref(3, 2) = reshape([ &
                                                0.259_DP, 0.619_DP, 0.122_DP, &
                                                0.175_DP, 0.590_DP, 0.235_DP], &
                                                [3, 2])
    real(DP), dimension(3) :: s, q
    real(DP) :: sp, total
    integer(I4B) :: i, k
    do k = 1, 2
      do i = 1, 3
        s(i) = sd(i, k)
      end do
      call pseudo_skin(hwd, hbd, hpd, s, sp, q)
      ! -- total skin, eqs. A-33 and A-35
      total = sp
      do i = 1, 3
        total = total + q(i) * s(i) / 0.45_DP
      end do
      call check(error, abs(total - st(k)) < 1.0e-3_DP, &
                 'total skin '//to_string(total))
      if (allocated(error)) return
      do i = 1, 3
        call check(error, abs(q(i) - qref(i, k)) < 1.0e-3_DP, &
                   'q('//to_string(i)//') = '//to_string(q(i)))
        if (allocated(error)) return
      end do
    end do
  end subroutine test_pseudo_skin_guerra_yildiz

  !> @brief The order of the intervals does not change the pseudo-skin
  !<
  subroutine test_pseudo_skin_order(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: hwd = 400.0_DP
    real(DP), parameter :: hbd(3) = [0.1_DP, 0.5_DP, 0.95_DP]
    real(DP), parameter :: hpd(3) = [0.1_DP, 0.3_DP, 0.05_DP]
    real(DP), parameter :: sd(3) = [6.0_DP, 4.0_DP, 0.0_DP]
    real(DP), parameter :: hbr(3) = [0.95_DP, 0.5_DP, 0.1_DP]
    real(DP), parameter :: hpr(3) = [0.05_DP, 0.3_DP, 0.1_DP]
    real(DP), parameter :: sdr(3) = [0.0_DP, 4.0_DP, 6.0_DP]
    real(DP), dimension(3) :: q, qr
    real(DP) :: sp, spr
    integer(I4B) :: i
    call pseudo_skin(hwd, hbd, hpd, sd, sp, q)
    call pseudo_skin(hwd, hbr, hpr, sdr, spr, qr)
    call check(error, is_close(sp, spr, rtol=1.0e-12_DP), &
               to_string(sp)//' /= '//to_string(spr))
    if (allocated(error)) return
    do i = 1, 3
      call check(error, is_close(q(i), qr(4 - i), rtol=1.0e-12_DP))
      if (allocated(error)) return
    end do
  end subroutine test_pseudo_skin_order

  !> @brief A screen split into two touching intervals has a lower pseudo-skin
  !! than one interval, and moves toward Yeh and Reynolds (1989), Table 1
  !<
  subroutine test_pseudo_skin_split(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: hwd = 1000.0_DP
    real(DP), parameter :: hbd(2) = [0.95_DP, 0.9_DP]
    real(DP), parameter :: hpd(2) = [0.05_DP, 0.05_DP]
    real(DP), parameter :: sd(2) = [DZERO, DZERO]
    real(DP), parameter :: sn = 41.541_DP
    real(DP), dimension(2) :: q
    real(DP) :: one, two
    one = sp1(hwd, 0.9_DP, 0.1_DP)
    call pseudo_skin(hwd, hbd, hpd, sd, two, q)
    call check(error, two < one .and. two > sn, &
               'one '//to_string(one)//', two '//to_string(two))
    if (allocated(error)) return
    ! -- the lower interval, nearer the middle of the layer, takes more flow
    call check(error, is_close(q(1) + q(2), DONE, rtol=1.0e-12_DP) .and. &
               q(2) > q(1))
  end subroutine test_pseudo_skin_split

end module TestHGeoUtil
