module TestMawConductance
  use KindModule, only: I4B, DP
  use ConstantsModule, only: DPI, DTWOPI
  use testdrive, only: check, error_type, new_unittest, test_failed, &
                       to_string, unittest_type
  use MathUtilModule, only: is_close
  use MawModule, only: maw_effective_radius, maw_thiem_term, &
                       maw_transmissivity_contrast, maw_skin_term, &
                       maw_mean_conductance, maw_partial_penetration_term, &
                       maw_pseudo_skin, maw_skin_radius_limit
  use HGeoUtilModule, only: pseudo_skin
  implicit none
  private
  public :: collect_mawconductance

  ! -- a 10 by 10 cell, 10 thick, with K11 = 10 and K22 = 1, a well of radius
  !    0.1, a skin of radius 0.3 and K 0.5, and a screen 4 thick
  real(DP), parameter :: area = 100.0_DP
  real(DP), parameter :: thick = 10.0_DP
  real(DP), parameter :: k11 = 10.0_DP
  real(DP), parameter :: k22 = 1.0_DP
  real(DP), parameter :: radius = 0.1_DP
  real(DP), parameter :: sradius = 0.3_DP
  real(DP), parameter :: hks = 0.5_DP
  real(DP), parameter :: thickw = 4.0_DP
  real(DP), parameter :: rtol = 1.0e-14_DP

contains

  subroutine collect_mawconductance(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)
    testsuite = [ &
                new_unittest("effective_radius", test_effective_radius), &
                new_unittest("thiem_term", test_thiem_term), &
                new_unittest("skin_term", test_skin_term), &
                new_unittest("screen_skin", test_screen_skin), &
                new_unittest("skin_radius_limit", test_skin_radius_limit), &
                new_unittest("mean_conductance", test_mean_conductance), &
                new_unittest("partial_penetration", test_partial_penetration) &
                ]
  end subroutine collect_mawconductance

  !> @brief sqrt(area / (8 pi)), and Peaceman's form for isotropic and
  !! anisotropic K
  !<
  subroutine test_effective_radius(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: re

    re = maw_effective_radius(k11, k22, thick, area, .false.)
    call check(error, is_close(re, sqrt(area / (8.0_DP * DPI)), rtol=rtol), &
               'simple '//to_string(re))
    if (allocated(error)) return

    ! -- isotropic: 0.28 sqrt(2) dx / 2
    re = maw_effective_radius(k11, k11, thick, area, .true.)
    call check(error, is_close(re, 1.9798989873223334_DP, rtol=rtol), &
               'isotropic '//to_string(re))
    if (allocated(error)) return

    ! -- anisotropic: 0.28 sqrt((r dx)**2 + (dx / r)**2) / (r + 1 / r), with
    !    r = (k22 / k11)**(1/4)
    re = maw_effective_radius(k11, k22, thick, area, .true.)
    call check(error, is_close(re, 2.231122037307681_DP, rtol=rtol), &
               'anisotropic '//to_string(re))
  end subroutine test_effective_radius

  !> @brief ln(re / rw) / (2 pi T)
  !<
  subroutine test_thiem_term(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: lc
    lc = maw_thiem_term(1.9798989873223334_DP, radius, DTWOPI * 10.0_DP * 5.0_DP)
    call check(error, is_close(lc, 0.009503558382986572_DP, rtol=rtol), &
               to_string(lc))
  end subroutine test_thiem_term

  !> @brief Transmissivity contrast and (Tcontrast - 1) ln(rs / rw) / (2 pi T)
  !<
  subroutine test_skin_term(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: tc, lc, t2pi

    tc = maw_transmissivity_contrast(sqrt(k11 * k22), thick, hks, thickw)
    call check(error, is_close(tc, 15.811388300841898_DP, rtol=rtol), &
               'contrast '//to_string(tc))
    if (allocated(error)) return

    t2pi = DTWOPI * thick * sqrt(k11 * k22)
    lc = maw_skin_term(tc, sradius, radius, t2pi)
    call check(error, is_close(lc, 0.08189555905181761_DP, rtol=rtol), &
               'skin '//to_string(lc))
    if (allocated(error)) return

    ! -- no skin when the skin and aquifer transmissivities are equal
    lc = maw_skin_term(1.0_DP, sradius, radius, t2pi)
    call check(error, lc == 0.0_DP, 'equal '//to_string(lc))
  end subroutine test_skin_term

  !> @brief Skin over a partial screen, (K / Ks - 1) ln(rs / rw) / (2 pi K bw)
  !<
  subroutine test_screen_skin(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: kh, tc, lc, lcfull, t2pi

    kh = sqrt(k11 * k22)
    tc = maw_transmissivity_contrast(kh, thickw, hks, thickw)
    call check(error, is_close(tc, 6.324555320336759_DP, rtol=rtol), &
               'contrast '//to_string(tc))
    if (allocated(error)) return

    lc = maw_skin_term(tc, sradius, radius, DTWOPI * thickw * kh)
    call check(error, is_close(lc, 0.07360171541727165_DP, rtol=rtol), &
               'skin '//to_string(lc))
    if (allocated(error)) return

    ! -- the cell form exceeds it by (b / bw - 1) ln(rs / rw) / (2 pi K b),
    !    a convergence loss already in the partial penetration term
    t2pi = DTWOPI * thick * kh
    lcfull = maw_skin_term(maw_transmissivity_contrast(kh, thick, hks, thickw), &
                           sradius, radius, t2pi)
    call check(error, &
               is_close(lcfull - lc, &
                        (thick / thickw - 1.0_DP) * log(sradius / radius) / &
                        t2pi, rtol=1.0e-12_DP), &
               'cell form '//to_string(lcfull))
  end subroutine test_screen_skin

  !> @brief 20 ft in the length units, meters when they are not defined
  !<
  subroutine test_skin_radius_limit(error)
    type(error_type), allocatable, intent(out) :: error
    call check(error, maw_skin_radius_limit(1) == 20.0_DP, 'feet')
    if (allocated(error)) return
    call check(error, is_close(maw_skin_radius_limit(2), 6.096_DP, rtol=rtol), &
               'meters')
    if (allocated(error)) return
    call check(error, is_close(maw_skin_radius_limit(3), 609.6_DP, rtol=rtol), &
               'centimeters')
    if (allocated(error)) return
    call check(error, is_close(maw_skin_radius_limit(0), 6.096_DP, rtol=rtol), &
               'undefined')
  end subroutine test_skin_radius_limit

  !> @brief hks 2 pi ravg b / (rs - rw)
  !<
  subroutine test_mean_conductance(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: c
    c = maw_mean_conductance(hks, radius, sradius, thickw)
    call check(error, is_close(c, 4.0_DP * DPI, rtol=rtol), to_string(c))
  end subroutine test_mean_conductance

  !> @brief Pseudo-skin and its loss for a partial screen, zero for a full one
  !<
  subroutine test_partial_penetration(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: top = 10.0_DP
    real(DP), parameter :: bot = 0.0_DP
    real(DP), parameter :: kz = 0.5_DP
    real(DP) :: kh, t2pi, lc, lcb, sp, spmaw
    real(DP), dimension(1) :: qd
    !
    kh = sqrt(k11 * k22)
    t2pi = DTWOPI * thick * kh
    !
    ! -- full screen
    lc = maw_partial_penetration_term(top, bot, top, bot, radius, kh, kz, t2pi)
    call check(error, lc == 0.0_DP, 'full '//to_string(lc))
    if (allocated(error)) return
    !
    ! -- screen over the top 4 of the cell
    lc = maw_partial_penetration_term(top, bot, top, 6.0_DP, radius, kh, kz, &
                                      t2pi)
    call pseudo_skin((thick / radius) * sqrt(kh / kz), [0.6_DP], [0.4_DP], &
                     [0.0_DP], sp, qd)
    call check(error, lc > 0.0_DP .and. is_close(lc, sp / t2pi, rtol=rtol), &
               'top '//to_string(lc))
    if (allocated(error)) return
    !
    ! -- the pseudo-skin alone, as listed in the connection table
    spmaw = maw_pseudo_skin(top, bot, top, 6.0_DP, radius, kh, kz)
    call check(error, is_close(spmaw, sp, rtol=rtol), &
               'pseudo-skin '//to_string(spmaw))
    if (allocated(error)) return
    !
    ! -- the same screen at the bottom of the cell
    lcb = maw_partial_penetration_term(top, bot, 4.0_DP, bot, radius, kh, kz, &
                                       t2pi)
    call check(error, is_close(lcb, lc, rtol=1.0e-12_DP), &
               'bottom '//to_string(lcb))
  end subroutine test_partial_penetration

end module TestMawConductance
