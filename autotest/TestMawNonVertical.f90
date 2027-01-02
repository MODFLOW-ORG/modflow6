module TestMawNonVertical

  use KindModule, only: I4B, DP
  use ConstantsModule, only: DZERO, DONE, DTWO, DTWOPI, DPIO180
  use MathUtilModule, only: is_close
  use testdrive, only: check, error_type, new_unittest, unittest_type
  use GeomUtilModule, only: polygon_extent
  use HGeoUtilModule, only: slant_skin
  use MawModule, only: maw_screen_length, maw_connection_length, &
                       maw_slant_length, maw_slant_run, maw_slant_skin_term, &
                       maw_plan_stretch, maw_stretched_slant_length, &
                       maw_screen_bottom

  implicit none
  private
  public :: collect_mawnonvertical

  ! a cell 20 length units long and 10 length units thick, with a screen that
  ! spans the cell thickness, matching the multi-aquifer well non-vertical
  ! connection chapter of the supplemental technical information
  real(DP), parameter :: dx = 20.0_DP
  real(DP), parameter :: dz = 10.0_DP
  real(DP), parameter :: radius = 0.25_DP

contains

  subroutine collect_mawnonvertical(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)
    testsuite = [ &
                new_unittest("screen_length_vertical", test_screen_vertical), &
                new_unittest("screen_length_tilted", test_screen_tilted), &
                new_unittest("screen_length_grows_near_horizontal", &
                             test_screen_near_horizontal), &
                new_unittest("connection_length_specified", &
                             test_connlen_specified), &
                new_unittest("connection_length_vertical", &
                             test_connlen_vertical), &
                new_unittest("connection_length_tilted", test_connlen_tilted), &
                new_unittest("connection_length_limit", test_connlen_limit), &
                new_unittest("connection_length_horizontal", &
                             test_connlen_horizontal), &
                new_unittest("extent_dis_cell", test_extent_dis), &
                new_unittest("extent_disv_cell", test_extent_disv), &
                new_unittest("extent_disu_cell", test_extent_disu), &
                new_unittest("connection_within_cell", test_within_cell), &
                new_unittest("connection_beyond_cell", test_beyond_cell), &
                new_unittest("slant_length", test_slant_length), &
                new_unittest("slant_run", test_slant_run), &
                new_unittest("slant_skin_term", test_slant_skin_term), &
                new_unittest("plan_stretch", test_plan_stretch), &
                new_unittest("stretched_slant_length", &
                             test_stretched_slant_length), &
                new_unittest("screen_bottom", test_screen_bottom) &
                ]
  end subroutine collect_mawnonvertical

  !> @brief Vertices of a dis cell, which is always a rectangle.
  !<
  subroutine dis_cell(xv, yv, delr, delc)
    real(DP), dimension(4), intent(out) :: xv
    real(DP), dimension(4), intent(out) :: yv
    real(DP), intent(in) :: delr
    real(DP), intent(in) :: delc
    xv = [DZERO, DZERO, delr, delr]
    yv = [DZERO, delc, delc, DZERO]
  end subroutine dis_cell

  !> @brief Vertices of a disv cell, here a regular hexagon.
  !<
  subroutine disv_cell(xv, yv, r)
    real(DP), dimension(6), intent(out) :: xv
    real(DP), dimension(6), intent(out) :: yv
    real(DP), intent(in) :: r
    integer(I4B) :: i
    real(DP) :: a
    do i = 1, 6
      a = real(i - 1, DP) * 6.0e1_DP * DPIO180
      xv(i) = r * cos(a)
      yv(i) = r * sin(a)
    end do
  end subroutine disv_cell

  !> @brief The horizontal distance spanned by a connection.
  !<
  function horizontal_distance(angle) result(hlen)
    real(DP), intent(in) :: angle !< tilt angle from vertical, in degrees
    real(DP) :: hlen
    real(DP) :: omega
    omega = angle * DPIO180
    hlen = maw_screen_length(dz, radius, omega) * sin(omega)
  end function horizontal_distance

  !> @brief A vertical connection is as long as the screen is thick.
  !<
  subroutine test_screen_vertical(error)
    type(error_type), allocatable, intent(out) :: error
    call check(error, is_close(maw_screen_length(dz, radius, DZERO), dz))
  end subroutine test_screen_vertical

  !> @brief A tilted connection is longer than the screen is thick.
  !<
  subroutine test_screen_tilted(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: lw
    ! (10 - 2 * 0.25 * sin(60)) / cos(60)
    lw = maw_screen_length(dz, radius, 6.0e1_DP * DPIO180)
    call check(error, is_close(lw, 19.13397459621556_DP))
  end subroutine test_screen_tilted

  !> @brief The connection length grows without bound near horizontal.
  !<
  subroutine test_screen_near_horizontal(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: lw
    ! (10 - 2 * 0.25 * sin(85)) / cos(85), more than five times the cell length
    lw = maw_screen_length(dz, radius, 8.5e1_DP * DPIO180)
    call check(error, is_close(lw, 109.02210630531792_DP))
  end subroutine test_screen_near_horizontal

  !> @brief A specified connection length is used at any angle.
  !<
  subroutine test_connlen_specified(error)
    type(error_type), allocatable, intent(out) :: error
    call check(error, maw_connection_length(dz, radius, DZERO, 12.0_DP) == &
               12.0_DP)
    call check(error, maw_connection_length(dz, radius, 9.0e1_DP, 12.0_DP) == &
               12.0_DP)
  end subroutine test_connlen_specified

  !> @brief A vertical connection is exactly as long as the screen is thick.
  !<
  subroutine test_connlen_vertical(error)
    type(error_type), allocatable, intent(out) :: error
    call check(error, maw_connection_length(dz, radius, DZERO, DZERO) == dz)
  end subroutine test_connlen_vertical

  !> @brief A tilted connection without a specified length uses the screen
  !! length.
  !<
  subroutine test_connlen_tilted(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: lw
    ! (10 - 2 * 0.25 * sin(60)) / cos(60)
    lw = maw_connection_length(dz, radius, 6.0e1_DP, DZERO)
    call check(error, is_close(lw, 19.13397459621556_DP))
  end subroutine test_connlen_tilted

  !> @brief The length is calculated just short of the near-horizontal limit
  !! and is zero beyond it.
  !<
  subroutine test_connlen_limit(error)
    type(error_type), allocatable, intent(out) :: error
    ! cos(89.99) is about 1.7e-4, above the limit of 1e-6:
    ! (10 - 2 * 0.25 * sin(89.99)) / cos(89.99)
    call check(error, &
               is_close(maw_connection_length(dz, radius, 89.99_DP, DZERO), &
                        54430.99085738953_DP, rtol=1.0e-8_DP))
    ! cos(89.9999) is about 1.7e-6, still above the limit; near 90 degrees
    ! the roundoff in the cosine is amplified, hence the tolerance
    call check(error, &
               is_close(maw_connection_length(dz, radius, 89.9999_DP, DZERO), &
                        5443099.053499998_DP, rtol=1.0e-8_DP))
    ! cos(89.99999) is about 1.7e-7, below the limit
    call check(error, maw_connection_length(dz, radius, 89.99999_DP, DZERO) == &
               DZERO)
  end subroutine test_connlen_limit

  !> @brief A horizontal connection without a specified length has none.
  !<
  subroutine test_connlen_horizontal(error)
    type(error_type), allocatable, intent(out) :: error
    call check(error, maw_connection_length(dz, radius, 9.0e1_DP, DZERO) == &
               DZERO)
  end subroutine test_connlen_horizontal

  !> @brief The extent of a dis cell is the diagonal of the rectangle.
  !<
  subroutine test_extent_dis(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), dimension(4) :: xv, yv
    call dis_cell(xv, yv, dx, 0.5_DP * dx)
    ! sqrt(20^2 + 10^2)
    call check(error, is_close(polygon_extent(xv, yv), 22.360679774997898_DP))
  end subroutine test_extent_dis

  !> @brief The extent of a disv cell is the longest diagonal of the polygon.
  !<
  subroutine test_extent_disv(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), dimension(6) :: xv, yv
    ! the longest diagonal of a regular hexagon is twice the circumradius
    call disv_cell(xv, yv, 0.5_DP * dx)
    call check(error, is_close(polygon_extent(xv, yv), dx))
  end subroutine test_extent_disv

  !> @brief A disu cell has no vertices, so its extent comes from the area.
  !<
  subroutine test_extent_disu(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), dimension(4) :: xv, yv
    real(DP) :: from_area
    ! the extent taken from the area of a square cell must be the extent
    ! calculated from the vertices of the same cell
    call dis_cell(xv, yv, dx, dx)
    from_area = sqrt(DTWO * dx * dx)
    call check(error, is_close(polygon_extent(xv, yv), from_area))
  end subroutine test_extent_disu

  !> @brief A 60 degree connection stays within a square cell.
  !<
  subroutine test_within_cell(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), dimension(4) :: xv, yv
    call dis_cell(xv, yv, dx, dx)
    call check(error, horizontal_distance(6.0e1_DP) < polygon_extent(xv, yv))
  end subroutine test_within_cell

  !> @brief An 85 degree connection extends well beyond a square cell.
  !<
  subroutine test_beyond_cell(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), dimension(4) :: xv, yv
    real(DP) :: hlen
    call dis_cell(xv, yv, dx, dx)
    hlen = horizontal_distance(8.5e1_DP)
    call check(error, hlen > polygon_extent(xv, yv))
    ! the connection spans more than three cell diagonals
    call check(error, hlen > 3.0_DP * polygon_extent(xv, yv))
  end subroutine test_beyond_cell

  !> @brief Slanted length from the angle and from the connection length,
  !! and zero for a vertical connection
  !<
  subroutine test_slant_length(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: angle = 60.0_DP
    real(DP) :: lslant
    lslant = maw_slant_length(dz, angle, DZERO)
    call check(error, is_close(lslant, DTWO * dz), 'from the angle')
    if (allocated(error)) return
    lslant = maw_slant_length(dz, 45.0_DP, DTWO * dz)
    call check(error, is_close(lslant, DTWO * dz), 'from the connection length')
    if (allocated(error)) return
    lslant = maw_slant_length(dz, DZERO, DZERO)
    call check(error, lslant == DZERO, 'vertical connection')
  end subroutine test_slant_length

  !> @brief Runs of slanted connections: listed downward, listed upward, and
  !! broken by a vertical connection and by a gap between screens
  !<
  subroutine test_slant_run(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), dimension(5), parameter :: &
      topw = [DZERO, -10.0_DP, -20.0_DP, -30.0_DP, -45.0_DP]
    real(DP), dimension(5), parameter :: &
      botw = [-10.0_DP, -20.0_DP, -30.0_DP, -40.0_DP, -50.0_DP]
    real(DP), dimension(5), parameter :: &
      lslant = [20.0_DP, 20.0_DP, DZERO, 20.0_DP, 10.0_DP]
    real(DP), dimension(2) :: toprev
    real(DP), dimension(2) :: botrev
    real(DP), dimension(2) :: lrev
    real(DP) :: hrun
    real(DP) :: lrun
    ! -- connections 1 and 2 form a run
    call maw_slant_run(2, topw, botw, lslant, hrun, lrun)
    call check(error, is_close(hrun, 20.0_DP) .and. is_close(lrun, 40.0_DP), &
               'downward run')
    if (allocated(error)) return
    ! -- connection 4 is between a vertical connection and a gap
    call maw_slant_run(4, topw, botw, lslant, hrun, lrun)
    call check(error, is_close(hrun, 10.0_DP) .and. is_close(lrun, 20.0_DP), &
               'run broken by a vertical connection and a gap')
    if (allocated(error)) return
    ! -- the first two connections listed upward
    toprev = [-10.0_DP, DZERO]
    botrev = [-20.0_DP, -10.0_DP]
    lrev = [20.0_DP, 20.0_DP]
    call maw_slant_run(1, toprev, botrev, lrev, hrun, lrun)
    call check(error, is_close(hrun, 20.0_DP) .and. is_close(lrun, 40.0_DP), &
               'upward run')
  end subroutine test_slant_run

  !> @brief Slant skin loss of a run, and none for a vertical run
  !<
  subroutine test_slant_skin_term(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: kh = 10.0_DP
    real(DP), parameter :: kz = DONE
    real(DP) :: t2pi
    real(DP) :: lc
    t2pi = DTWOPI * dz * kh
    lc = maw_slant_skin_term(DTWO * dz, 4.0_DP * dz, radius, kh, kz, t2pi)
    call check(error, &
               is_close(lc, slant_skin(DTWO * dz, 4.0_DP * dz, radius, kh, &
                                       kz) / t2pi), 'run of two connections')
    if (allocated(error)) return
    call check(error, lc < DZERO, 'slant skin is not negative')
    if (allocated(error)) return
    lc = maw_slant_skin_term(dz, dz, radius, kh, kz, t2pi)
    call check(error, abs(lc) < 1.0e-15_DP, 'vertical run')
  end subroutine test_slant_skin_term

  !> @brief Plan stretch factor: one when K11 = K22, and (Kg / K11)**0.5
  !! and (Kg / K22)**0.5 along the principal axes, and their mean square at
  !! 45 degrees
  !<
  subroutine test_plan_stretch(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: k11 = 10.0_DP
    real(DP), parameter :: k22 = DONE
    real(DP) :: kg
    real(DP) :: f
    kg = sqrt(k11 * k22)
    f = maw_plan_stretch(k11, k11, 30.0_DP * DPIO180)
    call check(error, is_close(f, DONE), 'isotropic')
    if (allocated(error)) return
    f = maw_plan_stretch(k11, k22, DZERO)
    call check(error, is_close(f, sqrt(kg / k11)), 'along K11')
    if (allocated(error)) return
    f = maw_plan_stretch(k11, k22, 90.0_DP * DPIO180)
    call check(error, is_close(f, sqrt(kg / k22)), 'along K22')
    if (allocated(error)) return
    f = maw_plan_stretch(k11, k22, 45.0_DP * DPIO180)
    call check(error, is_close(f * f, (kg / k11 + kg / k22) / DTWO), &
               '45 degrees')
    if (allocated(error)) return
    call check(error, &
               is_close(maw_plan_stretch(k11, k22, 30.0_DP * DPIO180), &
                        maw_plan_stretch(k11, k22, 210.0_DP * DPIO180)), &
               'opposite directions')
  end subroutine test_plan_stretch

  !> @brief Stretched length: unchanged for f = 1 and for a vertical
  !! connection, and a slant along K11 keeps its depth and shrinks its span
  !<
  subroutine test_stretched_slant_length(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: lslant
    real(DP) :: ls
    real(DP) :: f
    real(DP) :: theta
    lslant = dz / cos(60.0_DP * DPIO180)
    ls = maw_stretched_slant_length(dz, lslant, DONE)
    call check(error, is_close(ls, lslant), 'no stretch')
    if (allocated(error)) return
    ls = maw_stretched_slant_length(dz, dz, DTWO)
    call check(error, is_close(ls, dz), 'vertical connection')
    if (allocated(error)) return
    f = maw_plan_stretch(10.0_DP, DONE, DZERO)
    ls = maw_stretched_slant_length(dz, lslant, f)
    theta = acos(dz / ls)
    call check(error, is_close(tan(theta), f * tan(60.0_DP * DPIO180)), &
               'slant along K11')
  end subroutine test_stretched_slant_length

  !> @brief Screen bottom: the horizontal distance along the plan angle from
  !! the screen top
  !<
  subroutine test_screen_bottom(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: xbot
    real(DP) :: ybot
    call maw_screen_bottom(10.0_DP, 20.0_DP, 5.0_DP, DZERO, xbot, ybot)
    call check(error, is_close(xbot, 15.0_DP) .and. is_close(ybot, 20.0_DP), &
               'along x')
    if (allocated(error)) return
    call maw_screen_bottom(10.0_DP, 20.0_DP, 5.0_DP, 90.0_DP, xbot, ybot)
    call check(error, abs(xbot - 10.0_DP) < 1.0e-12_DP .and. &
               is_close(ybot, 25.0_DP), 'along y')
    if (allocated(error)) return
    call maw_screen_bottom(10.0_DP, 20.0_DP, 5.0_DP, 135.0_DP, xbot, ybot)
    call check(error, &
               is_close(xbot, 10.0_DP - 2.5_DP * sqrt(DTWO)) .and. &
               is_close(ybot, 20.0_DP + 2.5_DP * sqrt(DTWO)), &
               '135 degrees')
  end subroutine test_screen_bottom

end module TestMawNonVertical
