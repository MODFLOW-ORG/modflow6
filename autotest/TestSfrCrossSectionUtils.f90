module TestSfrCrossSectionUtils
  use KindModule, only: I4B, DP
  use ConstantsModule, only: DZERO, DONE, DTWO
  use testdrive, only: check, error_type, new_unittest, to_string, &
                       unittest_type
  use MathUtilModule, only: is_close
  use GwfSfrCrossSectionUtilsModule, only: get_cross_section_area, &
                                           get_saturated_topwidth, &
                                           get_depth_for_area, &
                                           scale_stations
  implicit none
  private
  public :: collect_sfrcrosssectionutils

  ! -- trapezoid: bottom width 6, side slopes of one, height 2
  integer(I4B), parameter :: NTRAP = 4
  real(DP), dimension(NTRAP), parameter :: TRAP_X = &
                                           [0.0_DP, 2.0_DP, 8.0_DP, 10.0_DP]
  real(DP), dimension(NTRAP), parameter :: TRAP_H = &
                                           [2.0_DP, 0.0_DP, 0.0_DP, 2.0_DP]
  ! -- irregular eight-point cross section
  integer(I4B), parameter :: NIRR = 8
  real(DP), dimension(NIRR), parameter :: IRR_X = &
                                          [0.0_DP, 1.0_DP, 2.0_DP, 3.0_DP, &
                                           5.0_DP, 7.0_DP, 8.0_DP, 10.0_DP]
  real(DP), dimension(NIRR), parameter :: IRR_H = &
                                          [3.0_DP, 2.0_DP, 1.0_DP, 0.0_DP, &
                                           0.0_DP, 1.0_DP, 2.5_DP, 3.0_DP]
  ! -- relative tolerance for the inverse of the area
  real(DP), parameter :: RTOL = 1.0e-12_DP

contains

  subroutine collect_sfrcrosssectionutils(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)
    testsuite = [ &
                new_unittest("scale_rectangle", test_scale_rectangle), &
                new_unittest("scale_cross_section", test_scale_cross_section), &
                new_unittest("depth_rectangle", test_depth_rectangle), &
                new_unittest("depth_trapezoid", test_depth_trapezoid), &
                new_unittest("depth_cross_section", test_depth_cross_section), &
                new_unittest("depth_zero_area", test_depth_zero_area) &
                ]
  end subroutine collect_sfrcrosssectionutils

  !> @brief A single station scales to the new width
  !<
  subroutine test_scale_rectangle(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), dimension(1) :: x
    !
    x(1) = 10.0_DP
    call scale_stations(1, x, 1.5_DP)
    call check(error, is_close(x(1), 15.0_DP), &
               'scaled width '//to_string(x(1)))
  end subroutine test_scale_rectangle

  !> @brief Scaling the stations scales the area and top width by the factor
  !<
  subroutine test_scale_cross_section(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: FACTOR = 1.75_DP
    real(DP), dimension(3), parameter :: depths = [0.5_DP, 2.0_DP, 4.0_DP]
    real(DP), dimension(NIRR) :: x
    real(DP) :: a0, a1, w0, w1
    integer(I4B) :: i
    !
    do i = 1, NIRR
      x(i) = IRR_X(i)
    end do
    call scale_stations(NIRR, x, FACTOR)
    w0 = get_saturated_topwidth(NIRR, IRR_X)
    w1 = get_saturated_topwidth(NIRR, x)
    call check(error, is_close(w1, FACTOR * w0), &
               'top width '//to_string(w1)//' /= '//to_string(FACTOR * w0))
    if (allocated(error)) return
    do i = 1, size(depths)
      a0 = get_cross_section_area(NIRR, IRR_X, IRR_H, depths(i))
      a1 = get_cross_section_area(NIRR, x, IRR_H, depths(i))
      call check(error, is_close(a1, FACTOR * a0, rtol=RTOL), &
                 'depth '//to_string(depths(i))//': area '// &
                 to_string(a1)//' /= '//to_string(FACTOR * a0))
      if (allocated(error)) return
    end do
  end subroutine test_scale_cross_section

  !> @brief The depth of a rectangular reach is the area over the width
  !<
  subroutine test_depth_rectangle(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), dimension(1) :: x, h
    real(DP) :: d
    !
    x(1) = 4.0_DP
    h(1) = DZERO
    d = get_depth_for_area(1, x, h, 12.0_DP)
    call check(error, is_close(d, 3.0_DP), 'depth '//to_string(d))
  end subroutine test_depth_rectangle

  !> @brief The depth of a trapezoid matches the closed form, below and
  !! above the top of the cross section
  !<
  subroutine test_depth_trapezoid(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), dimension(4), parameter :: depths = [0.1_DP, 1.0_DP, 2.0_DP, &
                                                   3.5_DP]
    real(DP) :: a, d, dexp
    integer(I4B) :: i
    !
    do i = 1, size(depths)
      dexp = depths(i)
      ! -- 6 d + d**2 up to the top at d = 2, then 16 + 10 (d - 2)
      if (dexp <= DTWO) then
        a = 6.0_DP * dexp + dexp * dexp
      else
        a = 16.0_DP + 10.0_DP * (dexp - DTWO)
      end if
      call check(error, &
                 is_close(get_cross_section_area(NTRAP, TRAP_X, TRAP_H, dexp), &
                          a, rtol=RTOL), &
                 'closed-form area at depth '//to_string(dexp))
      if (allocated(error)) return
      d = get_depth_for_area(NTRAP, TRAP_X, TRAP_H, a)
      call check(error, is_close(d, dexp, rtol=RTOL), &
                 'depth '//to_string(d)//' /= '//to_string(dexp))
      if (allocated(error)) return
    end do
  end subroutine test_depth_trapezoid

  !> @brief The depth inverts the area of an irregular cross section
  !<
  subroutine test_depth_cross_section(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), dimension(5), parameter :: depths = [0.01_DP, 0.7_DP, &
                                                   2.2_DP, 3.0_DP, 6.0_DP]
    real(DP) :: a, d
    integer(I4B) :: i
    !
    do i = 1, size(depths)
      a = get_cross_section_area(NIRR, IRR_X, IRR_H, depths(i))
      d = get_depth_for_area(NIRR, IRR_X, IRR_H, a)
      call check(error, is_close(d, depths(i), rtol=RTOL), &
                 'depth '//to_string(d)//' /= '//to_string(depths(i)))
      if (allocated(error)) return
    end do
  end subroutine test_depth_cross_section

  !> @brief No water gives a depth of zero
  !<
  subroutine test_depth_zero_area(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: d
    !
    d = get_depth_for_area(NIRR, IRR_X, IRR_H, DZERO)
    call check(error, d == DZERO, 'depth '//to_string(d))
  end subroutine test_depth_zero_area

end module TestSfrCrossSectionUtils
