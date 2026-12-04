module TestGwfSfrCommon
  use KindModule, only: I4B, DP
  use ConstantsModule, only: DZERO, DHALF, DONE
  use testdrive, only: check, error_type, new_unittest, to_string, &
                       unittest_type
  use MathUtilModule, only: is_close
  use GwfSfrCommonModule, only: kinematic_residual, kinematic_storage
  use GwfSfrCrossSectionUtilsModule, only: get_cross_section_area, &
                                           get_depth_for_area, scale_stations
  implicit none
  private
  public :: collect_gwfsfrcommon

  ! -- reach length, time step, and Courant numbers for the two stencils
  real(DP), parameter :: LENGTH = 10.0_DP
  real(DP), parameter :: DELT = 2.0_DP
  real(DP), parameter :: CR_LOW = 0.5_DP
  real(DP), parameter :: CR_HIGH = 2.0_DP

contains

  subroutine collect_gwfsfrcommon(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)
    testsuite = [ &
                new_unittest("storage_stencil", test_storage_stencil), &
                new_unittest("storage_sign", test_storage_sign), &
                new_unittest("storage_residual", test_storage_residual), &
                new_unittest("storage_telescopes", test_storage_telescopes), &
                new_unittest("storage_geometry_change", &
                             test_storage_geometry_change) &
                ]
  end subroutine collect_gwfsfrcommon

  !> @brief Each Courant number selects its own stencil
  !<
  subroutine test_storage_stencil(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: s

    ! -- previous areas 1 and 2, current areas 3 and 5
    s = kinematic_storage(1.0_DP, 2.0_DP, 3.0_DP, 5.0_DP, LENGTH, DELT, CR_LOW)
    call check(error, is_close(s, -12.5_DP), &
               'Courant number below one: '//to_string(s))
    if (allocated(error)) return
    s = kinematic_storage(1.0_DP, 2.0_DP, 3.0_DP, 5.0_DP, LENGTH, DELT, CR_HIGH)
    call check(error, is_close(s, -10.0_DP), &
               'Courant number above one: '//to_string(s))
  end subroutine test_storage_stencil

  !> @brief Water released from storage is positive for both stencils
  !<
  subroutine test_storage_sign(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: s

    ! -- the reach drains: every area decreases
    s = kinematic_storage(4.0_DP, 3.0_DP, 2.0_DP, 1.0_DP, LENGTH, DELT, CR_LOW)
    call check(error, s > DZERO, &
               'draining, Courant number below one: '//to_string(s))
    if (allocated(error)) return
    s = kinematic_storage(4.0_DP, 3.0_DP, 2.0_DP, 1.0_DP, LENGTH, DELT, CR_HIGH)
    call check(error, s > DZERO, &
               'draining, Courant number above one: '//to_string(s))
  end subroutine test_storage_sign

  !> @brief The storage term is the area term of the routing residual, with
  !! the opposite sign and multiplied by the reach length
  !<
  subroutine test_storage_residual(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), dimension(2), parameter :: courants = [CR_LOW, CR_HIGH]
    real(DP) :: s, r
    integer(I4B) :: i

    do i = 1, size(courants)
      ! -- with no flows, and a temporal weight of one, the residual is the
      !    area term alone
      r = kinematic_residual(DZERO, DZERO, DZERO, DZERO, &
                             1.5_DP, 2.5_DP, 0.75_DP, 4.0_DP, &
                             DZERO, LENGTH, DONE, DELT, courants(i))
      s = kinematic_storage(1.5_DP, 2.5_DP, 0.75_DP, 4.0_DP, LENGTH, DELT, &
                            courants(i))
      call check(error, is_close(s, -r * LENGTH), &
                 'Courant number '//to_string(courants(i))//': storage '// &
                 to_string(s)//', residual '//to_string(r))
      if (allocated(error)) return
    end do
  end subroutine test_storage_residual

  !> @brief Summed over time steps, the storage term is the change in the
  !! water held in the reach when each step starts from the areas the
  !! previous step ended with
  !<
  subroutine test_storage_telescopes(error)
    type(error_type), allocatable, intent(out) :: error
    integer(I4B), parameter :: NSTEP = 5
    real(DP), dimension(0:NSTEP), parameter :: aus = &
                                               [1.0_DP, 1.8_DP, 2.5_DP, &
                                                2.2_DP, 1.4_DP, 1.1_DP]
    real(DP), dimension(0:NSTEP), parameter :: ads = &
                                               [1.0_DP, 1.2_DP, 2.0_DP, &
                                                2.6_DP, 1.9_DP, 1.3_DP]
    real(DP) :: released, expected
    integer(I4B) :: k

    released = DZERO
    do k = 1, NSTEP
      released = released + &
                 kinematic_storage(aus(k - 1), ads(k - 1), aus(k), ads(k), &
                                   LENGTH, DELT, CR_LOW) * DELT
    end do
    expected = DHALF * ((aus(0) + ads(0)) - (aus(NSTEP) + ads(NSTEP))) * LENGTH
    call check(error, is_close(released, expected), &
               'released '//to_string(released)//' /= '//to_string(expected))
  end subroutine test_storage_telescopes

  !> @brief A wider channel holding the water of the previous time step
  !! releases none, for both stencils
  !<
  subroutine test_storage_geometry_change(error)
    type(error_type), allocatable, intent(out) :: error
    integer(I4B), parameter :: NPTS = 4
    real(DP), dimension(NPTS), parameter :: x0 = [0.0_DP, 2.0_DP, &
                                                  8.0_DP, 10.0_DP]
    real(DP), dimension(NPTS), parameter :: h = [2.0_DP, 0.0_DP, &
                                                 0.0_DP, 2.0_DP]
    real(DP), dimension(2), parameter :: courants = [CR_LOW, CR_HIGH]
    real(DP), dimension(NPTS) :: x
    real(DP) :: dus, dds, aa, ab, ac, ad, dc, dd, s
    integer(I4B) :: i
    !
    ! -- end areas at the end of the previous time step
    dus = 0.8_DP
    dds = 1.2_DP
    aa = get_cross_section_area(NPTS, x0, h, dus)
    ab = get_cross_section_area(NPTS, x0, h, dds)
    !
    ! -- double the width; the same water is held at smaller depths
    do i = 1, NPTS
      x(i) = x0(i)
    end do
    call scale_stations(NPTS, x, 2.0_DP)
    dc = get_depth_for_area(NPTS, x, h, aa)
    dd = get_depth_for_area(NPTS, x, h, ab)
    call check(error, dc < dus .and. dd < dds, &
               'depths '//to_string(dc)//', '//to_string(dd)//' did not fall')
    if (allocated(error)) return
    ac = get_cross_section_area(NPTS, x, h, dc)
    ad = get_cross_section_area(NPTS, x, h, dd)
    !
    ! -- the previous areas calculated with the new geometry differ
    call check(error,.not. is_close(get_cross_section_area(NPTS, x, h, dus), &
                                    aa), &
               'the geometry change does not change the area at a depth')
    if (allocated(error)) return
    !
    do i = 1, size(courants)
      s = kinematic_storage(aa, ab, ac, ad, LENGTH, DELT, courants(i))
      call check(error, abs(s) <= 1.0e-10_DP * aa * LENGTH / DELT, &
                 'Courant number '//to_string(courants(i))// &
                 ': water released '//to_string(s))
      if (allocated(error)) return
    end do
  end subroutine test_storage_geometry_change

end module TestGwfSfrCommon
