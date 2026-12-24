module TestXt3d
  use KindModule, only: DP
  use ConstantsModule, only: DZERO, DHALF, DONE
  use testdrive, only: check, error_type, new_unittest, unittest_type
  use Xt3dModule, only: hfb_fraction_removed
  implicit none
  private
  public :: collect_xt3d

  real(DP), parameter :: TOL = 1.0e-12_DP !< absolute tolerance

contains

  subroutine collect_xt3d(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)
    testsuite = [ &
                new_unittest("hfb_conductance", test_hfb_conductance), &
                new_unittest("hfb_multiplier", test_hfb_multiplier) &
                ]
  end subroutine collect_xt3d

  !> @brief A barrier conductance in series with the face conductance
  subroutine test_hfb_conductance(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: chat01, condhfb, fraction
    !
    ! -- equal conductances halve the face conductance
    chat01 = 2.0_DP
    condhfb = 2.0_DP
    fraction = hfb_fraction_removed(chat01, condhfb)
    call check(error, abs(fraction - DHALF) < TOL, &
               "equal conductances should remove half")
    if (allocated(error)) return
    !
    ! -- the remaining conductance is the series conductance
    condhfb = 0.5_DP
    fraction = hfb_fraction_removed(chat01, condhfb)
    call check(error, &
               abs(chat01 * (DONE - fraction) - &
                   chat01 * condhfb / (chat01 + condhfb)) < TOL, &
               "remaining conductance should be the series conductance")
  end subroutine test_hfb_conductance

  !> @brief A multiplier m (condhfb = -m) leaves the fraction m of the face
  subroutine test_hfb_multiplier(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: chat01 = 3.0_DP
    real(DP), dimension(4), parameter :: multipliers = &
                                         [DZERO, 0.1_DP, 0.9_DP, DONE]
    real(DP) :: fraction
    integer :: i
    !
    do i = 1, size(multipliers)
      fraction = hfb_fraction_removed(chat01, -multipliers(i))
      call check(error, abs((DONE - fraction) - multipliers(i)) < TOL, &
                 "a multiplier should leave that fraction of the face")
      if (allocated(error)) return
    end do
  end subroutine test_hfb_multiplier

end module TestXt3d
