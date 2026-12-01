module TestAts
  use KindModule, only: I4B, DP
  use testdrive, only: check, error_type, new_unittest, test_failed, &
                       to_string, unittest_type
  use AdaptiveTimeStepModule, only: ats_period_ended
  implicit none
  private
  public :: collect_ats

contains

  subroutine collect_ats(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)
    testsuite = [ &
                new_unittest("period_ended", test_period_ended), &
                new_unittest("period_ended_sweep", test_period_ended_sweep) &
                ]
  end subroutine collect_ats

  !> @brief A period ends only when the period time reaches the period
  !! length, within roundoff
  !<
  subroutine test_period_ended(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: perlen = 1.0_DP
    real(DP) :: pertim
    integer(I4B) :: i

    call check(error, ats_period_ended(perlen, perlen), 'period end')
    if (allocated(error)) return
    call check(error,.not. ats_period_ended(perlen - 1.0e-6_DP, perlen), &
               'small time left')
    if (allocated(error)) return
    ! ten steps of 0.1 sum to 0.9999999999999999
    pertim = 0.0_DP
    do i = 1, 10
      pertim = pertim + 0.1_DP
    end do
    call check(error, ats_period_ended(pertim, perlen), &
               'within roundoff: '//to_string(pertim))
  end subroutine test_period_ended

  !> @brief A step cut to the time left in the period ends the period
  !<
  subroutine test_period_ended_sweep(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), dimension(6), parameter :: perlens = &
                                         [1.0_DP, 1.5_DP, 7.0_DP, &
                                          10.0_DP, 365.25_DP, 1.0e5_DP]
    real(DP), dimension(7), parameter :: fracs = &
                                         [0.0_DP, 1.0e-4_DP, 0.1_DP, 0.3_DP, &
                                          0.7_DP, 0.9_DP, 0.9999_DP]
    real(DP) :: perlen, tstart, delt
    integer(I4B) :: i, j
    character(len=80) :: case

    do i = 1, size(perlens)
      perlen = perlens(i)
      do j = 1, size(fracs)
        tstart = fracs(j) * perlen
        delt = perlen - tstart
        write (case, '(a,g0,a,g0)') 'perlen ', perlen, ' tstart ', tstart
        call check(error, ats_period_ended(tstart + delt, perlen), &
                   'step to period end: '//trim(case))
        if (allocated(error)) return
        call check(error,.not. ats_period_ended(tstart, perlen), &
                   'step start: '//trim(case))
        if (allocated(error)) return
      end do
    end do
  end subroutine test_period_ended_sweep

end module TestAts
