module TestAts
  use KindModule, only: I4B, DP, LGP
  use testdrive, only: check, error_type, new_unittest, test_failed, &
                       to_string, unittest_type
  use AdaptiveTimeStepModule, only: ats_period_ended, ats_retry_delt
  implicit none
  private
  public :: collect_ats

contains

  subroutine collect_ats(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)
    testsuite = [ &
                new_unittest("period_ended", test_period_ended), &
                new_unittest("retry_shortened", test_retry_shortened), &
                new_unittest("retry_none_fits", test_retry_none_fits), &
                new_unittest("retry_sweep", test_retry_sweep) &
                ]
  end subroutine collect_ats

  !> @brief A period ends only when less than dtmin is left
  !<
  subroutine test_period_ended(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: perlen = 1.0_DP
    real(DP), parameter :: dtmin = 0.2_DP

    call check(error, ats_period_ended(perlen, perlen, dtmin), &
               'period end')
    if (allocated(error)) return
    call check(error, ats_period_ended(perlen - 0.5_DP * dtmin, perlen, &
                                       dtmin), 'half dtmin left')
    if (allocated(error)) return
    call check(error,.not. ats_period_ended(perlen - 1.5_DP * dtmin, &
                                            perlen, dtmin), &
               'more than dtmin left')
    if (allocated(error)) return
    ! 1.0 - 0.2 leaves 0.19999999999999996 in the period
    call check(error,.not. ats_period_ended(perlen - dtmin, perlen, dtmin), &
               'exactly dtmin left')
  end subroutine test_period_ended

  !> @brief A retry that would end within dtmin of the period end is
  !! shortened to leave dtmin, and does not end the period
  !<
  subroutine test_retry_shortened(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: perlen = 1.0_DP
    real(DP), parameter :: dtmin = 0.2_DP
    real(DP) :: delt_retry
    logical(LGP) :: retry

    retry = ats_retry_delt(0.0_DP, perlen, perlen, dtmin, 1.1_DP, delt_retry)
    call check(error, retry, 'no retry')
    if (allocated(error)) return
    call check(error, abs(delt_retry - (perlen - dtmin)) < 1.0e-12_DP, &
               'retry '//to_string(delt_retry))
    if (allocated(error)) return
    call check(error,.not. ats_period_ended(delt_retry, perlen, dtmin), &
               'retry ends the period')
  end subroutine test_retry_shortened

  !> @brief No retry is allowed when less than two dtmin are left or the
  !! failed step is not to be divided
  !<
  subroutine test_retry_none_fits(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: delt_retry

    call check(error,.not. ats_retry_delt(0.0_DP, 1.0_DP, 1.0_DP, 0.6_DP, &
                                          1.5_DP, delt_retry), &
               'retry shorter than dtmin')
    if (allocated(error)) return
    call check(error,.not. ats_retry_delt(0.0_DP, 1.0_DP, 1.0_DP, 0.1_DP, &
                                          1.0_DP, delt_retry), &
               'retry with dtfailadj of 1')
  end subroutine test_retry_none_fits

  !> @brief For a failed step that ends the period, a retry never ends the
  !! period, is at least dtmin, and is refused only if no step of at least
  !! dtmin fits
  !<
  subroutine test_retry_sweep(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), dimension(6), parameter :: perlens = &
                                         [1.0_DP, 1.5_DP, 7.0_DP, &
                                          10.0_DP, 365.25_DP, 1.0e5_DP]
    real(DP), dimension(6), parameter :: fracs = &
                                         [1.0e-4_DP, 1.0e-2_DP, 0.1_DP, &
                                          0.2_DP, 0.3_DP, 0.45_DP]
    real(DP), dimension(3), parameter :: dtfailadjs = &
                                         [1.1_DP, 1.5_DP, 5.0_DP]
    integer(I4B), parameter :: nstart = 9
    real(DP) :: perlen, dtmin, dtfailadj, tstart, delt, delt_retry, tol
    logical(LGP) :: retry
    integer(I4B) :: i, j, k, m
    character(len=120) :: case

    do i = 1, size(perlens)
      perlen = perlens(i)
      tol = 1.0e-12_DP * perlen
      do j = 1, size(fracs)
        dtmin = fracs(j) * perlen
        do k = 1, size(dtfailadjs)
          dtfailadj = dtfailadjs(k)
          ! start the failed step after m steps of dtmin
          tstart = 0.0_DP
          do m = 0, nstart
            delt = perlen - tstart
            if (delt < dtmin) exit
            write (case, '(a,g0,a,g0,a,g0,a,g0)') 'perlen ', perlen, &
              ' dtmin ', dtmin, ' dtfailadj ', dtfailadj, ' tstart ', tstart
            retry = ats_retry_delt(tstart, delt, perlen, dtmin, dtfailadj, &
                                   delt_retry)
            if (retry) then
              call check(error,.not. ats_period_ended(tstart + delt_retry, &
                                                      perlen, dtmin), &
                         'retry ends the period: '//trim(case))
              if (allocated(error)) return
              call check(error, delt_retry > dtmin - tol, &
                         'retry below dtmin: '//trim(case))
              if (allocated(error)) return
              call check(error, delt_retry < delt / dtfailadj + tol, &
                         'retry longer than allowed: '//trim(case))
              if (allocated(error)) return
            else
              call check(error, min(delt / dtfailadj, delt - dtmin) < &
                         dtmin + tol, 'retry refused: '//trim(case))
              if (allocated(error)) return
            end if
            tstart = tstart + dtmin
          end do
        end do
      end do
    end do
  end subroutine test_retry_sweep

end module TestAts
