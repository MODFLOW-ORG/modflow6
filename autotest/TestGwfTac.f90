module TestGwfTac
  use KindModule, only: DP
  use testdrive, only: check, error_type, new_unittest, unittest_type
  use MathUtilModule, only: is_close
  use GwfTacModule, only: tac_action, tac_check_change, tac_budget_terms, &
                          TAC_INACTIVE, TAC_HEAD, TAC_HEADPREVIOUS, &
                          TAC_HEADNEIGHBOR, TAC_HEADNBR_WEIGHTED, &
                          TAC_OK, TAC_ERR_INACTIVE, TAC_ERR_ACTIVE, &
                          TAC_ERR_NOPREVIOUS
  implicit none
  private
  public :: collect_gwftac

contains

  subroutine collect_gwftac(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)
    testsuite = [ &
                new_unittest("action", test_action), &
                new_unittest("check_inactive", test_check_inactive), &
                new_unittest("check_reactivate", test_check_reactivate), &
                new_unittest("budget_terms", test_budget_terms) &
                ]
  end subroutine collect_gwftac

  !> @brief Map PERIOD settings to actions
  subroutine test_action(error)
    type(error_type), allocatable, intent(out) :: error
    call check(error, tac_action('INACTIVE') == TAC_INACTIVE)
    if (allocated(error)) return
    call check(error, tac_action('HEAD') == TAC_HEAD)
    if (allocated(error)) return
    call check(error, tac_action('HEADPREVIOUS') == TAC_HEADPREVIOUS)
    if (allocated(error)) return
    call check(error, tac_action('HEADNEIGHBOR') == TAC_HEADNEIGHBOR)
    if (allocated(error)) return
    call check(error, tac_action('HEADNBR_WEIGHTED') == TAC_HEADNBR_WEIGHTED)
    if (allocated(error)) return
    call check(error, tac_action('ACTIVE') == 0)
  end subroutine test_action

  !> @brief Deactivating is allowed only for an active cell
  subroutine test_check_inactive(error)
    type(error_type), allocatable, intent(out) :: error
    call check(error, tac_check_change(1, TAC_INACTIVE, .false.) == TAC_OK)
    if (allocated(error)) return
    call check(error, &
               tac_check_change(0, TAC_INACTIVE, .true.) == TAC_ERR_INACTIVE)
  end subroutine test_check_inactive

  !> @brief Reactivating needs an inactive cell, and a saved head for
  !! HEADPREVIOUS
  subroutine test_check_reactivate(error)
    type(error_type), allocatable, intent(out) :: error
    call check(error, tac_check_change(0, TAC_HEAD, .false.) == TAC_OK)
    if (allocated(error)) return
    call check(error, tac_check_change(1, TAC_HEAD, .true.) == TAC_ERR_ACTIVE)
    if (allocated(error)) return
    call check(error, &
               tac_check_change(0, TAC_HEADPREVIOUS, .true.) == TAC_OK)
    if (allocated(error)) return
    call check(error, &
               tac_check_change(0, TAC_HEADPREVIOUS, .false.) == &
               TAC_ERR_NOPREVIOUS)
    if (allocated(error)) return
    call check(error, &
               tac_check_change(1, TAC_HEADPREVIOUS, .true.) == TAC_ERR_ACTIVE)
    if (allocated(error)) return
    call check(error, &
               tac_check_change(1, TAC_HEADNEIGHBOR, .false.) == TAC_ERR_ACTIVE)
    if (allocated(error)) return
    call check(error, tac_check_change(0, TAC_HEADNBR_WEIGHTED, .false.) &
               == TAC_OK)
  end subroutine test_check_reactivate

  !> @brief GWF and STORAGE rates of mixed and negative volumes in one step
  subroutine test_budget_terms(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), dimension(2, 2) :: budterm
    real(DP), parameter :: dt = 2.0_DP
    real(DP), parameter :: rtol = 1.0e-12_DP
    !
    ! -- cells 1 and 2 deactivated (100 and a negative -10), cells 3 and 4
    !    reactivated (30 and a negative -4): GWF in is (100 + 4) / dt, GWF
    !    out is (30 + 10) / dt, and the reservoir gains (104 - 40) / dt
    call tac_budget_terms([100.0_DP, -10.0_DP, 0.0_DP, 0.0_DP], &
                          [0.0_DP, 0.0_DP, 30.0_DP, -4.0_DP], dt, budterm)
    call check(error, is_close(budterm(1, 1), 52.0_DP, rtol=rtol), 'gwf in')
    if (allocated(error)) return
    call check(error, is_close(budterm(2, 1), 20.0_DP, rtol=rtol), 'gwf out')
    if (allocated(error)) return
    call check(error, budterm(1, 2) == 0.0_DP, 'storage in')
    if (allocated(error)) return
    call check(error, is_close(budterm(2, 2), 32.0_DP, rtol=rtol), &
               'storage out')
    if (allocated(error)) return
    !
    ! -- more added than removed: the reservoir loses water
    call tac_budget_terms([5.0_DP, 0.0_DP], [0.0_DP, 25.0_DP], dt, budterm)
    call check(error, is_close(budterm(1, 2), 10.0_DP, rtol=rtol), &
               'storage in, loss')
    if (allocated(error)) return
    call check(error, budterm(2, 2) == 0.0_DP, 'storage out, loss')
    if (allocated(error)) return
    !
    ! -- inflow equals outflow
    call check(error, is_close(budterm(1, 1) + budterm(1, 2), &
                               budterm(2, 1) + budterm(2, 2), rtol=rtol), &
               'balance')
  end subroutine test_budget_terms

end module TestGwfTac
