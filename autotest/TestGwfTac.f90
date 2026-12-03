module TestGwfTac
  use testdrive, only: check, error_type, new_unittest, unittest_type
  use GwfTacModule, only: tac_action, tac_check_change, &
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
                new_unittest("check_reactivate", test_check_reactivate) &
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

end module TestGwfTac
