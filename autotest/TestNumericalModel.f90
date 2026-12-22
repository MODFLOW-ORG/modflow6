module TestNumericalModel
  use KindModule, only: I4B, DP
  use ConstantsModule, only: DZERO
  use NumericalModelModule, only: NumericalModelType
  use testdrive, only: error_type, unittest_type, new_unittest, check

  implicit none
  private
  public :: collect_numericalmodel

contains

  subroutine collect_numericalmodel(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)

    testsuite = [ &
                new_unittest("add_exchange_flow", test_add_exchange_flow) &
                ]
  end subroutine collect_numericalmodel

  !> @brief Exchange flow goes to the diagonal and, by direction, to the
  !! exchange inflow and outflow arrays, except in inactive cells
  !<
  subroutine test_add_exchange_flow(error)
    type(error_type), allocatable, intent(out) :: error
    type(NumericalModelType) :: model
    integer(I4B), dimension(4), target :: ia = [1, 3, 5, 7]
    integer(I4B), dimension(3), target :: ibound = [1, 0, -1]
    real(DP), dimension(6), target :: flowja
    real(DP), dimension(3), target :: exgflowin, exgflowout

    flowja = DZERO
    exgflowin = DZERO
    exgflowout = DZERO
    model%ia => ia
    model%ibound => ibound
    model%flowja => flowja
    model%exgflowin => exgflowin
    model%exgflowout => exgflowout

    ! active cell, flow in and out
    call model%add_exchange_flow(1, 3.0_DP)
    call model%add_exchange_flow(1, -2.0_DP)
    ! inactive cell
    call model%add_exchange_flow(2, 5.0_DP)
    ! constant-head cell
    call model%add_exchange_flow(3, -4.0_DP)

    call check(error, all(flowja == [1.0_DP, 0.0_DP, 0.0_DP, 0.0_DP, &
                                     -4.0_DP, 0.0_DP]), "flowja")
    if (allocated(error)) return
    call check(error, all(exgflowin == [3.0_DP, 0.0_DP, 0.0_DP]), "inflow")
    if (allocated(error)) return
    call check(error, all(exgflowout == [2.0_DP, 0.0_DP, 4.0_DP]), "outflow")
  end subroutine test_add_exchange_flow

end module TestNumericalModel
