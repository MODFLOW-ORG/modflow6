module TestNeighborFill
  use KindModule, only: I4B, DP
  use testdrive, only: check, error_type, new_unittest, unittest_type
  use MathUtilModule, only: is_close
  use NeighborFillModule, only: fill_from_neighbors
  implicit none
  private
  public :: collect_neighborfill

contains

  subroutine collect_neighborfill(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)
    testsuite = [ &
                new_unittest("chain", test_chain), &
                new_unittest("chain_weighted", test_chain_weighted), &
                new_unittest("unreachable", test_unreachable), &
                new_unittest("same_ring", test_same_ring), &
                new_unittest("zero_weight", test_zero_weight) &
                ]
  end subroutine collect_neighborfill

  !> @brief Connections of a five-cell chain, diagonal first
  subroutine chain(ia, ja)
    integer(I4B), dimension(6), intent(out) :: ia
    integer(I4B), dimension(13), intent(out) :: ja
    ia = [1, 3, 6, 9, 12, 14]
    ja = [1, 2, 2, 1, 3, 3, 2, 4, 4, 3, 5, 5, 4]
  end subroutine chain

  !> @brief Ends 8 and 4 fill the chain inward: 8, 6, 4
  subroutine test_chain(error)
    type(error_type), allocatable, intent(out) :: error
    integer(I4B), dimension(6) :: ia
    integer(I4B), dimension(13) :: ja
    integer(I4B), dimension(5) :: isource, iring
    real(DP), dimension(5) :: x
    call chain(ia, ja)
    isource = [1, 0, 0, 0, 1]
    x = [8.0_DP, 0.0_DP, 0.0_DP, 0.0_DP, 4.0_DP]
    call fill_from_neighbors(ia, ja, isource, [2, 3, 4], x, iring)
    call check(error, all(iring == [0, 1, 2, 1, 0]))
    if (allocated(error)) return
    call check(error, is_close(x(2), 8.0_DP) .and. is_close(x(3), 6.0_DP) &
               .and. is_close(x(4), 4.0_DP))
  end subroutine test_chain

  !> @brief The middle cell takes the conductance-weighted mean
  subroutine test_chain_weighted(error)
    type(error_type), allocatable, intent(out) :: error
    integer(I4B), dimension(6) :: ia
    integer(I4B), dimension(13) :: ja
    integer(I4B), dimension(5) :: isource, iring
    real(DP), dimension(5) :: x
    real(DP), dimension(13) :: wgt
    call chain(ia, ja)
    isource = [1, 0, 0, 0, 1]
    x = [8.0_DP, 0.0_DP, 0.0_DP, 0.0_DP, 4.0_DP]
    ! -- cell 3 (positions 6 to 8) connects to cell 2 with weight 10 and to
    !    cell 4 with weight 16
    wgt = 1.0_DP
    wgt(7) = 10.0_DP
    wgt(8) = 16.0_DP
    call fill_from_neighbors(ia, ja, isource, [2, 3, 4], x, iring, wgt)
    call check(error, is_close(x(3), (10.0_DP * 8.0_DP + 16.0_DP * 4.0_DP) &
                               / 26.0_DP))
  end subroutine test_chain_weighted

  !> @brief Targets with no valued cell in reach are left unfilled
  subroutine test_unreachable(error)
    type(error_type), allocatable, intent(out) :: error
    integer(I4B), dimension(6) :: ia
    integer(I4B), dimension(13) :: ja
    integer(I4B), dimension(5) :: isource, iring
    real(DP), dimension(5) :: x
    call chain(ia, ja)
    isource = [0, 0, 0, 0, 0]
    x = -1.0_DP
    call fill_from_neighbors(ia, ja, isource, [2, 3], x, iring)
    call check(error, all(iring == 0) .and. is_close(x(2), -1.0_DP))
  end subroutine test_unreachable

  !> @brief Cells filled in the same ring do not use each other
  !!
  !! Triangle of cells 2, 3, and source 1 (value 2), with source 4 (value 10)
  !! also connected to cell 3: both targets fill in ring 1, cell 2 from cell 1
  !! only and cell 3 from cells 1 and 4.
  subroutine test_same_ring(error)
    type(error_type), allocatable, intent(out) :: error
    integer(I4B), dimension(5) :: ia
    integer(I4B), dimension(12) :: ja
    integer(I4B), dimension(4) :: isource, iring
    real(DP), dimension(4) :: x
    ia = [1, 4, 7, 11, 13]
    ja = [1, 2, 3, 2, 1, 3, 3, 1, 2, 4, 4, 3]
    isource = [1, 0, 0, 1]
    x = [2.0_DP, 0.0_DP, 0.0_DP, 10.0_DP]
    call fill_from_neighbors(ia, ja, isource, [2, 3], x, iring)
    call check(error, iring(2) == 1 .and. iring(3) == 1)
    if (allocated(error)) return
    call check(error, is_close(x(2), 2.0_DP) .and. is_close(x(3), 6.0_DP))
  end subroutine test_same_ring

  !> @brief A neighbor with zero weight does not count
  subroutine test_zero_weight(error)
    type(error_type), allocatable, intent(out) :: error
    integer(I4B), dimension(6) :: ia
    integer(I4B), dimension(13) :: ja
    integer(I4B), dimension(5) :: isource, iring
    real(DP), dimension(5) :: x
    real(DP), dimension(13) :: wgt
    call chain(ia, ja)
    isource = [1, 0, 0, 0, 1]
    x = [8.0_DP, 0.0_DP, 0.0_DP, 0.0_DP, 4.0_DP]
    ! -- cell 4 (positions 9 to 11) cannot see cell 5, so the chain fills
    !    from cell 1 only
    wgt = 1.0_DP
    wgt(11) = 0.0_DP
    call fill_from_neighbors(ia, ja, isource, [2, 3, 4], x, iring, wgt)
    call check(error, all(iring == [0, 1, 2, 3, 0]))
    if (allocated(error)) return
    call check(error, is_close(x(4), 8.0_DP))
  end subroutine test_zero_weight

end module TestNeighborFill
