!> @brief Fill cell values from the mean of their neighbors, ring by ring
!!
!! Each pass (ring) gives every unfilled target with at least one valued
!! neighbor the mean, or weighted mean, of those neighbors. A neighbor is
!! valued if it is a source or was filled in an earlier ring, so cells filled
!! in the same ring do not use each other.
!<
module NeighborFillModule
  use KindModule, only: DP, I4B
  use ConstantsModule, only: DZERO

  implicit none

  private
  public :: fill_from_neighbors

contains

  !> @brief Fill target values ring by ring from valued neighbors
  !!
  !! Connections of cell n are ja(ia(n):ia(n+1)-1); an entry equal to n
  !! (the diagonal) is skipped. With weights, a neighbor counts only if its
  !! connection weight is positive.
  !<
  pure subroutine fill_from_neighbors(ia, ja, isource, targets, x, iring, &
                                      wgt)
    integer(I4B), dimension(:), intent(in) :: ia !< row pointers (size n+1)
    integer(I4B), dimension(:), intent(in) :: ja !< connected cells
    integer(I4B), dimension(:), intent(in) :: isource !< 1 if the cell's value is known
    integer(I4B), dimension(:), intent(in) :: targets !< cells to fill
    real(DP), dimension(:), intent(inout) :: x !< cell values; targets are set
    integer(I4B), dimension(:), intent(out) :: iring !< ring that filled each cell, 0 if not filled
    real(DP), dimension(:), intent(in), optional :: wgt !< weight of each connection
    ! -- local
    integer(I4B) :: i, n, m, ipos, ring, nfilled
    real(DP) :: w, wsum, xsum
    !
    do n = 1, size(iring)
      iring(n) = 0
    end do
    ring = 0
    do
      ring = ring + 1
      nfilled = 0
      do i = 1, size(targets)
        n = targets(i)
        if (iring(n) /= 0) cycle
        wsum = DZERO
        xsum = DZERO
        do ipos = ia(n), ia(n + 1) - 1
          m = ja(ipos)
          if (m == n) cycle
          if (isource(m) == 0) then
            if (iring(m) == 0 .or. iring(m) >= ring) cycle
          end if
          w = 1.0_DP
          if (present(wgt)) w = wgt(ipos)
          if (w <= DZERO) cycle
          wsum = wsum + w
          xsum = xsum + w * x(m)
        end do
        if (wsum > DZERO) then
          x(n) = xsum / wsum
          iring(n) = ring
          nfilled = nfilled + 1
        end if
      end do
      if (nfilled == 0) exit
    end do
  end subroutine fill_from_neighbors

end module NeighborFillModule
