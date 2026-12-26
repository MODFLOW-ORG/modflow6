!> @brief Find and track cells with an undetermined dependent variable
!!
!! A row or column sum is nonzero from storage, a dependent-variable boundary,
!! or a constant value; flow between cells cancels in a column sum. A group of
!! connected rows with no nonzero row sum, or no nonzero column sum, is not
!! determined.
!<
module IsolatedCellsModule

  use KindModule, only: DP, I4B
  use ConstantsModule, only: DZERO
  use SortModule, only: qsort, search_sorted
  use DisjointSetModule, only: DisjointSetType

  implicit none
  private
  public :: row_sum_is_nonzero
  public :: sum_is_nonzero
  public :: column_sums
  public :: add_remote_terms
  public :: find_groups
  public :: flag_groups
  public :: boundary_links
  public :: merge_groups
  public :: IsolatedTrackerType
  public :: ROW_DETERMINED, COLUMN_DETERMINED, DETERMINED

  !> a sum is nonzero when its magnitude exceeds this fraction of its largest
  !! term; conductance terms alone cancel to a few rounding errors
  real(DP), parameter :: SUM_TOL = 1.0e-12_DP

  integer(I4B), parameter :: ROW_DETERMINED = 1 !< has a nonzero row sum
  integer(I4B), parameter :: COLUMN_DETERMINED = 2 !< has a nonzero column sum
  !> has both, so the group is determined
  integer(I4B), parameter :: DETERMINED = ior(ROW_DETERMINED, COLUMN_DETERMINED)

  !> @brief Record of the cells found with an undetermined dependent variable
  !<
  type :: IsolatedTrackerType
    integer(I4B) :: ncheck = 0 !< checks made
    integer(I4B), dimension(:), allocatable :: nfound !< checks that found each row
    integer(I4B), dimension(:), allocatable :: icheck_first !< check that first found each row
    integer(I4B), dimension(:), allocatable :: icheck_last !< check that last found each row
    integer(I4B), dimension(:), allocatable :: kper_first !< stress period first found
    integer(I4B), dimension(:), allocatable :: kstp_first !< time step first found
    integer(I4B), dimension(:), allocatable :: kper_last !< stress period last found
    integer(I4B), dimension(:), allocatable :: kstp_last !< time step last found
    integer(I4B), dimension(:), allocatable :: idry !< dry when first found (1)
  contains
    procedure :: record
    procedure :: cause
    procedure :: status
  end type IsolatedTrackerType

contains

  !> @brief Return 1 if the row sum is nonzero relative to the row's terms
  !<
  function row_sum_is_nonzero(nval, vals) result(nonzero)
    integer(I4B), intent(in) :: nval !< number of terms in the row
    real(DP), dimension(nval), intent(in) :: vals !< row terms
    integer(I4B) :: nonzero
    ! -- local
    integer(I4B) :: k
    real(DP) :: rsum, rmax

    rsum = DZERO
    rmax = DZERO
    do k = 1, nval
      rsum = rsum + vals(k)
      if (abs(vals(k)) > rmax) rmax = abs(vals(k))
    end do
    nonzero = sum_is_nonzero(rsum, rmax)
  end function row_sum_is_nonzero

  !> @brief Return 1 if a sum is nonzero relative to its largest term
  !<
  function sum_is_nonzero(vsum, vmax) result(nonzero)
    real(DP), intent(in) :: vsum !< sum of the terms
    real(DP), intent(in) :: vmax !< largest absolute term
    integer(I4B) :: nonzero

    nonzero = 0
    if (vmax > DZERO) then
      if (abs(vsum) > SUM_TOL * vmax) nonzero = 1
    end if
  end function sum_is_nonzero

  !> @brief Sum the local columns of the local rows, with their largest term
  !<
  subroutine column_sums(nrow, roff, ia, ja, a, colsum, colmax)
    integer(I4B), intent(in) :: nrow !< number of local rows
    integer(I4B), intent(in) :: roff !< global number of the row before the first
    integer(I4B), dimension(nrow + 1), intent(in) :: ia !< CSR row pointers
    integer(I4B), dimension(*), intent(in) :: ja !< global column numbers
    real(DP), dimension(*), intent(in) :: a !< matrix terms
    real(DP), dimension(nrow), intent(inout) :: colsum !< column sums
    real(DP), dimension(nrow), intent(inout) :: colmax !< largest column terms
    ! -- local
    integer(I4B) :: n, k, m

    do n = 1, nrow
      colsum(n) = DZERO
      colmax(n) = DZERO
    end do
    do n = 1, nrow
      do k = ia(n), ia(n + 1) - 1
        m = ja(k) - roff
        if (m < 1 .or. m > nrow) cycle
        colsum(m) = colsum(m) + a(k)
        if (abs(a(k)) > colmax(m)) colmax(m) = abs(a(k))
      end do
    end do
  end subroutine column_sums

  !> @brief Add the terms of rows on other processes to the local columns
  !<
  subroutine add_remote_terms(nrow, roff, nterm, tcol, tval, colsum, colmax)
    integer(I4B), intent(in) :: nrow !< number of local rows
    integer(I4B), intent(in) :: roff !< global number of the row before the first
    integer(I4B), intent(in) :: nterm !< number of terms
    integer(I4B), dimension(nterm), intent(in) :: tcol !< global column
    real(DP), dimension(nterm), intent(in) :: tval !< term
    real(DP), dimension(nrow), intent(inout) :: colsum !< column sums
    real(DP), dimension(nrow), intent(inout) :: colmax !< largest column terms
    ! -- local
    integer(I4B) :: i, m

    do i = 1, nterm
      m = tcol(i) - roff
      if (m < 1 .or. m > nrow) cycle
      colsum(m) = colsum(m) + tval(i)
      if (abs(tval(i)) > colmax(m)) colmax(m) = abs(tval(i))
    end do
  end subroutine add_remote_terms

  !> @brief Group the local rows connected by nonzero terms
  !!
  !! Each row gets the global number of the first row in its group, which
  !! identifies the group across processes.
  !<
  subroutine find_groups(nrow, roff, ia, ja, a, igid)
    integer(I4B), intent(in) :: nrow !< number of local rows
    integer(I4B), intent(in) :: roff !< global number of the row before the first
    integer(I4B), dimension(nrow + 1), intent(in) :: ia !< CSR row pointers
    integer(I4B), dimension(*), intent(in) :: ja !< global column numbers
    real(DP), dimension(*), intent(in) :: a !< matrix terms
    integer(I4B), dimension(nrow), intent(inout) :: igid !< group of each row
    ! -- local
    type(DisjointSetType) :: groups
    integer(I4B) :: n, k, m

    call groups%init(nrow)
    do n = 1, nrow
      do k = ia(n), ia(n + 1) - 1
        m = ja(k) - roff
        if (m < 1 .or. m > nrow .or. m == n) cycle
        if (a(k) == DZERO) cycle
        call groups%join(n, m)
      end do
    end do
    do n = 1, nrow
      igid(n) = groups%find(n) + roff
    end do
    call groups%destroy()
  end subroutine find_groups

  !> @brief Set the determined flags of each group from those of its rows
  !!
  !! group_determined is indexed by the group number less the row offset.
  !<
  subroutine flag_groups(nrow, roff, igid, row_flags, group_determined)
    integer(I4B), intent(in) :: nrow !< number of local rows
    integer(I4B), intent(in) :: roff !< global number of the row before the first
    integer(I4B), dimension(nrow), intent(in) :: igid !< group of each row
    integer(I4B), dimension(nrow), intent(in) :: &
      row_flags !< ROW_DETERMINED and COLUMN_DETERMINED flags of each row
    integer(I4B), dimension(nrow), intent(inout) :: &
      group_determined !< determined flags of each group
    ! -- local
    integer(I4B) :: n, m

    do n = 1, nrow
      group_determined(n) = 0
    end do
    do n = 1, nrow
      m = igid(n) - roff
      group_determined(m) = ior(group_determined(m), row_flags(n))
    end do
  end subroutine flag_groups

  !> @brief List the links from local groups to rows on other processes
  !!
  !! brow lists the local rows with any off-process column, whether or not the
  !! term is zero, so every linked row can be looked up; lgid, lrow, and lval
  !! list the nonzero terms as (local group, remote row, term).
  !<
  subroutine boundary_links(nrow, roff, ia, ja, a, igid, nbrow, brow, bgid, &
                            nlink, lgid, lrow, lval)
    integer(I4B), intent(in) :: nrow !< number of local rows
    integer(I4B), intent(in) :: roff !< global number of the row before the first
    integer(I4B), dimension(nrow + 1), intent(in) :: ia !< CSR row pointers
    integer(I4B), dimension(*), intent(in) :: ja !< global column numbers
    real(DP), dimension(*), intent(in) :: a !< matrix terms
    integer(I4B), dimension(nrow), intent(in) :: igid !< group of each row
    integer(I4B), intent(out) :: nbrow !< number of boundary rows
    integer(I4B), dimension(:), allocatable, intent(out) :: brow !< global row
    integer(I4B), dimension(:), allocatable, intent(out) :: bgid !< its group
    integer(I4B), intent(out) :: nlink !< number of links
    integer(I4B), dimension(:), allocatable, intent(out) :: lgid !< local group
    integer(I4B), dimension(:), allocatable, intent(out) :: lrow !< remote row
    real(DP), dimension(:), allocatable, intent(out) :: lval !< term
    ! -- local
    integer(I4B) :: n, k, m, ipass
    logical :: isbnd

    ! -- count on the first pass, fill on the second
    do ipass = 1, 2
      nbrow = 0
      nlink = 0
      do n = 1, nrow
        isbnd = .false.
        do k = ia(n), ia(n + 1) - 1
          m = ja(k) - roff
          if (m >= 1 .and. m <= nrow) cycle
          isbnd = .true.
          if (a(k) == DZERO) cycle
          nlink = nlink + 1
          if (ipass == 2) then
            lgid(nlink) = igid(n)
            lrow(nlink) = ja(k)
            lval(nlink) = a(k)
          end if
        end do
        if (isbnd) then
          nbrow = nbrow + 1
          if (ipass == 2) then
            brow(nbrow) = n + roff
            bgid(nbrow) = igid(n)
          end if
        end if
      end do
      if (ipass == 1) then
        allocate (brow(nbrow), bgid(nbrow), lgid(nlink), lrow(nlink), &
                  lval(nlink))
      end if
    end do
  end subroutine boundary_links

  !> @brief Merge groups linked across processes
  !!
  !! The arrays hold the boundary data from every process. On return,
  !! Each listed group takes the flags of its merged group.
  !<
  subroutine merge_groups(nb, brow, bgid, ng, gid, group_determined, nlink, &
                          lgid, lrow)
    integer(I4B), intent(in) :: nb !< number of boundary rows
    integer(I4B), dimension(nb), intent(in) :: brow !< global boundary rows
    integer(I4B), dimension(nb), intent(in) :: bgid !< group of each row
    integer(I4B), intent(in) :: ng !< number of groups
    integer(I4B), dimension(ng), intent(in) :: gid !< groups, no duplicates
    integer(I4B), dimension(ng), intent(inout) :: &
      group_determined !< determined flags of each group
    integer(I4B), intent(in) :: nlink !< number of links
    integer(I4B), dimension(nlink), intent(in) :: lgid !< group on one side
    integer(I4B), dimension(nlink), intent(in) :: lrow !< row on the other side
    ! -- local
    type(DisjointSetType) :: groups
    integer(I4B), dimension(:), allocatable :: gsort, gidx, rsort, ridx
    integer(I4B) :: i, ga, gb, ir

    call groups%init(ng)
    allocate (gsort(ng), gidx(ng), rsort(nb), ridx(nb))
    do i = 1, ng
      gsort(i) = gid(i)
      gidx(i) = i
    end do
    do i = 1, nb
      rsort(i) = brow(i)
      ridx(i) = i
    end do
    call qsort(gidx, gsort)
    call qsort(ridx, rsort)
    do i = 1, nlink
      ir = search_sorted(rsort, ridx, lrow(i))
      if (ir == 0) cycle
      ga = search_sorted(gsort, gidx, lgid(i))
      gb = search_sorted(gsort, gidx, bgid(ir))
      if (ga == 0 .or. gb == 0) cycle
      call groups%join(ga, gb)
    end do
    ! -- a merged group has the flags of all its members
    do i = 1, ng
      ir = groups%find(i)
      group_determined(ir) = ior(group_determined(ir), group_determined(i))
    end do
    do i = 1, ng
      group_determined(i) = group_determined(groups%find(i))
    end do
    call groups%destroy()
    deallocate (gsort, gidx, rsort, ridx)
  end subroutine merge_groups

  !> @brief Record the rows found in one check
  !!
  !! nnew returns the number of rows found for the first time.
  !<
  subroutine record(this, nrow, ifound, idry, kper, kstp, nnew)
    class(IsolatedTrackerType) :: this !< tracker
    integer(I4B), intent(in) :: nrow !< number of local rows
    integer(I4B), dimension(nrow), intent(in) :: ifound !< rows found (1)
    integer(I4B), dimension(nrow), intent(in) :: idry !< dry rows (1)
    integer(I4B), intent(in) :: kper !< stress period
    integer(I4B), intent(in) :: kstp !< time step
    integer(I4B), intent(out) :: nnew !< rows found for the first time
    ! -- local
    integer(I4B) :: n

    this%ncheck = this%ncheck + 1
    nnew = 0
    do n = 1, nrow
      if (ifound(n) == 0) cycle
      if (.not. allocated(this%nfound)) call allocate_tracker(this, nrow)
      if (this%nfound(n) == 0) then
        nnew = nnew + 1
        this%icheck_first(n) = this%ncheck
        this%kper_first(n) = kper
        this%kstp_first(n) = kstp
        this%idry(n) = idry(n)
      end if
      this%nfound(n) = this%nfound(n) + 1
      this%icheck_last(n) = this%ncheck
      this%kper_last(n) = kper
      this%kstp_last(n) = kstp
    end do
  end subroutine record

  !> @brief Return why a row was found: dry, or cut off by the input
  !<
  function cause(this, n) result(text)
    class(IsolatedTrackerType) :: this !< tracker
    integer(I4B), intent(in) :: n !< row
    character(len=5) :: text

    if (this%idry(n) /= 0) then
      text = 'DRY'
    else
      text = 'INPUT'
    end if
  end function cause

  !> @brief Return whether a row was still found by the last check
  !<
  function status(this, n) result(text)
    class(IsolatedTrackerType) :: this !< tracker
    integer(I4B), intent(in) :: n !< row
    character(len=13) :: text

    if (this%icheck_first(n) == this%ncheck) then
      text = 'NOT RECHECKED'
    else if (this%icheck_last(n) == this%ncheck) then
      text = 'PERSISTENT'
    else
      text = 'RECOVERED'
    end if
  end function status

  !> @brief Allocate and zero the tracker arrays
  !<
  subroutine allocate_tracker(this, nrow)
    type(IsolatedTrackerType), intent(inout) :: this !< tracker
    integer(I4B), intent(in) :: nrow !< number of local rows
    ! -- local
    integer(I4B) :: n

    allocate (this%nfound(nrow), this%icheck_first(nrow), &
              this%icheck_last(nrow), this%kper_first(nrow), &
              this%kstp_first(nrow), this%kper_last(nrow), &
              this%kstp_last(nrow), this%idry(nrow))
    do n = 1, nrow
      this%nfound(n) = 0
      this%icheck_first(n) = 0
      this%icheck_last(n) = 0
      this%kper_first(n) = 0
      this%kstp_first(n) = 0
      this%kper_last(n) = 0
      this%kstp_last(n) = 0
      this%idry(n) = 0
    end do
  end subroutine allocate_tracker

end module IsolatedCellsModule
