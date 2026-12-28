module BinaryFileReaderModule

  use, intrinsic :: iso_fortran_env, only: FILE_STORAGE_SIZE
  use KindModule, only: I4B, I8B, DP, LGP
  use ErrorUtilModule, only: pstop

  public :: BinaryFileHeaderType, BinaryFileReaderType
  public :: I4BUNITS, DPUNITS

  !> file storage units per value
  integer(I8B), parameter :: I4BUNITS = storage_size(1_I4B) / FILE_STORAGE_SIZE
  integer(I8B), parameter :: DPUNITS = storage_size(1.0_DP) / FILE_STORAGE_SIZE

  type :: BinaryFileHeaderType
    integer(I8B) :: pos !< record start position
    integer(I8B) :: size !< header size in file storage units
    integer(I8B) :: datasize !< data size in file storage units
    integer(I4B) :: kper, kstp
    real(DP) :: pertim, totim
  contains
    procedure :: get_str
  end type BinaryFileHeaderType

  type, abstract :: BinaryFileReaderType
    integer(I4B) :: inunit
    integer(I4B) :: nrecords = 0
    logical(LGP) :: indexed = .false.
    logical(LGP) :: endoffile = .false.
    logical(LGP) :: backward = .false. !< traverse records in reverse order
    integer(I4B) :: current_index = 0 !< index of the current record
    integer(I8B), allocatable :: record_positions(:) !< record start positions
    class(BinaryFileHeaderType), allocatable :: header
    class(BinaryFileHeaderType), allocatable :: headernext
  contains
    procedure(read_header_if), deferred :: read_header
    procedure(read_record_if), deferred :: read_record
    procedure :: build_index
    procedure :: peek_record
    procedure :: rewind
    procedure :: reset_index
    procedure :: seek_to_index
    procedure :: step_backward
  end type BinaryFileReaderType

  abstract interface
    subroutine read_header_if(this, success, iout)
      import BinaryFileReaderType
      import I4B, LGP
      class(BinaryFileReaderType), intent(inout) :: this
      logical(LGP), intent(out) :: success
      integer(I4B), intent(in), optional :: iout
    end subroutine read_header_if

    subroutine read_record_if(this, success, iout)
      import BinaryFileReaderType
      import I4B, LGP
      class(BinaryFileReaderType), intent(inout) :: this
      logical(LGP), intent(out) :: success
      integer(I4B), intent(in), optional :: iout
    end subroutine read_record_if
  end interface
contains

  !> @brief Get a string representation of the header.
  function get_str(this) result(str)
    class(BinaryFileHeaderType), intent(in) :: this
    character(len=:), allocatable :: str

    write (str, '(*(G0))') &
      'Binary file header (pos: ', this%pos, &
      ', kper: ', this%kper, &
      ', kstp: ', this%kstp, &
      ', pertim: ', this%pertim, &
      ', totim: ', this%totim, &
      ')'
    str = trim(str)
  end function get_str

  !> @brief Build an index of record positions by scanning headers.
  !!
  !! Reads only headers and seeks past each record's data. A final record
  !! that extends past the end of the file, as from a run that stopped
  !! while writing, is left out of the index.
  !<
  subroutine build_index(this)
    class(BinaryFileReaderType), intent(inout) :: this
    ! local
    logical(LGP) :: success
    integer(I4B) :: pass, n
    integer(I8B) :: fsize, next

    this%indexed = .false.
    if (allocated(this%record_positions)) deallocate (this%record_positions)
    inquire (unit=this%inunit, size=fsize)
    if (fsize < 0) call pstop(1, 'Cannot determine binary file size')

    ! first pass counts records, second stores their positions
    do pass = 1, 2
      call this%rewind()
      n = 0
      do
        call this%read_header(success)
        if (.not. success) exit
        next = this%header%pos + this%header%size + this%header%datasize
        if (next - 1 > fsize) exit
        n = n + 1
        if (pass == 2) this%record_positions(n) = this%header%pos
        read (this%inunit, pos=next)
      end do
      if (pass == 1) then
        this%nrecords = n
        allocate (this%record_positions(n))
      end if
    end do
    call this%rewind()
    this%indexed = .true.
    call this%reset_index()
  end subroutine build_index

  !> @brief Reset the current record index for the traversal direction.
  subroutine reset_index(this)
    class(BinaryFileReaderType), intent(inout) :: this

    if (this%indexed .and. this%backward) then
      this%current_index = this%nrecords + 1
    else
      this%current_index = 0
    end if
  end subroutine reset_index

  !> @brief Step to the previous indexed record when traversing backward.
  subroutine step_backward(this, success)
    class(BinaryFileReaderType), intent(inout) :: this
    logical(LGP), intent(out) :: success

    success = .true.
    if (.not. (this%indexed .and. this%backward)) return
    this%current_index = this%current_index - 1
    if (this%current_index < 1) then
      success = .false.
      this%endoffile = .true.
      return
    end if
    call this%seek_to_index(this%current_index)
  end subroutine step_backward

  !> @brief Position the file at the start of an indexed record
  subroutine seek_to_index(this, index)
    class(BinaryFileReaderType), intent(inout) :: this
    integer(I4B), intent(in) :: index
    ! local
    integer(I4B) :: iostat

    if (.not. this%indexed) &
      call pstop(1, 'Cannot seek to index in unindexed file')
    if (index < 1 .or. index > this%nrecords) then
      this%endoffile = .true.
      return
    end if

    read (this%inunit, pos=this%record_positions(index), iostat=iostat)
    if (iostat /= 0) call pstop(1, 'Error seeking to index position')
    ! peek_record deallocates headernext at end of file
    if (.not. allocated(this%headernext)) &
      allocate (this%headernext, mold=this%header)
    this%endoffile = .false.
    this%current_index = index
  end subroutine seek_to_index

  !> @brief Peek to see if another record is available.
  subroutine peek_record(this)
    class(BinaryFileReaderType), intent(inout) :: this
    ! local
    integer(I4B) :: iostat, next_idx

    if (this%endoffile) return

    if (this%indexed .and. this%backward) then
      ! Peek at the previous record in the index, then return
      ! to the start of the current record
      next_idx = this%current_index - 1
      if (next_idx >= 1 .and. next_idx <= this%nrecords) then
        this%headernext%pos = this%record_positions(next_idx)
        read (this%inunit, pos=this%headernext%pos, iostat=iostat) &
          this%headernext%kstp, this%headernext%kper
        if (this%current_index >= 1 .and. &
            this%current_index <= this%nrecords) &
          read (this%inunit, pos=this%record_positions(this%current_index), &
                iostat=iostat)
      else
        this%endoffile = .true.
      end if
    else
      inquire (this%inunit, pos=this%headernext%pos)
      read (this%inunit, iostat=iostat) this%headernext%kstp, this%headernext%kper
      if (iostat == 0) then
        read (this%inunit, pos=this%headernext%pos, iostat=iostat)
      else if (iostat < 0) then
        this%endoffile = .true.
        if (allocated(this%headernext)) deallocate (this%headernext)
      end if
    end if
  end subroutine peek_record

  !> @brief Rewind the file to the beginning.
  subroutine rewind (this)
    class(BinaryFileReaderType), intent(inout) :: this

    rewind (this%inunit)
    if (allocated(this%header)) deallocate (this%header)
    if (allocated(this%headernext)) deallocate (this%headernext)
    allocate (BinaryFileHeaderType :: this%header)
    allocate (BinaryFileHeaderType :: this%headernext)
    this%header%pos = 1
    this%headernext%pos = 1
    this%endoffile = .false.

    call this%reset_index()
  end subroutine rewind

end module BinaryFileReaderModule
