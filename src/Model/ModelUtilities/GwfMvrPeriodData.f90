!> @brief This module contains the GwfMvrPeriodDataModule Module
!!
!! This module contains the code for storing and reading
!! stress period data for the GwfMvr Package from the input context.
!!
!<
module GwfMvrPeriodDataModule
  use KindModule, only: DP, I4B
  use ConstantsModule, only: LENMEMPATH, LENMODELNAME, LENPACKAGENAME, &
                             LINELENGTH
  use SimModule, only: store_error

  implicit none
  private
  public GwfMvrPeriodDataType

  !> @brief Derived type for GwfMvrPeriodDataType
  !!
  !! This derived type contains information and methods for
  !! the data read for the GwfMvr Package.
  !!
  !<
  type GwfMvrPeriodDataType
    character(len=LENMODELNAME), &
      dimension(:), pointer, contiguous :: mname1 => null() !< provider model name
    character(len=LENPACKAGENAME), &
      dimension(:), pointer, contiguous :: pname1 => null() !< provider package name
    character(len=LENMODELNAME), &
      dimension(:), pointer, contiguous :: mname2 => null() !< receiver model name
    character(len=LENPACKAGENAME), &
      dimension(:), pointer, contiguous :: pname2 => null() !< receiver package name
    integer(I4B), dimension(:), pointer, contiguous :: id1 => null() !< provider reach number
    integer(I4B), dimension(:), pointer, contiguous :: id2 => null() !< receiver reach number
    integer(I4B), dimension(:), pointer, contiguous :: imvrtype => null() !< mover type (1, 2, 3, 4) corresponds to mvrtypes
    real(DP), dimension(:), pointer, contiguous :: value => null() !< factor or rate depending on mvrtype
  contains
    procedure :: construct
    procedure :: read_from_memory
    procedure :: destroy
  end type GwfMvrPeriodDataType

contains

  !> @brief Construct arrays
  !!
  !! Allocate maximum space for mover input.
  !!
  !<
  subroutine construct(this, maxsize, memoryPath)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate
    ! -- dummy
    class(GwfMvrPeriodDataType) :: this !< GwfMvrPeriodDataType
    integer(I4B), intent(in) :: maxsize !< size of arrays
    character(len=LENMEMPATH), intent(in) :: memoryPath !< memory manager path

    ! -- character arrays
    allocate (this%mname1(maxsize))
    allocate (this%pname1(maxsize))
    allocate (this%mname2(maxsize))
    allocate (this%pname2(maxsize))

    ! -- integer and real
    call mem_allocate(this%id1, maxsize, 'ID1', memoryPath)
    call mem_allocate(this%id2, maxsize, 'ID2', memoryPath)
    call mem_allocate(this%imvrtype, maxsize, 'IMVRTYPE', memoryPath)
    call mem_allocate(this%value, maxsize, 'VALUE', memoryPath)
  end subroutine construct

  !> @brief Copy the current period's mover entries from the input context
  !!
  !! Model names are read only when modelname is empty, as for an exchange
  !! mover; otherwise both are set to modelname.
  !<
  subroutine read_from_memory(this, input_mempath, input_fname, nmvr, &
                              modelname)
    ! -- modules
    use MemoryManagerModule, only: mem_setptr
    use CharacterStringModule, only: CharacterStringType
    use SimModule, only: store_error_filename
    ! -- dummy
    class(GwfMvrPeriodDataType) :: this !< GwfMvrPeriodDataType
    character(len=*), intent(in) :: input_mempath !< input context memory path
    character(len=*), intent(in) :: input_fname !< input file name
    integer(I4B), intent(out) :: nmvr !< number of mover entries read
    character(len=LENMODELNAME), intent(in) :: modelname !< name of model or empty string
    ! -- local
    integer(I4B), pointer :: nbound
    type(CharacterStringType), dimension(:), pointer, contiguous :: &
      mnames1, pnames1, mnames2, pnames2, mvrtypes
    integer(I4B), dimension(:), pointer, contiguous :: id1, id2
    real(DP), dimension(:), pointer, contiguous :: values
    character(len=LINELENGTH) :: mvrtype_char
    integer(I4B) :: i
    !
    ! -- set input context pointers
    call mem_setptr(nbound, 'NBOUND', input_mempath)
    call mem_setptr(pnames1, 'PNAME1', input_mempath)
    call mem_setptr(id1, 'ID1', input_mempath)
    call mem_setptr(pnames2, 'PNAME2', input_mempath)
    call mem_setptr(id2, 'ID2', input_mempath)
    call mem_setptr(mvrtypes, 'MVRTYPE', input_mempath)
    call mem_setptr(values, 'VALUE', input_mempath)
    if (modelname == '') then
      call mem_setptr(mnames1, 'MNAME1', input_mempath)
      call mem_setptr(mnames2, 'MNAME2', input_mempath)
    end if
    !
    ! -- number of movers, limited to MAXMVR by the loader
    nmvr = nbound
    !
    ! -- copy each mover entry
    do i = 1, nmvr
      if (modelname == '') then
        this%mname1(i) = mnames1(i)
        this%mname2(i) = mnames2(i)
      else
        this%mname1(i) = modelname
        this%mname2(i) = modelname
      end if
      this%pname1(i) = pnames1(i)
      this%id1(i) = id1(i)
      this%pname2(i) = pnames2(i)
      this%id2(i) = id2(i)
      mvrtype_char = mvrtypes(i)
      select case (mvrtype_char)
      case ('FACTOR')
        this%imvrtype(i) = 1
      case ('EXCESS')
        this%imvrtype(i) = 2
      case ('THRESHOLD')
        this%imvrtype(i) = 3
      case ('UPTO')
        this%imvrtype(i) = 4
      case default
        call store_error('Invalid mover type: '//trim(mvrtype_char))
        call store_error_filename(input_fname)
      end select
      this%value(i) = values(i)
    end do
  end subroutine read_from_memory

  !> @brief Destroy memory
  !!
  !! Deallocate memory from the memory manager.
  !!
  !<
  subroutine destroy(this)
    ! -- modules
    use MemoryManagerModule, only: mem_deallocate
    ! -- dummy
    class(GwfMvrPeriodDataType) :: this !< GwfMvrPeriodDataType

    ! -- character arrays
    deallocate (this%mname1)
    deallocate (this%pname1)
    deallocate (this%mname2)
    deallocate (this%pname2)

    ! -- integer and real
    call mem_deallocate(this%id1)
    call mem_deallocate(this%id2)
    call mem_deallocate(this%imvrtype)
    call mem_deallocate(this%value)
  end subroutine destroy

end module GwfMvrPeriodDataModule

