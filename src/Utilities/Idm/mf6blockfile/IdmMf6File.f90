!> @brief This module contains the IdmMf6FileModule
!!
!! This module contains high-level routines for loading
!! MODFLOW 6 ASCII source input. This module implements the
!! loader types that the IdmLoadModule creates and invokes.
!! It also creates and manages dynamic ASCII input loaders
!! for all supported types of MODFLOW 6 ASCII dynamic input.
!!
!<
module IdmMf6FileModule

  use KindModule, only: DP, I4B, LGP
  use SimVariablesModule, only: errmsg
  use ConstantsModule, only: LINELENGTH
  use SimModule, only: store_error, store_error_filename
  use BlockParserModule, only: BlockParserType
  use ModflowInputModule, only: ModflowInputType
  use InputLoadTypeModule, only: StaticPkgLoadBaseType, DynamicPkgLoadBaseType
  use AsciiInputLoadTypeModule, only: AsciiDynamicPkgLoadBaseType
  use NCFileVarsModule, only: NCPackageVarsType

  implicit none
  private
  public :: input_load
  public :: Mf6FileStaticPkgLoadType, Mf6FileDynamicPkgLoadType
  public :: open_mf6file

  !> @brief MF6File static loader type
  !<
  type, extends(StaticPkgLoadBaseType) :: Mf6FileStaticPkgLoadType
  contains
    procedure :: init => static_init
    procedure :: load => static_load
    procedure :: destroy => static_destroy
  end type Mf6FileStaticPkgLoadType

  !> @brief MF6File dynamic loader type
  !<
  type, extends(DynamicPkgLoadBaseType) :: Mf6FileDynamicPkgLoadType
    type(BlockParserType), pointer :: parser !< parser for MF6File period blocks
    integer(I4B), pointer :: iper => null() !< memory managed variable, loader iper
    integer(I4B), pointer :: ionper => null() !< memory managed variable, next load period
    logical(LGP), pointer :: hasperiodblocks => null() !< memory managed variable, file has a PERIOD block
    class(AsciiDynamicPkgLoadBaseType), pointer :: rp_loader => null()
    integer(I4B), allocatable :: blocks(:) !< PERIOD block numbers, backward simulation only
    integer(I4B) :: iblock = 0 !< number of the loaded PERIOD block, backward simulation only
  contains
    procedure :: init => dynamic_init
    procedure :: df => dynamic_df
    procedure :: ts_advance => dynamic_ad
    procedure :: rp => dynamic_rp
    procedure :: read_ionper => dynamic_read_ionper
    procedure, private :: scan_blocks
    procedure, private :: seek_block
    procedure, private :: skip_block
    procedure, private :: rp_backward
    procedure :: create_loader => dynamic_create_loader
    procedure :: destroy => dynamic_destroy
  end type Mf6FileDynamicPkgLoadType

contains

  !> @brief input load for traditional mf6 simulation static input file
  !<
  subroutine input_load(filename, mf6_input, component_filename, iout, nc_vars)
    use LoadMf6FileModule, only: LoadMf6FileType
    character(len=*), intent(in) :: filename
    type(ModflowInputType), intent(in) :: mf6_input
    character(len=*), intent(in) :: component_filename !< component (e.g. model) filename
    integer(I4B), intent(in) :: iout !< unit number for output
    type(NCPackageVarsType), pointer, optional, intent(in) :: nc_vars
    type(BlockParserType), allocatable, target :: parser !< block parser
    type(NCPackageVarsType), pointer :: netcdf_vars
    type(LoadMf6FileType) :: loader
    integer(I4B) :: inunit

    if (present(nc_vars)) then
      netcdf_vars => nc_vars
    else
      nullify (netcdf_vars)
    end if

    ! open input file
    inunit = open_mf6file(mf6_input%pkgtype, filename, component_filename, iout)

    ! allocate and initialize parser
    allocate (parser)
    call parser%Initialize(inunit, iout)

    ! invoke the load routine
    call loader%load(parser, mf6_input, netcdf_vars, filename, iout)

    ! clear parser file handles
    call parser%clear()

    ! cleanup
    deallocate (parser)
  end subroutine input_load

  !> @brief static loader init
  !<
  subroutine static_init(this, mf6_input, component_name, component_input_name, &
                         input_name)
    class(Mf6FileStaticPkgLoadType), intent(inout) :: this
    type(ModflowInputType), intent(in) :: mf6_input
    character(len=*), intent(in) :: component_name
    character(len=*), intent(in) :: component_input_name
    character(len=*), intent(in) :: input_name
    ! initialize base type
    call this%StaticPkgLoadType%init(mf6_input, component_name, &
                                     component_input_name, input_name)
  end subroutine static_init

  !> @brief load routine for static loader
  !<
  function static_load(this, iout) result(rp_loader)
    class(Mf6FileStaticPkgLoadType), intent(inout) :: this
    integer(I4B), intent(in) :: iout
    class(DynamicPkgLoadBaseType), pointer :: rp_loader
    class(Mf6FileDynamicPkgLoadType), pointer :: mf6_loader

    ! initialize return pointer
    nullify (rp_loader)

    ! load model package to input context
    if (this%iperblock > 0) then
      ! allocate dynamic loader
      allocate (mf6_loader)
      ! point to nc_vars structure
      mf6_loader%nc_vars => this%nc_vars
      ! nullify nc_vars pointer so it isn't deallocated
      nullify (this%nc_vars)
      ! initialize dynamic loader
      call mf6_loader%init(this%mf6_input, this%component_name, &
                           this%component_input_name, this%input_name, &
                           this%iperblock, iout)
      ! set return pointer to base dynamic loader
      rp_loader => mf6_loader
    else
      ! load static input
      call input_load(this%input_name, this%mf6_input, &
                      this%component_input_name, iout, this%nc_vars)
    end if
  end function static_load

  !> @brief static loader destroy
  !<
  subroutine static_destroy(this)
    class(Mf6FileStaticPkgLoadType), intent(inout) :: this
    ! deallocate base type
    call this%StaticPkgLoadType%destroy()
  end subroutine static_destroy

  !> @brief dynamic loader init
  !<
  subroutine dynamic_init(this, mf6_input, component_name, component_input_name, &
                          input_name, iperblock, iout)
    use MemoryManagerModule, only: mem_allocate
    use InputDefinitionModule, only: InputParamDefinitionType
    class(Mf6FileDynamicPkgLoadType), intent(inout) :: this
    type(ModflowInputType), intent(in) :: mf6_input
    character(len=*), intent(in) :: component_name
    character(len=*), intent(in) :: component_input_name
    character(len=*), intent(in) :: input_name
    integer(I4B), intent(in) :: iperblock
    integer(I4B), intent(in) :: iout
    integer(I4B) :: inunit

    ! initialize base loader
    call this%DynamicPkgLoadType%init(mf6_input, component_name, &
                                      component_input_name, input_name, &
                                      iperblock, iout)
    ! allocate scalars
    call mem_allocate(this%iper, 'IPER', mf6_input%mempath)
    call mem_allocate(this%ionper, 'IONPER', mf6_input%mempath)
    call mem_allocate(this%hasperiodblocks, 'HASPERIODBLOCKS', &
                      mf6_input%mempath)

    ! initialize
    this%iper = 0
    this%ionper = 0
    this%hasperiodblocks = .false.

    ! open input file
    inunit = open_mf6file(mf6_input%pkgtype, input_name, &
                          component_input_name, iout)

    ! allocate and initialize parser
    allocate (this%parser)
    call this%parser%Initialize(inunit, iout)

    ! allocate and initialize loader
    call this%create_loader()
  end subroutine dynamic_init

  !> @brief define routine for dynamic loader
  !<
  subroutine dynamic_df(this)
    use TdisModule, only: backward
    class(Mf6FileDynamicPkgLoadType), intent(inout) :: this
    ! invoke loader define
    call this%rp_loader%df()
    ! read first ionper
    if (backward) then
      call this%scan_blocks()
    else
      call this%read_ionper()
    end if
  end subroutine dynamic_df

  !> @brief advance routine for dynamic loader
  !<
  subroutine dynamic_ad(this)
    class(Mf6FileDynamicPkgLoadType), intent(inout) :: this
    ! invoke loader advance
    call this%rp_loader%ts_advance()
  end subroutine dynamic_ad

  !> @brief read and prepare routine for dynamic loader
  !<
  subroutine dynamic_rp(this)
    use TdisModule, only: backward, kper, nper
    class(Mf6FileDynamicPkgLoadType), intent(inout) :: this

    if (backward) then
      call this%rp_backward()
      return
    end if

    ! check if ready to load
    if (this%ionper /= kper) return

    ! dynamic load
    call this%rp_loader%rp(this%parser)

    ! update loaded iper
    this%iper = kper

    ! read next iper
    if (kper < nper) then
      call this%read_ionper()
    else
      this%ionper = nper + 1
    end if
  end subroutine dynamic_rp

  !> @brief read and prepare when stress periods run in reverse
  !!
  !! As in a forward simulation, a block applies to the period with its
  !! number and later ones, until the next block. No settings apply to
  !! periods before the first block.
  !<
  subroutine rp_backward(this)
    use MemoryManagerModule, only: get_isize, mem_setptr
    use TdisModule, only: kper, tdis_io_kper
    class(Mf6FileDynamicPkgLoadType), intent(inout) :: this
    integer(I4B), pointer :: nbound
    integer(I4B) :: iblock, isize

    ! find the block for this period
    iblock = maxval([0, pack(this%blocks, this%blocks <= tdis_io_kper())])
    if (iblock == this%iblock) return

    if (iblock > 0) then
      call this%seek_block(iblock)
      call this%rp_loader%rp(this%parser)
    else
      call get_isize('NBOUND', this%mf6_input%mempath, isize)
      if (isize > 0) then
        call mem_setptr(nbound, 'NBOUND', this%mf6_input%mempath)
        nbound = 0
      end if
    end if
    this%iblock = iblock
    this%iper = kper
  end subroutine rp_backward

  !> @brief find the numbers of the file's PERIOD blocks, up to nper
  !<
  subroutine scan_blocks(this)
    use ArrayHandlersModule, only: expandarray
    use TdisModule, only: nper
    class(Mf6FileDynamicPkgLoadType), intent(inout) :: this

    allocate (this%blocks(0))
    do
      call this%read_ionper(support_open_close=.false.)
      if (this%ionper > nper) exit
      call expandarray(this%blocks)
      this%blocks(size(this%blocks)) = this%ionper
      ! read_ionper checks the next number against iper
      this%iper = this%ionper
      call this%skip_block()
    end do
    this%iper = 0

    ! keep IONPER on the first block's number, as in forward mode
    if (size(this%blocks) > 0) this%ionper = this%blocks(1)
  end subroutine scan_blocks

  !> @brief go to the first line of a PERIOD block
  !<
  subroutine seek_block(this, iblock)
    class(Mf6FileDynamicPkgLoadType), intent(inout) :: this
    integer(I4B), intent(in) :: iblock !< block number
    character(len=LINELENGTH) :: blockname
    logical(LGP) :: found
    integer(I4B) :: ierr

    call this%parser%RewindFile()
    do
      call this%parser%GetBlock('*', found, ierr, supportOpenClose=.false., &
                                blockNameFound=blockname)
      if (.not. found) exit
      if (blockname == 'PERIOD') then
        if (this%parser%GetInteger() == iblock) then
          call this%parser%line_reader%bkspc(this%parser%GetUnit())
          call this%parser%GetBlock('PERIOD', found, ierr, &
                                    supportOpenClose=.true.)
          return
        end if
      end if
      call this%skip_block()
    end do
  end subroutine seek_block

  !> @brief read to the end of a block
  !<
  subroutine skip_block(this)
    class(Mf6FileDynamicPkgLoadType), intent(inout) :: this
    logical(LGP) :: endofblock

    endofblock = .false.
    do while (.not. endofblock)
      call this%parser%GetNextLine(endofblock)
    end do
  end subroutine skip_block

  !> @brief dynamic loader read ionper of next period block
  !<
  subroutine dynamic_read_ionper(this, support_open_close)
    use TdisModule, only: kper, nper
    class(Mf6FileDynamicPkgLoadType), intent(inout) :: this
    logical(LGP), intent(in), optional :: support_open_close
    character(len=LINELENGTH) :: line
    logical(LGP) :: isblockfound, support_oc
    integer(I4B) :: ierr
    character(len=*), parameter :: fmtblkerr = &
      &"('Looking for BEGIN PERIOD iper.  Found ', a, ' instead.')"

    support_oc = .true.
    if (present(support_open_close)) support_oc = support_open_close

    call this%parser%GetBlock('PERIOD', isblockfound, ierr, &
                              supportOpenClose=support_oc, &
                              blockRequired=.false.)
    ! set first period block IPER
    if (isblockfound) then
      ! the file has a PERIOD block, whatever its number. only set
      ! here: at end of file IONPER is nper + 1, the same value as
      ! a block numbered nper + 1, so IONPER can't tell them apart.
      ! never set false: later calls reach end of file after the
      ! last block, which would clear it for a file that has blocks.
      this%hasperiodblocks = .true.
      this%ionper = this%parser%GetInteger()
      if (this%ionper <= this%iper) then
        if (kper > 0) then
          write (errmsg, '(a, i0, a, i0, a, i0, a)') &
            'Error in stress period ', kper, &
            '. Period numbers not increasing.  Found ', this%ionper, &
            ' but last period block was assigned ', this%iper, '.'
        else
          write (errmsg, '(a, i0, a, i0, a)') &
            'Period numbers not increasing.  Found ', this%ionper, &
            ' but last period block was assigned ', this%iper, '.'
        end if
        call store_error(errmsg)
        call this%parser%StoreErrorUnit()
      end if
    else
      ! PERIOD block not found
      if (ierr < 0) then
        ! End of file found; data applies for remainder of simulation.
        this%ionper = nper + 1
      else
        ! Found invalid block
        call this%parser%GetCurrentLine(line)
        write (errmsg, fmtblkerr) adjustl(trim(line))
        call store_error(errmsg)
        call this%parser%StoreErrorUnit()
      end if
    end if
  end subroutine dynamic_read_ionper

  !> @brief allocate a dynamic loader based on load context
  !<
  subroutine dynamic_create_loader(this)
    use LayerArrayLoadModule, only: LayerArrayLoadType
    use GridArrayLoadModule, only: GridArrayLoadType
    use ListLoadModule, only: ListLoadType
    use Mf6FileSettingLoadModule, only: SettingLoadType
    use Mf6FileKeystringModule, only: KeystringLoadType
    use Mf6FileStoInputModule, only: StoInputType
    class(Mf6FileDynamicPkgLoadType), intent(inout) :: this
    class(ListLoadType), pointer :: list_loader
    class(GridArrayLoadType), pointer :: arrgrid_loader
    class(LayerArrayLoadType), pointer :: arrlayer_loader
    class(SettingLoadType), pointer :: setting_loader
    class(KeystringLoadType), pointer :: keystring_loader
    class(StoInputType), pointer :: sto_loader

    ! allocate and set loader
    if (this%mf6_input%subcomponent_type == 'STO') then
      allocate (sto_loader)
      this%rp_loader => sto_loader
    else if (this%mf6_input%subcomponent_type == 'OC' .or. &
             this%mf6_input%subcomponent_type == 'PRP') then
      allocate (setting_loader)
      this%rp_loader => setting_loader
    else if (this%has_keystring) then
      allocate (keystring_loader)
      this%rp_loader => keystring_loader
    else if (this%readasarrays) then
      allocate (arrlayer_loader)
      this%rp_loader => arrlayer_loader
    else if (this%readarraygrid) then
      allocate (arrgrid_loader)
      this%rp_loader => arrgrid_loader
    else
      allocate (list_loader)
      this%rp_loader => list_loader
    end if

    ! set nc_vars pointer
    this%rp_loader%nc_vars => this%nc_vars

    ! initialize loader
    call this%rp_loader%ainit(this%mf6_input, &
                              this%component_name, &
                              this%component_input_name, &
                              this%input_name, &
                              this%iperblock, &
                              this%parser, &
                              this%iout)
  end subroutine dynamic_create_loader

  !> @brief dynamic loader destroy
  !<
  subroutine dynamic_destroy(this)
    use MemoryManagerModule, only: mem_deallocate
    class(Mf6FileDynamicPkgLoadType), intent(inout) :: this

    ! deallocate scalars
    call mem_deallocate(this%iper)
    call mem_deallocate(this%ionper)
    call mem_deallocate(this%hasperiodblocks)

    ! deallocate loader
    nullify (this%rp_loader%nc_vars)
    call this%rp_loader%destroy()
    deallocate (this%rp_loader)

    ! deallocate parser
    call this%parser%clear()
    deallocate (this%parser)

    ! deallocate input context
    call this%DynamicPkgLoadType%destroy()
  end subroutine dynamic_destroy

  !> @brief open a model package files
  !<
  function open_mf6file(filetype, filename, component_fname, iout) result(inunit)
    use InputOutputModule, only: openfile, getunit
    character(len=*), intent(in) :: filetype
    character(len=*), intent(in) :: filename
    character(len=*), intent(in) :: component_fname
    integer(I4B), intent(in) :: iout
    integer(I4B) :: inunit

    ! initialize
    inunit = 0

    if (filename /= '') then
      ! get unit number and open file
      inunit = getunit()
      call openfile(inunit, iout, trim(adjustl(filename)), filetype, &
                    'FORMATTED', 'SEQUENTIAL', 'OLD')
    else
      write (errmsg, '(a,a,a)') &
        'File unspecified, cannot load model or package &
        &type "', trim(filetype), '".'
      call store_error(errmsg)
      call store_error_filename(component_fname)
    end if
  end function open_mf6file

end module IdmMf6FileModule
