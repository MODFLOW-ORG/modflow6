module FlowModelInterfaceModule

  use KindModule, only: DP, I4B, LGP
  use ConstantsModule, only: DONE, DZERO, DHALF, LINELENGTH, LENBUDTXT, &
                             LENPACKAGENAME, LENVARNAME, LENMEMPATH
  use SimModule, only: store_error, count_errors, store_error_unit, &
                       store_error_filename, store_warning
  use SimVariablesModule, only: errmsg
  use NumericalPackageModule, only: NumericalPackageType
  use BaseDisModule, only: DisBaseType
  use ListModule, only: ListType
  use BudgetFileReaderModule, only: BudgetFileReaderType, BudgetFileHeaderType
  use HeadFileReaderModule, only: HeadFileReaderType, HeadFileHeaderType
  use GridFileReaderModule, only: GridFileReaderType
  use PackageBudgetModule, only: PackageBudgetType
  use BudgetObjectModule, only: BudgetObjectType, budgetobject_cr_bfr
  use MemoryManagerModule, only: mem_allocate

  implicit none
  private
  public :: FlowModelInterfaceType
  public :: is_csub_storage

  type, extends(NumericalPackageType) :: FlowModelInterfaceType

    character(len=LENPACKAGENAME) :: text = '' !< text string for package
    logical, pointer :: flows_from_file => null() !< if .false., then flows come from GWF through GWF-Model exg
    type(ListType), pointer :: gwfbndlist => null() !< list of gwf stress packages
    integer(I4B), pointer :: iflowsupdated => null() !< flows were updated for this time step
    integer(I4B), dimension(:), pointer, contiguous :: ibound => null() !< pointer to this model ibound
    real(DP), dimension(:), pointer, contiguous :: gwfflowja => null() !< pointer to the GWF flowja array
    real(DP), dimension(:, :), pointer, contiguous :: gwfspdis => null() !< pointer to npf specific discharge array
    real(DP), dimension(:), pointer, contiguous :: gwfhead => null() !< pointer to the GWF head array
    real(DP), dimension(:), pointer, contiguous :: gwfsat => null() !< pointer to the GWF saturation array
    integer(I4B), dimension(:), pointer, contiguous :: ibdgwfsat0 => null() !< mark cells with saturation = 0 to exclude from dispersion
    integer(I4B), pointer :: idryinactive => null() !< mark cells with an additional flag to exclude from deactivation (gwe will simulate conduction through dry cells)
    real(DP), dimension(:), pointer, contiguous :: gwfstrgss => null() !< pointer to flow model QSTOSS
    real(DP), dimension(:), pointer, contiguous :: gwfstrgsy => null() !< pointer to flow model QSTOSY
    real(DP), dimension(:), pointer, contiguous :: gwfstrgcsub => null() !< total CSUB storage flow in each cell
    integer(I4B), dimension(:), pointer, contiguous :: gwfceltyp => null() !< pointer to flow model NPF icelltype
    integer(I4B), pointer :: igwfspdis => null() !< indicates if gwfspdis is available
    integer(I4B), pointer :: igwfstrgss => null() !< indicates if gwfstrgss is available
    integer(I4B), pointer :: igwfstrgsy => null() !< indicates if gwfstrgsy is available
    integer(I4B), pointer :: igwfstrgcsub => null() !< indicates if gwfstrgcsub is available
    integer(I4B), pointer :: igwfceltyp => null() !< indicates if gwfceltyp is available
    integer(I4B), pointer :: iubud => null() !< unit number GWF budget file
    integer(I4B), pointer :: iuhds => null() !< unit number GWF head file
    integer(I4B), pointer :: iumvr => null() !< unit number GWF mover budget file
    integer(I4B), pointer :: iugrb => null() !< unit number binary grid file
    integer(I4B), pointer :: nflowpack => null() !< number of GWF flow packages
    integer(I4B), dimension(:), pointer, contiguous :: igwfmvrterm => null() !< flag to indicate that gwf package is a mover term
    type(BudgetFileReaderType) :: bfr !< budget file reader
    type(HeadFileReaderType) :: hfr !< head file reader
    type(GridFileReaderType) :: gfr !< grid file reader
    type(PackageBudgetType), dimension(:), allocatable :: gwfpackages !< used to get flows between a package and gwf
    type(BudgetObjectType), pointer :: mvrbudobj => null() !< pointer to the mover budget object
    character(len=16), dimension(:), allocatable :: flowpacknamearray !< array of boundary package names (e.g. LAK-1, SFR-3, etc.)
    character(len=LENVARNAME) :: depvartype = ''

  contains

    procedure :: advance_bfr
    procedure :: advance_hfr
    procedure :: allocate_arrays
    procedure :: allocate_gwfpackages
    procedure :: allocate_scalars
    procedure :: check_backward_period
    procedure :: check_backward_time
    procedure :: check_bfr_cells
    procedure :: check_grid_connections
    procedure :: model_string
    procedure :: deallocate_gwfpackages
    procedure :: finalize_bfr
    procedure :: finalize_hfr
    procedure :: fmi_ar
    procedure :: fmi_da
    procedure :: fmi_df
    procedure :: get_package_index
    procedure :: initialize_bfr
    procedure :: initialize_gwfterms_from_bfr
    procedure :: initialize_gwfterms_from_gwfbndlist
    procedure :: initialize_hfr
    procedure :: single_steady_step
    procedure :: source_options
    procedure :: source_packagedata
    procedure :: source_packagedata_other
    procedure :: read_grid

  end type FlowModelInterfaceType

contains

  !> @brief Define the flow model interface
  !<
  subroutine fmi_df(this, dis, idryinactive)
    ! -- modules
    ! -- dummy
    class(FlowModelInterfaceType) :: this
    class(DisBaseType), pointer, intent(in) :: dis
    integer(I4B), intent(in) :: idryinactive
    ! -- formats
    character(len=*), parameter :: fmtfmi = &
      "(1x,/1x,'FMI -- FLOW MODEL INTERFACE, VERSION 2, 8/17/2023',            &
      &' INPUT READ FROM MEMPATH: ', A, //)"
    character(len=*), parameter :: fmtfmi0 = &
                    "(1x,/1x,'FMI -- FLOW MODEL INTERFACE,'&
                    &' VERSION 2, 8/17/2023')"
    !
    ! --print a message identifying the FMI package.
    if (this%iout > 0) then
      if (this%inunit /= 0) then
        write (this%iout, fmtfmi) this%input_mempath
      else
        write (this%iout, fmtfmi0)
        if (this%flows_from_file) then
          write (this%iout, '(a)') '  FLOWS ARE ASSUMED TO BE ZERO.'
        else
          write (this%iout, '(a)') '  FLOWS PROVIDED BY A GWF MODEL IN THIS &
            &SIMULATION'
        end if
      end if
    end if
    !
    ! -- Store pointers
    this%dis => dis
    !
    ! -- Read fmi options
    if (this%inunit /= 0) then
      call this%source_options()
    end if
    !
    ! -- Read packagedata options
    if (this%inunit /= 0 .and. this%flows_from_file) then
      call this%source_packagedata()
      call this%initialize_gwfterms_from_bfr()
    end if
    !
    ! -- If GWF-Model exchange is active, setup flow terms
    if (.not. this%flows_from_file) then
      call this%initialize_gwfterms_from_gwfbndlist()
    end if
    !
    ! -- Set flag that stops dry flows from being deactivated in a GWE
    !    transport model since conduction will still be simulated.
    !    0: GWE (skip deactivation step); 1: GWT (default: use existing code)
    this%idryinactive = idryinactive
  end subroutine fmi_df

  !> @brief Allocate the package
  !<
  subroutine fmi_ar(this, ibound)
    ! -- modules
    ! -- dummy
    class(FlowModelInterfaceType) :: this
    integer(I4B), dimension(:), pointer, contiguous :: ibound
    !
    ! -- store pointers to arguments that were passed in
    this%ibound => ibound
    !
    ! -- Allocate arrays
    call this%allocate_arrays(this%dis%nodes)
  end subroutine fmi_ar

  !> @brief Deallocate variables
  !<
  subroutine fmi_da(this)
    ! -- modules
    use MemoryManagerModule, only: mem_deallocate
    ! -- dummy
    class(FlowModelInterfaceType) :: this
    ! -- todo: finalize hfr and bfr either here or in a finalize routine
    !
    ! -- deallocate any memory stored with gwfpackages
    call this%deallocate_gwfpackages()
    !
    ! -- deallocate fmi arrays
    if (allocated(this%gwfpackages)) then
      deallocate (this%gwfpackages)
      deallocate (this%flowpacknamearray)
      call mem_deallocate(this%igwfmvrterm)
    end if
    call mem_deallocate(this%ibdgwfsat0)
    !
    if (this%flows_from_file) then
      call mem_deallocate(this%gwfstrgss)
      call mem_deallocate(this%gwfstrgsy)
      call mem_deallocate(this%gwfstrgcsub)
      call mem_deallocate(this%gwfceltyp)
    end if
    !
    ! -- special treatment, these could be from mem_checkin
    call mem_deallocate(this%gwfhead, 'GWFHEAD', this%memoryPath)
    call mem_deallocate(this%gwfsat, 'GWFSAT', this%memoryPath)
    call mem_deallocate(this%gwfspdis, 'GWFSPDIS', this%memoryPath)
    call mem_deallocate(this%gwfflowja, 'GWFFLOWJA', this%memoryPath)
    !
    ! -- deallocate scalars
    call mem_deallocate(this%flows_from_file)
    call mem_deallocate(this%iflowsupdated)
    call mem_deallocate(this%igwfspdis)
    call mem_deallocate(this%igwfstrgss)
    call mem_deallocate(this%igwfstrgsy)
    call mem_deallocate(this%igwfstrgcsub)
    call mem_deallocate(this%igwfceltyp)
    call mem_deallocate(this%iubud)
    call mem_deallocate(this%iuhds)
    call mem_deallocate(this%iumvr)
    call mem_deallocate(this%iugrb)
    call mem_deallocate(this%nflowpack)
    call mem_deallocate(this%idryinactive)
    !
    ! -- deallocate parent
    call this%NumericalPackageType%da()
  end subroutine fmi_da

  !> @brief Allocate scalars
  !<
  subroutine allocate_scalars(this)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate, mem_setptr
    use MemoryManagerExtModule, only: mem_set_value
    ! -- dummy
    class(FlowModelInterfaceType) :: this
    ! -- local
    !
    ! -- allocate scalars in NumericalPackageType
    call this%NumericalPackageType%allocate_scalars()
    !
    ! -- Allocate
    call mem_allocate(this%flows_from_file, 'FLOWS_FROM_FILE', this%memoryPath)
    call mem_allocate(this%iflowsupdated, 'IFLOWSUPDATED', this%memoryPath)
    call mem_allocate(this%igwfspdis, 'IGWFSPDIS', this%memoryPath)
    call mem_allocate(this%igwfstrgss, 'IGWFSTRGSS', this%memoryPath)
    call mem_allocate(this%igwfstrgsy, 'IGWFSTRGSY', this%memoryPath)
    call mem_allocate(this%igwfstrgcsub, 'IGWFSTRGCSUB', this%memoryPath)
    call mem_allocate(this%igwfceltyp, 'IGWFCELTYP', this%memoryPath)
    call mem_allocate(this%iubud, 'IUBUD', this%memoryPath)
    call mem_allocate(this%iuhds, 'IUHDS', this%memoryPath)
    call mem_allocate(this%iumvr, 'IUMVR', this%memoryPath)
    call mem_allocate(this%iugrb, 'IUGRB', this%memoryPath)
    call mem_allocate(this%nflowpack, 'NFLOWPACK', this%memoryPath)
    call mem_allocate(this%idryinactive, "IDRYINACTIVE", this%memoryPath)
    !
    ! !
    ! -- Initialize
    this%flows_from_file = .true.
    this%iflowsupdated = 1
    this%igwfspdis = 0
    this%igwfstrgss = 0
    this%igwfstrgsy = 0
    this%igwfstrgcsub = 0
    this%igwfceltyp = 0
    this%iubud = 0
    this%iuhds = 0
    this%iumvr = 0
    this%iugrb = 0
    this%nflowpack = 0
    this%idryinactive = 1
  end subroutine allocate_scalars

  !> @brief Allocate arrays
  !<
  subroutine allocate_arrays(this, nodes)
    use MemoryManagerModule, only: mem_allocate
    !modules
    use ConstantsModule, only: DZERO
    ! -- dummy
    class(FlowModelInterfaceType) :: this
    integer(I4B), intent(in) :: nodes
    ! -- local
    integer(I4B) :: n
    !
    ! -- Allocate ibdgwfsat0, which is an indicator array marking cells with
    !    saturation greater than 0.0 with a value of 1
    call mem_allocate(this%ibdgwfsat0, nodes, 'IBDGWFSAT0', this%memoryPath)
    do n = 1, nodes
      this%ibdgwfsat0(n) = 1
    end do
    !
    ! -- Allocate differently depending on whether or not flows are
    !    being read from a file.
    if (this%flows_from_file) then
      call mem_allocate(this%gwfflowja, this%dis%con%nja, &
                        'GWFFLOWJA', this%memoryPath)
      call mem_allocate(this%gwfsat, nodes, 'GWFSAT', this%memoryPath)
      call mem_allocate(this%gwfhead, nodes, 'GWFHEAD', this%memoryPath)
      call mem_allocate(this%gwfspdis, 3, nodes, 'GWFSPDIS', this%memoryPath)
      do n = 1, nodes
        this%gwfsat(n) = DONE
        this%gwfhead(n) = DZERO
        this%gwfspdis(:, n) = DZERO
      end do
      do n = 1, size(this%gwfflowja)
        this%gwfflowja(n) = DZERO
      end do
      !
      ! -- allocate and initialize storage arrays
      if (this%igwfstrgss == 0) then
        call mem_allocate(this%gwfstrgss, 1, 'GWFSTRGSS', this%memoryPath)
      else
        call mem_allocate(this%gwfstrgss, nodes, 'GWFSTRGSS', this%memoryPath)
      end if
      if (this%igwfstrgsy == 0) then
        call mem_allocate(this%gwfstrgsy, 1, 'GWFSTRGSY', this%memoryPath)
      else
        call mem_allocate(this%gwfstrgsy, nodes, 'GWFSTRGSY', this%memoryPath)
      end if
      if (this%igwfstrgcsub == 0) then
        call mem_allocate(this%gwfstrgcsub, 1, 'GWFSTRGCSUB', this%memoryPath)
      else
        call mem_allocate(this%gwfstrgcsub, nodes, 'GWFSTRGCSUB', &
                          this%memoryPath)
      end if
      do n = 1, size(this%gwfstrgss)
        this%gwfstrgss(n) = DZERO
      end do
      do n = 1, size(this%gwfstrgsy)
        this%gwfstrgsy(n) = DZERO
      end do
      do n = 1, size(this%gwfstrgcsub)
        this%gwfstrgcsub(n) = DZERO
      end do
      ! allocate and initialize cell type array. if the FMI is in a separate
      ! simulation from the GWF model, we expect cell type to have been read
      ! already if the binary grid file was provided to FMI. otherwise don't
      ! initialize the cell type array to any default; unless it is received
      ! from GWF NPF by an EXG it's undefined as indicated by igwfceltyp = 0
      if (this%igwfceltyp == 0) &
        call mem_allocate(this%gwfceltyp, nodes, 'GWFCELTYP', this%memoryPath)
      !
      ! -- If there is no fmi package, then there are no flows at all or a
      !    connected GWF model, so allocate gwfpackages to zero
      if (this%inunit == 0) call this%allocate_gwfpackages(this%nflowpack)
    end if
  end subroutine allocate_arrays

  !> @brief Source input options for package
  !<
  subroutine source_options(this)
    ! -- modules
    use MemoryManagerExtModule, only: mem_set_value
    ! -- dummy
    class(FlowModelInterfaceType) :: this
    ! -- local
    logical(LGP) :: found_ipakcb
    character(len=*), parameter :: fmtisvflow = &
      "(4x,'CELL-BY-CELL FLOW INFORMATION WILL BE SAVED TO BINARY FILE &
      &WHENEVER ICBCFL IS NOT ZERO AND FLOW IMBALANCE CORRECTION ACTIVE.')"

    ! -- source package input
    call mem_set_value(this%ipakcb, 'SAVE_FLOWS', this%input_mempath, &
                       found_ipakcb)

    write (this%iout, '(1x,a)') 'PROCESSING FMI OPTIONS'

    if (found_ipakcb) then
      this%ipakcb = -1
      write (this%iout, fmtisvflow)
    end if

    write (this%iout, '(1x,a)') 'END OF FMI OPTIONS'
  end subroutine source_options

  !> @brief Source input options for package
  !<
  subroutine source_packagedata(this)
    ! -- modules
    use MemoryManagerModule, only: mem_setptr, get_isize
    use MemoryManagerExtModule, only: mem_set_value, memorystore_release
    use CharacterStringModule, only: CharacterStringType
    use OpenSpecModule, only: ACCESS, FORM
    use ConstantsModule, only: LINELENGTH, DEM6, LENPACKAGENAME
    use InputOutputModule, only: getunit, openfile, urdaux
    ! -- dummy
    class(FlowModelInterfaceType) :: this
    ! -- local
    type(CharacterStringType), dimension(:), contiguous, &
      pointer :: flowtypes
    type(CharacterStringType), dimension(:), contiguous, &
      pointer :: fileops
    type(CharacterStringType), dimension(:), contiguous, &
      pointer :: fnames
    character(len=*), parameter :: errnobud = &
                       'GWFBUDGET must be specified in the FMI PACKAGEDATA &
      &block.'
    character(len=*), parameter :: warnnohds = &
                       'GWFHEAD not specified in the FMI PACKAGEDATA block. &
      &Cells that go dry in the flow model will be treated as active.'
    character(len=LINELENGTH) :: flowtype, fileop, fname
    integer(I4B) :: inunit, n, isize
    logical(LGP) :: exist

    call get_isize('FLOWTYPE', this%input_mempath, isize)
    if (isize < 0) then
      call store_error(errnobud)
      call store_error_filename(this%input_fname)
    end if

    call mem_setptr(flowtypes, 'FLOWTYPE', this%input_mempath)
    call mem_setptr(fileops, 'FILEIN', this%input_mempath)
    call mem_setptr(fnames, 'FNAME', this%input_mempath)

    write (this%iout, '(1x,a)') 'PROCESSING FMI PACKAGEDATA'

    do n = 1, size(flowtypes)
      flowtype = flowtypes(n)
      fileop = fileops(n)
      fname = fnames(n)

      inquire (file=trim(fname), exist=exist)
      if (.not. exist) then
        call store_error('Could not find file '//trim(fname))
        cycle
      end if

      if (fileop /= 'FILEIN') then
        call store_error('Unexpected packagedata input keyword read: "' &
                         //trim(fileop)//'".')
        cycle
      end if

      select case (flowtype)
      case ('GWFBUDGET')
        inunit = getunit()
        call openfile(inunit, this%iout, fname, 'DATA(BINARY)', FORM, &
                      ACCESS, 'OLD')
        this%iubud = inunit
        call this%initialize_bfr()
      case ('GWFHEAD')
        inunit = getunit()
        call openfile(inunit, this%iout, fname, 'DATA(BINARY)', FORM, &
                      ACCESS, 'OLD')
        this%iuhds = inunit
        call this%initialize_hfr()
      case ('GWFMOVER')
        inunit = getunit()
        call openfile(inunit, this%iout, fname, 'DATA(BINARY)', FORM, &
                      ACCESS, 'OLD')
        this%iumvr = inunit
        call budgetobject_cr_bfr(this%mvrbudobj, 'MVT', this%iumvr, &
                                 this%iout)
        call this%mvrbudobj%fill_from_bfr(this%dis, this%iout)
      case ('GWFGRID')
        inunit = getunit()
        call openfile(inunit, this%iout, fname, 'DATA(BINARY)', &
                      FORM, ACCESS, 'OLD')
        this%iugrb = inunit
        call this%read_grid()
      case default
        call this%source_packagedata_other(flowtype, fname)
      end select
    end do

    write (this%iout, '(1x,a)') 'END OF FMI PACKAGEDATA'

    if (this%iubud == 0) call store_error(errnobud)
    if (this%iuhds == 0) call store_warning(warnnohds)

    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if

    call memorystore_release('FLOWTYPE', this%input_mempath)
    call memorystore_release('FILEIN', this%input_mempath)
    call memorystore_release('FNAME', this%input_mempath)
  end subroutine source_packagedata

  !> @brief Source a packagedata entry with a model-specific flow type
  subroutine source_packagedata_other(this, flowtype, fname)
    class(FlowModelInterfaceType) :: this
    character(len=*), intent(in) :: flowtype !< packagedata flow type
    character(len=*), intent(in) :: fname !< packagedata file name

    write (errmsg, '(a,3(1x,a))') &
      'UNKNOWN', trim(adjustl(this%text)), 'PACKAGEDATA:', trim(flowtype)
    call store_error(errmsg)
  end subroutine source_packagedata_other

  !> @brief Read/validate flow model grid
  !<
  subroutine read_grid(this)
    ! -- modules
    use DisModule, only: DisType
    use DisvModule, only: DisvType
    use DisuModule, only: DisuType
    use Dis2dModule, only: Dis2dType
    use Disv2dModule, only: Disv2dType
    use Disv1dModule, only: Disv1dType
    ! -- dummy
    class(FlowModelInterfaceType) :: this
    ! -- local
    integer(I4B) :: user_nodes
    integer(I4B), allocatable :: idomain1d(:), idomain2d(:, :), idomain3d(:, :, :)
    character(len=LENVARNAME) :: dis_type
    ! -- formats
    character(len=*), parameter :: fmtdiserr = &
      "('Error in ',a,': Models do not have the same discretization. &
      &GWF model has ', i0, ' user nodes, this model has ', i0, '. &
      &Ensure discretization packages, including IDOMAIN, are identical.')"
    character(len=*), parameter :: fmtidomerr = &
      "('Error in ',a,': models do not have the same discretization. &
      &Models have different IDOMAIN arrays. &
      &Ensure discretization packages, including IDOMAIN, are identical.')"
    character(len=*), parameter :: fmttypeerr = &
      "('The grid file is for a ', a, ' grid and ', a, ' uses a ', a, &
      &' grid. Ensure discretization packages, including IDOMAIN, are &
      &identical.')"
    character(len=*), parameter :: fmtdimerr = &
      "('The grid file dimensions differ from the dimensions of ', a, '. &
      &Ensure discretization packages, including IDOMAIN, are identical.')"

    call this%gfr%initialize(this%iugrb)

    ! check that the grid types are the same
    call this%dis%get_dis_type(dis_type)
    if (trim(this%gfr%grid_type) /= trim(dis_type)) then
      write (errmsg, fmttypeerr) trim(this%gfr%grid_type), &
        trim(this%model_string()), trim(dis_type)
      call store_error(errmsg, terminate=.TRUE.)
    end if

    ! load icelltype array
    if (this%gfr%has_variable("ICELLTYPE")) then
      this%igwfceltyp = 1
      call mem_allocate(this%gwfceltyp, this%dis%nodesuser, &
                        'GWFCELTYP', this%memoryPath)
      call this%gfr%read_int_1d_into("ICELLTYPE", this%gwfceltyp)
    end if

    ! check grid equivalence
    select case (this%gfr%grid_type)
    case ('DIS')
      select type (dis => this%dis)
      type is (DisType)
        user_nodes = this%gfr%read_int("NCELLS")
        if (user_nodes /= this%dis%nodesuser) then
          write (errmsg, fmtdiserr) &
            trim(this%text), user_nodes, this%dis%nodesuser
          call store_error(errmsg, terminate=.TRUE.)
        end if
        if (this%gfr%read_int("NLAY") /= dis%nlay .or. &
            this%gfr%read_int("NROW") /= dis%nrow .or. &
            this%gfr%read_int("NCOL") /= dis%ncol) then
          write (errmsg, fmtdimerr) trim(this%model_string())
          call store_error(errmsg, terminate=.TRUE.)
        end if
        idomain1d = this%gfr%read_int_1d("IDOMAIN")
        idomain3d = reshape(idomain1d, [ &
                            this%gfr%read_int("NCOL"), &
                            this%gfr%read_int("NROW"), &
                            this%gfr%read_int("NLAY") &
                            ])
        if (.not. all(dis%idomain == idomain3d)) then
          write (errmsg, fmtidomerr) trim(this%text)
          call store_error(errmsg, terminate=.TRUE.)
        end if
      end select
    case ('DISV')
      select type (dis => this%dis)
      type is (DisvType)
        user_nodes = this%gfr%read_int("NCELLS")
        if (user_nodes /= this%dis%nodesuser) then
          write (errmsg, fmtdiserr) &
            trim(this%text), user_nodes, this%dis%nodesuser
          call store_error(errmsg, terminate=.TRUE.)
        end if
        if (this%gfr%read_int("NLAY") /= dis%nlay .or. &
            this%gfr%read_int("NCPL") /= dis%ncpl) then
          write (errmsg, fmtdimerr) trim(this%model_string())
          call store_error(errmsg, terminate=.TRUE.)
        end if
        idomain1d = this%gfr%read_int_1d("IDOMAIN")
        idomain2d = reshape(idomain1d, [ &
                            this%gfr%read_int("NCPL"), &
                            this%gfr%read_int("NLAY") &
                            ])
        if (.not. all(dis%idomain == idomain2d)) then
          write (errmsg, fmtidomerr) trim(this%text)
          call store_error(errmsg, terminate=.TRUE.)
        end if
      end select
    case ('DISU')
      select type (dis => this%dis)
      type is (DisuType)
        user_nodes = this%gfr%read_int("NODES")
        if (user_nodes /= this%dis%nodesuser) then
          write (errmsg, fmtdiserr) &
            trim(this%text), user_nodes, this%dis%nodesuser
          call store_error(errmsg, terminate=.TRUE.)
        end if
        idomain1d = this%gfr%read_int_1d("IDOMAIN")
        if (.not. all(dis%idomain == idomain1d)) then
          write (errmsg, fmtidomerr) trim(this%text)
          call store_error(errmsg, terminate=.TRUE.)
        end if
      end select
    case ('DIS2D')
      select type (dis => this%dis)
      type is (Dis2dType)
        user_nodes = this%gfr%read_int("NCELLS")
        if (user_nodes /= this%dis%nodesuser) then
          write (errmsg, fmtdiserr) &
            trim(this%text), user_nodes, this%dis%nodesuser
          call store_error(errmsg, terminate=.TRUE.)
        end if
        if (this%gfr%read_int("NROW") /= dis%nrow .or. &
            this%gfr%read_int("NCOL") /= dis%ncol) then
          write (errmsg, fmtdimerr) trim(this%model_string())
          call store_error(errmsg, terminate=.TRUE.)
        end if
        idomain1d = this%gfr%read_int_1d("IDOMAIN")
        idomain2d = reshape(idomain1d, [ &
                            this%gfr%read_int("NCOL"), &
                            this%gfr%read_int("NROW") &
                            ])
        if (.not. all(dis%idomain == idomain2d)) then
          write (errmsg, fmtidomerr) trim(this%text)
          call store_error(errmsg, terminate=.TRUE.)
        end if
      end select
    case ('DISV2D')
      select type (dis => this%dis)
      type is (Disv2dType)
        user_nodes = this%gfr%read_int("NODES")
        if (user_nodes /= this%dis%nodesuser) then
          write (errmsg, fmtdiserr) &
            trim(this%text), user_nodes, this%dis%nodesuser
          call store_error(errmsg, terminate=.TRUE.)
        end if
        idomain1d = this%gfr%read_int_1d("IDOMAIN")
        if (.not. all(dis%idomain == idomain1d)) then
          write (errmsg, fmtidomerr) trim(this%text)
          call store_error(errmsg, terminate=.TRUE.)
        end if
      end select
    case ('DISV1D')
      select type (dis => this%dis)
      type is (Disv1dType)
        user_nodes = this%gfr%read_int("NCELLS")
        if (user_nodes /= this%dis%nodesuser) then
          write (errmsg, fmtdiserr) &
            trim(this%text), user_nodes, this%dis%nodesuser
          call store_error(errmsg, terminate=.TRUE.)
        end if
        idomain1d = this%gfr%read_int_1d("IDOMAIN")
        if (.not. all(dis%idomain == idomain1d)) then
          write (errmsg, fmtidomerr) trim(this%text)
          call store_error(errmsg, terminate=.TRUE.)
        end if
      end select
    end select

    if (allocated(idomain3d)) deallocate (idomain3d)
    if (allocated(idomain2d)) deallocate (idomain2d)
    if (allocated(idomain1d)) deallocate (idomain1d)

    ! check that the cells are connected the same way
    call this%check_grid_connections()

    call this%gfr%finalize()
  end subroutine read_grid

  !> @brief Check the cell connections of the grid file against this model
  !<
  subroutine check_grid_connections(this)
    class(FlowModelInterfaceType) :: this
    ! -- local
    integer(I4B), allocatable :: ia(:), ja(:)
    integer(I4B) :: n, ipos
    logical(LGP) :: same
    ! -- formats
    character(len=*), parameter :: fmtconerr = &
      "('The flow model and ', a, ' do not have the same cell connections. &
      &Ensure discretization packages, including IDOMAIN, are identical.')"
    !
    ia = this%gfr%read_int_1d("IA")
    ja = this%gfr%read_int_1d("JA")
    same = size(ia) == size(this%dis%con%iausr) .and. &
           size(ja) == size(this%dis%con%jausr)
    if (same) then
      do n = 1, size(ia)
        if (ia(n) /= this%dis%con%iausr(n)) then
          same = .false.
          exit
        end if
      end do
    end if
    if (same) then
      do ipos = 1, size(ja)
        if (ja(ipos) /= this%dis%con%jausr(ipos)) then
          same = .false.
          exit
        end if
      end do
    end if
    if (.not. same) then
      write (errmsg, fmtconerr) trim(this%model_string())
      call store_error(errmsg)
    end if
  end subroutine check_grid_connections

  !> @brief Initialize the budget file reader
  !!
  !! The flow model connections in the budget file must match the
  !! connections of this model.
  !<
  subroutine initialize_bfr(this)
    use TdisModule, only: backward
    class(FlowModelInterfaceType) :: this
    integer(I4B) :: ncrbud
    ! -- formats
    character(len=*), parameter :: fmtnjaerr = &
      "('The budget file has ', i0, ' flow model connections and ', a, &
      &' has ', i0, '. The model grid, including IDOMAIN, must be the same &
      &as the grid of the flow model.')"
    !
    this%bfr%backward = backward
    call this%bfr%initialize(this%iubud, this%iout, ncrbud)
    !
    ! -- check that the flow model and this model have the same connections
    if (this%bfr%hasimeth1flowja) then
      if (size(this%bfr%flowja) /= this%dis%con%nja) then
        write (errmsg, fmtnjaerr) size(this%bfr%flowja), &
          trim(this%model_string()), this%dis%con%nja
        call store_error(errmsg)
      end if
    end if
    !
    ! -- check that the flow model and this model have the same active cells
    call this%check_bfr_cells()
  end subroutine initialize_bfr

  !> @brief Check the active cells of the budget file against this model
  !!
  !! The DATA-SPDIS or DATA-SAT record of the first time step lists every
  !! active cell of the flow model by user node number.
  !<
  subroutine check_bfr_cells(this)
    class(FlowModelInterfaceType) :: this
    ! -- local
    integer(I4B), parameter :: maxcells = 20
    integer(I4B) :: i, iterm, nu, ncells
    logical(LGP) :: success
    character(len=LINELENGTH) :: nodestr, mstr
    ! -- formats
    character(len=*), parameter :: fmtcellerr = &
      "('Cell ', a, ' is active in the flow model but not in ', &
      &a, '.')"
    character(len=*), parameter :: fmtncellerr = &
      "('Cells active in the flow model but not in ', a, ': ', i0, &
      &' (up to ', i0, ' are listed). The model grid, including IDOMAIN, &
      &must be the same as the grid of the flow model.')"
    character(len=*), parameter :: fmtnodeerr = &
      "('The budget file has ', i0, ' active flow model cells and ', a, &
      &' has ', i0, '. The model grid, including IDOMAIN, must be the same &
      &as the grid of the flow model.')"
    !
    mstr = this%model_string()
    do iterm = 1, this%bfr%nbudterms
      call this%bfr%read_record(success)
      if (.not. success) exit
      select type (h => this%bfr%header)
      type is (BudgetFileHeaderType)
        if (trim(adjustl(h%budtxt)) /= 'DATA-SPDIS' .and. &
            trim(adjustl(h%budtxt)) /= 'DATA-SAT') cycle
        ! -- a listed cell of this grid must be active in this model;
        !    numbers outside the grid are skipped, as in advance_bfr
        ncells = 0
        do i = 1, h%nlist
          nu = this%bfr%nodesrc(i)
          if (nu < 1 .or. nu > this%dis%nodesuser) cycle
          if (this%dis%get_nodenumber(nu, 0) <= 0) then
            ncells = ncells + 1
            if (ncells <= maxcells) then
              call this%dis%nodeu_to_string(nu, nodestr)
              write (errmsg, fmtcellerr) trim(adjustl(nodestr)), trim(mstr)
              call store_error(errmsg)
            end if
          end if
        end do
        if (ncells > 0) then
          write (errmsg, fmtncellerr) trim(mstr), ncells, maxcells
          call store_error(errmsg)
        end if
        if (h%nlist /= this%dis%nodes) then
          write (errmsg, fmtnodeerr) h%nlist, trim(mstr), this%dis%nodes
          call store_error(errmsg)
        end if
        exit
      end select
    end do
    call this%bfr%rewind()
  end subroutine check_bfr_cells

  !> @brief Return the model type and name for messages
  !<
  function model_string(this) result(str)
    use MemoryManagerModule, only: mem_setptr
    use MemoryHelperModule, only: create_mem_path
    class(FlowModelInterfaceType) :: this
    character(len=LINELENGTH) :: str
    ! -- local
    character(len=:), pointer :: macronym
    !
    call mem_setptr(macronym, 'MACRONYM', create_mem_path(this%name_model))
    str = trim(macronym)//' model '//trim(this%name_model)
  end function model_string

  !> @brief Advance the budget file reader
  !!
  !! Advance the budget file reader by reading the next chunk
  !! of information for the current time step and stress period.
  !! In backward mode all flows are negated.
  !<
  subroutine advance_bfr(this)
    ! -- modules
    use TdisModule, only: kstp, kper, endofsimulation, &
                          period_number, step_number
    ! -- dummy
    class(FlowModelInterfaceType) :: this
    ! -- local
    logical :: success
    integer(I4B) :: n
    integer(I4B) :: ipos
    integer(I4B) :: nu, nr
    integer(I4B) :: ip, i, ii
    integer(I4B) :: prev_gwf_kper
    real(DP) :: qsign
    logical :: readnext
    ! -- format
    character(len=*), parameter :: fmtkstpkper = &
                 "(1x,/1x,'FMI READING BUDGET TERMS &
                 &FOR KSTP ', i0, ' KPER ', i0)"
    character(len=*), parameter :: fmtbudkstpkper = &
      "(1x,/1x, 'FMI SETTING BUDGET TERMS &
      &FOR KSTP ', i0, ' AND KPER ',        &
      &i0, ' TO BUDGET FILE TERMS FROM &
      &KSTP ', i0, ' AND KPER ', i0)"
    character(len=*), parameter :: fmtbadtdis = &
      "(4x, 'TIME DISCRETIZATION IN BUDGET FILE &
      &IS INCOMPATIBLE WITH TIME DISCRETIZATION IN COUPLED MODEL. &
      &IF THERE IS MORE THAN ONE TIME STEP IN THE BUDGET FILE FOR A &
      &GIVEN STRESS PERIOD, BUDGET FILE TIME STEPS MUST MATCH THE &
      &COUPLED MODEL TIME STEPS ONE-FOR-ONE IN THAT STRESS PERIOD.')"
    !
    ! -- If the latest record read from the budget file is from a stress
    ! -- period with only one time step, reuse that record (do not read a
    ! -- new record) if the running model is still in that same stress period,
    ! -- or if that record is the last one in the budget file.
    ! -- In backward mode the file is traversed in reverse, so the period
    ! -- boundary condition is headernext%kper == header%kper - 1.
    readnext = .true.
    if (kstp * kper > 1) then
      if (this%bfr%header%kstp == 1) then
        if (this%bfr%endoffile) then
          readnext = .false.
        else if (.not. this%bfr%backward .and. &
                 this%bfr%header%kper == kper .and. &
                 this%bfr%headernext%kper == kper + 1) then
          readnext = .false.
        else if (this%bfr%backward .and. kstp > 1 .and. &
                 this%bfr%headernext%kper == this%bfr%header%kper - 1) then
          readnext = .false.
        end if
      else if (this%bfr%endoffile .and. .not. this%bfr%backward) then
        write (errmsg, '(4x,a)') 'REACHED END OF GWF BUDGET &
          &FILE BEFORE READING SUFFICIENT BUDGET INFORMATION FOR THIS &
          &SIMULATION.'
        call store_error(errmsg)
        call store_error_unit(this%iubud)
      end if
    end if
    !
    ! -- Read the next record
    if (readnext) then
      !
      ! -- Write the current time step and stress period
      write (this%iout, fmtkstpkper) step_number(), period_number()
      !
      ! -- Save GWF kper before reading to verify backward progression
      prev_gwf_kper = this%bfr%header%kper
      !
      ! -- Flows change sign in backward mode
      qsign = DONE
      if (this%bfr%backward) qsign = -DONE
      !
      ! -- loop through the budget terms for this stress period
      !    i is the counter for gwf flow packages
      ip = 1
      do n = 1, size(this%gwfstrgcsub)
        this%gwfstrgcsub(n) = DZERO
      end do
      do n = 1, this%bfr%nbudterms
        call this%bfr%read_record(success, this%iout)
        if (.not. success) then
          write (errmsg, '(4x,a)') 'GWF BUDGET READ NOT SUCCESSFUL'
          call store_error(errmsg)
          call store_error_unit(this%iubud)
        end if
        !
        ! -- Forward mode: GWF period and step must match the model's.
        ! -- Backward mode: see backward_record_matches.
        if (.not. this%bfr%backward) then
          if (kper /= this%bfr%header%kper) then
            write (errmsg, fmtbadtdis)
            call store_error(errmsg)
            call store_error_unit(this%iubud)
          end if
          if (this%bfr%header%kstp > 1 .and. (kstp /= this%bfr%header%kstp)) then
            write (errmsg, fmtbadtdis)
            call store_error(errmsg)
            call store_error_unit(this%iubud)
          end if
        else if (.not. backward_record_matches(this%bfr%header%kper, &
                                               this%bfr%header%kstp, &
                                               prev_gwf_kper)) then
          write (errmsg, fmtbadtdis)
          call store_error(errmsg)
          call store_error_unit(this%iubud)
        end if
        if (this%bfr%backward) &
          call this%check_backward_time(this%bfr%header, 'BUDGET', this%iubud)
        !
        ! -- parse based on the type of data, and compress all user node
        !    numbers into reduced node numbers
        select type (h => this%bfr%header)
        type is (BudgetFileHeaderType)
          select case (trim(adjustl(h%budtxt)))
          case ('FLOW-JA-FACE')
            !
            ! -- bfr%flowja contains only reduced connections so there is
            !    a one-to-one match with this%gwfflowja
            do ipos = 1, size(this%bfr%flowja)
              this%gwfflowja(ipos) = qsign * this%bfr%flowja(ipos)
            end do
          case ('DATA-SPDIS')
            do i = 1, h%nlist
              nu = this%bfr%nodesrc(i)
              nr = this%dis%get_nodenumber(nu, 0)
              if (nr <= 0) cycle
              this%gwfspdis(1, nr) = qsign * this%bfr%auxvar(1, i)
              this%gwfspdis(2, nr) = qsign * this%bfr%auxvar(2, i)
              this%gwfspdis(3, nr) = qsign * this%bfr%auxvar(3, i)
            end do
          case ('DATA-SAT')
            do i = 1, h%nlist
              nu = this%bfr%nodesrc(i)
              nr = this%dis%get_nodenumber(nu, 0)
              if (nr <= 0) cycle
              this%gwfsat(nr) = this%bfr%auxvar(1, i)
            end do
          case ('STO-SS')
            do nu = 1, this%dis%nodesuser
              nr = this%dis%get_nodenumber(nu, 0)
              if (nr <= 0) cycle
              this%gwfstrgss(nr) = qsign * this%bfr%flow(nu)
            end do
          case ('STO-SY')
            do nu = 1, this%dis%nodesuser
              nr = this%dis%get_nodenumber(nu, 0)
              if (nr <= 0) cycle
              this%gwfstrgsy(nr) = qsign * this%bfr%flow(nu)
            end do
          case default
            !
            ! -- total the CSUB storage terms, which are arrays or lists
            if (is_csub_storage(h%budtxt)) then
              do i = 1, size(this%bfr%flow)
                nr = this%dis%get_nodenumber(this%bfr%nodesrc(i), 0)
                if (nr <= 0) cycle
                this%gwfstrgcsub(nr) = this%gwfstrgcsub(nr) + this%bfr%flow(i)
              end do
            end if
            ! Match by package name and budget text
            do ii = 1, this%nflowpack
              if (trim(adjustl(this%gwfpackages(ii)%name)) == &
                  trim(adjustl(h%dstpackagename)) .and. &
                  trim(adjustl(this%gwfpackages(ii)%budtxt)) == &
                  trim(adjustl(h%budtxt))) then
                call this%gwfpackages(ii)%copy_values( &
                  h%nlist, &
                  this%bfr%nodesrc, &
                  this%bfr%flow, &
                  this%bfr%auxvar)
                do i = 1, this%gwfpackages(ii)%nbound
                  nu = this%gwfpackages(ii)%nodelist(i)
                  nr = this%dis%get_nodenumber(nu, 0)
                  this%gwfpackages(ii)%nodelist(i) = nr
                  this%gwfpackages(ii)%flow(i) = &
                    qsign * this%gwfpackages(ii)%flow(i)
                end do
                exit
              end if
            end do
            ip = ip + 1
          end select
        end select
      end do

      ! If this is the final time step, make sure no records for this
      ! period are being skipped. In forward mode the current period is
      ! kper; in backward mode it is the GWF period just read (header%kper).
      if (endofsimulation .and. .not. this%bfr%endoffile) then
        if (.not. this%bfr%backward) then
          if (this%bfr%headernext%kper == kper) then
            write (errmsg, fmtbadtdis)
            call store_error(errmsg)
            call store_error_unit(this%iubud)
          end if
        else
          if (this%bfr%headernext%kper == this%bfr%header%kper) then
            write (errmsg, fmtbadtdis)
            call store_error(errmsg)
            call store_error_unit(this%iubud)
          end if
        end if
      end if
    else
      if (this%bfr%backward .and. kstp == 1) &
        call this%check_backward_period('BUDGET', this%iubud)
      !
      ! -- write message to indicate that flows are being reused
      write (this%iout, fmtbudkstpkper) step_number(), period_number(), &
        this%bfr%header%kstp, this%bfr%header%kper
      !
      ! -- set the flag to indicate that flows were not updated
      this%iflowsupdated = 0
    end if
  end subroutine advance_bfr

  !> @brief Finalize the budget file reader
  subroutine finalize_bfr(this)
    class(FlowModelInterfaceType) :: this
    call this%bfr%finalize()
  end subroutine finalize_bfr

  !> @brief Initialize the head file reader
  subroutine initialize_hfr(this)
    use TdisModule, only: backward
    class(FlowModelInterfaceType) :: this
    ! -- local
    integer(I4B) :: nvalues
    ! -- formats
    character(len=*), parameter :: fmtheaderr = &
      "('The head file has ', i0, ' values in each time step and ', a, &
      &' has ', i0, ' cells. The model grid must be the same as the grid of &
      &the flow model.')"
    !
    this%hfr%backward = backward
    call this%hfr%initialize(this%iuhds, this%iout)
    !
    ! -- check that the head file has one value for every cell of this model
    if (allocated(this%hfr%head)) then
      nvalues = this%hfr%nlay * size(this%hfr%head)
      if (nvalues /= this%dis%nodesuser) then
        write (errmsg, fmtheaderr) nvalues, trim(this%model_string()), &
          this%dis%nodesuser
        call store_error(errmsg)
      end if
    end if
  end subroutine initialize_hfr

  !> @brief Advance the head file reader
  subroutine advance_hfr(this)
    ! modules
    use TdisModule, only: kstp, kper, endofsimulation, &
                          period_number, step_number
    class(FlowModelInterfaceType) :: this
    integer(I4B) :: nu, nr, i, n, ilay
    integer(I4B) :: ncpl
    integer(I4B) :: prev_gwf_kper
    real(DP) :: val
    logical :: readnext
    logical :: success
    character(len=*), parameter :: fmtkstpkper = &
                         "(1x,/1x,'FMI READING HEAD FOR &
                         &KSTP ', i0, ' KPER ', i0)"
    character(len=*), parameter :: fmthdskstpkper = &
      "(1x,/1x, 'FMI SETTING HEAD FOR KSTP ', i0, ' AND KPER ',        &
      &i0, ' TO BINARY FILE HEADS FROM KSTP ', i0, ' AND KPER ', i0)"
    character(len=*), parameter :: fmtbadtdis = &
      "(4x, 'TIME DISCRETIZATION IN HEAD FILE &
      &IS INCOMPATIBLE WITH TIME DISCRETIZATION IN COUPLED MODEL. &
      &IF THERE IS MORE THAN ONE TIME STEP IN THE HEAD FILE FOR A &
      &GIVEN STRESS PERIOD, HEAD FILE TIME STEPS MUST MATCH THE &
      &COUPLED MODEL TIME STEPS ONE-FOR-ONE IN THAT STRESS PERIOD.')"
    !
    ! -- If the latest record read from the head file is from a stress
    ! -- period with only one time step, reuse that record (do not read a
    ! -- new record) if the running model is still in that same stress period,
    ! -- or if that record is the last one in the head file.
    ! -- In backward mode the file is traversed in reverse, so the period
    ! -- boundary condition is headernext%kper == header%kper - 1.
    readnext = .true.
    if (kstp * kper > 1) then
      if (this%hfr%header%kstp == 1) then
        if (this%hfr%endoffile) then
          readnext = .false.
        else if (.not. this%hfr%backward .and. &
                 this%hfr%header%kper == kper .and. &
                 this%hfr%headernext%kper == kper + 1) then
          readnext = .false.
        else if (this%hfr%backward .and. kstp > 1 .and. &
                 this%hfr%headernext%kper == this%hfr%header%kper - 1) then
          readnext = .false.
        end if
      else if (this%hfr%endoffile .and. .not. this%hfr%backward) then
        write (errmsg, '(4x,a)') 'REACHED END OF GWF HEAD &
          &FILE BEFORE READING SUFFICIENT HEAD INFORMATION FOR THIS &
          &SIMULATION.'
        call store_error(errmsg)
        call store_error_unit(this%iuhds)
      end if
    end if
    !
    ! -- Read the next record
    if (readnext) then
      !
      ! -- write to list file that heads are being read
      write (this%iout, fmtkstpkper) step_number(), period_number()
      !
      ! -- Save GWF kper before reading to verify backward progression
      prev_gwf_kper = this%hfr%header%kper
      !
      ! -- loop through the layered heads for this time step
      do n = 1, this%hfr%nlay
        !
        ! -- read next head chunk
        call this%hfr%read_record(success, this%iout)
        if (.not. success) then
          write (errmsg, '(4x,a)') 'GWF HEAD READ NOT SUCCESSFUL'
          call store_error(errmsg)
          call store_error_unit(this%iuhds)
        end if
        !
        ! -- Forward mode: GWF period and step must match the model's.
        ! -- Backward mode: see backward_record_matches.
        if (.not. this%hfr%backward) then
          if (kper /= this%hfr%header%kper) then
            write (errmsg, fmtbadtdis)
            call store_error(errmsg)
            call store_error_unit(this%iuhds)
          end if
          if (this%hfr%header%kstp > 1 .and. (kstp /= this%hfr%header%kstp)) then
            write (errmsg, fmtbadtdis)
            call store_error(errmsg)
            call store_error_unit(this%iuhds)
          end if
        else if (.not. backward_record_matches(this%hfr%header%kper, &
                                               this%hfr%header%kstp, &
                                               prev_gwf_kper)) then
          write (errmsg, fmtbadtdis)
          call store_error(errmsg)
          call store_error_unit(this%iuhds)
        end if
        if (this%hfr%backward) &
          call this%check_backward_time(this%hfr%header, 'HEAD', this%iuhds)
        !
        ! -- get the layer from the record header, since
        !    layers are read in reverse in backward mode
        ilay = n
        select type (h => this%hfr%header)
        type is (HeadFileHeaderType)
          ilay = h%ilay
        end select
        if (ilay < 1 .or. ilay > this%hfr%nlay) then
          write (errmsg, '(4x,a,i0,a)') &
            'INVALID LAYER NUMBER (', ilay, ') IN GWF HEAD FILE.'
          call store_error(errmsg)
          call store_error_unit(this%iuhds)
        end if
        !
        ! -- fill the head array for this layer and
        !    compress into reduced form
        ncpl = size(this%hfr%head)
        do i = 1, ncpl
          nu = (ilay - 1) * ncpl + i
          nr = this%dis%get_nodenumber(nu, 0)
          val = this%hfr%head(i)
          if (nr > 0) this%gwfhead(nr) = val
        end do
      end do

      ! If this is the final time step, make sure no records for this
      ! period are being skipped. In forward mode the current period is
      ! kper; in backward mode it is the GWF period just read (header%kper).
      if (endofsimulation .and. .not. this%hfr%endoffile) then
        if (.not. this%hfr%backward) then
          if (this%hfr%headernext%kper == kper) then
            write (errmsg, fmtbadtdis)
            call store_error(errmsg)
            call store_error_unit(this%iuhds)
          end if
        else
          if (this%hfr%headernext%kper == this%hfr%header%kper) then
            write (errmsg, fmtbadtdis)
            call store_error(errmsg)
            call store_error_unit(this%iuhds)
          end if
        end if
      end if
    else
      if (this%hfr%backward .and. kstp == 1) &
        call this%check_backward_period('HEAD', this%iuhds)
      write (this%iout, fmthdskstpkper) step_number(), period_number(), &
        this%hfr%header%kstp, this%hfr%header%kper
    end if
  end subroutine advance_hfr

  !> @brief Check a record read in backward mode against the model time step.
  !!
  !! Model period kper, step kstp pairs with the GWF period one below the
  !! previously read record's at kstp == 1, the same period at kstp > 1,
  !! and, when the file has more than one step in the period, GWF step
  !! nstp(kper) - kstp + 1.
  !<
  function backward_record_matches(hdr_kper, hdr_kstp, prev_kper) &
    result(matches)
    use TdisModule, only: kstp, kper, nstp
    integer(I4B), intent(in) :: hdr_kper !< period of the record just read
    integer(I4B), intent(in) :: hdr_kstp !< step of the record just read
    integer(I4B), intent(in) :: prev_kper !< period of the previous record
    logical(LGP) :: matches

    matches = .true.
    if (kstp == 1) then
      if (kper > 1 .and. hdr_kper /= prev_kper - 1) matches = .false.
    else
      if (hdr_kper /= prev_kper) matches = .false.
    end if
    if (hdr_kstp > 1 .or. kstp > 1) then
      if (hdr_kstp /= nstp(kper) - kstp + 1) matches = .false.
    end if
  end function backward_record_matches

  !> @brief Check the time of a record read in backward mode
  !!
  !! The first record read must be from the last stress period, so that
  !! period numbers are the same as the flow model's.
  !!
  !! The flow model step must end at the time in its stress period where
  !! the model's step starts, counting back from the end of the period.
  !! When one flow model step covers several model steps, the record is
  !! read in the first, so this compares the period lengths.
  !<
  subroutine check_backward_time(this, header, filetype, iunit)
    use TdisModule, only: kper, nper, delt, pertim, perlen, &
                          period_number, step_number
    use BinaryFileReaderModule, only: BinaryFileHeaderType
    use MathUtilModule, only: is_close
    class(FlowModelInterfaceType) :: this
    class(BinaryFileHeaderType), intent(in) :: header !< header of the record just read
    character(len=*), intent(in) :: filetype !< type of file, for messages
    integer(I4B), intent(in) :: iunit !< file unit number
    ! -- local
    real(DP), parameter :: rtol = 1.0e-5_DP !< fraction of the period length
    real(DP) :: expected
    ! -- formats
    character(len=*), parameter :: fmtnpererr = &
      "('The number of stress periods is ', i0, ', but the last stress period &
      &in the GWF ', a, ' file is ', i0, '. To run backward, the simulation &
      &must have the same number of stress periods as the flow model.')"
    character(len=*), parameter :: fmttimeerr = &
      "('Stress period ', i0, ', time step ', i0, ' does not match the time &
      &discretization of the flow model. It needs a flow model step ending at &
      &time ', 1pg0.8, ' in the stress period, but period ', i0, ', step ', &
      &i0, ' in the GWF ', a, ' file ends at ', 1pg0.8, '. To run backward, &
      &TDIS must have the stress periods of the flow model.')"
    !
    if (kper == 1 .and. header%kper /= nper) then
      if (this%single_steady_step()) return
      write (errmsg, fmtnpererr) nper, filetype, header%kper
      call store_error(errmsg)
      call store_error_unit(iunit)
    end if
    !
    expected = perlen(kper) - (pertim - delt)
    if (is_close(expected, header%pertim, atol=rtol * perlen(kper))) return
    if (this%single_steady_step()) return
    write (errmsg, fmttimeerr) period_number(), step_number(), expected, &
      header%kper, header%kstp, filetype, header%pertim
    call store_error(errmsg)
    call store_error_unit(iunit)
  end subroutine check_backward_time

  !> @brief Check a stress period with no records left to read in backward mode
  !<
  subroutine check_backward_period(this, filetype, iunit)
    use TdisModule, only: period_number
    class(FlowModelInterfaceType) :: this
    character(len=*), intent(in) :: filetype !< type of file, for messages
    integer(I4B), intent(in) :: iunit !< file unit number
    ! -- formats
    character(len=*), parameter :: fmtpererr = &
      "('The simulation has more stress periods than the GWF ', a, ' file. &
      &There is nothing to read for period ', i0, '.')"
    !
    if (this%single_steady_step()) return
    write (errmsg, fmtpererr) filetype, period_number()
    call store_error(errmsg)
    call store_error_unit(iunit)
  end subroutine check_backward_period

  !> @brief Return true if the flow model files hold one steady time step
  !!
  !! The flow is then the same at all times, so the model's stress periods
  !! and time steps need not match the flow model's. Only for backward mode,
  !! where the files are indexed.
  !<
  function single_steady_step(this) result(steady)
    class(FlowModelInterfaceType) :: this
    logical(LGP) :: steady
    ! -- local
    integer(I4B) :: i
    !
    steady = this%bfr%nrecords == this%bfr%nbudterms
    if (this%iuhds /= 0) &
      steady = steady .and. this%hfr%nrecords == this%hfr%nlay
    do i = 1, this%bfr%nbudterms
      select case (trim(adjustl(this%bfr%budtxtarray(i))))
      case ('STO-SS', 'STO-SY')
        steady = .false.
      end select
    end do
  end function single_steady_step

  !> @brief Finalize the head file reader
  subroutine finalize_hfr(this)
    class(FlowModelInterfaceType) :: this
    close (this%iuhds)
  end subroutine finalize_hfr

  !> @brief Initialize gwf terms from budget file
  !!
  !! initialize terms and figure out how many
  !! different terms and packages are contained within the file
  !<
  subroutine initialize_gwfterms_from_bfr(this)
    ! -- dummy
    class(FlowModelInterfaceType) :: this
    ! -- local
    integer(I4B) :: nflowpack
    integer(I4B) :: i, ip
    integer(I4B) :: naux
    logical :: found_flowja
    logical :: found_dataspdis
    logical :: found_datasat
    logical :: found_stoss
    logical :: found_stosy
    integer(I4B), dimension(:), allocatable :: imap
    !
    ! -- Calculate the number of gwf flow packages
    allocate (imap(this%bfr%nbudterms))
    imap(:) = 0
    nflowpack = 0
    found_flowja = .false.
    found_dataspdis = .false.
    found_datasat = .false.
    found_stoss = .false.
    found_stosy = .false.
    do i = 1, this%bfr%nbudterms
      select case (trim(adjustl(this%bfr%budtxtarray(i))))
      case ('FLOW-JA-FACE')
        found_flowja = .true.
      case ('DATA-SPDIS')
        found_dataspdis = .true.
        this%igwfspdis = 1
      case ('DATA-SAT')
        found_datasat = .true.
      case ('STO-SS')
        found_stoss = .true.
        this%igwfstrgss = 1
      case ('STO-SY')
        found_stosy = .true.
        this%igwfstrgsy = 1
      case ('DATA-TAC')
        write (errmsg, '(a)') 'The GWF budget file was written by a model &
          &with a TAC package, which cannot yet be used with transport or &
          &particle tracking.'
        call store_error(errmsg, terminate=.true.)
      case default
        if (is_csub_storage(this%bfr%budtxtarray(i))) this%igwfstrgcsub = 1
        nflowpack = nflowpack + 1
        imap(i) = 1
      end select
    end do
    !
    ! -- allocate gwfpackage arrays
    call this%allocate_gwfpackages(nflowpack)
    !
    ! -- Copy the package name and aux names from budget file reader
    !    to the gwfpackages derived-type variable
    ip = 1
    do i = 1, this%bfr%nbudterms
      if (imap(i) == 0) cycle
      call this%gwfpackages(ip)%set_name(this%bfr%dstpackagenamearray(i), &
                                         this%bfr%budtxtarray(i))
      naux = this%bfr%nauxarray(i)
      call this%gwfpackages(ip)%set_auxname(naux, this%bfr%auxtxtarray(1:naux, i))
      ip = ip + 1
    end do
    !
    ! -- Copy just the package names for the boundary packages into
    !    the flowpacknamearray
    ip = 1
    do i = 1, size(imap)
      if (imap(i) == 1) then
        this%flowpacknamearray(ip) = this%bfr%dstpackagenamearray(i)
        ip = ip + 1
      end if
    end do
    !
    ! -- Error if specific discharge, saturation or flowja not found
    if (.not. found_dataspdis) then
      write (errmsg, '(a)') 'Specific discharge not found in &
                            &budget file. SAVE_SPECIFIC_DISCHARGE and &
                            &SAVE_FLOWS must be activated in the NPF package.'
      call store_error(errmsg)
    end if
    if (.not. found_datasat) then
      write (errmsg, '(a)') 'Saturation not found in &
                            &budget file. SAVE_SATURATION and &
                            &SAVE_FLOWS must be activated in the NPF package.'
      call store_error(errmsg)
    end if
    if (.not. found_flowja) then
      write (errmsg, '(a)') 'FLOWJA not found in &
                            &budget file. SAVE_FLOWS must &
                            &be activated in the NPF package.'
      call store_error(errmsg)
    end if
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if
  end subroutine initialize_gwfterms_from_bfr

  !> @brief Initialize gwf terms from a GWF exchange
  subroutine initialize_gwfterms_from_gwfbndlist(this)
    ! -- modules
    use BndModule, only: BndType, GetBndFromList
    ! -- dummy
    class(FlowModelInterfaceType) :: this
    ! -- local
    integer(I4B) :: ngwfpack
    integer(I4B) :: ngwfterms
    integer(I4B) :: ip
    integer(I4B) :: imover
    integer(I4B) :: ntomvr
    integer(I4B) :: iterm
    character(len=LENPACKAGENAME) :: budtxt
    class(BndType), pointer :: packobj => null()
    !
    ! -- determine size of gwf terms
    ngwfpack = this%gwfbndlist%Count()
    !
    ! -- Count number of to-mvr terms, but do not include advanced packages
    !    as those mover terms are not losses from the cell, but rather flows
    !    within the advanced package
    ntomvr = 0
    do ip = 1, ngwfpack
      packobj => GetBndFromList(this%gwfbndlist, ip)
      imover = packobj%imover
      if (packobj%isadvpak /= 0) imover = 0
      if (imover /= 0) then
        ntomvr = ntomvr + 1
      end if
    end do
    !
    ! -- Allocate arrays in fmi of size ngwfterms, which is the number of
    !    packages plus the number of packages with mover terms.
    ngwfterms = ngwfpack + ntomvr
    call this%allocate_gwfpackages(ngwfterms)
    !
    ! -- Assign values in the fmi package
    iterm = 1
    do ip = 1, ngwfpack
      !
      ! -- set and store names
      packobj => GetBndFromList(this%gwfbndlist, ip)
      budtxt = adjustl(packobj%text)
      call this%gwfpackages(iterm)%set_name(packobj%packName, budtxt)
      this%flowpacknamearray(iterm) = packobj%packName
      call this%gwfpackages(iterm)%set_auxname(packobj%naux, &
                                               packobj%auxname)
      iterm = iterm + 1
      !
      ! -- if this package has a mover associated with it, then add another
      !    term that corresponds to the mover flows
      imover = packobj%imover
      if (packobj%isadvpak /= 0) imover = 0
      if (imover /= 0) then
        budtxt = trim(adjustl(packobj%text))//'-TO-MVR'
        call this%gwfpackages(iterm)%set_name(packobj%packName, budtxt)
        this%flowpacknamearray(iterm) = packobj%packName
        call this%gwfpackages(iterm)%set_auxname(packobj%naux, &
                                                 packobj%auxname)
        this%igwfmvrterm(iterm) = 1
        iterm = iterm + 1
      end if
    end do
  end subroutine initialize_gwfterms_from_gwfbndlist

  !> @brief Allocate budget packages
  !!
  !! gwfpackages is an array of PackageBudget objects.
  !! This routine allocates gwfpackages to the proper size and initializes some
  !! member variables.
  !<
  subroutine allocate_gwfpackages(this, ngwfterms)
    ! -- modules
    use ConstantsModule, only: LENMEMPATH
    use MemoryManagerModule, only: mem_allocate
    ! -- dummy
    class(FlowModelInterfaceType) :: this
    integer(I4B), intent(in) :: ngwfterms
    ! -- local
    integer(I4B) :: n
    character(len=LENMEMPATH) :: memPath
    !
    ! -- direct allocate
    allocate (this%gwfpackages(ngwfterms))
    allocate (this%flowpacknamearray(ngwfterms))
    !
    ! -- mem_allocate
    call mem_allocate(this%igwfmvrterm, ngwfterms, 'IGWFMVRTERM', this%memoryPath)
    !
    ! -- initialize
    this%nflowpack = ngwfterms
    do n = 1, this%nflowpack
      this%igwfmvrterm(n) = 0
      this%flowpacknamearray(n) = ''
      !
      ! -- Create a mempath for each individual flow package data set
      !    of the form, MODELNAME/FMI-FTn
      write (memPath, '(a, i0)') trim(this%memoryPath)//'-FT', n
      call this%gwfpackages(n)%initialize(memPath)
    end do
  end subroutine allocate_gwfpackages

  !> @brief Deallocate memory in the gwfpackages array
  subroutine deallocate_gwfpackages(this)
    class(FlowModelInterfaceType) :: this
    integer(I4B) :: n

    do n = 1, this%nflowpack
      call this%gwfpackages(n)%da()
    end do
  end subroutine deallocate_gwfpackages

  !> @brief Find the package index for the package with the given name
  subroutine get_package_index(this, name, idx)
    use BndModule, only: BndType, GetBndFromList
    class(FlowModelInterfaceType) :: this
    character(len=*), intent(in) :: name
    integer(I4B), intent(inout) :: idx
    ! -- local
    integer(I4B) :: ip
    !
    ! -- Look through all the packages and return the index with name
    idx = 0
    do ip = 1, size(this%flowpacknamearray)
      if (this%flowpacknamearray(ip) == name) then
        idx = ip
        exit
      end if
    end do
    if (idx == 0) then
      call store_error('Error in get_package_index.  Could not find '//name, &
                       terminate=.TRUE.)
    end if
  end subroutine get_package_index

  !> @brief Determine if a budget term is a CSUB storage flow
  !<
  function is_csub_storage(budtxt) result(is_storage)
    ! -- dummy
    character(len=*), intent(in) :: budtxt !< budget term name
    ! -- result
    logical :: is_storage
    !
    is_storage = index(adjustl(budtxt), 'CSUB-') == 1
  end function is_csub_storage

end module FlowModelInterfaceModule
