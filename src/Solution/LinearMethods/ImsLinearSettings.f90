module ImsLinearSettingsModule
  use KindModule
  use ConstantsModule
  use MemoryManagerModule, only: mem_allocate, mem_deallocate
  use SimModule, only: store_error, store_warning
  implicit none
  private

  !> @brief IMS complexity options
  !<
  enum, bind(C)
    enumerator :: COMPLEXITY_UNSET = 0 !< no complexity option
    enumerator :: COMPLEXITY_SIMPLE = 1 !< SIMPLE
    enumerator :: COMPLEXITY_MODERATE = 2 !< MODERATE
    enumerator :: COMPLEXITY_COMPLEX = 3 !< COMPLEX
  end enum
  public :: COMPLEXITY_UNSET, COMPLEXITY_SIMPLE, COMPLEXITY_MODERATE, &
            COMPLEXITY_COMPLEX

  !> @brief IMS print options
  !<
  enum, bind(C)
    enumerator :: PRINT_NONE = 0 !< no solver output
    enumerator :: PRINT_SUMMARY = 1 !< summary of solver iterations
    enumerator :: PRINT_ALL = 2 !< detailed solver output
  end enum
  public :: PRINT_NONE, PRINT_SUMMARY, PRINT_ALL

  !> @brief IMS linear acceleration methods
  !<
  enum, bind(C)
    enumerator :: LINACC_UNKNOWN = 0 !< acceleration method not set
    enumerator :: LINACC_CG = 1 !< conjugate gradient
    enumerator :: LINACC_BICGSTAB = 2 !< BiCGSTAB
  end enum
  public :: LINACC_UNKNOWN, LINACC_CG, LINACC_BICGSTAB

  !> @brief IMS inner convergence options
  !<
  enum, bind(C)
    enumerator :: CNVG_DEFAULT = 0 !< no keyword: infinity norm, absolute RCLOSE
    enumerator :: CNVG_STRICT = 1 !< STRICT: infinity norm, first inner iteration
    enumerator :: CNVG_L2NORM_RCLOSE = 2 !< L2NORM_RCLOSE: L2 norm, absolute RCLOSE
    enumerator :: CNVG_RELATIVE_RCLOSE = 3 !< RELATIVE_RCLOSE: L2 norm reduction
    enumerator :: CNVG_L2NORM_RELATIVE_RCLOSE = 4 !< L2NORM_RELATIVE_RCLOSE
  end enum
  public :: CNVG_DEFAULT, CNVG_STRICT, CNVG_L2NORM_RCLOSE, &
            CNVG_RELATIVE_RCLOSE, CNVG_L2NORM_RELATIVE_RCLOSE

  !> @brief Inner (linear) convergence status
  !<
  enum, bind(C)
    enumerator :: INNER_FORCE_OUTER = -1 !< stop, but force another outer iteration
    enumerator :: INNER_NOT_CONVERGED = 0 !< not converged
    enumerator :: INNER_CONVERGED = 1 !< converged
  end enum
  public :: INNER_FORCE_OUTER, INNER_NOT_CONVERGED, INNER_CONVERGED

  !> @brief IMS matrix scaling methods
  !<
  enum, bind(C)
    enumerator :: SCALING_NONE = 0 !< no scaling
    enumerator :: SCALING_DIAGONAL = 1 !< symmetric diagonal scaling
    enumerator :: SCALING_L2NORM = 2 !< L2 norm scaling
  end enum
  public :: SCALING_NONE, SCALING_DIAGONAL, SCALING_L2NORM

  !> @brief IMS matrix reordering methods
  !<
  enum, bind(C)
    enumerator :: ORDER_NONE = 0 !< original ordering
    enumerator :: ORDER_RCM = 1 !< reverse Cuthill-McKee
    enumerator :: ORDER_MD = 2 !< minimum degree
  end enum
  public :: ORDER_NONE, ORDER_RCM, ORDER_MD

  !> default number of levels in the AMG hierarchy
  integer(I4B), public, parameter :: AMG_LEVELS_DEFAULT = 10

  !> @brief IMS linear preconditioner types
  !<
  enum, bind(C)
    enumerator :: IPC_UNKNOWN = 0 !< preconditioner type not set
    enumerator :: IPC_ILU0 = 1 !< ILU0 (incomplete LU, zero fill)
    enumerator :: IPC_MILU0 = 2 !< modified ILU0
    enumerator :: IPC_ILUT = 3 !< ILUT (incomplete LU with threshold)
    enumerator :: IPC_MILUT = 4 !< modified ILUT
    enumerator :: IPC_AMG = 5 !< algebraic multigrid
  end enum
  public :: IPC_UNKNOWN, IPC_ILU0, IPC_MILU0, IPC_ILUT, IPC_MILUT, IPC_AMG
  public :: resolve_ipc
  public :: uses_l2_norm

  !> @brief IMS AMG smoother types
  !<
  enum, bind(C)
    enumerator :: SMOOTHER_ILU0 = 1 !< ILU(0) smoother at finest level (default)
    enumerator :: SMOOTHER_L1GS = 2 !< l1 Gauss-Seidel smoother at all AMG levels
    enumerator :: SMOOTHER_ILU0_ALL = 3 !< ILU(0) smoother at all AMG levels
  end enum
  public :: SMOOTHER_ILU0, SMOOTHER_L1GS, SMOOTHER_ILU0_ALL

  type, public :: ImsLinearSettingsType
    character(len=LENMEMPATH) :: memory_path
    real(DP), pointer :: dvclose => null() !< dependent variable closure criterion
    real(DP), pointer :: rclose => null() !< residual closure criterion
    integer(I4B), pointer :: icnvgopt => null() !< convergence option
    integer(I4B), pointer :: iter1 => null() !< max. iterations
    integer(I4B), pointer :: ilinmeth => null() !< linear solver method
    integer(I4B), pointer :: iscl => null() !< scaling method
    integer(I4B), pointer :: iord => null() !< reordering method
    integer(I4B), pointer :: north => null() !< number of orthogonalizations
    real(DP), pointer :: relax => null() !< relaxation factor
    integer(I4B), pointer :: level => null() !< nr. of preconditioner levels
    real(DP), pointer :: droptol => null() !< drop tolerance for preconditioner
    integer(I4B), pointer :: ifdparam => null() !< complexity option
    integer(I4B), pointer :: ipc_type => null() !< preconditioner type (0=ILU default, 1=AMG)
    logical(LGP) :: level_specified = .false. !< PRECONDITIONER_LEVELS was read from file
    integer(I4B), pointer :: nsmooth => null() !< AMG smoother iterations per level
    integer(I4B), pointer :: smoother_type => null() !< AMG smoother type
    real(DP), pointer :: strength_threshold => null() !< AMG strength-of-connection threshold
  contains
    procedure :: init
    procedure :: preset_config
    procedure :: source_input
    procedure :: check_settings
    procedure :: destroy
  end type

contains

  subroutine init(this, mem_path)
    use MemoryHelperModule, only: create_mem_path
    class(ImsLinearSettingsType) :: this !< linear settings
    character(len=LENMEMPATH) :: mem_path !< solution memory path

    this%memory_path = create_mem_path(mem_path, 'IMSLINEAR')

    call mem_allocate(this%dvclose, 'DVCLOSE', this%memory_path)
    call mem_allocate(this%rclose, 'RCLOSE', this%memory_path)
    call mem_allocate(this%icnvgopt, 'ICNVGOPT', this%memory_path)
    call mem_allocate(this%iter1, 'ITER1', this%memory_path)
    call mem_allocate(this%ilinmeth, 'ILINMETH', this%memory_path)
    call mem_allocate(this%iscl, 'ISCL', this%memory_path)
    call mem_allocate(this%iord, 'IORD', this%memory_path)
    call mem_allocate(this%north, 'NORTH', this%memory_path)
    call mem_allocate(this%relax, 'RELAX', this%memory_path)
    call mem_allocate(this%level, 'LEVEL', this%memory_path)
    call mem_allocate(this%droptol, 'DROPTOL', this%memory_path)
    call mem_allocate(this%ifdparam, 'IDFPARAM', this%memory_path)
    call mem_allocate(this%ipc_type, 'IPCTYPE', this%memory_path)
    call mem_allocate(this%nsmooth, 'NSMOOTH', this%memory_path)
    call mem_allocate(this%smoother_type, 'SMOOTHERTYPE', this%memory_path)
    call mem_allocate(this%strength_threshold, 'STRTHRESH', this%memory_path)

    ! defaults
    this%dvclose = DZERO
    this%rclose = DZERO
    this%icnvgopt = CNVG_DEFAULT
    this%iter1 = 0
    this%ilinmeth = LINACC_UNKNOWN
    this%iscl = SCALING_NONE
    this%iord = ORDER_NONE
    this%north = 0
    this%relax = DZERO
    this%level = 0
    this%droptol = DZERO
    this%ifdparam = COMPLEXITY_UNSET
    this%ipc_type = 0
    this%nsmooth = 2
    this%smoother_type = SMOOTHER_ILU0
    this%strength_threshold = 0.25_dp

  end subroutine init

  !> @brief Set solver pre-configured settings based on complexity option
  !<
  subroutine preset_config(this, idfparam)
    class(ImsLinearSettingsType) :: this !< linear settings
    integer(I4B) :: idfparam !< complexity option

    this%ifdparam = idfparam

    select case (idfparam)
    case (COMPLEXITY_SIMPLE)
      this%iter1 = 50
      this%ilinmeth = LINACC_CG
      this%iscl = SCALING_NONE
      this%iord = ORDER_NONE
      this%dvclose = DEM3
      this%rclose = DEM1
      this%relax = DZERO
      this%level = 0
      this%droptol = DZERO
      this%north = 0
    case (COMPLEXITY_MODERATE)
      this%iter1 = 100
      this%ilinmeth = LINACC_BICGSTAB
      this%iscl = SCALING_NONE
      this%iord = ORDER_NONE
      this%dvclose = DEM2
      this%rclose = DEM1
      this%relax = 0.97d0
      this%level = 0
      this%droptol = DZERO
      this%north = 0
    case (COMPLEXITY_COMPLEX)
      this%iter1 = 500
      this%ilinmeth = LINACC_BICGSTAB
      this%iscl = SCALING_NONE
      this%iord = ORDER_NONE
      this%dvclose = DEM1
      this%rclose = DEM1
      this%relax = DZERO
      this%level = 5
      this%droptol = DEM4
      this%north = 2
    end select

  end subroutine preset_config

  !> @brief Source the linear solver settings from the input context,
  !< overriding the values set for the complexity with preset_config
  subroutine source_input(this, input_mempath, iout)
    use MemoryManagerExtModule, only: mem_set_value
    use SlnImsInputModule, only: SlnImsParamFoundType
    class(ImsLinearSettingsType) :: this !< linear settings
    character(len=*), intent(in) :: input_mempath !< IMS input context
    integer(I4B) :: iout !< listing file
    ! local
    type(SlnImsParamFoundType) :: found
    character(len=LINELENGTH) :: errmsg
    character(len=LINELENGTH) :: keyword

    write (iout, '(/1x,a)') 'PROCESSING LINEAR DATA'

    call mem_set_value(this%dvclose, 'INNER_DVCLOSE', input_mempath, &
                       found%inner_dvclose)
    call mem_set_value(this%rclose, 'INNER_RCLOSE', input_mempath, &
                       found%inner_rclose)

    ! -- an unrecognized RCLOSE_OPTION keeps the default criterion
    keyword = ''
    call mem_set_value(keyword, 'RCLOSE_OPTION', input_mempath, &
                       found%rclose_option)
    if (found%rclose_option) then
      select case (keyword)
      case ('STRICT')
        this%icnvgopt = CNVG_STRICT
      case ('L2NORM_RCLOSE')
        this%icnvgopt = CNVG_L2NORM_RCLOSE
      case ('RELATIVE_RCLOSE')
        this%icnvgopt = CNVG_RELATIVE_RCLOSE
      case ('L2NORM_RELATIVE_RCLOSE')
        this%icnvgopt = CNVG_L2NORM_RELATIVE_RCLOSE
      end select
    end if

    call mem_set_value(this%iter1, 'INNER_MAXIMUM', input_mempath, &
                       found%inner_maximum)

    keyword = ''
    call mem_set_value(keyword, 'LINEAR_ACCEL', input_mempath, &
                       found%linear_accel)
    if (found%linear_accel) then
      select case (keyword)
      case ('CG')
        this%ilinmeth = LINACC_CG
      case ('BICGSTAB')
        this%ilinmeth = LINACC_BICGSTAB
      case default
        this%ilinmeth = LINACC_UNKNOWN
        write (errmsg, '(3a)') &
          'Unknown IMSLINEAR LINEAR_ACCELERATION method (', &
          trim(keyword), ').'
        call store_error(errmsg)
      end select
    end if

    keyword = ''
    call mem_set_value(keyword, 'SCALING_METHOD', input_mempath, &
                       found%scaling_method)
    if (found%scaling_method) then
      select case (keyword)
      case ('NONE')
        this%iscl = SCALING_NONE
      case ('DIAGONAL')
        this%iscl = SCALING_DIAGONAL
      case ('L2NORM')
        this%iscl = SCALING_L2NORM
      case default
        this%iscl = SCALING_NONE
        write (errmsg, '(3a)') &
          'Unknown IMSLINEAR SCALING_METHOD (', trim(keyword), ').'
        call store_error(errmsg)
      end select
    end if

    keyword = ''
    call mem_set_value(keyword, 'REORDER_METHOD', input_mempath, &
                       found%reorder_method)
    if (found%reorder_method) then
      select case (keyword)
      case ('NONE')
        this%iord = ORDER_NONE
      case ('RCM')
        this%iord = ORDER_RCM
      case ('MD')
        this%iord = ORDER_MD
      case default
        this%iord = ORDER_NONE
        write (errmsg, '(3a)') &
          'Unknown IMSLINEAR REORDERING_METHOD (', trim(keyword), ').'
        call store_error(errmsg)
      end select
    end if

    call mem_set_value(this%north, 'NORTH', input_mempath, &
                       found%north)
    call mem_set_value(this%relax, 'RELAX', input_mempath, &
                       found%relax)

    call mem_set_value(this%level, 'LEVEL', input_mempath, &
                       found%level)
    this%level_specified = found%level
    if (found%level .and. this%level < 0) then
      write (errmsg, '(a,1x,a)') &
        'IMSLINEAR PRECONDITIONER_LEVELS must be greater than', &
        'or equal to zero'
      call store_error(errmsg)
    end if

    call mem_set_value(this%droptol, 'DROPTOL', &
                       input_mempath, found%droptol)
    if (found%droptol .and. this%droptol < DZERO) then
      write (errmsg, '(a,1x,a)') &
        'IMSLINEAR PRECONDITIONER_DROP_TOLERANCE', &
        'must be greater than or equal to zero'
      call store_error(errmsg)
    end if

    ! -- preconditioner type
    keyword = ''
    call mem_set_value(keyword, 'IPCTYPE', input_mempath, &
                       found%ipctype)
    if (found%ipctype) then
      select case (keyword)
      case ('AMG')
        this%ipc_type = 1
      case ('ILU')
        this%ipc_type = 0
      case default
        write (errmsg, '(3a)') &
          'Unknown IMSLINEAR PRECONDITIONER_TYPE (', trim(keyword), ').'
        call store_error(errmsg)
      end select
    end if

    ! -- AMG smoother iterations per level
    call mem_set_value(this%nsmooth, 'NSMOOTH', input_mempath, &
                       found%nsmooth)
    if (found%nsmooth .and. this%nsmooth < 1) then
      write (errmsg, '(a)') &
        'IMSLINEAR NUMBER_SMOOTHING_ITERATIONS must be greater than zero'
      call store_error(errmsg)
    end if

    ! -- AMG smoother type
    keyword = ''
    call mem_set_value(keyword, 'SMOOTHER_TYPE', input_mempath, &
                       found%smoother_type)
    if (found%smoother_type) then
      select case (keyword)
      case ('ILU0')
        this%smoother_type = SMOOTHER_ILU0
      case ('L1GS')
        this%smoother_type = SMOOTHER_L1GS
      case ('ILU0_ALL')
        this%smoother_type = SMOOTHER_ILU0_ALL
      case default
        write (errmsg, '(3a)') &
          'Unknown IMSLINEAR SMOOTHER_TYPE (', trim(keyword), &
          '). Valid values are ILU0, L1GS, and ILU0_ALL.'
        call store_error(errmsg)
      end select
    end if

    ! -- AMG strength-of-connection threshold for aggregation
    call mem_set_value(this%strength_threshold, 'STRTHRESH', input_mempath, &
                       found%strthresh)
    if (found%strthresh .and. &
        (this%strength_threshold < DZERO .or. &
         this%strength_threshold >= DONE)) then
      write (errmsg, '(a)') &
        'IMSLINEAR PRECONDITIONER_STRENGTH_THRESHOLD must be '// &
        'greater than or equal to 0.0 and less than 1.0'
      call store_error(errmsg)
    end if

    write (iout, '(1x,a)') 'END OF LINEAR DATA'
  end subroutine source_input

  !> @brief Check the settings after reading the configuration from file
  !<
  subroutine check_settings(this)
    class(ImsLinearSettingsType) :: this !< linear settings
    ! local
    character(len=LINELENGTH) :: warnmsg

    if (this%level == 0 .and. this%droptol > 0.0_dp) then
      write (warnmsg, '(a)') "PRECONDITIONER_DROP_TOLERANCE is ignored because &
                             &PRECONDITIONER_LEVELS equals zero."
      call store_warning(warnmsg)
    end if

    ! -- the COMPLEXITY presets set PRECONDITIONER_LEVELS for the ILU fill
    !    level, which is not a useful hierarchy depth for AMG
    if (this%ipc_type == 1 .and. .not. this%level_specified) then
      this%level = AMG_LEVELS_DEFAULT
    end if

  end subroutine check_settings

  subroutine destroy(this)
    class(ImsLinearSettingsType) :: this !< linear settings

    call mem_deallocate(this%dvclose)
    call mem_deallocate(this%rclose)
    call mem_deallocate(this%icnvgopt)
    call mem_deallocate(this%iter1)
    call mem_deallocate(this%ilinmeth)
    call mem_deallocate(this%iscl)
    call mem_deallocate(this%iord)
    call mem_deallocate(this%north)
    call mem_deallocate(this%relax)
    call mem_deallocate(this%level)
    call mem_deallocate(this%droptol)
    call mem_deallocate(this%ifdparam)
    call mem_deallocate(this%ipc_type)
    call mem_deallocate(this%nsmooth)
    call mem_deallocate(this%smoother_type)
    call mem_deallocate(this%strength_threshold)

  end subroutine destroy

  !> @brief Resolve the preconditioner enum from the ILU controls
  !!
  !! Maps the ILU fill level and relaxation factor to a specific IPC_*
  !! preconditioner:
  !!   level > 0   -> IPC_ILUT  (-> IPC_MILUT when relax > 0)
  !!   level == 0  -> IPC_ILU0  (-> IPC_MILU0 when relax > 0)
  !!
  !! Extracted into a pure function so the same resolution can be reused when
  !! preconditioner settings change at runtime (e.g. by stress period).
  !<
  pure function resolve_ipc(ipc_type, level, relax) result(ipc)
    integer(I4B), intent(in) :: ipc_type !< preconditioner-type keyword (0 = ILU, 1 = AMG)
    integer(I4B), intent(in) :: level !< ILU fill level
    real(DP), intent(in) :: relax !< relaxation factor (> 0 selects the modified ILU)
    integer(I4B) :: ipc !< resolved preconditioner enum (IPC_*)
    !
    ! -- AMG is selected explicitly; otherwise map the ILU controls to the
    !    target enum (do not rely on IPC_* being consecutive); relax > 0
    !    selects the modified variant
    if (ipc_type == 1) then
      ipc = IPC_AMG
    else if (level > 0) then
      if (relax > DZERO) then
        ipc = IPC_MILUT
      else
        ipc = IPC_ILUT
      end if
    else
      if (relax > DZERO) then
        ipc = IPC_MILU0
      else
        ipc = IPC_ILU0
      end if
    end if
  end function resolve_ipc

  !> @brief Return true if the convergence option tests the L2 norm
  !<
  pure function uses_l2_norm(icnvgopt) result(l2)
    integer(I4B), intent(in) :: icnvgopt !< convergence option (CNVG_*)
    logical(LGP) :: l2 !< true for the L2 norm options

    select case (icnvgopt)
    case (CNVG_L2NORM_RCLOSE, CNVG_RELATIVE_RCLOSE, CNVG_L2NORM_RELATIVE_RCLOSE)
      l2 = .true.
    case default
      l2 = .false.
    end select
  end function uses_l2_norm

end module
