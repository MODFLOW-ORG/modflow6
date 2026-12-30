! This is the numerical solution module.

module NumericalSolutionModule
  use KindModule, only: DP, I4B, LGP
  use ErrorUtilModule, only: pstop
  use TimerModule, only: code_timer
  use ProfilerModule
  use ConstantsModule, only: LINELENGTH, LENSOLUTIONNAME, LENPAKLOC, DPREC, &
                             DZERO, DEM20, DEM15, DEM3, DEM2, DEM1, DHALF, &
                             DONETHIRD, DONE, DTHREE, TABLEFT, TABRIGHT, &
                             MNORMAL, MVALIDATE, ISOCHK_NONE, ISOCHK_TSTEP, &
                             ISOCHK_OUTER, LENMEMPATH, LENMODELNAME
  use MemoryHelperModule, only: create_mem_path
  use TableModule, only: TableType, table_cr
  Use MessageModule, only: write_message
  use MathUtilModule, only: is_close
  use VersionModule, only: IDEVELOPMODE
  use BaseModelModule, only: BaseModelType
  use BaseExchangeModule, only: BaseExchangeType
  use BaseSolutionModule, only: BaseSolutionType, AddBaseSolutionToList
  use ListModule, only: ListType
  use ListsModule, only: basesolutionlist
  use InputOutputModule, only: getunit, append_processor_id
  use IsolatedCellsModule, only: IsolatedTrackerType
  use NumericalModelModule, only: NumericalModelType, &
                                  AddNumericalModelToList, &
                                  GetNumericalModelFromList
  use SequentialExchangeModule, only: SequentialExchangeType, &
                                      AddSequentialExchangeToList, &
                                      GetSequentialExchangeFromList
  use NumericalExchangeModule, only: NumericalExchangeType, &
                                     AddNumericalExchangeToList, &
                                     GetNumericalExchangeFromList
  use SparseModule, only: sparsematrix
  use SimVariablesModule, only: iout, isim_mode, errmsg, &
                                proc_id, nr_procs, simulation_mode, &
                                idm_context, icheck_isolated
  use SimStagesModule
  use IMSLinearModule
  use MatrixBaseModule
  use VectorBaseModule
  use LinearSolverBaseModule
  use ImsLinearSettingsModule
  use IMSLinearMisc, only: ims_misc_dvscale
  use LinearSolverFactory, only: create_linear_solver
  use MatrixBaseModule
  use ConvergenceSummaryModule

  implicit none
  private

  public :: NumericalSolutionType
  public :: GetNumericalSolutionFromList
  public :: CastAsNumericalSolutionClass
  public :: create_numerical_solution
  public :: idvscale_flag

  !> @brief Linear solvers
  !<
  enum, bind(C)
    enumerator :: IMS_SOLVER = 1 !< IMS linear solver
    enumerator :: PETSC_SOLVER = 2 !< PETSc linear solver
  end enum

  !> @brief Under-relaxation methods
  !<
  enum, bind(C)
    enumerator :: UR_NONE = 0 !< no under-relaxation
    enumerator :: UR_SIMPLE = 1 !< simple under-relaxation
    enumerator :: UR_COOLEY = 2 !< Cooley under-relaxation
    enumerator :: UR_DBD = 3 !< delta-bar-delta under-relaxation
  end enum

  !> @brief Pseudo-transient continuation options
  !<
  enum, bind(C)
    enumerator :: PTC_FIRST_OFF = -1 !< not used in the first stress period
    enumerator :: PTC_OFF = 0 !< not used
    enumerator :: PTC_ON = 1 !< used in every stress period
  end enum

  type, extends(BaseSolutionType) :: NumericalSolutionType
    character(len=LENMEMPATH) :: memory_path !< the path for storing solution variables in the memory manager
    character(len=LINELENGTH) :: fname !< input file name
    character(len=LENMEMPATH) :: input_mempath !< input context mempath
    character(len=16) :: solver_mode !< the type of solve: sequential, parallel, mayve block, etc.
    type(ListType), pointer :: modellist !< list of models in solution
    type(ListType), pointer :: exchangelist !< list of exchanges in solution
    type(ListType), pointer :: seqexchangelist !< list of sequential exchanges that pass data into this solution
    integer(I4B), pointer :: id !< solution number
    integer(I4B), pointer :: iu !< input file unit
    real(DP), pointer :: ttform !< timer - total formulation time
    real(DP), pointer :: ttsoln !< timer - total solution time
    integer(I4B), pointer :: isymmetric => null() !< flag indicating if matrix symmetry is required
    integer(I4B), pointer :: neq => null() !< number of equations
    integer(I4B), pointer :: matrix_offset => null() !< offset of linear system when part of distributed solution
    class(LinearSolverBaseType), pointer :: linear_solver => null() !< the linear solver for this solution
    class(MatrixBaseType), pointer :: system_matrix => null() !< sparse A-matrix for the system of equations
    class(VectorBaseType), pointer :: vec_rhs => null() !< the right-hand side vector
    class(VectorBaseType), pointer :: vec_x => null() !< the dependent-variable vector
    real(DP), dimension(:), pointer, contiguous :: rhs => null() !< right-hand side vector values
    real(DP), dimension(:), pointer, contiguous :: x => null() !< dependent-variable vector values
    integer(I4B), dimension(:), pointer, contiguous :: active => null() !< active cell array
    real(DP), dimension(:), pointer, contiguous :: xtemp => null() !< temporary vector for previous dependent-variable iterate
    !
    ! -- sparse matrix data
    real(DP), pointer :: theta => null() !< under-relaxation theta
    real(DP), pointer :: akappa => null() !< under-relaxation kappa
    real(DP), pointer :: gamma => null() !< under-relaxation gamma
    real(DP), pointer :: amomentum => null() !< under-relaxation momentum term
    real(DP), pointer :: breduc => null() !< backtracking reduction factor
    real(DP), pointer :: btol => null() !< backtracking tolerance
    real(DP), pointer :: res_lim => null() !< backtracking residual threshold
    real(DP), pointer :: dvclose => null() !< dependent-variable closure criteria
    real(DP), pointer :: bigchold => null() !< cooley under-relaxation weight
    real(DP), pointer :: bigch => null() !< under-relaxation maximum dependent-variable change
    real(DP), pointer :: relaxold => null() !< under-relaxation previous relaxation factor
    real(DP), pointer :: res_prev => null() !< previous L-2 norm
    real(DP), pointer :: res_new => null() !< current L-2 norm
    integer(I4B), pointer :: icnvg => null() !< convergence flag (1) non-convergence (0)
    integer(I4B), pointer :: itertot_timestep => null() !< total nr. of linear solves per call to sln_ca
    integer(I4B), pointer :: iouttot_timestep => null() !< total nr. of outer iterations per call to sln_ca
    integer(I4B), pointer :: itertot_sim => null() !< total nr. of inner iterations for simulation
    integer(I4B), pointer :: mxiter => null() !< maximum number of Picard iterations
    integer(I4B), pointer :: linsolver => null() !< linear solver used (IMS, PETSC, ...)
    integer(I4B), pointer :: nonmeth => null() !< under-relaxation method used
    integer(I4B), pointer :: numtrack => null() !< maximum number of backtracks
    integer(I4B), pointer :: iprims => null() !< solver print option
    integer(I4B), pointer :: ibflag => null() !< backtracking flag (1) on (0) off
    integer(I4B), dimension(:, :), pointer, contiguous :: lrch => null() !< location of the largest dependent-variable change at the end of a Picard iteration
    real(DP), dimension(:), pointer, contiguous :: hncg => null() !< largest dependent-variable change at the end of a Picard iteration
    real(DP), dimension(:), pointer, contiguous :: dxold => null() !< DBD under-relaxation previous dependent-variable change
    real(DP), dimension(:), pointer, contiguous :: deold => null() !< DBD under-relaxation dependent-variable change variable
    real(DP), dimension(:), pointer, contiguous :: wsave => null() !< DBD under-relaxation sign-change factor
    real(DP), dimension(:), pointer, contiguous :: hchold => null() !< DBD under-relaxation weighted dependent-variable change
    !
    ! -- convergence summary information
    character(len=31), dimension(:), pointer, contiguous :: caccel => null() !< convergence string
    integer(I4B), pointer :: icsvouterout => null() !< Picard iteration CSV output flag and file unit
    integer(I4B), pointer :: icsvinnerout => null() !< Inner iteration CSV output flag and file unit
    integer(I4B), pointer :: nitermax => null() !< maximum number of iterations in a time step (maxiter * maxinner)
    integer(I4B), pointer :: convnmod => null() !< number of models in the solution
    integer(I4B), dimension(:), pointer, contiguous :: convmodstart => null() !< pointer to the start of each model in the convmod* arrays
    !
    ! -- refactoring
    type(ConvergenceSummaryType), pointer :: cnvg_summary => null() !< details on the convergence behavior within a timestep
    type(ImsLinearSettingsType), pointer :: linear_settings => null() !< IMS settings for linear solver
    !
    ! -- normalization of X and RHS
    integer(I4B), pointer :: idv_scale => null() !< flag indicating if the X and right hand side will be scaled
    real(DP), pointer :: dscale => null() !< X and RHS scaling factor (maximum X)
    !
    ! -- check for groups of cells whose heads are not determined
    integer(I4B), pointer :: icheckisolated => null() !< check at the next assembly (1) or not (0)
    type(IsolatedTrackerType) :: isotrack !< cells with an undetermined dv
    integer(I4B) :: nisonote = 0 !< listing notes written about newly found cells
    !
    ! -- pseudo-transient continuation
    integer(I4B), pointer :: iallowptc => null() !< flag indicating if ptc applied this time step
    integer(I4B), pointer :: iptcopt => null() !< option for how to calculate the initial PTC value (ptcdel0)
    integer(I4B), pointer :: iptcout => null() !< PTC output flag and file unit
    real(DP), pointer :: l2norm0 => null() !< L-2 norm at the start of the first Picard iteration
    real(DP), pointer :: ptcdel => null() !< PTC delta value
    real(DP), pointer :: ptcdel0 => null() !< initial PTC delta value
    real(DP), pointer :: ptcexp => null() !< PTC exponent
    !
    ! -- timer handles
    integer(I4B) :: tmr_prep_solve !< timer - prepare solve
    integer(I4B) :: tmr_solve !< timer - solve
    integer(I4B) :: tmr_final_solve !< timer - finalize solve
    integer(I4B) :: tmr_formulate !< timer - formulate
    integer(I4B) :: tmr_linsolve !< timer - linear solve
    integer(I4B) :: tmr_flows !< timer - calculate flows
    integer(I4B) :: tmr_budgets !< timer - calculate budgets
    character(len=24) :: id_postfix !< solution id based postfix for timer titles
    !
    ! -- adaptive time step
    real(DP), pointer :: atsfrac => null() !< adaptive time step faction
    !
    ! -- linear accelerator storage
    type(ImsLinearDataType), pointer :: imslinear => null() !< IMS linear acceleration object
    !
    ! -- sparse object
    type(sparsematrix) :: sparse !< sparse object
    !
    ! -- table objects
    type(TableType), pointer :: innertab => null() !< inner iteration table object
    type(TableType), pointer :: outertab => null() !< Picard iteration table object
    !
    ! -- for synchronization of exchanges
    class(*), pointer :: synchronize_ctx => null()
    procedure(synchronize_iface), pointer :: synchronize => null()

  contains
    procedure :: sln_df
    procedure :: sln_ar
    procedure :: sln_dt
    procedure :: sln_ad
    procedure :: sln_ot
    procedure :: sln_ca
    procedure :: sln_fp
    procedure :: sln_da
    procedure :: add_model
    procedure :: add_exchange
    procedure :: get_models
    procedure :: get_exchanges
    procedure :: save

    ! 'protected' (this can be overridden)
    procedure :: sln_has_converged
    procedure :: sln_package_convergence
    procedure :: sln_sync_newtonur_flag
    procedure :: sln_nur_has_converged
    procedure :: sln_calc_ptc
    procedure :: sln_underrelax
    procedure :: sln_backtracking_xupdate
    procedure :: get_backtracking_flag
    procedure :: apply_backtracking
    procedure :: sln_get_idvscale
    procedure :: sln_count_idvscale
    procedure :: sln_maxval
    procedure :: sln_set_fixed_rows
    procedure :: sln_check_isolated
    procedure :: sln_has_gwf
    procedure :: sln_sum_columns
    procedure :: sln_merge_isolated
    procedure :: sln_record_isolated
    procedure :: sln_isolated_label
    procedure :: sln_isolated_summary

    ! private
    procedure, private :: sln_connect
    procedure, private :: sln_reset
    procedure, private :: sln_ls
    procedure, private :: sln_setouter
    procedure, private :: sln_source_options
    procedure, private :: sln_source_nonlinear
    procedure, private :: sln_backtracking
    procedure, private :: sln_calcdx
    procedure, private :: sln_calc_residual
    procedure, private :: sln_l2norm
    procedure, private :: sln_get_dxmax
    procedure, private :: sln_get_loc
    procedure, private :: sln_get_nodeu
    procedure, private :: allocate_scalars
    procedure, private :: allocate_arrays
    procedure, private :: convergence_summary
    procedure, private :: csv_convergence_summary
    procedure, private :: sln_buildsystem
    procedure, private :: writeCSVHeader
    procedure, private :: writePTCInfoToFile

    ! Expose these for use through the BMI/XMI:
    procedure, public :: prepareSolve
    procedure, public :: solve
    procedure, public :: finalizeSolve

  end type NumericalSolutionType

  abstract interface
    subroutine synchronize_iface(solution, stage, ctx)
      import NumericalSolutionType
      import I4B
      class(NumericalSolutionType) :: solution
      integer(I4B) :: stage
      class(*), pointer :: ctx
    end subroutine synchronize_iface
  end interface

contains

  !> @brief Create a new solution
  !!
  !!  Create a new solution using the data in filename, assign this new
  !!  solution an id number and store the solution in the basesolutionlist.
  !!  The solution input is read from the input context in sln_ar.
  !!
  !<
  subroutine create_numerical_solution(num_sol, filename, id)
    ! -- modules
    use SimVariablesModule, only: iout
    ! -- dummy variables
    class(NumericalSolutionType), pointer :: num_sol !< the create solution
    character(len=*), intent(in) :: filename !< solution input file name
    integer(I4B), intent(in) :: id !< solution id
    ! -- local variables
    class(BaseSolutionType), pointer :: solbase => null()
    character(len=LENSOLUTIONNAME) :: solutionname
    !
    ! -- Create a new solution and add it to the basesolutionlist container
    solbase => num_sol
    write (solutionname, '(a, i0)') 'SLN_', id
    !
    num_sol%name = solutionname
    num_sol%memory_path = create_mem_path(solutionname)
    allocate (num_sol%modellist)
    allocate (num_sol%exchangelist)
    allocate (num_sol%seqexchangelist)
    !
    call num_sol%allocate_scalars()
    !
    call AddBaseSolutionToList(basesolutionlist, solbase)
    !
    num_sol%id = id
    !
    ! -- set the input file name and input context, read in sln_ar
    num_sol%fname = filename
    num_sol%input_mempath = create_mem_path(solutionname, 'IMS', idm_context)
    write (iout, '(/a,a)') ' Creating solution: ', num_sol%name
  end subroutine create_numerical_solution

  !> @brief Allocate scalars
  !!
  !!  Allocate scalars for a new solution.
  !!
  !<
  subroutine allocate_scalars(this)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate
    ! -- dummy variables
    class(NumericalSolutionType) :: this
    !
    ! -- allocate scalars
    call mem_allocate(this%id, 'ID', this%memory_path)
    call mem_allocate(this%iu, 'IU', this%memory_path)
    call mem_allocate(this%ttform, 'TTFORM', this%memory_path)
    call mem_allocate(this%ttsoln, 'TTSOLN', this%memory_path)
    call mem_allocate(this%isymmetric, 'ISYMMETRIC', this%memory_path)
    call mem_allocate(this%neq, 'NEQ', this%memory_path)
    call mem_allocate(this%matrix_offset, 'MATRIX_OFFSET', this%memory_path)
    call mem_allocate(this%dvclose, 'DVCLOSE', this%memory_path)
    call mem_allocate(this%bigchold, 'BIGCHOLD', this%memory_path)
    call mem_allocate(this%bigch, 'BIGCH', this%memory_path)
    call mem_allocate(this%relaxold, 'RELAXOLD', this%memory_path)
    call mem_allocate(this%res_prev, 'RES_PREV', this%memory_path)
    call mem_allocate(this%res_new, 'RES_NEW', this%memory_path)
    call mem_allocate(this%icnvg, 'ICNVG', this%memory_path)
    call mem_allocate(this%itertot_timestep, 'ITERTOT_TIMESTEP', this%memory_path)
    call mem_allocate(this%iouttot_timestep, 'IOUTTOT_TIMESTEP', this%memory_path)
    call mem_allocate(this%itertot_sim, 'INNERTOT_SIM', this%memory_path)
    call mem_allocate(this%mxiter, 'MXITER', this%memory_path)
    call mem_allocate(this%linsolver, 'LINSOLVER', this%memory_path)
    call mem_allocate(this%nonmeth, 'NONMETH', this%memory_path)
    call mem_allocate(this%iprims, 'IPRIMS', this%memory_path)
    call mem_allocate(this%theta, 'THETA', this%memory_path)
    call mem_allocate(this%akappa, 'AKAPPA', this%memory_path)
    call mem_allocate(this%gamma, 'GAMMA', this%memory_path)
    call mem_allocate(this%amomentum, 'AMOMENTUM', this%memory_path)
    call mem_allocate(this%breduc, 'BREDUC', this%memory_path)
    call mem_allocate(this%btol, 'BTOL', this%memory_path)
    call mem_allocate(this%res_lim, 'RES_LIM', this%memory_path)
    call mem_allocate(this%numtrack, 'NUMTRACK', this%memory_path)
    call mem_allocate(this%ibflag, 'IBFLAG', this%memory_path)
    call mem_allocate(this%icsvouterout, 'ICSVOUTEROUT', this%memory_path)
    call mem_allocate(this%icsvinnerout, 'ICSVINNEROUT', this%memory_path)
    call mem_allocate(this%nitermax, 'NITERMAX', this%memory_path)
    call mem_allocate(this%convnmod, 'CONVNMOD', this%memory_path)
    call mem_allocate(this%icheckisolated, 'ICHECKISOLATED', this%memory_path)
    call mem_allocate(this%iallowptc, 'IALLOWPTC', this%memory_path)
    call mem_allocate(this%iptcopt, 'IPTCOPT', this%memory_path)
    call mem_allocate(this%iptcout, 'IPTCOUT', this%memory_path)
    call mem_allocate(this%l2norm0, 'L2NORM0', this%memory_path)
    call mem_allocate(this%ptcdel, 'PTCDEL', this%memory_path)
    call mem_allocate(this%ptcdel0, 'PTCDEL0', this%memory_path)
    call mem_allocate(this%ptcexp, 'PTCEXP', this%memory_path)
    call mem_allocate(this%atsfrac, 'ATSFRAC', this%memory_path)
    call mem_allocate(this%idv_scale, 'IDV_SCALE', this%memory_path)
    call mem_allocate(this%dscale, 'DSCALE', this%memory_path)
    !
    ! -- initialize scalars
    this%isymmetric = 0
    this%id = 0
    this%iu = 0
    this%ttform = DZERO
    this%ttsoln = DZERO
    this%neq = 0
    this%dvclose = DZERO
    this%bigchold = DZERO
    this%bigch = DZERO
    this%relaxold = DZERO
    this%res_prev = DZERO
    this%icnvg = 0
    this%itertot_timestep = 0
    this%iouttot_timestep = 0
    this%itertot_sim = 0
    this%mxiter = 0
    this%linsolver = IMS_SOLVER
    this%nonmeth = UR_NONE
    this%iprims = PRINT_NONE
    this%theta = DONE
    this%akappa = DZERO
    this%gamma = DONE
    this%amomentum = DZERO
    this%breduc = DZERO
    this%btol = 0
    this%res_lim = DZERO
    this%numtrack = 0
    this%ibflag = 0
    this%icsvouterout = 0
    this%icsvinnerout = 0
    this%nitermax = 0
    this%convnmod = 0
    this%icheckisolated = 0
    this%iallowptc = PTC_ON
    this%iptcopt = 0
    this%iptcout = 0
    this%l2norm0 = DZERO
    this%ptcdel = DZERO
    this%ptcdel0 = DZERO
    this%ptcexp = done
    this%atsfrac = DONETHIRD
    this%idv_scale = 0
    this%dscale = DONE
  end subroutine allocate_scalars

  !> @brief Allocate arrays
  !!
  !!  Allocate arrays for a new solution.
  !!
  !<
  subroutine allocate_arrays(this)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate
    ! -- dummy variables
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    ! -- local variables
    class(NumericalModelType), pointer :: mp => null()
    integer(I4B) :: i
    integer(I4B) :: ieq
    !
    ! -- initialize the number of models in the solution
    this%convnmod = this%modellist%Count()
    !
    ! -- allocate arrays
    call mem_allocate(this%active, this%neq, 'IACTIVE', this%memory_path)
    call mem_allocate(this%xtemp, this%neq, 'XTEMP', this%memory_path)
    call mem_allocate(this%dxold, this%neq, 'DXOLD', this%memory_path)
    call mem_allocate(this%hncg, 0, 'HNCG', this%memory_path)
    call mem_allocate(this%lrch, 3, 0, 'LRCH', this%memory_path)
    call mem_allocate(this%wsave, 0, 'WSAVE', this%memory_path)
    call mem_allocate(this%hchold, 0, 'HCHOLD', this%memory_path)
    call mem_allocate(this%deold, 0, 'DEOLD', this%memory_path)
    call mem_allocate(this%convmodstart, this%convnmod + 1, 'CONVMODSTART', &
                      this%memory_path)
    !
    ! -- initialize allocated arrays
    do i = 1, this%neq
      this%xtemp(i) = DZERO
      this%dxold(i) = DZERO
      this%active(i) = 1 !default is active
    end do
    !
    ! -- initialize convmodstart
    ieq = 1
    this%convmodstart(1) = ieq
    do i = 1, this%modellist%Count()
      mp => GetNumericalModelFromList(this%modellist, i)
      ieq = ieq + mp%neq
      this%convmodstart(i + 1) = ieq
    end do
  end subroutine allocate_arrays

  !> @brief Define the solution
  !!
  !!  Define a new solution. Must be called after the models and exchanges have
  !!  been added to solution. The order of the steps is (1) Allocate neq and nja,
  !!  (2) Assign model offsets and solution ids, (3) Allocate and initialize
  !!  the solution arrays, (4) Point each model's x and rhs arrays, and
  !!  (5) Initialize the sparsematrix instance
  !!
  !<
  subroutine sln_df(this)
    ! modules
    use MemoryManagerModule, only: mem_allocate
    use SimVariablesModule, only: simulation_mode
    ! -- dummy variables
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    ! -- local variables
    class(NumericalModelType), pointer :: mp => null()
    integer(I4B) :: i
    integer(I4B), allocatable, dimension(:) :: rowmaxnnz
    integer(I4B) :: ncol, irow_start, irow_end
    integer(I4B) :: mod_offset
    !
    ! -- set sol id and determine nr. of equation in this solution
    do i = 1, this%modellist%Count()
      mp => GetNumericalModelFromList(this%modellist, i)
      call mp%set_idsoln(this%id)
      this%neq = this%neq + mp%neq
    end do
    !
    ! -- set up the (possibly parallel) linear system
    if (simulation_mode == 'PARALLEL') then
      this%solver_mode = 'PETSC'
    else
      this%solver_mode = 'IMS'
    end if
    !
    ! -- allocate settings structure
    allocate (this%linear_settings)
    !
    ! -- create linear system matrix and compatible vectors
    this%linear_solver => create_linear_solver(this%solver_mode, this%name)
    this%system_matrix => this%linear_solver%create_matrix()
    this%vec_x => this%system_matrix%create_vec_mm(this%neq, 'X', &
                                                   this%memory_path)
    this%x => this%vec_x%get_array()
    this%vec_rhs => this%system_matrix%create_vec_mm(this%neq, 'RHS', &
                                                     this%memory_path)
    this%rhs => this%vec_rhs%get_array()
    !
    call this%vec_rhs%get_ownership_range(irow_start, irow_end)
    ncol = this%vec_rhs%get_size()
    !
    ! -- calculate and set offsets
    mod_offset = irow_start - 1
    this%matrix_offset = irow_start - 1
    do i = 1, this%modellist%Count()
      mp => GetNumericalModelFromList(this%modellist, i)
      call mp%set_moffset(mod_offset)
      mod_offset = mod_offset + mp%neq
    end do
    !
    ! -- Allocate and initialize solution arrays
    call this%allocate_arrays()
    !
    ! -- Create convergence summary report
    allocate (this%cnvg_summary)
    call this%cnvg_summary%init(this%modellist%Count(), this%convmodstart, &
                                this%memory_path)
    !
    ! -- Go through each model and point x, ibound, and rhs to solution
    do i = 1, this%modellist%Count()
      mp => GetNumericalModelFromList(this%modellist, i)
      call mp%set_xptr(this%x, this%matrix_offset, 'X', this%name)
      call mp%set_rhsptr(this%rhs, this%matrix_offset, 'RHS', this%name)
      call mp%set_iboundptr(this%active, this%matrix_offset, 'IBOUND', this%name)
    end do
    !
    ! -- Create the sparsematrix instance
    allocate (rowmaxnnz(this%neq))
    do i = 1, this%neq
      rowmaxnnz(i) = 4
    end do
    call this%sparse%init(this%neq, ncol, rowmaxnnz)
    this%sparse%offset = this%matrix_offset
    deallocate (rowmaxnnz)
    !
    ! -- Assign connections, fill ia/ja, map connections
    call this%sln_connect()

    ! add timers
    write (this%id_postfix, '(a,i0,a)') " (", this%id, ")"
    this%tmr_prep_solve = -1
    this%tmr_solve = -1
    this%tmr_final_solve = -1
    this%tmr_formulate = -1
    this%tmr_linsolve = -1
    this%tmr_flows = -1
    this%tmr_budgets = -1

  end subroutine sln_df

  !> @brief Allocate and read data
  !!
  !!  Allocate and read data for a solution.
  !!
  !<
  subroutine sln_ar(this)
    ! -- modules
    use MemoryManagerModule, only: mem_reallocate
    use SimVariablesModule, only: iout
    use SimModule, only: store_error, count_errors, store_error_filename
    ! -- dummy variables
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    ! -- local variables
    class(NumericalModelType), pointer :: mp => null()
    class(NumericalExchangeType), pointer :: cp => null()
    integer(I4B) :: i
    integer(I4B) :: ifdparam, mxvl, npp
    integer(I4B) :: ierr
    character(len=*), parameter :: fmtheader = &
      "(1x,/1x,'IMS -- ITERATIVE MODEL SOLUTION PACKAGE, VERSION 6, 4/28/2017', &
      &/1x,'INPUT READ FROM MEMPATH: ', a)"
    character(len=*), parameter :: fmterrasym = &
      "(a,' **',a,'** PRODUCES AN ASYMMETRIC COEFFICIENT MATRIX, BUT THE       &
      &CONJUGATE GRADIENT METHOD WAS SELECTED. USE BICGSTAB INSTEAD. ')"
    !
    ! identify package and initialize.
    write (iout, fmtheader) trim(this%input_mempath)
    !
    ! -- initialize
    i = 1
    ifdparam = COMPLEXITY_SIMPLE
    npp = 0
    mxvl = 0
    !
    ! -- source options
    call this%sln_source_options(ifdparam)
    !
    ! -- set default nonlinear parameters for the complexity, then source
    !    the nonlinear input
    call this%sln_setouter(ifdparam)
    call this%sln_source_nonlinear()
    !
    if (THIS%theta < DEM3) then
      this%theta = DEM3
    end if
    !
    ! -- backtracking is only used with under-relaxation
    if (this%nonmeth == UR_NONE) then
      this%ibflag = 0
    end if
    !
    ! -- check that MXITER is greater than zero
    if (this%mxiter <= 0) then
      write (errmsg, '(a)') 'Outer iteration number must be > 0.'
      call store_error(errmsg)
    END IF
    !
    ! -- write under-relaxation option
    if (this%nonmeth /= UR_NONE) then
      WRITE (IOUT, *) '**UNDER-RELAXATION WILL BE USED***'
      WRITE (IOUT, *)
    else
      WRITE (IOUT, *) '***UNDER-RELAXATION WILL NOT BE USED***'
      WRITE (IOUT, *)
    end if
    !
    ! -- ensure gamma is > 0 for simple
    if (this%nonmeth == UR_SIMPLE) then
      if (this%gamma == 0) then
        WRITE (errmsg, '(a)') &
          'GAMMA must be greater than zero if SIMPLE under-relaxation is used.'
        call store_error(errmsg)
      end if
    end if

    if (this%solver_mode == 'PETSC') then
      this%linsolver = PETSC_SOLVER
    end if

    ! configure linear settings
    call this%linear_settings%init(this%memory_path)
    call this%linear_settings%preset_config(ifdparam)
    call this%linear_settings%source_input(this%input_mempath, iout)
    call this%linear_settings%check_settings()
    !
    if (this%linear_settings%ilinmeth == LINACC_CG) then
      this%isymmetric = 1
    end if
    !
    ! -- call secondary subroutine to initialize and read linear
    !    solver parameters IMSLINEAR solver
    if (this%solver_mode == "IMS") then
      allocate (this%imslinear)
      WRITE (IOUT, *) '***IMS LINEAR SOLVER WILL BE USED***'
      call this%imslinear%imslinear_allocate(this%name, IOUT, this%iprims, &
                                             this%mxiter, this%neq, &
                                             this%system_matrix, this%rhs, &
                                             this%x, this%linear_settings)
      !
      ! -- petsc linear solver flag
    else if (this%solver_mode == "PETSC") then
      call this%linear_solver%initialize(this%system_matrix, &
                                         this%linear_settings, &
                                         this%cnvg_summary)
      !
      ! -- incorrect linear solver flag
    else
      write (errmsg, '(a)') &
        'Incorrect value for linear solution method specified.'
      call store_error(errmsg)
    end if
    !
    ! -- write message about matrix symmetry
    if (this%isymmetric == 1) then
      write (iout, '(1x,a,/)') 'A symmetric matrix will be solved'
    else
      write (iout, '(1x,a,/)') 'An asymmetric matrix will be solved'
    end if
    !
    ! -- If CG, then go through each model and each exchange and check
    !    for asymmetry
    if (this%isymmetric == 1) then
      !
      ! -- Models
      do i = 1, this%modellist%Count()
        mp => GetNumericalModelFromList(this%modellist, i)
        if (mp%get_iasym() /= 0) then
          write (errmsg, fmterrasym) 'MODEL', trim(adjustl(mp%name))
          call store_error(errmsg)
        end if
      end do
      !
      ! -- Exchanges
      do i = 1, this%exchangelist%Count()
        cp => GetNumericalExchangeFromList(this%exchangelist, i)
        if (cp%get_iasym() /= 0) then
          write (errmsg, fmterrasym) 'EXCHANGE', trim(adjustl(cp%name))
          call store_error(errmsg)
        end if
      end do
      !
    end if

    !
    ! determine if the x and rhs should be scaled
    this%idv_scale = this%sln_get_idvscale()

    if (this%idv_scale > 0) then
      write (iout, '(2(1x,a,/),1x,a,/,6x,a,/)') &
        'X and RHS will be scaled to avoid very large positive or negative', &
        'dependent variable values in the model IMS package.', &
        'NOTE: Specified outer and inner DVCLOSE values in the model IMS &
        &package', 'will be relative closure criteria.'
    else if (this%idv_scale < 0) then
      write (errmsg, '(2(a,1x))') &
        'dependent_variable_scaling must be specified for all models in', &
        'the solution and can only be used with GWT and GWE models. '
      call store_error(errmsg)
    end if
    !
    !
    ! -- write solver data to output file
    !
    ! -- non-linear solver data
    WRITE (IOUT, 9002) this%dvclose, this%mxiter, &
      this%iprims, this%nonmeth, this%linsolver
    !
    ! -- standard outer iteration formats
9002 FORMAT(1X, 'OUTER ITERATION CONVERGENCE CRITERION    (DVCLOSE) = ', E15.6, &
           /1X, 'MAXIMUM NUMBER OF OUTER ITERATIONS        (MXITER) = ', I0, &
           /1X, 'SOLVER PRINTOUT INDEX                     (IPRIMS) = ', I0, &
           /1X, 'NONLINEAR ITERATION METHOD            (NONLINMETH) = ', I0, &
           /1X, 'LINEAR SOLUTION METHOD                   (LINMETH) = ', I0)
    !
    if (this%nonmeth == UR_SIMPLE) then
      write (iout, 9003) this%gamma
    else if (this%nonmeth == UR_COOLEY) then
      write (iout, 9004) this%gamma
    else if (this%nonmeth == UR_DBD) then
      write (iout, 9005) this%theta, this%akappa, this%gamma, this%amomentum
    end if
    !
    ! -- write backtracking information
    if (this%numtrack /= 0) write (iout, 9006) this%numtrack, this%btol, &
      this%breduc, this%res_lim
    !
    ! -- under-relaxation formats (simple, cooley, dbd)
9003 FORMAT(1X, 'UNDER-RELAXATION FACTOR                    (GAMMA) = ', E15.6)
9004 FORMAT(1X, 'UNDER-RELAXATION PREVIOUS HISTORY FACTOR   (GAMMA) = ', E15.6)
9005 FORMAT(1X, 'UNDER-RELAXATION WEIGHT REDUCTION FACTOR   (THETA) = ', E15.6, &
           /1X, 'UNDER-RELAXATION WEIGHT INCREASE INCREMENT (KAPPA) = ', E15.6, &
           /1X, 'UNDER-RELAXATION PREVIOUS HISTORY FACTOR   (GAMMA) = ', E15.6, &
           /1X, 'UNDER-RELAXATION MOMENTUM TERM         (AMOMENTUM) = ', E15.6)
    !
    ! -- backtracking formats
9006 FORMAT(1X, 'MAXIMUM NUMBER OF BACKTRACKS            (NUMTRACK) = ', I0, &
           /1X, 'BACKTRACKING TOLERANCE FACTOR               (BTOL) = ', E15.6, &
           /1X, 'BACKTRACKING REDUCTION FACTOR             (BREDUC) = ', E15.6, &
           /1X, 'BACKTRACKING RESIDUAL LIMIT              (RES_LIM) = ', E15.6)
    !
    ! -- linear solver data
    if (this%linsolver == IMS_SOLVER) then
      call this%imslinear%imslinear_summary(this%mxiter)
    else
      call this%linear_solver%print_summary()
    end if

    ! -- write summary of solver error messages
    ierr = count_errors()
    if (ierr > 0) then
      call store_error_filename(this%fname)
    end if
    !
    ! reallocate space for nonlinear arrays and initialize
    call mem_reallocate(this%hncg, this%mxiter, 'HNCG', this%name)
    call mem_reallocate(this%lrch, 3, this%mxiter, 'LRCH', this%name)

    ! delta-bar-delta under-relaxation
    if (this%nonmeth == UR_DBD) then
      call mem_reallocate(this%wsave, this%neq, 'WSAVE', this%name)
      call mem_reallocate(this%hchold, this%neq, 'HCHOLD', this%name)
      call mem_reallocate(this%deold, this%neq, 'DEOLD', this%name)
      do i = 1, this%neq
        this%wsave(i) = DZERO
        this%hchold(i) = DZERO
        this%deold(i) = DZERO
      end do
    end if
    this%hncg = DZERO
    this%lrch = 0

    ! allocate space for saving solver convergence history
    if (this%iprims == PRINT_ALL .or. this%icsvinnerout > 0) then
      this%nitermax = this%linear_settings%iter1 * this%mxiter
    else
      this%nitermax = 1
    end if

    allocate (this%caccel(this%nitermax))

    !
    ! -- resize convergence report
    call this%cnvg_summary%reinit(this%nitermax)
    !
    ! -- check for numerical solution errors
    ierr = count_errors()
    if (ierr > 0) then
      call store_error_filename(this%fname)
    end if
  end subroutine sln_ar

  !> @brief Calculate delt
  !!
  !!  Calculate time step length.
  !!
  !<
  subroutine sln_dt(this)
    ! -- modules
    use TdisModule, only: kstp, kper, delt, ats
    use ConstantsModule, only: DTHREE
    ! -- dummy variables
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    ! -- local variables
    integer(I4B) :: idir
    real(DP) :: delt_temp
    real(DP) :: fact_lower
    real(DP) :: fact_upper
    !
    ! -- increase or decrease delt based on kiter fraction.  atsfrac should be
    !    a value of about 1/3.  If the number of outer iterations is less than
    !    1/3 of mxiter, then increase step size.  If the number of outer
    !    iterations is greater than 2/3 of mxiter, then decrease step size.
    if (this%atsfrac > DZERO) then
      delt_temp = delt
      fact_lower = this%mxiter * this%atsfrac
      fact_upper = this%mxiter - fact_lower
      if (this%iouttot_timestep < int(fact_lower)) then
        ! -- increase delt according to tsfactats
        idir = 1
      else if (this%iouttot_timestep > int(fact_upper)) then
        ! -- decrease delt according to tsfactats
        idir = -1
      else
        ! -- do not change delt
        idir = 0
      end if
      !
      ! -- submit stable dt for upcoming step
      call ats%ats_submit_delt(kstp, kper, delt_temp, &
                               this%memory_path, idir=idir)
    end if
  end subroutine sln_dt

  !> @brief Advance solution
  !!
  !!  Advance solution.
  !!
  !<
  subroutine sln_ad(this)
    ! -- modules
    use TdisModule, only: kstp, kper
    ! -- dummy variables
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    !
    ! -- write headers to CSV file
    if (kper == 1 .and. kstp == 1) then
      call this%writeCSVHeader()
    end if

    ! write PTC info on models to iout
    call this%writePTCInfoToFile(kper)

    ! -- check every time step with -ci
    if (icheck_isolated >= ISOCHK_TSTEP) this%icheckisolated = 1

    ! reset convergence flag and inner solve counter
    this%icnvg = 0
    this%itertot_timestep = 0
    this%iouttot_timestep = 0
  end subroutine sln_ad

  !> @brief Output solution
  !!
  !!  Output solution data. Currently does nothing.
  !!
  !<
  subroutine sln_ot(this)
    ! -- dummy variables
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    !
    ! -- Nothing to do here
  end subroutine sln_ot

  !> @brief Finalize solution
  !!
  !!  Finalize a solution.
  !!
  !<
  subroutine sln_fp(this)
    use SimVariablesModule, only: iout
    ! -- dummy variables
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    !
    ! -- report GWF cells with an undetermined head
    call this%sln_isolated_summary()
    !
    ! -- write timer output
    if (IDEVELOPMODE == 1) then
      write (iout, '(//1x,a,1x,a,1x,a)') &
        'Solution', trim(adjustl(this%name)), 'summary'
      write (iout, "(1x,70('-'))")
      write (iout, '(1x,a,1x,g0,1x,a)') &
        'Total formulate time: ', this%ttform, 'seconds'
      write (iout, '(1x,a,1x,g0,1x,a,/)') &
        'Total solution time:  ', this%ttsoln, 'seconds'
    end if
  end subroutine sln_fp

  !> @brief Deallocate solution
  !!
  !!  Deallocate a solution.
  !!
  !<
  subroutine sln_da(this)
    ! -- modules
    use MemoryManagerModule, only: mem_deallocate
    use MemoryManagerExtModule, only: memorystore_remove
    ! -- dummy variables
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    !
    ! -- IMSLinearModule
    if (this%linsolver == IMS_SOLVER) then
      call this%imslinear%imslinear_da()
      deallocate (this%imslinear)
    end if
    !
    ! -- lists
    call this%modellist%Clear()
    call this%exchangelist%Clear()
    call this%seqexchangelist%Clear()
    deallocate (this%modellist)
    deallocate (this%exchangelist)
    deallocate (this%seqexchangelist)

    call this%system_matrix%destroy()
    deallocate (this%system_matrix)
    call this%vec_x%destroy()
    deallocate (this%vec_x)
    call this%vec_rhs%destroy()
    deallocate (this%vec_rhs)

    !
    ! -- character arrays
    deallocate (this%caccel)
    !
    ! -- inner iteration table object
    if (associated(this%innertab)) then
      call this%innertab%table_da()
      deallocate (this%innertab)
      nullify (this%innertab)
    end if
    !
    ! -- outer iteration table object
    if (associated(this%outertab)) then
      call this%outertab%table_da()
      deallocate (this%outertab)
      nullify (this%outertab)
    end if
    !
    ! -- arrays
    call mem_deallocate(this%active)
    call mem_deallocate(this%xtemp)
    call mem_deallocate(this%dxold)
    call mem_deallocate(this%hncg)
    call mem_deallocate(this%lrch)
    call mem_deallocate(this%wsave)
    call mem_deallocate(this%hchold)
    call mem_deallocate(this%deold)
    call mem_deallocate(this%convmodstart)
    !
    ! -- convergence report
    call this%cnvg_summary%destroy()
    deallocate (this%cnvg_summary)
    !
    ! -- linear solver
    call this%linear_solver%destroy()
    deallocate (this%linear_solver)
    !
    ! -- linear solver settings
    call this%linear_settings%destroy()
    deallocate (this%linear_settings)
    !
    ! -- Scalars
    call mem_deallocate(this%id)
    call mem_deallocate(this%iu)
    call mem_deallocate(this%ttform)
    call mem_deallocate(this%ttsoln)
    call mem_deallocate(this%isymmetric)
    call mem_deallocate(this%neq)
    call mem_deallocate(this%matrix_offset)
    call mem_deallocate(this%dvclose)
    call mem_deallocate(this%bigchold)
    call mem_deallocate(this%bigch)
    call mem_deallocate(this%relaxold)
    call mem_deallocate(this%res_prev)
    call mem_deallocate(this%res_new)
    call mem_deallocate(this%icnvg)
    call mem_deallocate(this%itertot_timestep)
    call mem_deallocate(this%iouttot_timestep)
    call mem_deallocate(this%itertot_sim)
    call mem_deallocate(this%mxiter)
    call mem_deallocate(this%linsolver)
    call mem_deallocate(this%nonmeth)
    call mem_deallocate(this%iprims)
    call mem_deallocate(this%theta)
    call mem_deallocate(this%akappa)
    call mem_deallocate(this%gamma)
    call mem_deallocate(this%amomentum)
    call mem_deallocate(this%breduc)
    call mem_deallocate(this%btol)
    call mem_deallocate(this%res_lim)
    call mem_deallocate(this%numtrack)
    call mem_deallocate(this%ibflag)
    call mem_deallocate(this%icsvouterout)
    call mem_deallocate(this%icsvinnerout)
    call mem_deallocate(this%nitermax)
    call mem_deallocate(this%convnmod)
    call mem_deallocate(this%icheckisolated)
    call mem_deallocate(this%iallowptc)
    call mem_deallocate(this%iptcopt)
    call mem_deallocate(this%iptcout)
    call mem_deallocate(this%l2norm0)
    call mem_deallocate(this%ptcdel)
    call mem_deallocate(this%ptcdel0)
    call mem_deallocate(this%ptcexp)
    call mem_deallocate(this%atsfrac)
    call mem_deallocate(this%idv_scale)
    call mem_deallocate(this%dscale)
    !
    ! -- remove the solution input context
    call memorystore_remove(this%name, 'IMS', idm_context)
  end subroutine sln_da

  !> @brief Solve solution
  !!
  !!  Solve the models in this solution for kper and kstp.
  !!
  !<
  subroutine sln_ca(this, isgcnvg, isuppress_output)
    ! -- modules
    use TdisModule, only: kstp, kper
    ! -- dummy variables
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    integer(I4B), intent(inout) :: isgcnvg !< solution group convergence flag
    integer(I4B), intent(in) :: isuppress_output !< flag for suppressing output
    ! -- local variables
    class(NumericalModelType), pointer :: mp => null()
    character(len=LINELENGTH) :: line
    character(len=LINELENGTH) :: fmt
    integer(I4B) :: im
    integer(I4B) :: kiter ! non-linear iteration counter

    ! advance the models, exchanges, and solution
    call this%prepareSolve()

    select case (isim_mode)
    case (MVALIDATE)
      line = 'mode="validation" -- Skipping matrix assembly and solution.'
      ! -- with -ci, assemble at the starting heads of each stress period,
      !    with the Newton terms, and check; other models are not checked,
      !    and transport flows are not available without a flow solution
      if (icheck_isolated /= ISOCHK_NONE .and. kstp == 1 .and. &
          this%sln_has_gwf()) then
        call this%sln_buildsystem(1, inewton=1)
        do im = 1, this%modellist%Count()
          mp => GetNumericalModelFromList(this%modellist, im)
          call mp%model_nr(1, this%system_matrix, 1)
        end do
        call this%sln_check_isolated(kper, kstp)
        line = 'mode="validation" -- Assembled at the starting '// &
               'heads to check for cells with an undetermined head; '// &
               'skipping solution.'
      end if
      fmt = "(/,1x,a,/)"
      do im = 1, this%modellist%Count()
        mp => GetNumericalModelFromList(this%modellist, im)
        call mp%model_message(line, fmt=fmt)
      end do
    case (MNORMAL)
      ! nonlinear iteration loop for this solution
      outerloop: do kiter = 1, this%mxiter

        ! perform a single iteration
        call this%solve(kiter, isuppress_output)

        ! exit if converged
        if (this%icnvg == 1) then
          exit outerloop
        end if

      end do outerloop

      ! finish up, write convergence info, CSV file, budgets and flows, ...
      call this%finalizeSolve(kiter, isgcnvg, isuppress_output)
    end select
  end subroutine sln_ca

  !> @brief CSV header
  !!
  !!  Write header for solver output to comma-separated value files.
  !!
  !<
  subroutine writeCSVHeader(this)
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    ! local variables
    integer(I4B) :: im
    class(NumericalModelType), pointer :: mp => null()
    !
    ! -- outer iteration csv header
    if (this%icsvouterout > 0) then
      write (this%icsvouterout, '(*(G0,:,","))') &
        'total_inner_iterations', 'totim', 'kper', 'kstp', 'nouter', &
        'inner_iterations', 'solution_outer_dvmax', &
        'solution_outer_dvmax_model', 'solution_outer_dvmax_package', &
        'solution_outer_dvmax_node'
    end if
    !
    ! -- inner iteration csv header
    if (this%icsvinnerout > 0) then
      write (this%icsvinnerout, '(*(G0,:,","))', advance='NO') &
        'total_inner_iterations', 'totim', 'kper', 'kstp', 'nouter', &
        'ninner', 'solution_inner_dvmax', 'solution_inner_dvmax_model', &
        'solution_inner_dvmax_node'
      write (this%icsvinnerout, '(*(G0,:,","))', advance='NO') &
        '', 'solution_inner_rmax', 'solution_inner_rmax_model', &
        'solution_inner_rmax_node'
      ! solver items specific to ims solver
      if (this%linsolver == IMS_SOLVER) then
        write (this%icsvinnerout, '(*(G0,:,","))', advance='NO') &
          '', 'solution_inner_alpha'
        if (this%imslinear%ilinmeth == LINACC_BICGSTAB) then
          write (this%icsvinnerout, '(*(G0,:,","))', advance='NO') &
            '', 'solution_inner_omega'
        end if
      end if
      ! -- check for more than one model - ims only
      if (this%convnmod > 1 .or. simulation_mode == "PARALLEL") then
        do im = 1, this%modellist%Count()
          mp => GetNumericalModelFromList(this%modellist, im)
          write (this%icsvinnerout, '(*(G0,:,","))', advance='NO') &
            '', trim(adjustl(mp%name))//'_inner_dvmax', &
            trim(adjustl(mp%name))//'_inner_dvmax_node', &
            trim(adjustl(mp%name))//'_inner_rmax', &
            trim(adjustl(mp%name))//'_inner_rmax_node'
        end do
      end if
      write (this%icsvinnerout, '(a)') ''
    end if
  end subroutine writeCSVHeader

  !> @brief PTC header
  !!
  !!  Write header for pseudo-transient continuation information to a file.
  !!
  !<
  subroutine writePTCInfoToFile(this, kper)
    ! -- dummy variables
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    integer(I4B), intent(in) :: kper !< current stress period number
    ! -- local variable
    integer(I4B) :: n, im, iallowptc, iptc
    class(NumericalModelType), pointer :: mp => null()

    ! -- determine if PTC will be used in any model
    n = 1
    do im = 1, this%modellist%Count()
      !
      ! -- set iallowptc
      ! -- no_ptc_option is FIRST
      if (this%iallowptc == PTC_FIRST_OFF) then
        if (kper > 1) then
          iallowptc = 1
        else
          iallowptc = 0
        end if
        ! -- no_ptc_option is ALL (0) or using PTC (1)
      else
        iallowptc = this%iallowptc
      end if

      if (iallowptc > 0) then
        mp => GetNumericalModelFromList(this%modellist, im)
        call mp%model_ptcchk(iptc)
      else
        iptc = 0
      end if

      if (iptc /= 0) then
        if (n == 1) then
          write (iout, '(//)')
          n = 0
        end if
        write (iout, '(1x,a,1x,i0,1x,3a)') &
          'PSEUDO-TRANSIENT CONTINUATION WILL BE APPLIED TO MODEL', im, '("', &
          trim(adjustl(mp%name)), '") DURING THIS TIME STEP'
      end if
    end do

  end subroutine writePTCInfoToFile

  !> @brief prepare to solve
  !!
  !!  Prepare for the system solve by advancing the simulation.
  !!
  !<
  subroutine prepareSolve(this)
    ! -- dummy variables
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    ! -- local variables
    integer(I4B) :: ic
    integer(I4B) :: im
    class(NumericalExchangeType), pointer :: cp => null()
    class(NumericalModelType), pointer :: mp => null()
    class(SequentialExchangeType), pointer :: sp => null()

    ! start timer
    call g_prof%start("Prepare solve"//this%id_postfix, this%tmr_prep_solve)

    ! pass data from sequential exchanges, before anything else
    do ic = 1, this%seqexchangelist%Count()
      sp => GetSequentialExchangeFromList(this%seqexchangelist, ic)
      call sp%exg_transfer(this%id)
    end do

    ! synchronize for AD
    call this%synchronize(STG_BFR_EXG_AD, this%synchronize_ctx)

    ! -- Exchange advance
    do ic = 1, this%exchangelist%Count()
      cp => GetNumericalExchangeFromList(this%exchangelist, ic)
      call cp%exg_ad()
    end do

    ! -- Model advance
    do im = 1, this%modellist%Count()
      mp => GetNumericalModelFromList(this%modellist, im)
      call mp%model_ad()
    end do

    ! advance solution
    call this%sln_ad()

    ! stop timer
    call g_prof%stop(this%tmr_prep_solve)

  end subroutine prepareSolve

  !> @brief Build and solve the simulation
  !!
  !! Builds and solve the system for this numerical solution.
  !! It roughly consists of the following steps
  !! (1) backtracking, (2) reset amat and rhs (3) calculate matrix
  !! terms (*_cf), (4) add coefficients to matrix (*_fc), (6) newton-raphson,
  !! (6) PTC, (7) linear solve, (8) convergence checks, (9) write output,
  !! and (10) underrelaxation
  !!
  !<
  subroutine solve(this, kiter, isuppress_output)
    ! -- modules
    use TdisModule, only: kstp, kper, totim
    ! -- dummy variables
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    integer(I4B), intent(in) :: kiter !< Picard iteration number
    integer(I4B), intent(in) :: isuppress_output !< flag for suppressing output
    ! -- local variables
    class(NumericalModelType), pointer :: mp => null()
    class(NumericalExchangeType), pointer :: cp => null()
    character(len=LINELENGTH) :: title
    character(len=LINELENGTH) :: tag
    character(len=LENPAKLOC) :: cmod
    character(len=LENPAKLOC) :: cpak
    character(len=LENPAKLOC) :: cpakout
    character(len=LENPAKLOC) :: strh
    character(len=25) :: cval
    character(len=7) :: cmsg
    integer(I4B) :: ic
    integer(I4B) :: im, m_idx, model_id
    integer(I4B) :: icsv0
    integer(I4B) :: kcsv0
    integer(I4B) :: ntabrows
    integer(I4B) :: ntabcols
    integer(I4B) :: i0, i1
    integer(I4B) :: itestmat, n
    integer(I4B) :: iter
    integer(I4B) :: inewtonur
    integer(I4B) :: locmax_nur
    integer(I4B) :: iend
    integer(I4B) :: icnvgmod
    integer(I4B) :: iptc
    integer(I4B) :: node_user
    integer(I4B) :: ipak
    integer(I4B) :: ipos0
    integer(I4B) :: ipos1
    real(DP) :: dxmax_nur
    real(DP) :: dxold_max
    real(DP) :: ptcf
    real(DP) :: ttform
    real(DP) :: ttsoln
    real(DP) :: dpak
    real(DP) :: outer_hncg

    ! start timer
    call g_prof%start("Solve"//this%id_postfix, this%tmr_solve)

    !
    ! -- initialize local variables
    icsv0 = max(1, this%itertot_sim + 1)
    kcsv0 = max(1, this%itertot_timestep + 1)
    !
    ! -- create header for outer iteration table
    if (this%iprims /= PRINT_NONE) then
      if (.not. associated(this%outertab)) then
        !
        ! -- create outer iteration table
        ! -- table dimensions
        ntabrows = 1
        ntabcols = 6
        if (this%numtrack > 0) then
          ntabcols = ntabcols + 4
        end if
        !
        ! -- initialize table and define columns
        title = trim(this%memory_path)//' OUTER ITERATION SUMMARY'
        call table_cr(this%outertab, this%name, title)
        call this%outertab%table_df(ntabrows, ntabcols, iout, &
                                    finalize=.FALSE.)
        tag = 'OUTER ITERATION STEP'
        call this%outertab%initialize_column(tag, 25, alignment=TABLEFT)
        tag = 'OUTER ITERATION'
        call this%outertab%initialize_column(tag, 10, alignment=TABRIGHT)
        tag = 'INNER ITERATION'
        call this%outertab%initialize_column(tag, 10, alignment=TABRIGHT)
        if (this%numtrack > 0) then
          tag = 'BACKTRACK FLAG'
          call this%outertab%initialize_column(tag, 10, alignment=TABRIGHT)
          tag = 'BACKTRACK ITERATIONS'
          call this%outertab%initialize_column(tag, 10, alignment=TABRIGHT)
          tag = 'INCOMING RESIDUAL'
          call this%outertab%initialize_column(tag, 15, alignment=TABRIGHT)
          tag = 'OUTGOING RESIDUAL'
          call this%outertab%initialize_column(tag, 15, alignment=TABRIGHT)
        end if
        tag = 'MAXIMUM CHANGE'
        call this%outertab%initialize_column(tag, 15, alignment=TABRIGHT)
        tag = 'STEP SUCCESS'
        call this%outertab%initialize_column(tag, 7, alignment=TABRIGHT)
        tag = 'MAXIMUM CHANGE MODEL-(CELLID) OR MODEL-PACKAGE-(NUMBER)'
        call this%outertab%initialize_column(tag, 34, alignment=TABRIGHT)
      end if
    end if
    !
    ! -- backtracking
    if (this%numtrack > 0) then
      call this%sln_backtracking(mp, cp, kiter)
    end if
    !
    call code_timer(0, ttform, this%ttform)
    call g_prof%start("Formulate", this%tmr_formulate)
    !
    ! -- (re)build the solution matrix
    call this%sln_buildsystem(kiter, inewton=1)
    !
    ! -- Calculate pseudo-transient continuation factor for each model
    call this%sln_calc_ptc(iptc, ptcf)
    !
    ! -- Add model Newton-Raphson terms to solution
    do im = 1, this%modellist%Count()
      mp => GetNumericalModelFromList(this%modellist, im)
      call mp%model_nr(kiter, this%system_matrix, 1)
    end do
    call code_timer(1, ttform, this%ttform)
    call g_prof%stop(this%tmr_formulate)

    ! x and rhs scaling
    if (this%idv_scale /= 0) then
      call this%sln_maxval(this%neq, this%x, this%dscale)
      call ims_misc_dvscale(0, this%neq, this%dscale, this%x, this%rhs)
    end if
    !
    ! -- linear solve
    call code_timer(0, ttsoln, this%ttsoln)
    call g_prof%start("Linear solve", this%tmr_linsolve)
    call this%sln_ls(kiter, kstp, kper, iter, iptc, ptcf)
    call g_prof%stop(this%tmr_linsolve)
    call code_timer(1, ttsoln, this%ttsoln)
    !
    ! -- increment counters storing the total number of linear and
    !    non-linear iterations for this timestep and the total
    !    number of linear iterations for all timesteps
    this%itertot_timestep = this%itertot_timestep + iter
    this%iouttot_timestep = this%iouttot_timestep + 1
    this%itertot_sim = this%itertot_sim + iter
    !
    ! -- save matrix to a file
    !    to enable set itestmat to 1 and recompile
    !-------------------------------------------------------
    itestmat = 0
    if (itestmat /= 0) then
      open (99, file='sol_MF6.TXT')
      WRITE (99, *) 'MATRIX SOLUTION FOLLOWS'
      WRITE (99, '(10(I8,G15.4))') (n, this%x(N), N=1, this%NEQ)
      close (99)
      call pstop()
    end if
    !-------------------------------------------------------
    !
    ! -- check convergence of solution
    call this%sln_get_dxmax(this%hncg(kiter), this%lrch(1, kiter))
    if (this%icnvg /= INNER_NOT_CONVERGED) then
      this%icnvg = 0
      if (this%sln_has_converged(this%hncg(kiter))) then
        this%icnvg = 1
      end if
    end if
    !
    ! -- set failure flag
    if (this%icnvg == 0) then
      cmsg = ' '
    else
      cmsg = '*'
    end if
    !
    ! -- set flag if this is the last outer iteration
    iend = 0
    if (kiter == this%mxiter) then
      iend = 1
    end if
    !
    ! -- write maximum dependent-variable change from linear solver to list file
    if (this%iprims /= PRINT_NONE) then
      cval = 'Model'
      call this%sln_get_loc(this%lrch(1, kiter), strh)
      !
      ! -- add data to outertab
      call this%outertab%add_term(cval)
      call this%outertab%add_term(kiter)
      call this%outertab%add_term(iter)
      if (this%numtrack > 0) then
        call this%outertab%add_term(' ')
        call this%outertab%add_term(' ')
        call this%outertab%add_term(' ')
        call this%outertab%add_term(' ')
      end if
      call this%outertab%add_term(this%hncg(kiter))
      call this%outertab%add_term(cmsg)
      call this%outertab%add_term(trim(strh))
    end if
    !
    ! -- Additional convergence check for exchanges
    do ic = 1, this%exchangelist%Count()
      cp => GetNumericalExchangeFromList(this%exchangelist, ic)
      call cp%exg_cc(this%icnvg)
    end do
    !
    ! -- additional convergence check for model packages
    icnvgmod = this%icnvg
    cpak = ' '
    ipak = 0
    dpak = DZERO
    do im = 1, this%modellist%Count()
      mp => GetNumericalModelFromList(this%modellist, im)
      call mp%get_mcellid(0, cmod)
      call mp%model_cc(this%itertot_sim, kiter, iend, icnvgmod, &
                       cpak, ipak, dpak)
      if (ipak /= 0) then
        ipos0 = index(cpak, '-', back=.true.)
        ipos1 = len_trim(cpak)
        write (cpakout, '(a,a,"-(",i0,")",a)') &
          trim(cmod), cpak(1:ipos0 - 1), ipak, cpak(ipos0:ipos1)
      else
        cpakout = ' '
      end if
    end do
    !
    ! -- evaluate package convergence - only done if convergence is achieved
    if (this%icnvg == 1) then
      this%icnvg = this%sln_package_convergence(dpak, cpakout, iend)
      !
      ! -- write maximum change in package convergence check
      if (this%iprims /= PRINT_NONE) then
        cval = 'Package'
        if (this%icnvg /= 1) then
          cmsg = ' '
        else
          cmsg = '*'
        end if
        if (len_trim(cpakout) > 0) then
          !
          ! -- add data to outertab
          call this%outertab%add_term(cval)
          call this%outertab%add_term(kiter)
          call this%outertab%add_term(' ')
          if (this%numtrack > 0) then
            call this%outertab%add_term(' ')
            call this%outertab%add_term(' ')
            call this%outertab%add_term(' ')
            call this%outertab%add_term(' ')
          end if
          call this%outertab%add_term(dpak)
          call this%outertab%add_term(cmsg)
          call this%outertab%add_term(cpakout)
        end if
      end if
    end if
    !
    ! -- under-relaxation - only done if convergence not achieved
    if (this%icnvg /= 1) then
      if (this%nonmeth /= UR_NONE) then
        call this%sln_underrelax(kiter, this%hncg(kiter), this%neq, &
                                 this%active, this%x, this%xtemp)
      else
        call this%sln_calcdx(this%neq, this%active, &
                             this%x, this%xtemp, this%dxold)
      end if
      !
      ! -- adjust heads by newton under-relaxation, if necessary
      inewtonur = 0
      dxmax_nur = DZERO
      locmax_nur = 0
      do im = 1, this%modellist%Count()
        mp => GetNumericalModelFromList(this%modellist, im)
        i0 = mp%moffset + 1 - this%matrix_offset
        i1 = i0 + mp%neq - 1
        call mp%model_nur(mp%neq, this%x(i0:i1), this%xtemp(i0:i1), &
                          this%dxold(i0:i1), inewtonur, dxmax_nur, locmax_nur)
      end do
      !
      ! -- synchronize Newton Under-relaxation flag
      inewtonur = this%sln_sync_newtonur_flag(inewtonur)
      !
      ! -- check for convergence if newton under-relaxation applied
      if (inewtonur /= 0) then
        !
        ! -- calculate maximum change in heads in cells that have
        !    not been adjusted by newton under-relxation
        call this%sln_maxval(this%neq, this%dxold, dxold_max)
        !
        ! -- evaluate convergence
        if (this%sln_nur_has_converged(dxold_max, this%hncg(kiter))) then
          !
          ! -- converged
          this%icnvg = 1
          !
          ! -- reset outer dependent-variable change and location for output
          call this%sln_get_dxmax(this%hncg(kiter), this%lrch(1, kiter))
          !
          ! -- write revised dependent-variable change data after
          !    newton under-relaxation
          if (this%iprims /= PRINT_NONE) then
            cval = 'Newton under-relaxation'
            cmsg = '*'
            call this%sln_get_loc(this%lrch(1, kiter), strh)
            !
            ! -- add data to outertab
            call this%outertab%add_term(cval)
            call this%outertab%add_term(kiter)
            call this%outertab%add_term(iter)
            if (this%numtrack > 0) then
              call this%outertab%add_term(' ')
              call this%outertab%add_term(' ')
              call this%outertab%add_term(' ')
              call this%outertab%add_term(' ')
            end if
            call this%outertab%add_term(this%hncg(kiter))
            call this%outertab%add_term(cmsg)
            call this%outertab%add_term(trim(strh))
          end if
        end if
      end if
    end if
    !
    ! -- write to outer iteration csv file
    if (this%icsvouterout > 0) then
      !
      ! -- set outer dependent-variable change variable
      outer_hncg = this%hncg(kiter)
      !
      ! -- model convergence error
      if (abs(outer_hncg) > abs(dpak)) then
        !
        ! -- get model number and user node number
        call this%sln_get_nodeu(this%lrch(1, kiter), m_idx, node_user)
        mp => GetNumericalModelFromList(this%modellist, m_idx)
        model_id = mp%id
        cpakout = ''
      else if (outer_hncg == DZERO .and. dpak == DZERO) then ! zero change, location could be any
        model_id = 0
        node_user = 0
        !
        ! -- then it's a package convergence error
      else
        !
        ! -- set convergence error, model number, user node number,
        !    and package name
        outer_hncg = dpak
        ipos0 = index(cmod, '_')
        read (cmod(1:ipos0 - 1), *) model_id
        node_user = ipak
        ipos0 = index(cpak, '-', back=.true.)
        cpakout = cpak(1:ipos0 - 1)
      end if

      write (this%icsvouterout, '(*(G0,:,","))') &
        this%itertot_sim, totim, kper, kstp, kiter, iter, &
        outer_hncg, model_id, trim(cpakout), node_user
    end if
    !
    ! -- write to inner iteration csv file
    if (this%icsvinnerout > 0) then
      call this%csv_convergence_summary(this%icsvinnerout, totim, kper, kstp, &
                                        kiter, iter, icsv0, kcsv0)
    end if

    ! undo x and rhs scaling
    if (this%idv_scale /= 0) then
      call ims_misc_dvscale(1, this%neq, this%dscale, this%x, this%rhs)
    end if

    ! stop timer
    call g_prof%stop(this%tmr_solve)

  end subroutine solve

  !> @brief finalize a solution
  !!
  !!  Finalize the solution. Called after the outer iteration loop.
  !!
  !<
  subroutine finalizeSolve(this, kiter, isgcnvg, isuppress_output)
    ! -- modules
    use TdisModule, only: kper, kstp
    ! -- dummy variables
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    integer(I4B), intent(in) :: kiter !< Picard iteration number after convergence or failure
    integer(I4B), intent(inout) :: isgcnvg !< solution group convergence flag
    integer(I4B), intent(in) :: isuppress_output !< flag for suppressing output
    ! -- local variables
    integer(I4B) :: ic, im
    class(NumericalModelType), pointer :: mp => null()
    class(NumericalExchangeType), pointer :: cp => null()
    ! -- formats for convergence info
    character(len=*), parameter :: fmtnocnvg = &
      "(1X,'Solution ', i0, ' did not converge for stress period ', i0, &
      &' and time step ', i0)"
    character(len=*), parameter :: fmtcnvg = &
      "(1X, I0, ' CALLS TO NUMERICAL SOLUTION ', 'IN TIME STEP ', I0, &
      &' STRESS PERIOD ',I0,/1X,I0,' TOTAL ITERATIONS')"

    ! start timer
    call g_prof%start("Finalize solve"//this%id_postfix, this%tmr_final_solve)

    !
    ! -- finalize the outer iteration table
    if (this%iprims /= PRINT_NONE) then
      call this%outertab%finalize_table()
    end if
    !
    ! -- write convergence info
    !
    ! -- convergence was achieved
    if (this%icnvg /= 0) then
      if (this%iprims /= PRINT_NONE) then
        write (iout, fmtcnvg) kiter, kstp, kper, this%itertot_timestep
      end if
      !
      ! -- convergence was not achieved
    else
      write (iout, fmtnocnvg) this%id, kper, kstp
    end if
    !
    ! -- write inner iteration convergence summary
    if (this%iprims == PRINT_ALL) then
      !
      ! -- write summary for each model
      do im = 1, this%modellist%Count()
        mp => GetNumericalModelFromList(this%modellist, im)
        call this%convergence_summary(mp%iout, im, this%itertot_timestep)
      end do
      !
      ! -- write summary for entire solution
      call this%convergence_summary(iout, this%convnmod + 1, &
                                    this%itertot_timestep)
    end if
    !
    ! -- set solution group convergence flag
    if (this%icnvg == 0) isgcnvg = 0

    call g_prof%start("Calculate flows", this%tmr_flows)

    !
    ! -- Calculate flow for each model
    do im = 1, this%modellist%Count()
      mp => GetNumericalModelFromList(this%modellist, im)
      call mp%model_cq(this%icnvg, isuppress_output)
    end do
    !
    ! -- Calculate flow for each exchange. This must come before model
    !    budgets: CHD rates include exchange flow.
    do ic = 1, this%exchangelist%Count()
      cp => GetNumericalExchangeFromList(this%exchangelist, ic)
      call cp%exg_cq(isgcnvg, isuppress_output, this%id)
    end do

    call g_prof%stop(this%tmr_flows)
    call g_prof%start("Calculate budgets", this%tmr_budgets)

    !
    ! -- Budget terms for each model
    do im = 1, this%modellist%Count()
      mp => GetNumericalModelFromList(this%modellist, im)
      call mp%model_bd(this%icnvg, isuppress_output)
    end do
    !
    ! -- Budget terms for each exchange
    do ic = 1, this%exchangelist%Count()
      cp => GetNumericalExchangeFromList(this%exchangelist, ic)
      call cp%exg_bd(isgcnvg, isuppress_output, this%id)
    end do

    ! stop timer
    call g_prof%stop(this%tmr_budgets)
    call g_prof%stop(this%tmr_final_solve)

  end subroutine finalizeSolve

  ! helper routine to calculate coefficients and setup the solution matrix
  subroutine sln_buildsystem(this, kiter, inewton)
    class(NumericalSolutionType) :: this
    integer(I4B), intent(in) :: kiter
    integer(I4B), intent(in) :: inewton
    ! local
    integer(I4B) :: im, ic
    class(NumericalModelType), pointer :: mp
    class(NumericalExchangeType), pointer :: cp
    !
    ! -- Set amat and rhs to zero
    call this%sln_reset()

    ! reset models
    do im = 1, this%modellist%Count()
      mp => GetNumericalModelFromList(this%modellist, im)
      call mp%model_reset()
    end do

    ! synchronize for CF
    call this%synchronize(STG_BFR_EXG_CF, this%synchronize_ctx)

    !
    ! -- Calculate the matrix terms for each exchange
    do ic = 1, this%exchangelist%Count()
      cp => GetNumericalExchangeFromList(this%exchangelist, ic)
      call cp%exg_cf(kiter)
    end do
    !
    ! -- Calculate the matrix terms for each model
    do im = 1, this%modellist%Count()
      mp => GetNumericalModelFromList(this%modellist, im)
      call mp%model_cf(kiter)
    end do

    ! synchronize for FC
    call this%synchronize(STG_BFR_EXG_FC, this%synchronize_ctx)

    !
    ! -- Add exchange coefficients to the solution
    do ic = 1, this%exchangelist%Count()
      cp => GetNumericalExchangeFromList(this%exchangelist, ic)
      call cp%exg_fc(kiter, this%system_matrix, this%rhs, inewton)
    end do
    !
    ! -- Add model coefficients to the solution
    do im = 1, this%modellist%Count()
      mp => GetNumericalModelFromList(this%modellist, im)
      call mp%model_fc(kiter, this%system_matrix, inewton)
    end do

  end subroutine sln_buildsystem

  !> @brief Solution convergence summary
  !!
  !!  Save convergence summary to a File.
  !!
  !<
  subroutine convergence_summary(this, iu, im, itertot_timestep)
    ! -- modules
    use InputOutputModule, only: getunit
    ! -- dummy variables
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    integer(I4B), intent(in) :: iu !< file unit number for summary file
    integer(I4B), intent(in) :: im !< model number
    integer(I4B), intent(in) :: itertot_timestep !< total iteration for the time step
    ! -- local variables
    character(len=LINELENGTH) :: title
    character(len=LINELENGTH) :: tag
    character(len=LENPAKLOC) :: loc_dvmax_str
    character(len=LENPAKLOC) :: loc_rmax_str
    integer(I4B) :: ntabrows
    integer(I4B) :: ntabcols
    integer(I4B) :: iinner
    integer(I4B) :: i0
    integer(I4B) :: iouter
    integer(I4B) :: j
    integer(I4B) :: k
    integer(I4B) :: locdv
    integer(I4B) :: locdr
    real(DP) :: dv !< the maximum change in the dependent variable
    real(DP) :: res !< the maximum value of the residual vector
    !
    ! -- initialize local variables
    loc_dvmax_str = ''
    loc_rmax_str = ''
    iouter = 1
    locdv = 0
    locdr = 0
    !
    ! -- initialize inner iteration summary table
    if (.not. associated(this%innertab)) then
      !
      ! -- create outer iteration table
      ! -- table dimensions
      ntabrows = itertot_timestep
      ntabcols = 7
      !
      ! -- initialize table and define columns
      title = trim(this%memory_path)//' INNER ITERATION SUMMARY'
      call table_cr(this%innertab, this%name, title)
      call this%innertab%table_df(ntabrows, ntabcols, iu)
      tag = 'TOTAL ITERATION'
      call this%innertab%initialize_column(tag, 10, alignment=TABRIGHT)
      tag = 'OUTER ITERATION'
      call this%innertab%initialize_column(tag, 10, alignment=TABRIGHT)
      tag = 'INNER ITERATION'
      call this%innertab%initialize_column(tag, 10, alignment=TABRIGHT)
      tag = 'MAXIMUM CHANGE'
      call this%innertab%initialize_column(tag, 15, alignment=TABRIGHT)
      tag = 'MAXIMUM CHANGE MODEL-(CELLID)'
      call this%innertab%initialize_column(tag, LENPAKLOC, alignment=TABRIGHT)
      tag = 'MAXIMUM RESIDUAL'
      call this%innertab%initialize_column(tag, 15, alignment=TABRIGHT)
      tag = 'MAXIMUM RESIDUAL MODEL-(CELLID)'
      call this%innertab%initialize_column(tag, LENPAKLOC, alignment=TABRIGHT)
      !
      ! -- reset the output unit and the number of rows (maxbound)
    else
      call this%innertab%set_maxbound(itertot_timestep)
      call this%innertab%set_iout(iu)
    end if
    !
    ! -- write the inner iteration summary to unit iu
    i0 = 0
    do k = 1, itertot_timestep
      iinner = this%cnvg_summary%itinner(k)
      if (iinner <= i0) then
        iouter = iouter + 1
      end if
      if (im > this%convnmod) then
        dv = DZERO
        res = DZERO
        do j = 1, this%convnmod
          if (ABS(this%cnvg_summary%convdvmax(j, k)) > ABS(dv)) then
            locdv = this%cnvg_summary%convlocdv(j, k)
            dv = this%cnvg_summary%convdvmax(j, k)
          end if
          if (ABS(this%cnvg_summary%convrmax(j, k)) > ABS(res)) then
            locdr = this%cnvg_summary%convlocr(j, k)
            res = this%cnvg_summary%convrmax(j, k)
          end if
        end do
      else
        locdv = this%cnvg_summary%convlocdv(im, k)
        locdr = this%cnvg_summary%convlocr(im, k)
        dv = this%cnvg_summary%convdvmax(im, k)
        res = this%cnvg_summary%convrmax(im, k)
      end if
      call this%sln_get_loc(locdv, loc_dvmax_str)
      call this%sln_get_loc(locdr, loc_rmax_str)
      !
      ! -- add data to innertab
      call this%innertab%add_term(k)
      call this%innertab%add_term(iouter)
      call this%innertab%add_term(iinner)
      call this%innertab%add_term(dv)
      call this%innertab%add_term(adjustr(trim(loc_dvmax_str)))
      call this%innertab%add_term(res)
      call this%innertab%add_term(adjustr(trim(loc_rmax_str)))
      !
      ! -- update i0
      i0 = iinner
    end do
  end subroutine convergence_summary

  !> @brief Solution convergence CSV summary
  !!
  !!  Save convergence summary to a comma-separated value file.
  !!
  !<
  subroutine csv_convergence_summary(this, iu, totim, kper, kstp, kouter, &
                                     niter, istart, kstart)
    ! -- modules
    use InputOutputModule, only: getunit
    ! -- dummy variables
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    integer(I4B), intent(in) :: iu !< file unit number
    real(DP), intent(in) :: totim !< total simulation time
    integer(I4B), intent(in) :: kper !< stress period number
    integer(I4B), intent(in) :: kstp !< time step number
    integer(I4B), intent(in) :: kouter !< number of outer (Picard) iterations
    integer(I4B), intent(in) :: niter !< number of inner iteration in this time step
    integer(I4B), intent(in) :: istart !< starting iteration number for this time step
    integer(I4B), intent(in) :: kstart !< starting position in the conv* arrays
    ! -- local
    integer(I4B) :: itot
    integer(I4B) :: m_idx, j, k
    integer(I4B) :: kpos
    integer(I4B) :: loc_dvmax !< solution node number (row) of max. dep. var. change
    integer(I4B) :: loc_rmax !< solution node number (row) of max. residual
    integer(I4B) :: model_id, node_user
    real(DP) :: dvmax !< maximum dependent variable change
    real(DP) :: rmax !< maximum residual
    class(NumericalModelType), pointer :: num_mod => null()
    !
    ! -- initialize local variables
    itot = istart
    !
    ! -- write inner iteration results to the inner csv output file
    do k = 1, niter
      kpos = kstart + k - 1
      write (iu, '(*(G0,:,","))', advance='NO') &
        itot, totim, kper, kstp, kouter, k
      !
      ! -- solution summary
      dvmax = DZERO
      rmax = DZERO
      do j = 1, this%convnmod
        if (ABS(this%cnvg_summary%convdvmax(j, kpos)) > ABS(dvmax)) then
          loc_dvmax = this%cnvg_summary%convlocdv(j, kpos)
          dvmax = this%cnvg_summary%convdvmax(j, kpos)
        end if
        if (ABS(this%cnvg_summary%convrmax(j, kpos)) > ABS(rmax)) then
          loc_rmax = this%cnvg_summary%convlocr(j, kpos)
          rmax = this%cnvg_summary%convrmax(j, kpos)
        end if
      end do
      !
      ! -- no change, could be anywhere
      if (dvmax == DZERO) loc_dvmax = 0
      if (rmax == DZERO) loc_rmax = 0
      !
      ! -- get model number and user node number for max. dep. var. change
      if (loc_dvmax > 0) then
        call this%sln_get_nodeu(loc_dvmax, m_idx, node_user)
        num_mod => GetNumericalModelFromList(this%modellist, m_idx)
        model_id = num_mod%id
      else
        model_id = 0
        node_user = 0
      end if
      write (iu, '(*(G0,:,","))', advance='NO') '', dvmax, model_id, node_user
      !
      ! -- get model number and user node number for max. residual
      if (loc_rmax > 0) then
        call this%sln_get_nodeu(loc_rmax, m_idx, node_user)
        num_mod => GetNumericalModelFromList(this%modellist, m_idx)
        model_id = num_mod%id
      else
        model_id = 0
        node_user = 0
      end if
      write (iu, '(*(G0,:,","))', advance='NO') '', rmax, model_id, node_user
      !
      ! -- write ims acceleration parameters
      if (this%linsolver == IMS_SOLVER) then
        write (iu, '(*(G0,:,","))', advance='NO') &
          '', trim(adjustl(this%caccel(kpos)))
      end if
      !
      ! -- write information for each model
      if (this%convnmod > 1 .or. simulation_mode == "PARALLEL") then
        do j = 1, this%cnvg_summary%convnmod
          loc_dvmax = this%cnvg_summary%convlocdv(j, kpos)
          dvmax = this%cnvg_summary%convdvmax(j, kpos)
          loc_rmax = this%cnvg_summary%convlocr(j, kpos)
          rmax = this%cnvg_summary%convrmax(j, kpos)
          !
          ! -- get model number and user node number for max. dep. var. change
          if (loc_dvmax > 0) then
            call this%sln_get_nodeu(loc_dvmax, m_idx, node_user)
          else
            node_user = 0
          end if
          write (iu, '(*(G0,:,","))', advance='NO') '', dvmax, node_user
          !
          ! -- get model number and user node number for max. residual
          if (loc_rmax > 0) then
            call this%sln_get_nodeu(loc_rmax, m_idx, node_user)
          else
            node_user = 0
          end if
          write (iu, '(*(G0,:,","))', advance='NO') '', rmax, node_user
        end do
      end if
      !
      ! -- write line
      write (iu, '(a)') ''
      !
      ! -- update itot
      itot = itot + 1
    end do
    !
    ! -- flush file
    flush (iu)
  end subroutine csv_convergence_summary

  !> @brief Save solution data to a file
  !!
  !!  Save solution ia vector, ja vector , coefficient matrix, right-hand side
  !!  vector, and the dependent-variable vector to a file.
  !!
  !<
  subroutine save(this, filename)
    use SparseMatrixModule
    ! -- modules
    use InputOutputModule, only: getunit
    ! -- dummy variables
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    character(len=*), intent(in) :: filename !< filename to save solution data
    ! -- local variables
    integer(I4B) :: inunit
    !
    select type (spm => this%system_matrix)
    class is (SparseMatrixType)
      inunit = getunit()
      open (unit=inunit, file=filename, status='unknown')
      write (inunit, *) 'ia'
      write (inunit, *) spm%ia
      write (inunit, *) 'ja'
      write (inunit, *) spm%ja
      write (inunit, *) 'amat'
      write (inunit, *) spm%amat
      write (inunit, *) 'rhs'
      write (inunit, *) this%rhs
      write (inunit, *) 'x'
      write (inunit, *) this%x
      close (inunit)
    end select
  end subroutine save

  !> @brief Add a model
  !!
  !!  Add a model to solution.
  !!
  !<
  subroutine add_model(this, mp)
    ! -- dummy variables
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    class(BaseModelType), pointer, intent(in) :: mp !< model instance
    ! -- local variables
    class(NumericalModelType), pointer :: m => null()
    !
    ! -- add a model
    select type (mp)
    class is (NumericalModelType)
      m => mp
      call AddNumericalModelToList(this%modellist, m)
    end select
  end subroutine add_model

  !> @brief Get a list of models
  !!
  !!  Returns a pointer to the list of models in this solution.
  !!
  !<
  function get_models(this) result(models)
    ! -- return variable
    type(ListType), pointer :: models !< pointer to the model list
    ! -- dummy variables
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance

    models => this%modellist

  end function get_models

  !> @brief Add exchange
  !!
  !!  Add an exchange to this%exchangelist, or a sequential exchange to
  !!  this%seqexchangelist.
  !!
  !<
  subroutine add_exchange(this, exchange)
    ! -- dummy variables
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    class(BaseExchangeType), pointer, intent(in) :: exchange !< model exchange instance
    ! -- local variables
    class(NumericalExchangeType), pointer :: num_ex => null()
    class(SequentialExchangeType), pointer :: seq_ex => null()
    !
    ! -- add exchange
    select type (exchange)
    class is (NumericalExchangeType)
      num_ex => exchange
      call AddNumericalExchangeToList(this%exchangelist, num_ex)
    class is (SequentialExchangeType)
      seq_ex => exchange
      call AddSequentialExchangeToList(this%seqexchangelist, seq_ex)
    end select
  end subroutine add_exchange

  !> @brief Returns a pointer to the list of exchanges in this solution
  !<
  function get_exchanges(this) result(exchanges)
    class(NumericalSolutionType) :: this !< instance of the numerical solution
    type(ListType), pointer :: exchanges !< pointer to the exchange list

    exchanges => this%exchangelist

  end function get_exchanges

  !> @brief Assign solution connections
  !!
  !!  Assign solution connections. This is the main workhorse method for a
  !!  solution. The method goes through all the models and all the connections
  !!  and builds up the sparse matrix. Steps are (1) add internal model
  !!  connections, (2) add cross terms, (3) allocate solution arrays, (4) create
  !!  mapping arrays, and (5) fill cross term values if necessary.
  !!
  !<
  subroutine sln_connect(this)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate
    ! -- dummy variables
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    ! -- local variables
    class(NumericalModelType), pointer :: mp => null()
    class(NumericalExchangeType), pointer :: cp => null()
    integer(I4B) :: im
    integer(I4B) :: ic
    !
    ! -- Add internal model connections to sparse
    do im = 1, this%modellist%Count()
      mp => GetNumericalModelFromList(this%modellist, im)
      call mp%model_ac(this%sparse)
    end do
    !
    ! -- synchronize before AC
    call this%synchronize(STG_BFR_EXG_AC, this%synchronize_ctx)
    !
    ! -- Add the cross terms to sparse
    do ic = 1, this%exchangelist%Count()
      cp => GetNumericalExchangeFromList(this%exchangelist, ic)
      call cp%exg_ac(this%sparse)
    end do
    !
    ! -- The number of non-zero array values are now known so
    ! -- ia and ja can be created from sparse. then destroy sparse
    call this%sparse%sort()
    call this%system_matrix%init(this%sparse, this%name)
    call this%sparse%destroy()
    !
    ! -- Create mapping arrays for each model.  Mapping assumes
    ! -- that each row has the diagonal in the first position,
    ! -- however, rows do not need to be sorted.
    do im = 1, this%modellist%Count()
      mp => GetNumericalModelFromList(this%modellist, im)
      call mp%model_mc(this%system_matrix)
    end do
    !
    ! -- Create arrays for mapping exchange connections to global solution
    do ic = 1, this%exchangelist%Count()
      cp => GetNumericalExchangeFromList(this%exchangelist, ic)
      call cp%exg_mc(this%system_matrix)
    end do
  end subroutine sln_connect

  !> @brief Reset the solution
  !!
  !!  Reset the solution by setting the coefficient matrix and right-hand side
  !!  vectors to zero.
  !!
  !<
  subroutine sln_reset(this)
    ! -- dummy variables
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    !
    ! -- reset the solution
    call this%system_matrix%zero_entries()
    call this%vec_rhs%zero_entries()
  end subroutine sln_reset

  !> @brief Solve the linear system of equations
  !!
  !!  Solve the linear system of equations. Steps include (1) matrix cleanup,
  !!  (2) add pseudo-transient continuation terms, and (3) residual reduction.
  !!
  !<
  subroutine sln_ls(this, kiter, kstp, kper, in_iter, iptc, ptcf)
    ! -- dummy variables
    class(NumericalSolutionType), intent(inout) :: this !< NumericalSolutionType instance
    integer(I4B), intent(in) :: kiter
    integer(I4B), intent(in) :: kstp
    integer(I4B), intent(in) :: kper
    integer(I4B), intent(inout) :: in_iter
    integer(I4B), intent(inout) :: iptc
    real(DP), intent(in) :: ptcf
    ! -- local variables
    logical(LGP) :: lsame
    integer(I4B) :: ieq
    integer(I4B) :: irow_glo
    integer(I4B) :: itestmat
    integer(I4B) :: ipos
    integer(I4B) :: icol_s
    integer(I4B) :: icol_e
    integer(I4B) :: iptct
    integer(I4B) :: iallowptc
    real(DP) :: diagval
    real(DP) :: l2norm
    real(DP) :: ptcval
    real(DP) :: bnorm
    character(len=50) :: fname
    character(len=*), parameter :: fmtfname = "('mf6mat_', i0, '_', i0, &
      &'_', i0, '_', i0, '.txt')"
    !
    ! -- store x in temporary location
    do ieq = 1, this%neq
      this%xtemp(ieq) = this%x(ieq)
    end do
    !
    ! -- with -ci, check the assembled system for groups of cells whose heads
    !    are not determined, before small diagonals are replaced and PTC is
    !    added
    if (this%icheckisolated == 1) then
      call this%sln_check_isolated(kper, kstp)
      if (icheck_isolated /= ISOCHK_OUTER) this%icheckisolated = 0
    end if
    !
    ! -- set the rows of constant-head and no-flow cells and small diagonals
    call this%sln_set_fixed_rows()
    !
    ! -- pseudo transient continuation
    !
    ! -- set iallowptc
    ! -- no_ptc_option is FIRST
    if (this%iallowptc == PTC_FIRST_OFF) then
      if (kper > 1) then
        iallowptc = 1
      else
        iallowptc = 0
      end if
      !
      ! -- no_ptc_option is ALL (0) or using PTC (1)
    else
      iallowptc = this%iallowptc
    end if
    !
    ! -- set iptct
    iptct = iptc * iallowptc
    !
    ! -- calculate or modify pseudo transient continuation terms and add
    !    to amat diagonals
    if (iptct /= 0) then
      call this%sln_l2norm(l2norm)
      ! -- confirm that the l2norm exceeds previous l2norm
      !    if not, there is no need to add ptc terms
      if (kiter == 1) then
        if (kper > 1 .or. kstp > 1) then
          if (l2norm <= this%l2norm0) then
            iptc = 0
          end if
        end if
      else
        lsame = is_close(l2norm, this%l2norm0)
        if (lsame) then
          iptc = 0
        end if
      end if
    end if
    iptct = iptc * iallowptc
    if (iptct /= 0) then
      if (kiter == 1) then
        if (this%iptcout > 0) then
          write (this%iptcout, '(A10,6(1x,A15))') 'OUTER ITER', &
            '         PTCDEL', '        L2NORM0', '         L2NORM', &
            '        RHSNORM', '       1/PTCDEL', ' RHSNORM/L2NORM'
        end if
        if (this%ptcdel0 > DZERO) then
          this%ptcdel = this%ptcdel0
        else
          if (this%iptcopt == 0) then
            !
            ! -- ptcf is the reciprocal of the pseudo-time step
            this%ptcdel = DONE / ptcf
          else
            bnorm = DZERO
            do ieq = 1, this%neq
              if (this%active(ieq) .gt. 0) then
                bnorm = bnorm + this%rhs(ieq) * this%rhs(ieq)
              end if
            end do
            bnorm = sqrt(bnorm)
            this%ptcdel = bnorm / l2norm
          end if
        end if
      else
        if (l2norm > DZERO) then
          this%ptcdel = this%ptcdel * (this%l2norm0 / l2norm)**this%ptcexp
        else
          this%ptcdel = DZERO
        end if
      end if
      if (this%ptcdel > DZERO) then
        ptcval = DONE / this%ptcdel
      else
        ptcval = DONE
      end if
      bnorm = DZERO
      do ieq = 1, this%neq
        irow_glo = ieq + this%matrix_offset
        if (this%active(ieq) > 0) then
          diagval = abs(this%system_matrix%get_diag_value(irow_glo))
          bnorm = bnorm + this%rhs(ieq) * this%rhs(ieq)
          call this%system_matrix%add_diag_value(irow_glo, -ptcval)
          this%rhs(ieq) = this%rhs(ieq) - ptcval * this%x(ieq)
        end if
      end do
      bnorm = sqrt(bnorm)
      if (this%iptcout > 0) then
        write (this%iptcout, '(i10,5(1x,e15.7),1(1x,f15.6))') &
          kiter, this%ptcdel, this%l2norm0, l2norm, bnorm, &
          ptcval, bnorm / l2norm
      end if
      this%l2norm0 = l2norm
    end if
    !
    ! -- save rhs, amat to a file
    !    to enable set itestmat to 1 and recompile
    !-------------------------------------------------------
    itestmat = 0
    if (itestmat == 1) then
      write (fname, fmtfname) this%id, kper, kstp, kiter
      print *, 'Saving amat to: ', trim(adjustl(fname))

      itestmat = getunit()
      open (itestmat, file=trim(adjustl(fname)))
      write (itestmat, *) 'NODE, RHS, AMAT FOLLOW'
      do ieq = 1, this%neq
        irow_glo = ieq + this%matrix_offset
        icol_s = this%system_matrix%get_first_col_pos(irow_glo)
        icol_e = this%system_matrix%get_last_col_pos(irow_glo)
        write (itestmat, '(*(G0,:,","))') &
          irow_glo, &
          this%rhs(ieq), &
          (this%system_matrix%get_column(ipos), ipos=icol_s, icol_e), &
          (this%system_matrix%get_value_pos(ipos), ipos=icol_s, icol_e)
      end do
      close (itestmat)
      !stop
    end if
    !-------------------------------------------------------
    !
    ! -- call appropriate linear solver
    !
    ! -- ims linear solver - linmeth option 1
    if (this%linsolver == IMS_SOLVER) then
      call this%imslinear%imslinear_apply(this%icnvg, kstp, kiter, in_iter, &
                                          this%nitermax, this%convnmod, &
                                          this%convmodstart, this%caccel, &
                                          this%cnvg_summary)
    else if (this%linsolver == PETSC_SOLVER) then
      call this%linear_solver%solve(kiter, this%vec_rhs, &
                                    this%vec_x, this%cnvg_summary)
      in_iter = this%linear_solver%iteration_number
      this%icnvg = this%linear_solver%is_converged
    end if
  end subroutine sln_ls

  !
  !> @brief Source IMS options
  !!
  !! Source the OPTIONS block from the input context and return the
  !! complexity option.
  !<
  subroutine sln_source_options(this, ifdparam)
    use MemoryManagerExtModule, only: mem_set_value
    use SimModule, only: store_error
    use InputOutputModule, only: getunit, openfile
    use SlnImsInputModule, only: SlnImsParamFoundType
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    integer(I4B), intent(inout) :: ifdparam !< complexity option (COMPLEXITY_*)
    type(SlnImsParamFoundType) :: found
    character(len=LINELENGTH) :: keyword, fname
    integer(I4B), target :: ival_target
    real(DP), target :: rval_target
    integer(I4B), pointer :: ival
    real(DP), pointer :: rval
    character(len=*), parameter :: fmtcsvout = &
      "(4x, 'CSV OUTPUT WILL BE SAVED TO FILE: ', a, &
      &/4x, 'OPENED ON UNIT: ', I7)"
    character(len=*), parameter :: fmtptcout = &
      "(4x, 'PTC OUTPUT WILL BE SAVED TO FILE: ', a, &
      &/4x, 'OPENED ON UNIT: ', I7)"

    ! -- scalar input is copied through pointers
    ival => ival_target
    rval => rval_target

    write (iout, '(/1x,a)') 'PROCESSING IMS OPTIONS'

    keyword = ''
    call mem_set_value(keyword, 'PRINT_OPTION', this%input_mempath, &
                       found%print_option)
    if (found%print_option) then
      select case (keyword)
      case ('NONE')
        this%iprims = PRINT_NONE
      case ('SUMMARY')
        this%iprims = PRINT_SUMMARY
      case ('ALL')
        this%iprims = PRINT_ALL
      case default
        write (errmsg, '(3a)') &
          'Unknown IMS print option (', trim(keyword), ').'
        call store_error(errmsg)
      end select
    end if

    keyword = ''
    call mem_set_value(keyword, 'COMPLEXITY', this%input_mempath, &
                       found%complexity)
    if (found%complexity) then
      select case (keyword)
      case ('SIMPLE')
        ifdparam = COMPLEXITY_SIMPLE
        write (iout, '(1x,a,/,1x,a)') 'SIMPLE OPTION:', &
          'DEFAULT SOLVER INPUT VALUES FOR FAST SOLUTIONS'
      case ('MODERATE')
        ifdparam = COMPLEXITY_MODERATE
        write (iout, '(1x,a,/,1x,a)') 'MODERATE OPTION:', &
          'DEFAULT SOLVER INPUT VALUES REFLECT MODERATELY NONLINEAR MODEL'
      case ('COMPLEX')
        ifdparam = COMPLEXITY_COMPLEX
        write (iout, '(1x,a,/,1x,a)') 'COMPLEX OPTION:', &
          'DEFAULT SOLVER INPUT VALUES REFLECT STRONGLY NONLINEAR MODEL'
      case default
        write (errmsg, '(3a)') &
          'Unknown IMS COMPLEXITY option (', trim(keyword), ').'
        call store_error(errmsg)
      end select
    end if

    fname = ''
    call mem_set_value(fname, 'OUTER_CSVFILE', this%input_mempath, &
                       found%outer_csvfile)
    if (found%outer_csvfile) then
      if (nr_procs > 1) then
        call append_processor_id(fname, proc_id)
      end if
      this%icsvouterout = getunit()
      call openfile(this%icsvouterout, iout, fname, 'CSV_OUTER_OUTPUT', &
                    filstat_opt='REPLACE')
      write (iout, fmtcsvout) trim(fname), this%icsvouterout
    end if

    fname = ''
    call mem_set_value(fname, 'INNER_CSVFILE', this%input_mempath, &
                       found%inner_csvfile)
    if (found%inner_csvfile) then
      if (nr_procs > 1) then
        call append_processor_id(fname, proc_id)
      end if
      this%icsvinnerout = getunit()
      call openfile(this%icsvinnerout, iout, fname, 'CSV_INNER_OUTPUT', &
                    filstat_opt='REPLACE')
      write (iout, fmtcsvout) trim(fname), this%icsvinnerout
    end if

    call mem_set_value(ival, 'NO_PTC', this%input_mempath, found%no_ptc)
    if (found%no_ptc) then
      keyword = ''
      call mem_set_value(keyword, 'NO_PTC_OPTION', this%input_mempath, &
                         found%no_ptc_option)
      ! -- FIRST disables PTC for the first period; anything else for all
      if (keyword == 'FIRST') then
        this%iallowptc = PTC_FIRST_OFF
        keyword = 'THE FIRST'
      else
        this%iallowptc = PTC_OFF
        keyword = 'ALL'
      end if
      write (iout, '(3x,a)') 'PSEUDO-TRANSIENT CONTINUATION DISABLED FOR'// &
        ' '//trim(keyword)//' STRESS-PERIOD(S)'
    end if

    rval = DZERO
    call mem_set_value(rval, 'ATSFRAC', &
                       this%input_mempath, found%atsfrac)
    if (found%atsfrac) then
      if (rval < DZERO .or. rval > DHALF) then
        write (errmsg, '(a,G0)') 'Value for ATS_OUTER_MAXIMUM_FRAC must be &
          &between 0 and 0.5.  Found ', rval
        call store_error(errmsg)
      end if
      this%atsfrac = rval
      write (iout, '(3x,A,G0)') 'ADAPTIVE TIME STEP SETTING FOUND.  FRACTION &
        &OF OUTER MAXIMUM USED TO INCREASE OR DECREASE TIME STEP SIZE IS ', &
        this%atsfrac
    end if

    ! -- options available only in develop mode builds; the input loader
    !    rejects them otherwise
    call mem_set_value(ival, 'DEV_PTC', this%input_mempath, found%dev_ptc)
    if (found%dev_ptc) then
      this%iallowptc = PTC_ON
      write (iout, '(1x,A)') 'PSEUDO-TRANSIENT CONTINUATION ENABLED'
    end if

    fname = ''
    call mem_set_value(fname, 'DEV_PTCFILE', this%input_mempath, &
                       found%dev_ptcfile)
    if (found%dev_ptcfile) then
      this%iallowptc = PTC_ON
      if (nr_procs > 1) then
        call append_processor_id(fname, proc_id)
      end if
      this%iptcout = getunit()
      call openfile(this%iptcout, iout, fname, 'PTC-OUT', &
                    filstat_opt='REPLACE')
      write (iout, fmtptcout) trim(fname), this%iptcout
    end if

    call mem_set_value(ival, 'DEV_PTC_OPTION', this%input_mempath, &
                       found%dev_ptc_option)
    if (found%dev_ptc_option) then
      this%iallowptc = PTC_ON
      this%iptcopt = 1
      write (iout, '(1x,A)') &
        'PSEUDO-TRANSIENT CONTINUATION USES BNORM AND L2NORM TO '// &
        'SET INITIAL VALUE'
    end if

    rval = DZERO
    call mem_set_value(rval, 'DEV_PTC_EXPONENT', this%input_mempath, &
                       found%dev_ptc_exponent)
    if (found%dev_ptc_exponent) then
      if (rval <= DZERO) then
        write (errmsg, '(a)') 'PTC_EXPONENT must be > 0.'
        call store_error(errmsg)
      else
        this%iallowptc = PTC_ON
        this%ptcexp = rval
        write (iout, '(1x,A,1x,g15.7)') &
          'PSEUDO-TRANSIENT CONTINUATION EXPONENT', this%ptcexp
      end if
    end if

    rval = DZERO
    call mem_set_value(rval, 'DEV_PTC_DEL0', this%input_mempath, &
                       found%dev_ptc_del0)
    if (found%dev_ptc_del0) then
      if (rval <= DZERO) then
        write (errmsg, '(a)') 'IMS sln_ar: PTC_DEL0 must be > 0.'
        call store_error(errmsg)
      else
        this%iallowptc = PTC_ON
        this%ptcdel0 = rval
        write (iout, '(1x,A,1x,g15.7)') &
          'PSEUDO-TRANSIENT CONTINUATION INITIAL TIMESTEP', this%ptcdel0
      end if
    end if

    write (iout, '(1x,a)') 'END OF IMS OPTIONS'
  end subroutine sln_source_options

  !> @brief Source IMS nonlinear input
  !!
  !! Source the NONLINEAR block from the input context, replacing the
  !! complexity defaults for the values given.
  !<
  subroutine sln_source_nonlinear(this)
    use MemoryManagerExtModule, only: mem_set_value
    use SimModule, only: store_error
    use SlnImsInputModule, only: SlnImsParamFoundType
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    type(SlnImsParamFoundType) :: found
    character(len=LINELENGTH) :: keyword

    write (iout, '(/1x,a)') 'PROCESSING IMS NONLINEAR'

    call mem_set_value(this%dvclose, 'OUTER_DVCLOSE', this%input_mempath, &
                       found%outer_dvclose)
    call mem_set_value(this%mxiter, 'OUTER_MAXIMUM', this%input_mempath, &
                       found%outer_maximum)

    keyword = ''
    call mem_set_value(keyword, 'UNDER_RELAXATION', this%input_mempath, &
                       found%under_relaxation)
    if (found%under_relaxation) then
      select case (keyword)
      case ('NONE')
        this%nonmeth = UR_NONE
      case ('SIMPLE')
        this%nonmeth = UR_SIMPLE
      case ('COOLEY')
        this%nonmeth = UR_COOLEY
      case ('DBD')
        this%nonmeth = UR_DBD
      case default
        this%nonmeth = UR_NONE
        write (errmsg, '(3a)') &
          'Unknown UNDER_RELAXATION specified (', trim(keyword), ').'
        call store_error(errmsg)
      end select
    end if

    call mem_set_value(this%theta, 'THETA', &
                       this%input_mempath, found%theta)
    call mem_set_value(this%akappa, 'AKAPPA', &
                       this%input_mempath, found%akappa)
    call mem_set_value(this%gamma, 'GAMMA', &
                       this%input_mempath, found%gamma)
    call mem_set_value(this%amomentum, 'AMOMENTUM', &
                       this%input_mempath, found%amomentum)
    call mem_set_value(this%numtrack, 'NUMTRACK', &
                       this%input_mempath, found%numtrack)
    if (found%numtrack) then
      if (this%numtrack > 0) this%ibflag = 1
    end if
    call mem_set_value(this%btol, 'BTOL', &
                       this%input_mempath, found%btol)
    call mem_set_value(this%breduc, 'BREDUC', &
                       this%input_mempath, found%breduc)
    call mem_set_value(this%res_lim, 'RES_LIM', &
                       this%input_mempath, found%res_lim)

    write (iout, '(1x,a)') 'END OF IMS NONLINEAR DATA'
  end subroutine sln_source_nonlinear

  !> @brief Set default Picard iteration variables
  !!
  !!  Set default Picard iteration variables based on passed complexity option.
  !!
  !<
  subroutine sln_setouter(this, ifdparam)
    ! -- dummy variables
    class(NumericalSolutionType), intent(inout) :: this !< NumericalSolutionType instance
    integer(I4B), intent(in) :: ifdparam !< complexity option (COMPLEXITY_*)
    !
    ! -- simple option
    select case (ifdparam)
    case (COMPLEXITY_SIMPLE)
      this%dvclose = dem3
      this%mxiter = 25
      this%nonmeth = UR_NONE
      this%theta = DONE
      this%akappa = DZERO
      this%gamma = DONE
      this%amomentum = DZERO
      this%numtrack = 0
      this%btol = DZERO
      this%breduc = DZERO
      this%res_lim = DZERO
      !
      ! -- moderate
    case (COMPLEXITY_MODERATE)
      this%dvclose = dem2
      this%mxiter = 50
      this%nonmeth = UR_DBD
      this%theta = 0.9d0
      this%akappa = 0.0001d0
      this%gamma = DZERO
      this%amomentum = DZERO
      this%numtrack = 0
      this%btol = DZERO
      this%breduc = DZERO
      this%res_lim = DZERO
      !
      ! -- complex
    case (COMPLEXITY_COMPLEX)
      this%dvclose = dem1
      this%mxiter = 100
      this%nonmeth = UR_DBD
      this%theta = 0.8d0
      this%akappa = 0.0001d0
      this%gamma = DZERO
      this%amomentum = DZERO
      this%numtrack = 20
      this%btol = 1.05d0
      this%breduc = 0.1d0
      this%res_lim = 0.002d0
    end select
  end subroutine sln_setouter

  !> @brief Perform backtracking
  !!
  !!  Perform backtracking on the solution in the maximum number of backtrack
  !!  iterations (nbtrack) is greater than 0 and the backtracking criteria
  !!  are exceeded.
  !!
  !<
  subroutine sln_backtracking(this, mp, cp, kiter)
    ! -- dummy variables
    class(NumericalSolutionType), intent(inout) :: this !< NumericalSolutionType instance
    class(NumericalModelType), pointer :: mp !< model pointer (currently null())
    class(NumericalExchangeType), pointer :: cp !< exchange pointer (currently null())
    integer(I4B), intent(in) :: kiter !< Picard iteration number
    ! -- local variables
    character(len=7) :: cmsg
    integer(I4B) :: nb
    integer(I4B) :: btflag
    integer(I4B) :: ibflag
    integer(I4B) :: ibtcnt
    real(DP) :: resin
    !
    ! -- initialize local variables
    ibflag = 0

    !
    ! -- refill amat and rhs with standard conductance
    call this%sln_buildsystem(kiter, inewton=0)

    !
    ! -- calculate initial l2 norm
    if (kiter == 1) then
      call this%sln_l2norm(this%res_prev)
      resin = this%res_prev
      ibflag = 0
    else
      call this%sln_l2norm(this%res_new)
      resin = this%res_new
    end if
    ibtcnt = 0
    if (kiter > 1) then
      if (this%res_new > this%res_prev * this%btol) then
        !
        ! -- iterate until backtracking complete
        btloop: do nb = 1, this%numtrack
          !
          ! -- backtrack the dependent variable
          call this%sln_backtracking_xupdate(btflag)
          !
          ! -- dependent-variable change less than dvclose
          if (btflag == 0) then
            ibflag = 4
            exit btloop
          end if
          !
          ibtcnt = nb

          ! recalculate linear system (amat and rhs)
          call this%sln_buildsystem(kiter, inewton=0)

          !
          ! -- calculate updated l2norm
          call this%sln_l2norm(this%res_new)
          !
          ! -- evaluate if back tracking can be terminated
          if (nb == this%numtrack) then
            ibflag = 2
            exit btloop
          end if
          if (this%res_new < this%res_prev * this%btol) then
            ibflag = 1
            exit btloop
          end if
          if (this%res_new < this%res_lim) then
            exit btloop
          end if
        end do btloop
      end if
      ! -- save new residual
      this%res_prev = this%res_new
    end if
    !
    ! -- write back backtracking results
    if (this%iprims /= PRINT_NONE) then
      if (ibtcnt > 0) then
        cmsg = ' '
      else
        cmsg = '*'
      end if
      !
      ! -- add data to outertab
      call this%outertab%add_term('Backtracking')
      call this%outertab%add_term(kiter)
      call this%outertab%add_term(' ')
      if (this%numtrack > 0) then
        call this%outertab%add_term(ibflag)
        call this%outertab%add_term(ibtcnt)
        call this%outertab%add_term(resin)
        call this%outertab%add_term(this%res_prev)
      end if
      call this%outertab%add_term(' ')
      call this%outertab%add_term(cmsg)
      call this%outertab%add_term(' ')
    end if
  end subroutine sln_backtracking

  !> @brief Backtracking update of the dependent variable
  !!
  !!  Backtracking update of the dependent variable if the calculated backtracking
  !!  update exceeds the dependent variable closure criteria.
  !!
  !<
  subroutine sln_backtracking_xupdate(this, bt_flag)
    ! -- dummy variables
    class(NumericalSolutionType), intent(inout) :: this !< NumericalSolutionType instance
    integer(I4B), intent(inout) :: bt_flag !< backtracking flag (1) backtracking performed (0) backtracking not performed

    bt_flag = this%get_backtracking_flag()

    ! perform backtracking if ...
    if (bt_flag > 0) then
      call this%apply_backtracking()
    end if

  end subroutine sln_backtracking_xupdate

  !> @brief Check if backtracking should be applied for this solution,
  !< returns 1: yes, 0: no
  function get_backtracking_flag(this) result(bt_flag)
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    integer(I4B) :: bt_flag !< backtracking flag (1) backtracking performed (0) backtracking not performed
    ! local
    integer(I4B) :: n
    real(DP) :: dx
    real(DP) :: dx_abs
    real(DP) :: dx_abs_max

    ! default is off
    bt_flag = 0

    ! find max. change
    dx_abs_max = 0.0
    do n = 1, this%neq
      if (this%active(n) < 1) cycle
      dx = this%x(n) - this%xtemp(n)
      dx_abs = abs(dx)
      if (dx_abs > dx_abs_max) dx_abs_max = dx_abs
    end do

    ! if backtracking, set flag
    if (this%breduc * dx_abs_max >= this%dvclose) then
      bt_flag = 1
    end if

  end function get_backtracking_flag

  !> @brief Check if dependent variable scaling should be applied for this solution
  !!
  !! Returns 1 if all models scale the dependent variable, 0 if none do, and
  !! -1 (an error) if only some do.
  !<
  function sln_get_idvscale(this) result(idv_scale)
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    integer(I4B) :: idv_scale !< dependent variable scaling flag
    ! local
    integer(I4B) :: nscaled
    integer(I4B) :: nmodels

    call this%sln_count_idvscale(nscaled, nmodels)
    idv_scale = idvscale_flag(nscaled, nmodels)

  end function sln_get_idvscale

  !> @brief Count the models in this solution that scale the dependent variable
  !<
  subroutine sln_count_idvscale(this, nscaled, nmodels)
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    integer(I4B), intent(out) :: nscaled !< number of models that scale
    integer(I4B), intent(out) :: nmodels !< number of models
    ! local
    class(NumericalModelType), pointer :: mp => null()
    integer(I4B) :: i

    nscaled = 0
    nmodels = this%modellist%Count()
    do i = 1, nmodels
      mp => GetNumericalModelFromList(this%modellist, i)
      if (mp%get_idv_scale() /= 0) then
        nscaled = nscaled + 1
      end if
    end do

  end subroutine sln_count_idvscale

  !> @brief Dependent variable scaling flag from the number of models that scale
  !<
  pure function idvscale_flag(nscaled, nmodels) result(idv_scale)
    integer(I4B), intent(in) :: nscaled !< number of models that scale
    integer(I4B), intent(in) :: nmodels !< number of models
    integer(I4B) :: idv_scale !< 1 all scale, 0 none scale, -1 only some scale

    if (nscaled == 0) then
      idv_scale = 0
    else if (nscaled == nmodels) then
      idv_scale = 1
    else
      idv_scale = -1
    end if

  end function idvscale_flag

  !> @brief Update x with backtracking
  !<
  subroutine apply_backtracking(this)
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    ! local
    integer(I4B) :: n
    real(DP) :: delx

    do n = 1, this%neq
      if (this%active(n) < 1) cycle
      delx = this%breduc * (this%x(n) - this%xtemp(n))
      this%x(n) = this%xtemp(n) + delx
    end do

  end subroutine

  !> @brief Calculate the solution L-2 norm for all
  !! active cells using
  !!
  !!  A = the linear system matrix
  !!  x = the dependent variable vector
  !!  b = the right-hand side vector
  !!
  !!       r = A * x - b
  !!     r_i = 0 if cell i is inactive
  !!  L2norm = || r ||_2
  !<
  subroutine sln_l2norm(this, l2norm)
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    real(DP) :: l2norm !< calculated L-2 norm
    ! local
    class(VectorBaseType), pointer :: vec_resid

    ! calc. residual vector
    vec_resid => this%system_matrix%create_vec(this%neq)
    call this%sln_calc_residual(vec_resid)

    ! 2-norm
    l2norm = vec_resid%norm2()

    ! clean up temp. vector
    call vec_resid%destroy()
    deallocate (vec_resid)
  end subroutine sln_l2norm

  !> @brief Get the maximum value from a vector
  !!
  !!  Return the maximum value in a vector using a normalized form.
  !!
  !<
  subroutine sln_maxval(this, nsize, v, vmax)
    ! -- dummy variables
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    integer(I4B), intent(in) :: nsize !< length of vector
    real(DP), dimension(nsize), intent(in) :: v !< input vector
    real(DP), intent(inout) :: vmax !< maximum value
    ! -- local variables
    integer(I4B) :: n
    real(DP) :: d
    real(DP) :: denom
    real(DP) :: dnorm
    !
    ! -- determine maximum value
    vmax = v(1)
    do n = 2, nsize
      d = v(n)
      denom = abs(vmax)
      if (denom == DZERO) then
        denom = DPREC
      end if
      !
      ! -- calculate normalized value
      dnorm = abs(d) / denom
      if (dnorm > DONE) then
        vmax = d
      end if
    end do
  end subroutine sln_maxval

  !> @brief Calculate dependent-variable change
  !!
  !!  Calculate the dependent-variable change for every cell.
  !!
  !<
  subroutine sln_calcdx(this, neq, active, x, xtemp, dx)
    ! -- dummy variables
    class(NumericalSolutionType), intent(inout) :: this !< NumericalSolutionType instance
    integer(I4B), intent(in) :: neq !< number of equations
    integer(I4B), dimension(neq), intent(in) :: active !< active cell flag (1)
    real(DP), dimension(neq), intent(in) :: x !< current dependent-variable
    real(DP), dimension(neq), intent(in) :: xtemp !< previous dependent-variable
    real(DP), dimension(neq), intent(inout) :: dx !< dependent-variable change
    ! -- local
    integer(I4B) :: n
    !
    ! -- calculate dependent-variable change
    do n = 1, neq
      ! -- skip inactive nodes
      if (active(n) < 1) then
        dx(n) = DZERO
      else
        dx(n) = x(n) - xtemp(n)
      end if
    end do
  end subroutine sln_calcdx

  !> @brief Set the rows of constant-head and no-flow cells and small diagonals
  !!
  !! A constant-head or no-flow row becomes the identity with the current head
  !! on the right-hand side, and an active cell with a diagonal near zero holds
  !! its current head.
  !<
  subroutine sln_set_fixed_rows(this)
    ! -- dummy variables
    class(NumericalSolutionType), intent(inout) :: this !< NumericalSolutionType instance
    ! -- local variables
    integer(I4B) :: ieq
    integer(I4B) :: irow_glo
    integer(I4B) :: ipos
    integer(I4B) :: icol_s
    integer(I4B) :: icol_e
    integer(I4B) :: jcol
    real(DP) :: adiag
    real(DP) :: diagval
    !
    do ieq = 1, this%neq
      !
      ! -- get (global) cell id
      irow_glo = ieq + this%matrix_offset
      !
      ! -- make adjustments to the continuity equation for the node
      ! -- adjust small diagonal coefficient in an active cell
      if (this%active(ieq) > 0) then
        diagval = -DONE
        adiag = abs(this%system_matrix%get_diag_value(irow_glo))
        if (adiag < DEM15) then
          call this%system_matrix%set_diag_value(irow_glo, diagval)
          this%rhs(ieq) = this%rhs(ieq) + diagval * this%x(ieq)
        end if
        ! -- Dirichlet boundary or no-flow cell
      else
        call this%system_matrix%set_diag_value(irow_glo, DONE)
        call this%system_matrix%zero_row_offdiag(irow_glo)
        this%rhs(ieq) = this%x(ieq)
      end if
    end do
    !
    ! -- complete adjustments for Dirichlet boundaries for a symmetric matrix
    if (this%isymmetric == 1 .and. simulation_mode == "SEQUENTIAL") then
      do ieq = 1, this%neq
        if (this%active(ieq) > 0) then
          icol_s = this%system_matrix%get_first_col_pos(ieq)
          icol_e = this%system_matrix%get_last_col_pos(ieq)
          do ipos = icol_s, icol_e
            jcol = this%system_matrix%get_column(ipos)
            if (jcol == ieq) cycle
            if (this%active(jcol) < 0) then
              this%rhs(ieq) = this%rhs(ieq) - &
                              (this%system_matrix%get_value_pos(ipos) * &
                               this%x(jcol))
              call this%system_matrix%set_value_pos(ipos, DZERO)
            end if

          end do
        end if
      end do
    end if
  end subroutine sln_set_fixed_rows

  !> @brief Warn about cells with an undetermined dependent variable
  !!
  !! Groups the rows connected by nonzero terms and reports the groups in
  !! which every row or every column sums to zero, which have no storage,
  !! dependent-variable boundary, or constant value. Constant-head, no-flow,
  !! and rows of models other than GWF are treated as determined.
  !<
  subroutine sln_check_isolated(this, kper, kstp)
    ! -- modules
    use IsolatedCellsModule, only: row_sum_is_nonzero, sum_is_nonzero, &
                                   column_sums, find_groups, flag_groups, &
                                   boundary_links, ROW_DETERMINED, &
                                   COLUMN_DETERMINED, DETERMINED
    ! -- dummy
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    integer(I4B), intent(in) :: kper !< stress period
    integer(I4B), intent(in) :: kstp !< time step
    ! -- local
    class(NumericalModelType), pointer :: mp
    integer(I4B), dimension(:), allocatable :: ia, ja, row_flags, igid
    integer(I4B), dimension(:), allocatable :: group_determined
    integer(I4B), dimension(:), allocatable :: brow, bgid, lgid, lrow
    real(DP), dimension(:), allocatable :: a, lval, colsum, colmax
    integer(I4B) :: nrow, roff, nnz, n, k, ipos, ipos0, ipos1
    integer(I4B) :: im, mstart, mend, nbrow, nlink
    !
    ! -- only GWF rows are checked
    if (.not. this%sln_has_gwf()) return
    !
    ! -- copy the local rows, with global column numbers
    nrow = this%neq
    roff = this%system_matrix%get_row_offset()
    allocate (ia(nrow + 1))
    ia(1) = 1
    do n = 1, nrow
      ipos0 = this%system_matrix%get_first_col_pos(n + roff)
      ipos1 = this%system_matrix%get_last_col_pos(n + roff)
      ia(n + 1) = ia(n) + ipos1 - ipos0 + 1
    end do
    nnz = ia(nrow + 1) - 1
    allocate (ja(nnz), a(nnz), row_flags(nrow), igid(nrow), &
              group_determined(nrow), colsum(nrow), colmax(nrow))
    do n = 1, nrow
      ipos0 = this%system_matrix%get_first_col_pos(n + roff)
      ipos1 = this%system_matrix%get_last_col_pos(n + roff)
      k = ia(n)
      do ipos = ipos0, ipos1
        ja(k) = this%system_matrix%get_column(ipos)
        a(k) = this%system_matrix%get_value_pos(ipos)
        ! -- a constant-head or no-flow row is the identity
        if (this%active(n) < 1) then
          a(k) = DZERO
          if (ja(k) == n + roff) a(k) = DONE
        end if
        k = k + 1
      end do
    end do
    !
    ! -- group the rows, and sum the columns over all processes
    call find_groups(nrow, roff, ia, ja, a, igid)
    call boundary_links(nrow, roff, ia, ja, a, igid, nbrow, brow, bgid, &
                        nlink, lgid, lrow, lval)
    call column_sums(nrow, roff, ia, ja, a, colsum, colmax)
    call this%sln_sum_columns(nrow, roff, nlink, lrow, lval, colsum, colmax)
    !
    ! -- the determined flags of each row and of its column
    do n = 1, nrow
      row_flags(n) = 0
      if (row_sum_is_nonzero(ia(n + 1) - ia(n), a(ia(n))) /= 0) &
        row_flags(n) = ior(row_flags(n), ROW_DETERMINED)
      if (sum_is_nonzero(colsum(n), colmax(n)) /= 0) &
        row_flags(n) = ior(row_flags(n), COLUMN_DETERMINED)
      if (this%active(n) < 1) row_flags(n) = DETERMINED
    end do
    !
    ! -- rows of models other than GWF are treated as determined
    do im = 1, this%modellist%Count()
      mp => GetNumericalModelFromList(this%modellist, im)
      if (mp%macronym == 'GWF') cycle
      call mp%get_mrange(mstart, mend)
      do n = mstart - roff, mend - roff
        row_flags(n) = DETERMINED
      end do
    end do
    !
    ! -- merge groups that cross processes, and report
    call flag_groups(nrow, roff, igid, row_flags, group_determined)
    call this%sln_merge_isolated(nrow, roff, group_determined, nbrow, brow, &
                                 bgid, nlink, lgid, lrow)
    call this%sln_record_isolated(nrow, roff, igid, group_determined, kper, kstp)
    !
    deallocate (ia, ja, a, row_flags, igid, group_determined, colsum, colmax, &
                brow, bgid, lgid, lrow, lval)
  end subroutine sln_check_isolated

  !> @brief Return true if the solution has a GWF model
  !<
  function sln_has_gwf(this) result(has_gwf)
    ! -- dummy
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    ! -- return
    logical(LGP) :: has_gwf
    ! -- local
    class(NumericalModelType), pointer :: mp
    integer(I4B) :: im
    !
    has_gwf = .false.
    do im = 1, this%modellist%Count()
      mp => GetNumericalModelFromList(this%modellist, im)
      if (mp%macronym == 'GWF') then
        has_gwf = .true.
        exit
      end if
    end do
  end function sln_has_gwf

  !> @brief Add the terms of other processes to the column sums (none in a
  !! serial solution)
  !<
  subroutine sln_sum_columns(this, nrow, roff, nlink, lrow, lval, colsum, &
                             colmax)
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    integer(I4B), intent(in) :: nrow !< number of local rows
    integer(I4B), intent(in) :: roff !< global number of the row before the first
    integer(I4B), intent(in) :: nlink !< number of links to other processes
    integer(I4B), dimension(nlink), intent(in) :: lrow !< remote row
    real(DP), dimension(nlink), intent(in) :: lval !< term
    real(DP), dimension(nrow), intent(inout) :: colsum !< column sums
    real(DP), dimension(nrow), intent(inout) :: colmax !< largest column terms
  end subroutine sln_sum_columns

  !> @brief Merge groups that cross processes (none in a serial solution)
  !<
  subroutine sln_merge_isolated(this, nrow, roff, group_determined, nbrow, &
                                brow, bgid, nlink, lgid, lrow)
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    integer(I4B), intent(in) :: nrow !< number of local rows
    integer(I4B), intent(in) :: roff !< global number of the row before the first
    integer(I4B), dimension(nrow), intent(inout) :: &
      group_determined !< determined flags of each group
    integer(I4B), intent(in) :: nbrow !< number of boundary rows
    integer(I4B), dimension(nbrow), intent(in) :: brow !< global boundary rows
    integer(I4B), dimension(nbrow), intent(in) :: bgid !< their groups
    integer(I4B), intent(in) :: nlink !< number of links to other processes
    integer(I4B), dimension(nlink), intent(in) :: lgid !< local group
    integer(I4B), dimension(nlink), intent(in) :: lrow !< remote row
  end subroutine sln_merge_isolated

  !> @brief Record the cells with an undetermined dependent variable found
  !!
  !! A cell is dry when its head is below its bottom. The first time cells
  !! are found, a note is written to the listing file.
  !<
  subroutine sln_record_isolated(this, nrow, roff, igid, group_determined, &
                                 kper, kstp)
    ! -- modules
    use IsolatedCellsModule, only: DETERMINED
    ! -- dummy
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    integer(I4B), intent(in) :: nrow !< number of local rows
    integer(I4B), intent(in) :: roff !< global number of the row before the first
    integer(I4B), dimension(nrow), intent(in) :: igid !< group of each row
    integer(I4B), dimension(nrow), intent(in) :: &
      group_determined !< determined flags of each group
    integer(I4B), intent(in) :: kper !< stress period
    integer(I4B), intent(in) :: kstp !< time step
    ! -- local
    integer(I4B), parameter :: MAXNOTES = 20 !< notes written
    integer(I4B), parameter :: MAXCELLS = 5 !< cells named in a note
    class(NumericalModelType), pointer :: mp
    character(len=LINELENGTH) :: label
    character(len=LENMODELNAME) :: mname
    character(len=LINELENGTH) :: cellid
    character(len=:), allocatable :: msg
    integer(I4B), dimension(:), allocatable :: ifound, idry
    integer(I4B) :: n, node, im, mstart, mend, nnew, nlisted
    !
    ! -- the rows found, and whether each is a dry cell
    allocate (ifound(nrow), idry(nrow))
    do n = 1, nrow
      ifound(n) = 0
      idry(n) = 0
      if (group_determined(igid(n) - roff) /= DETERMINED) ifound(n) = 1
    end do
    do im = 1, this%modellist%Count()
      mp => GetNumericalModelFromList(this%modellist, im)
      call mp%get_mrange(mstart, mend)
      do n = mstart - roff, mend - roff
        node = n + roff - mstart + 1
        if (ifound(n) == 0 .or. node > mp%dis%nodes) cycle
        if (this%x(n) < mp%dis%bot(node)) idry(n) = 1
      end do
    end do
    call this%isotrack%record(nrow, ifound, idry, kper, kstp, nnew)
    !
    ! -- note the first cells found
    if (nnew > 0 .and. this%nisonote < MAXNOTES) then
      this%nisonote = this%nisonote + 1
      write (label, '(3(a,i0),a)') 'Stress period ', kper, ', time step ', &
        kstp, ': ', nnew, ' cell(s) with an undetermined dependent variable '// &
        'found for the first time'
      msg = trim(label)//':'
      nlisted = 0
      do n = 1, nrow
        if (ifound(n) == 0 .or. this%isotrack%nfound(n) /= 1) cycle
        call this%sln_isolated_label(n + roff, mname, cellid)
        msg = msg//' '//trim(mname)//' '//trim(cellid)
        nlisted = nlisted + 1
        if (nlisted == MAXCELLS) exit
      end do
      if (nnew > MAXCELLS) msg = msg//' ...'
      write (iout, '(/,1x,a)') msg
      ! -- keep the note if the solve that follows fails
      flush (iout)
    end if
    deallocate (ifound, idry)
  end subroutine sln_record_isolated

  !> @brief Return the model name and user cell ID of a global row
  !<
  subroutine sln_isolated_label(this, irow, mname, cellid)
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    integer(I4B), intent(in) :: irow !< global row
    character(len=*), intent(inout) :: mname !< model name
    character(len=*), intent(inout) :: cellid !< user cell ID
    ! -- local
    class(NumericalModelType), pointer :: mp
    character(len=LINELENGTH) :: mcellid
    integer(I4B) :: im, mstart, mend

    mname = ''
    cellid = ''
    do im = 1, this%modellist%Count()
      mp => GetNumericalModelFromList(this%modellist, im)
      call mp%get_mrange(mstart, mend)
      if (irow >= mstart .and. irow <= mend) then
        ! -- get_mcellid gives the model number and type before the first '-'
        call mp%get_mcellid(irow - mstart + 1, mcellid)
        mname = mp%name
        cellid = mcellid(index(mcellid, '-') + 1:)
        exit
      end if
    end do
  end subroutine sln_isolated_label

  !> @brief Write the table of cells with an undetermined dependent variable
  !<
  subroutine sln_isolated_summary(this)
    ! -- modules
    use ConstantsModule, only: TABCENTER, TABLEFT, TABRIGHT
    use TableModule, only: TableType, table_cr
    use SimModule, only: store_warning
    ! -- dummy
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    ! -- local
    integer(I4B), parameter :: MAXROWS = 1000 !< cells listed in the table
    class(NumericalModelType), pointer :: mp
    type(TableType), pointer :: tbl => null()
    character(len=LINELENGTH) :: tag, cellid
    character(len=LENMODELNAME) :: mname
    character(len=20), dimension(4) :: cnum
    character(len=:), allocatable :: models
    integer(I4B) :: n, ncell, ninput, nrecov, npersist, nrows, roff
    integer(I4B) :: im, mstart, mend, nmcell
    !
    if (.not. allocated(this%isotrack%nfound)) return
    roff = this%system_matrix%get_row_offset()
    !
    ! -- count the cells by cause and status, and list the models with cells
    ncell = 0
    ninput = 0
    nrecov = 0
    npersist = 0
    models = ''
    do im = 1, this%modellist%Count()
      mp => GetNumericalModelFromList(this%modellist, im)
      call mp%get_mrange(mstart, mend)
      nmcell = 0
      do n = mstart - roff, mend - roff
        if (this%isotrack%nfound(n) == 0) cycle
        nmcell = nmcell + 1
        if (this%isotrack%cause(n) == 'INPUT') then
          ninput = ninput + 1
        else if (this%isotrack%status(n) == 'RECOVERED') then
          nrecov = nrecov + 1
        else
          npersist = npersist + 1
        end if
      end do
      if (nmcell == 0) cycle
      if (ncell > 0) models = models//', '
      models = models//trim(mp%name)
      ncell = ncell + nmcell
    end do
    nrows = min(ncell, MAXROWS)
    !
    ! -- table of the cells
    tag = 'CELLS WITH AN UNDETERMINED DEPENDENT VARIABLE IN SOLUTION '// &
          trim(this%name)
    call table_cr(tbl, this%name, tag)
    call tbl%table_df(nrows, 10, iout)
    tag = 'MODEL'
    call tbl%initialize_column(tag, LENMODELNAME, alignment=TABLEFT)
    tag = 'CELL'
    call tbl%initialize_column(tag, 20, alignment=TABLEFT)
    tag = 'CAUSE'
    call tbl%initialize_column(tag, 6, alignment=TABCENTER)
    tag = 'STATUS'
    call tbl%initialize_column(tag, 13, alignment=TABCENTER)
    tag = 'FIRST STRESS PERIOD'
    call tbl%initialize_column(tag, 8, alignment=TABRIGHT)
    tag = 'FIRST TIME STEP'
    call tbl%initialize_column(tag, 8, alignment=TABRIGHT)
    tag = 'LAST STRESS PERIOD'
    call tbl%initialize_column(tag, 8, alignment=TABRIGHT)
    tag = 'LAST TIME STEP'
    call tbl%initialize_column(tag, 8, alignment=TABRIGHT)
    tag = 'CHECKS FINDING CELL'
    call tbl%initialize_column(tag, 8, alignment=TABRIGHT)
    tag = 'CHECKS SINCE FIRST FOUND'
    call tbl%initialize_column(tag, 8, alignment=TABRIGHT)
    ncell = 0
    do n = 1, this%neq
      if (this%isotrack%nfound(n) == 0) cycle
      ncell = ncell + 1
      if (ncell > nrows) exit
      call this%sln_isolated_label(n + roff, mname, cellid)
      call tbl%add_term(trim(mname))
      call tbl%add_term(trim(cellid))
      call tbl%add_term(this%isotrack%cause(n))
      call tbl%add_term(this%isotrack%status(n))
      call tbl%add_term(this%isotrack%kper_first(n))
      call tbl%add_term(this%isotrack%kstp_first(n))
      call tbl%add_term(this%isotrack%kper_last(n))
      call tbl%add_term(this%isotrack%kstp_last(n))
      call tbl%add_term(this%isotrack%nfound(n))
      call tbl%add_term(this%isotrack%ncheck - this%isotrack%icheck_first(n) &
                        + 1)
    end do
    call tbl%table_da()
    deallocate (tbl)
    !
    ! -- one warning for the simulation
    write (cnum(1), '(i0)') ninput + nrecov + npersist
    write (cnum(2), '(i0)') ninput
    write (cnum(3), '(i0)') nrecov
    write (cnum(4), '(i0)') npersist
    call store_warning(trim(cnum(1))//' cell(s) in solution '// &
                       trim(this%name)//' (model(s) '//models//') had no '// &
                       'storage, dependent-variable boundary, or constant '// &
                       'value when checked, so their dependent variable '// &
                       'was not determined at that check: '//trim(cnum(2))// &
                       ' not dry, '//trim(cnum(3))// &
                       ' dry and later reconnected, and '//trim(cnum(4))// &
                       ' dry and still isolated at the last check. A cell '// &
                       'that is not dry is cut off by the input, or is '// &
                       'connected only to a head-dependent boundary with '// &
                       'no flow at the checked values (for example, a '// &
                       'drain with the head below its elevation) and may '// &
                       'be determined later. See the table of cells with '// &
                       'an undetermined dependent variable in the '// &
                       'simulation listing file.')
    if (ncell > MAXROWS) then
      write (cnum(1), '(i0)') MAXROWS
      call store_warning('Only the first '//trim(cnum(1))//' cells with an '// &
                         'undetermined dependent variable are listed in the '// &
                         'table.')
    end if
  end subroutine sln_isolated_summary

  !> @brief Calculate pseudo-transient continuation factor
  !< from the models in the solution
  subroutine sln_calc_ptc(this, iptc, ptcf)
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    integer(I4B) :: iptc !< PTC (1) or not (0)
    real(DP) :: ptcf !< the PTC factor calculated
    ! local
    integer(I4B) :: im
    class(NumericalModelType), pointer :: mp
    class(VectorBaseType), pointer :: vec_resid

    iptc = 0
    ptcf = DZERO

    ! calc. residual vector
    vec_resid => this%system_matrix%create_vec(this%neq)
    call this%sln_calc_residual(vec_resid)

    ! determine ptc
    do im = 1, this%modellist%Count()
      mp => GetNumericalModelFromList(this%modellist, im)
      call mp%model_ptc(vec_resid, iptc, ptcf)
    end do

    ! clean up temp. vector
    call vec_resid%destroy()
    deallocate (vec_resid)

  end subroutine sln_calc_ptc

  !> @brief Calculate the current residual vector r = A*x - b,
  !< zeroes out for inactive cells
  subroutine sln_calc_residual(this, vec_resid)
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    class(VectorBaseType), pointer :: vec_resid !< the residual vector
    ! local
    integer(I4B) :: n

    call this%system_matrix%multiply(this%vec_x, vec_resid) ! r = A*x

    call vec_resid%axpy(-1.0_DP, this%vec_rhs) ! r = r - b

    do n = 1, this%neq
      if (this%active(n) < 1) then
        call vec_resid%set_value_local(n, 0.0_DP) ! r_i = 0 if inactive
      end if
    end do

  end subroutine sln_calc_residual

  !> @brief Under-relaxation
  !!
  !!  Under relax using the simple, cooley, or delta-bar-delta methods.
  !!
  !<
  subroutine sln_underrelax(this, kiter, bigch, neq, active, x, xtemp)
    ! -- dummy variables
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    integer(I4B), intent(in) :: kiter !< Picard iteration number
    real(DP), intent(in) :: bigch !< maximum dependent-variable change
    integer(I4B), intent(in) :: neq !< number of equations
    integer(I4B), dimension(neq), intent(in) :: active !< active cell flag (1)
    real(DP), dimension(neq), intent(inout) :: x !< current dependent-variable
    real(DP), dimension(neq), intent(in) :: xtemp !< previous dependent-variable
    ! -- local variables
    integer(I4B) :: n
    real(DP) :: ww
    real(DP) :: delx
    real(DP) :: relax
    real(DP) :: es
    real(DP) :: aes
    real(DP) :: amom
    !
    ! -- option for using simple dampening (as done by MODFLOW-2005 PCG)
    if (this%nonmeth == UR_SIMPLE) then
      do n = 1, neq
        !
        ! -- skip inactive nodes
        if (active(n) < 1) cycle
        !
        ! -- compute step-size (delta x)
        delx = x(n) - xtemp(n)
        this%dxold(n) = delx

        ! -- dampen dependent variable solution
        x(n) = xtemp(n) + this%gamma * delx
      end do
      !
      ! -- option for using cooley underrelaxation
    else if (this%nonmeth == UR_COOLEY) then
      !
      ! -- set bigch
      this%bigch = bigch
      !
      ! -- initialize values for first iteration
      if (kiter == 1) then
        relax = DONE
        this%relaxold = DONE
        this%bigchold = bigch
      else
        !
        ! -- compute relaxation factor
        es = this%bigch / (this%bigchold * this%relaxold)
        aes = abs(es)
        if (es < -DONE) then
          relax = dhalf / aes
        else
          relax = (DTHREE + es) / (DTHREE + aes)
        end if
      end if
      this%relaxold = relax
      !
      ! -- modify cooley to use weighted average of past changes
      this%bigchold = (DONE - this%gamma) * this%bigch + this%gamma * &
                      this%bigchold
      !
      ! -- compute new dependent variable after under-relaxation
      if (relax < DONE) then
        do n = 1, neq
          !
          ! -- skip inactive nodes
          if (active(n) < 1) cycle
          !
          ! -- update dependent variable
          delx = x(n) - xtemp(n)
          this%dxold(n) = delx
          x(n) = xtemp(n) + relax * delx
        end do
      end if
      !
      ! -- option for using delta-bar-delta scheme to under-relax for all equations
    else if (this%nonmeth == UR_DBD) then
      do n = 1, neq
        !
        ! -- skip inactive nodes
        if (active(n) < 1) cycle
        !
        ! -- compute step-size (delta x) and initialize d-b-d parameters
        delx = x(n) - xtemp(n)
        !
        ! -- initialize values for first iteration
        if (kiter == 1) then
          this%wsave(n) = DONE
          this%hchold(n) = DEM20
          this%deold(n) = DZERO
        end if
        !
        ! -- compute new relaxation term as per delta-bar-delta
        ww = this%wsave(n)
        !
        ! for flip-flop condition, decrease factor
        if (this%deold(n) * delx < DZERO) then
          ww = this%theta * this%wsave(n)
          ! -- when change is of same sign, increase factor
        else
          ww = this%wsave(n) + this%akappa
        end if
        if (ww > DONE) ww = DONE
        this%wsave(n) = ww
        !
        ! -- compute weighted average of past changes in hchold
        if (kiter == 1) then
          this%hchold(n) = delx
        else
          this%hchold(n) = (DONE - this%gamma) * delx + &
                           this%gamma * this%hchold(n)
        end if
        !
        ! -- store slope (change) term for next iteration
        this%deold(n) = delx
        this%dxold(n) = delx
        !
        ! -- compute accepted step-size and new dependent variable
        amom = DZERO
        if (kiter > 4) amom = this%amomentum
        delx = delx * ww + amom * this%hchold(n)
        x(n) = xtemp(n) + delx
      end do
      !
    end if
  end subroutine sln_underrelax

  !> @brief Determine maximum dependent-variable change
  !!
  !!  Determine the maximum dependent-variable change at the end of a
  !!  Picard iteration.
  !!
  !<
  subroutine sln_get_dxmax(this, hncg, lrch)
    ! -- dummy variables
    class(NumericalSolutionType), intent(inout) :: this !< NumericalSolutionType instance
    real(DP), intent(inout) :: hncg !< maximum dependent-variable change
    integer(I4B), intent(inout) :: lrch !< location of the maximum dependent-variable change
    ! -- local variables
    integer(I4B) :: nb
    real(DP) :: bigch
    real(DP) :: abigch
    integer(I4B) :: n
    real(DP) :: hdif
    real(DP) :: ahdif
    !
    ! -- determine the maximum change
    nb = 0
    bigch = DZERO
    abigch = DZERO
    do n = 1, this%neq
      if (this%active(n) < 1) cycle
      hdif = this%x(n) - this%xtemp(n)
      ahdif = abs(hdif)
      if (ahdif > abigch) then
        bigch = hdif
        abigch = ahdif
        nb = n
      end if
    end do
    !
    !-----store maximum change value and location
    hncg = bigch
    lrch = nb
  end subroutine sln_get_dxmax

  function sln_has_converged(this, max_dvc) result(has_converged)
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    real(DP) :: max_dvc !< the maximum dependent variable change
    logical(LGP) :: has_converged !< True, when converged

    has_converged = .false.
    if (abs(max_dvc) <= this%dvclose) then
      has_converged = .true.
    end if

  end function sln_has_converged

  !> @brief Check package convergence
  !<
  function sln_package_convergence(this, dpak, cpakout, iend) result(ivalue)
    ! dummy
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    real(DP), intent(in) :: dpak !< Newton Under-relaxation flag
    character(len=LENPAKLOC), intent(in) :: cpakout !< string with package that caused failure
    integer(I4B), intent(in) :: iend !< flag indicating if last inner iteration (iend=1)
    ! local
    integer(I4B) :: ivalue
    ivalue = 1
    if (abs(dpak) > this%dvclose) then
      ivalue = 0
      ! -- write message to stdout
      if (iend /= 0) then
        write (errmsg, '(3a)') &
          'PACKAGE (', trim(cpakout), ') CAUSED CONVERGENCE FAILURE'
        call write_message(errmsg)
      end if
    end if

  end function sln_package_convergence

  !> @brief Synchronize Newton Under-relaxation flag
  !<
  function sln_sync_newtonur_flag(this, inewtonur) result(ivalue)
    ! dummy
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    integer(I4B), intent(in) :: inewtonur !< Newton Under-relaxation flag
    ! local
    integer(I4B) :: ivalue !< Default is set to current value (1 = under-relaxation applied)

    ivalue = inewtonur

  end function sln_sync_newtonur_flag

  !> @brief Custom convergence check for when Newton UR has been applied
  !<
  function sln_nur_has_converged(this, dxold_max, hncg) &
    result(has_converged)
    class(NumericalSolutionType) :: this !< NumericalSolutionType instance
    real(DP), intent(in) :: dxold_max !< the maximum dependent variable change for unrelaxed cells
    real(DP), intent(in) :: hncg !< largest dep. var. change at end of Picard iteration
    logical(LGP) :: has_converged !< True, when converged

    has_converged = .false.
    if (abs(dxold_max) <= this%dvclose .and. &
        abs(hncg) <= this%dvclose) then
      has_converged = .true.
    end if

  end function sln_nur_has_converged

  !> @brief Get cell location string
  !!
  !! Get the cell location string for the provided solution node number.
  !< Returns empty string when node not found.
  subroutine sln_get_loc(this, nodesln, str)
    ! -- dummy variables
    class(NumericalSolutionType), intent(inout) :: this !< NumericalSolutionType instance
    integer(I4B), intent(in) :: nodesln !< solution node number
    character(len=*), intent(inout) :: str !< string with user node number
    ! -- local variables
    class(NumericalModelType), pointer :: mp => null()
    integer(I4B) :: i
    integer(I4B) :: istart
    integer(I4B) :: iend
    integer(I4B) :: noder
    integer(I4B) :: nglo
    !
    ! -- initialize dummy variables
    str = ''
    !
    ! -- initialize local variables
    noder = 0
    !
    ! -- when parallel, account for offset
    nglo = nodesln + this%matrix_offset
    !
    ! -- calculate and set offsets
    do i = 1, this%modellist%Count()
      mp => GetNumericalModelFromList(this%modellist, i)
      istart = 0
      iend = 0
      call mp%get_mrange(istart, iend)
      if (nglo >= istart .and. nglo <= iend) then
        noder = nglo - istart + 1
        call mp%get_mcellid(noder, str)
        exit
      end if
    end do
  end subroutine sln_get_loc

  !> @brief Get user node number
  !!
  !!  Get the user node number from a model for the provided solution node number.
  !!
  !<
  subroutine sln_get_nodeu(this, nodesln, im, nodeu)
    ! -- dummy variables
    class(NumericalSolutionType), intent(inout) :: this !< NumericalSolutionType instance
    integer(I4B), intent(in) :: nodesln !< solution node number
    integer(I4B), intent(inout) :: im !< solution model index (index in model list for this solution)
    integer(I4B), intent(inout) :: nodeu !< user node number
    ! -- local variables
    class(NumericalModelType), pointer :: mp => null()
    integer(I4B) :: i
    integer(I4B) :: istart
    integer(I4B) :: iend
    integer(I4B) :: noder, nglo
    !
    ! -- initialize local variables
    noder = 0
    !
    ! -- when parallel, account for offset
    nglo = nodesln + this%matrix_offset
    !
    ! -- calculate and set offsets
    do i = 1, this%modellist%Count()
      mp => GetNumericalModelFromList(this%modellist, i)
      istart = 0
      iend = 0
      call mp%get_mrange(istart, iend)
      if (nglo >= istart .and. nglo <= iend) then
        noder = nglo - istart + 1
        call mp%get_mnodeu(noder, nodeu)
        im = i
        exit
      end if
    end do
  end subroutine sln_get_nodeu

  !> @brief Cast a object as a Numerical Solution
  !!
  !!  Get a numerical solution from a list.
  !!
  !<
  function CastAsNumericalSolutionClass(obj) result(res)
    ! -- dummy variables
    class(*), pointer, intent(inout) :: obj !< generic object
    ! -- return variable
    class(NumericalSolutionType), pointer :: res !< output NumericalSolutionType
    !
    ! -- initialize return variable
    res => null()
    !
    ! -- determine if obj is associated
    if (.not. associated(obj)) return
    !
    ! -- set res
    select type (obj)
    class is (NumericalSolutionType)
      res => obj
    end select
  end function CastAsNumericalSolutionClass

  !> @brief Get a numerical solution
  !!
  !!  Get a numerical solution from a list.
  !!
  !<
  function GetNumericalSolutionFromList(list, idx) result(res)
    ! -- dummy variables
    type(ListType), intent(inout) :: list !< list of numerical solutions
    integer(I4B), intent(in) :: idx !< value to retrieve from the list
    ! -- return variables
    class(NumericalSolutionType), pointer :: res !< numerical solution
    ! -- local variables
    class(*), pointer :: obj
    !
    obj => list%GetItem(idx)
    res => CastAsNumericalSolutionClass(obj)
  end function GetNumericalSolutionFromList
end module NumericalSolutionModule
