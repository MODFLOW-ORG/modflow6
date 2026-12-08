!> @brief This module contains the storage package methods
!!
!! This module contains the methods used to add the effects of storage
!! on the groundwater flow equation. The contribution of specific
!! storage and specific yield can be represented.
!!
!<
module GwfStoModule

  use KindModule, only: DP, I4B, LGP
  use ConstantsModule, only: DZERO, DEM6, DEM4, DHALF, DONE, DTWO, &
                             LENBUDTXT, LINELENGTH
  use SimVariablesModule, only: errmsg
  use SimModule, only: store_error, store_error_filename, count_errors
  use SmoothingModule, only: sQuadraticSaturation, &
                             sQuadraticSaturationDerivative, &
                             sQSaturation, sLinearSaturation
  use BaseDisModule, only: DisBaseType
  use NumericalPackageModule, only: NumericalPackageType
  use GwfStorageUtilsModule, only: SsCapacity, SyCapacity, SsTerms, SyTerms, &
                                   StoredVolume
  use TvsModule, only: TvsType, tvs_cr
  use MatrixBaseModule
  use GwfStoExtModule, only: GwfStoFormContainerType, &
                             GwfStoFormulationType, &
                             MAX_EXT_STO_FORMS, &
                             DEFAULT_STORAGE

  implicit none
  public :: GwfStoType, sto_cr

  character(len=LENBUDTXT), dimension(2) :: budtxt = & !< text labels for budget terms
    &['          STO-SS', '          STO-SY']

  type, extends(NumericalPackageType) :: GwfStoType
    integer(I4B), pointer :: istor_coef => null() !< indicates if ss is the storage coefficient
    integer(I4B), pointer :: iconf_ss => null() !< indicates if ss is 0 below the top of a layer
    integer(I4B), pointer :: iorig_ss => null() !< indicates if the original storage specific storage formulation should be used
    integer(I4B), pointer :: iss => null() !< steady state flag: 1 = steady, 0 = transient
    integer(I4B), pointer :: iusesy => null() !< flag set if any cell is convertible (0, 1)
    integer(I4B), dimension(:), pointer, contiguous :: iconvert => null() !< confined (0) or convertible (1)
    real(DP), dimension(:), pointer, contiguous :: ss => null() !< specific storage or storage coefficient
    real(DP), dimension(:), pointer, contiguous :: sy => null() !< specific yield
    real(DP), dimension(:), pointer, contiguous :: strgss => null() !< vector of specific storage rates
    real(DP), dimension(:), pointer, contiguous :: strgsy => null() !< vector of specific yield rates
    integer(I4B), dimension(:), pointer, contiguous :: ibound => null() !< pointer to model ibound
    real(DP), pointer :: satomega => null() !< newton-raphson saturation omega
    integer(I4B), pointer :: integratechanges => null() !< indicates if mid-simulation ss and sy changes should be integrated via an additional matrix formulation term
    integer(I4B), pointer :: intvs => null() !< TVS (time-varying storage) unit number (0 if unused)
    type(TvsType), pointer :: tvs => null() !< TVS object
    real(DP), dimension(:), pointer, contiguous, private :: oldss => null() !< previous time step specific storage
    real(DP), dimension(:), pointer, contiguous, private :: oldsy => null() !< previous time step specific yield
    integer(I4B), pointer :: iper => null() !< input context loaded period
    character(len=:), pointer :: storage !< input context storage string

    integer(I4B), dimension(:), pointer, contiguous :: iformulation => null() !< active formulation for the connection (size: n)
                                                                              !! with values 0 (= default) up to SIZE_STORAGE_FORM - 1
    type(GwfStoFormContainerType), dimension(MAX_EXT_STO_FORMS), private :: &
      sto_formulations !< alternative storage calculations by extension
    class(GwfStoFormulationType), pointer :: default_form => null() !< default storage formulation
  contains
    procedure :: sto_ar
    procedure :: sto_rp
    procedure :: sto_ad
    procedure :: sto_fc
    procedure :: sto_fn
    procedure :: sto_cq
    procedure :: sto_bd
    procedure :: sto_save_model_flows
    procedure :: sto_da
    procedure :: allocate_scalars
    procedure :: add_sto_formulation
    procedure :: stored_volume
    ! private
    procedure, private :: allocate_arrays
    procedure, private :: source_options
    procedure, private :: source_data
    procedure, private :: log_options
    procedure, private :: save_old_ss_sy
    procedure, public :: reset_old_ss_sy
    procedure, private :: fc_default_sto
    procedure, private :: fn_default_sto
    procedure, private :: cq_default_sto
    procedure, private :: stored_volume_default_sto
    procedure :: stored_volume_previous

  end type

  !> @brief Default storage formulation
  !!
  !! Wraps the standard STO fill so it participates in the additive list of
  !! storage formulations. Nodes claimed by an exclusive formulation are
  !! skipped.
  !<
  type, extends(GwfStoFormulationType) :: DefaultStorageFormulationType
    class(GwfStoType), pointer :: sto => null() !< owning STO package
  contains
    procedure :: is_active => default_storage_is_active
    procedure :: fc => default_storage_fc
    procedure :: fn => default_storage_fn
    procedure :: cq => default_storage_cq
    procedure :: bd => default_storage_bd
    procedure :: save_flows => default_storage_save_flows
    procedure :: stored_volume => default_storage_stored_volume
  end type DefaultStorageFormulationType

contains

  !> @brief Create a new package object
  !!
  !!  Create a new storage (STO) object
  !!
  !<
  subroutine sto_cr(stoobj, name_model, mempath, inunit, iout)
    ! -- dummy variables
    type(GwfStoType), pointer :: stoobj !< GwfStoType object
    character(len=*), intent(in) :: name_model !< name of model
    character(len=*), intent(in) :: mempath !< input context mem path
    integer(I4B), intent(in) :: inunit !< package input file unit
    integer(I4B), intent(in) :: iout !< model listing file unit
    !
    ! -- Create the object
    allocate (stoobj)
    !
    ! -- create name and memory path
    call stoobj%set_names(1, name_model, 'STO', 'STO', mempath)
    !
    ! -- Allocate scalars
    call stoobj%allocate_scalars()
    !
    ! -- Set variables
    stoobj%inunit = inunit
    stoobj%iout = iout
  end subroutine sto_cr

  !> @brief Allocate and read method for package
  !!
  !!  Method to allocate and read static data for the STO package.
  !!
  !<
  subroutine sto_ar(this, dis, ibound)
    ! -- modules
    use MemoryManagerModule, only: mem_setptr
    use MemoryHelperModule, only: create_mem_path
    ! -- dummy variables
    class(GwfStoType) :: this !< GwfStoType object
    class(DisBaseType), pointer, intent(in) :: dis !< model discretization object
    integer(I4B), dimension(:), pointer, contiguous :: ibound !< model ibound array
    ! -- local variables
    ! -- formats
    character(len=*), parameter :: fmtsto = &
      "(1x,/1x,'STO -- STORAGE PACKAGE, VERSION 1, 5/19/2014', &
      &' INPUT READ FROM MEMPATH: ', A, //)"
    !
    ! --print a message identifying the storage package.
    write (this%iout, fmtsto) this%input_mempath
    !
    ! -- store pointers to arguments that were passed in
    this%dis => dis
    this%ibound => ibound
    !
    ! -- set pointer to gwf iss
    call mem_setptr(this%iss, 'ISS', create_mem_path(this%name_model))
    !
    ! -- Allocate arrays
    call this%allocate_arrays(dis%nodes)
    !!
    !! -- Register side effect handlers
    !call this%register_handlers()
    !
    ! -- Read storage options
    call this%source_options()
    !
    ! -- read the data block
    call this%source_data()
    !
    ! -- TVS
    if (this%intvs /= 0) then
      call this%tvs%ar(this%dis)
    end if

  end subroutine sto_ar

  !> @brief Read and prepare method for package
  !!
  !!  Method to read and prepare stress period data for the STO package.
  !!
  !<
  subroutine sto_rp(this)
    ! -- modules
    use TdisModule, only: kper
    implicit none
    ! -- dummy variables
    class(GwfStoType) :: this !< GwfStoType object
    ! -- local variables
    character(len=16) :: css(0:1)
    ! -- data
    data css(0)/'       TRANSIENT'/
    data css(1)/'    STEADY-STATE'/
    !
    ! -- Store ss and sy values from end of last stress period if needed
    if (this%integratechanges /= 0) then
      call this%save_old_ss_sy()
    end if
    !
    ! -- confirm package is active
    if (this%inunit <= 0) return
    !
    ! -- process STO period data if loaded for this period
    if (this%iper == kper) then
      write (this%iout, '(//,1x,a)') 'PROCESSING STORAGE PERIOD DATA'
      !
      ! -- set period iss
      if (this%storage == 'STEADY-STATE') then
        this%iss = 1
      else if (this%storage == 'TRANSIENT') then
        this%iss = 0
      else
        write (errmsg, '(a,a)') 'Unknown STORAGE data tag: ', &
          trim(this%storage)
        call store_error(errmsg)
        call store_error_filename(this%input_fname)
      end if
      !
      write (this%iout, '(1x,a)') 'END PROCESSING STORAGE PERIOD DATA'
      !
      write (this%iout, '(//1X,A,I0,A,A,/)') &
        'STRESS PERIOD ', kper, ' IS ', trim(adjustl(css(this%iss)))
    end if
    !
    ! -- TVS (has its own PERIOD blocks independent of STO)
    if (this%intvs /= 0) then
      call this%tvs%rp()
    end if
  end subroutine sto_rp

  !> @brief Advance the package
  !!
  !!  Advance data in the STO package.
  !!
  !<
  subroutine sto_ad(this)
    ! -- modules
    use TdisModule, only: kstp
    use SimVariablesModule, only: iFailedStepRetry
    ! -- dummy variables
    class(GwfStoType) :: this !< GwfStoType object
    !
    ! -- Store ss and sy values from end of last time step if needed; on a
    !    retry ss and sy hold the failed try's TVS values, so keep the saved
    if (this%integratechanges /= 0 .and. kstp > 1 .and. &
        iFailedStepRetry == 0) then
      call this%save_old_ss_sy()
    end if
    !
    ! -- TVS
    if (this%intvs /= 0) then
      call this%tvs%ad()
    end if
  end subroutine sto_ad

  !> @brief Fill A and right-hand side for the package
  !!
  !!  Fill the coefficient matrix and right-hand side with the STO package terms.
  !!
  !<
  subroutine sto_fc(this, kiter, hold, hnew, matrix_sln, idxglo, rhs)
    use TdisModule, only: delt
    ! -- dummy variables
    class(GwfStoType) :: this !< GwfStoType object
    integer(I4B), intent(in) :: kiter !< outer iteration number
    real(DP), intent(in), dimension(:) :: hold !< previous heads
    real(DP), intent(in), dimension(:) :: hnew !< current heads
    class(MatrixBaseType), pointer :: matrix_sln !< A matrix
    integer(I4B), intent(in), dimension(:) :: idxglo !< global index model to solution
    real(DP), intent(inout), dimension(:) :: rhs !< right-hand side
    ! -- local variables
    integer(I4B) :: iform
    ! -- formats
    character(len=*), parameter :: fmtsperror = &
      &"('DETECTED TIME STEP LENGTH OF ZERO.  GWF STORAGE PACKAGE CANNOT BE ', &
      &'USED UNLESS DELT IS NON-ZERO.')"
    !
    ! -- test if steady-state stress period
    if (this%iss /= 0) return
    !
    ! -- Ensure time step length is not zero
    if (delt == DZERO) then
      write (errmsg, fmtsperror)
      call store_error(errmsg, terminate=.TRUE.)
    end if
    !
    ! -- Each active formulation runs over all cells and adds its storage
    !    terms; the default storage formulation is always active.
    call this%default_form%fc(kiter, matrix_sln, rhs, idxglo, hold, hnew)
    do iform = 1, MAX_EXT_STO_FORMS
      if (this%sto_formulations(iform)%is_active) then
        call this%sto_formulations(iform)%form%fc( &
          kiter, matrix_sln, rhs, idxglo, hold, hnew)
      end if
    end do
  end subroutine sto_fc

  !> @brief Fill coefficients for the default storage formulation
  !!
  !! Runs over all cells and fills the standard STO terms, skipping cells
  !! claimed by an exclusive formulation.
  !<
  subroutine default_storage_fc(this, kiter, matrix_sln, rhs, &
                                idxglo, h_old, h_new)
    class(DefaultStorageFormulationType), intent(inout) :: this !< default formulation
    integer(I4B), intent(in) :: kiter !< outer iteration number
    class(MatrixBaseType), pointer, intent(inout) :: matrix_sln !< A matrix
    real(DP), dimension(:), intent(inout) :: rhs !< right-hand side
    integer(I4B), dimension(:), intent(in) :: idxglo !< global index model to solution
    real(DP), dimension(:), intent(in) :: h_old !< previous heads
    real(DP), dimension(:), intent(in) :: h_new !< current heads
    ! local
    integer(I4B) :: n

    do n = 1, this%sto%dis%nodes
      if (this%sto%ibound(n) < 1) cycle
      ! skip cells claimed by an exclusive formulation
      if (this%sto%iformulation(n) /= DEFAULT_STORAGE) cycle
      call this%sto%fc_default_sto(n, matrix_sln, rhs, idxglo, h_old, h_new)
    end do

  end subroutine default_storage_fc

  !> @brief Default storage FC
  !<
  subroutine fc_default_sto(this, n, matrix_sln, rhs, idxglo, hold, hnew)
    use TdisModule, only: delt
    class(GwfStoType) :: this !< GwfStoType object
    integer(I4B), intent(in) :: n
    class(MatrixBaseType), pointer, intent(inout) :: matrix_sln
    real(DP), dimension(:), intent(inout) :: rhs
    integer(I4B), dimension(:), intent(in) :: idxglo
    real(DP), dimension(:), intent(in) :: hold
    real(DP), dimension(:), intent(in) :: hnew
    ! local
    integer(I4B) :: idiag
    real(DP) :: tled
    real(DP) :: sc1, sc2
    real(DP) :: rho1, rho2
    real(DP) :: sc1old, sc2old, rho1old, rho2old
    real(DP) :: tp, bt
    real(DP) :: snold, snnew
    real(DP) :: aterm, rhsterm
    !
    ! -- set variables
    tled = DONE / delt
    idiag = this%dis%con%ia(n)
    !
    ! -- aquifer elevations and thickness
    tp = this%dis%top(n)
    bt = this%dis%bot(n)
    !
    ! -- aquifer saturation
    if (this%iconvert(n) == 0) then
      snold = DONE
      snnew = DONE
    else
      snold = sQuadraticSaturation(tp, bt, hold(n), this%satomega)
      snnew = sQuadraticSaturation(tp, bt, hnew(n), this%satomega)
    end if
    !
    ! -- storage coefficients
    sc1 = SsCapacity(this%istor_coef, tp, bt, this%dis%area(n), this%ss(n))
    rho1 = sc1 * tled
    !
    if (this%integratechanges /= 0) then
      ! -- Integration of storage changes (e.g. when using TVS):
      !    separate the old (start of time step) and new (end of time step)
      !    primary storage capacities
      sc1old = SsCapacity(this%istor_coef, tp, bt, this%dis%area(n), &
                          this%oldss(n))
      rho1old = sc1old * tled
    else
      ! -- No integration of storage changes: old and new values are
      !    identical => normal MF6 storage formulation
      rho1old = rho1
    end if
    !
    ! -- calculate specific storage terms
    call SsTerms(this%iconvert(n), this%iorig_ss, this%iconf_ss, tp, bt, &
                 rho1, rho1old, snnew, snold, hnew(n), hold(n), &
                 aterm, rhsterm)
    !
    ! -- add specific storage terms to amat and rhs
    call matrix_sln%add_value_pos(idxglo(idiag), aterm)
    rhs(n) = rhs(n) + rhsterm
    !
    ! -- specific yield
    if (this%iconvert(n) /= 0) then
      rhsterm = DZERO
      !
      ! -- secondary storage coefficient
      sc2 = SyCapacity(this%dis%area(n), this%sy(n))
      rho2 = sc2 * tled
      !
      if (this%integratechanges /= 0) then
        ! -- Integration of storage changes (e.g. when using TVS):
        !    separate the old (start of time step) and new (end of time step)
        !    secondary storage capacities
        sc2old = SyCapacity(this%dis%area(n), this%oldsy(n))
        rho2old = sc2old * tled
      else
        ! -- No integration of storage changes: old and new values are
        !    identical => normal MF6 storage formulation
        rho2old = rho2
      end if
      !
      ! -- calculate specific storage terms
      call SyTerms(tp, bt, rho2, rho2old, snnew, snold, &
                   aterm, rhsterm)
      !
      ! -- add specific yield terms to amat and rhs
      call matrix_sln%add_value_pos(idxglo(idiag), aterm)
      rhs(n) = rhs(n) + rhsterm
    end if

  end subroutine fc_default_sto

  !> @brief Fill Newton-Raphson terms in A and right-hand side for the package
  !!
  !!  Fill the coefficient matrix and right-hand side with STO package
  !!  with Newton-Raphson terms.
  !!
  !<
  subroutine sto_fn(this, kiter, hold, hnew, matrix_sln, idxglo, rhs)
    ! -- dummy variables
    class(GwfStoType) :: this !< GwfStoType object
    integer(I4B), intent(in) :: kiter !< outer iteration number
    real(DP), intent(in), dimension(:) :: hold !< previous heads
    real(DP), intent(in), dimension(:) :: hnew !< current heads
    class(MatrixBaseType), pointer :: matrix_sln !< A matrix
    integer(I4B), intent(in), dimension(:) :: idxglo !< global index model to solution
    real(DP), intent(inout), dimension(:) :: rhs !< right-hand side
    ! -- local variables
    integer(I4B) :: iform
    !
    ! -- test if steady-state stress period
    if (this%iss /= 0) return
    !
    ! -- Each active formulation runs over all cells and adds its newton
    !    terms; the default storage formulation is always active.
    call this%default_form%fn(kiter, matrix_sln, rhs, idxglo, hold, hnew)
    do iform = 1, MAX_EXT_STO_FORMS
      if (this%sto_formulations(iform)%is_active) then
        call this%sto_formulations(iform)%form%fn( &
          kiter, matrix_sln, rhs, idxglo, hold, hnew)
      end if
    end do
  end subroutine sto_fn

  !> @brief Fill newton terms for the default storage formulation
  !!
  !! Runs over all cells and fills the standard STO newton terms, skipping
  !! cells claimed by an exclusive formulation.
  !<
  subroutine default_storage_fn(this, kiter, matrix_sln, rhs, &
                                idxglo, h_old, h_new)
    class(DefaultStorageFormulationType), intent(inout) :: this !< default formulation
    integer(I4B), intent(in) :: kiter !< outer iteration number
    class(MatrixBaseType), pointer, intent(inout) :: matrix_sln !< A matrix
    real(DP), dimension(:), intent(inout) :: rhs !< right-hand side
    integer(I4B), dimension(:), intent(in) :: idxglo !< global index model to solution
    real(DP), dimension(:), intent(in) :: h_old !< previous heads
    real(DP), dimension(:), intent(in) :: h_new !< current heads
    ! local
    integer(I4B) :: n

    do n = 1, this%sto%dis%nodes
      if (this%sto%ibound(n) <= 0) cycle
      ! skip cells claimed by an exclusive formulation
      if (this%sto%iformulation(n) /= DEFAULT_STORAGE) cycle
      call this%sto%fn_default_sto(n, matrix_sln, rhs, idxglo, h_old, h_new)
    end do

  end subroutine default_storage_fn

  subroutine fn_default_sto(this, n, matrix_sln, rhs, idxglo, hold, hnew)
    use TdisModule, only: delt
    class(GwfStoType), intent(inout) :: this
    integer(I4B), intent(in) :: n
    class(MatrixBaseType), pointer, intent(inout) :: matrix_sln
    real(DP), dimension(:), intent(inout) :: rhs
    integer(I4B), dimension(:), intent(in) :: idxglo
    real(DP), dimension(:), intent(in) :: hold
    real(DP), dimension(:), intent(in) :: hnew
    ! local
    integer(I4B) :: idiag
    real(DP) :: tled
    real(DP) :: sc1, sc2, rho1, rho2
    real(DP) :: tp, bt
    real(DP) :: tthk
    real(DP) :: h
    real(DP) :: snnew
    real(DP) :: derv, rterm, drterm
    !
    ! set variables
    tled = DONE / delt
    idiag = this%dis%con%ia(n)
    !
    ! -- aquifer elevations and thickness
    tp = this%dis%top(n)
    bt = this%dis%bot(n)
    tthk = tp - bt
    h = hnew(n)
    !
    ! -- aquifer saturation
    snnew = sQuadraticSaturation(tp, bt, h)
    !
    ! -- storage coefficients
    sc1 = SsCapacity(this%istor_coef, tp, bt, this%dis%area(n), this%ss(n))
    sc2 = SyCapacity(this%dis%area(n), this%sy(n))
    rho1 = sc1 * tled
    rho2 = sc2 * tled
    !
    ! -- calculate newton terms for specific storage
    !    and specific yield
    if (this%iconvert(n) /= 0) then
      !
      ! -- calculate saturation derivative
      derv = sQuadraticSaturationDerivative(tp, bt, h)
      !
      ! -- newton terms for specific storage
      if (this%iconf_ss == 0) then
        if (this%iorig_ss == 0) then
          drterm = -rho1 * derv * (h - bt) + rho1 * tthk * snnew * derv
        else
          drterm = -(rho1 * derv * h)
        end if
        call matrix_sln%add_value_pos(idxglo(idiag), drterm)
        rhs(n) = rhs(n) + drterm * h
      end if
      !
      ! -- newton terms for specific yield
      !    only calculated if the current saturation
      !    is less than one
      if (snnew < DONE) then
        ! -- calculate newton terms for specific yield
        if (snnew > DZERO) then
          rterm = -rho2 * tthk * snnew
          drterm = -rho2 * tthk * derv
          call matrix_sln%add_value_pos(idxglo(idiag), drterm + rho2)
          rhs(n) = rhs(n) - rterm + drterm * h + rho2 * bt
        end if
      end if
    end if

  end subroutine fn_default_sto

  !> @brief Calculate flows for package
  !!
  !!  Flow calculation for the STO package components. Components include
  !!  specific storage and specific yield storage.
  !!
  !<
  subroutine sto_cq(this, flowja, hnew, hold)
    ! -- dummy variables
    class(GwfStoType) :: this !< GwfStoType object
    real(DP), dimension(:), contiguous, intent(inout) :: flowja !< connection flows
    real(DP), dimension(:), contiguous, intent(in) :: hnew !< current head
    real(DP), dimension(:), contiguous, intent(in) :: hold !< previous head
    ! -- local variables
    integer(I4B) :: n
    integer(I4B) :: iform
    !
    ! -- reset storage rates
    do n = 1, this%dis%nodes
      this%strgss(n) = DZERO
      this%strgsy(n) = DZERO
    end do
    !
    if (this%iss == 1) return !< no storage for steady state period
    !
    ! -- Each active formulation runs over all cells and adds its storage
    !    change; the default storage formulation is always active.
    call this%default_form%cq(flowja, hnew, hold)
    do iform = 1, MAX_EXT_STO_FORMS
      if (this%sto_formulations(iform)%is_active) then
        call this%sto_formulations(iform)%form%cq(flowja, hnew, hold)
      end if
    end do
  end subroutine sto_cq

  !> @brief Calculate flows for the default storage formulation
  !!
  !! Runs over all cells and stores the standard STO change in storage,
  !! skipping cells claimed by an exclusive formulation.
  !<
  subroutine default_storage_cq(this, flowja, h_new, h_old)
    class(DefaultStorageFormulationType), intent(inout) :: this !< default formulation
    real(DP), dimension(:), intent(inout) :: flowja !< connection flows
    real(DP), dimension(:), intent(in) :: h_new !< current head
    real(DP), dimension(:), intent(in) :: h_old !< previous head
    ! local
    integer(I4B) :: n

    do n = 1, this%sto%dis%nodes
      if (this%sto%ibound(n) <= 0) cycle
      ! skip cells claimed by an exclusive formulation
      if (this%sto%iformulation(n) /= DEFAULT_STORAGE) cycle
      call this%sto%cq_default_sto(n, flowja, h_new, h_old)
    end do

  end subroutine default_storage_cq

  !> @brief The default formulation uses the claim mask, not is_active
  !<
  function default_storage_is_active(this, n) result(is_active)
    class(DefaultStorageFormulationType), intent(inout) :: this !< default formulation
    integer(I4B), intent(in) :: n !< reduced node number
    logical(LGP) :: is_active !< always false for the default formulation
    is_active = .false.
  end function default_storage_is_active

  !> @brief Default storage budget is handled directly by sto_bd
  !<
  subroutine default_storage_bd(this, isuppress_output, model_budget)
    use BudgetModule, only: BudgetType
    class(DefaultStorageFormulationType), intent(inout) :: this !< default formulation
    integer(I4B), intent(in) :: isuppress_output !< flag to suppress model output
    type(BudgetType), intent(inout) :: model_budget !< model budget object
  end subroutine default_storage_bd

  !> @brief Default storage flows are saved directly by sto_save_model_flows
  !<
  subroutine default_storage_save_flows(this, iprint, ibinun)
    class(DefaultStorageFormulationType), intent(inout) :: this !< default formulation
    integer(I4B), intent(in) :: iprint !< print flag
    integer(I4B), intent(in) :: ibinun !< cell-by-cell file unit number
  end subroutine default_storage_save_flows

  !> @brief Releasable stored volume (L3) in cell n for the default formulation
  !<
  function default_storage_stored_volume(this, n, h) result(vol)
    class(DefaultStorageFormulationType), intent(in) :: this !< default formulation
    integer(I4B), intent(in) :: n !< reduced node number
    real(DP), intent(in) :: h !< head
    real(DP) :: vol !< stored volume
    vol = this%sto%stored_volume_default_sto(n, h)
  end function default_storage_stored_volume

  !> @brief Releasable stored volume (L3) in cell n at head h
  !!
  !! Calculated by the formulation that handles the cell, relative to its own
  !! reference, so only the difference between two heads is meaningful; it
  !! equals the storage budget.
  !<
  function stored_volume(this, n, h) result(vol)
    class(GwfStoType), intent(in) :: this !< GwfStoType object
    integer(I4B), intent(in) :: n !< reduced node number
    real(DP), intent(in) :: h !< head
    real(DP) :: vol !< stored volume
    ! local
    integer(I4B) :: iform
    character(len=LINELENGTH) :: cellstr

    iform = this%iformulation(n)
    if (iform == DEFAULT_STORAGE) then
      vol = this%default_form%stored_volume(n, h)
    else
      if (.not. this%sto_formulations(iform)%is_active) then
        call this%dis%noder_to_string(n, cellstr)
        write (errmsg, '(a,i0,a,a)') 'No storage formulation ', iform, &
          ' is registered for cell ', trim(adjustl(cellstr))
        call store_error(errmsg, terminate=.true.)
      end if
      vol = this%sto_formulations(iform)%form%stored_volume(n, h)
    end if
  end function stored_volume

  !> @brief Releasable stored volume (L3) in cell n at head h from STO
  !!
  !! Specific yield and specific storage only, relative to the cell bottom
  !! for a convertible cell, to the cell center (top with SS_CONFINED_ONLY)
  !! for a confined cell, and to elevation zero for the specific storage of
  !! the original formulation.
  !<
  function stored_volume_default_sto(this, n, h, ssn, syn) result(vol)
    class(GwfStoType), intent(in) :: this !< GwfStoType object
    integer(I4B), intent(in) :: n !< reduced node number
    real(DP), intent(in) :: h !< head
    real(DP), intent(in), optional :: ssn !< specific storage, if not the current
    real(DP), intent(in), optional :: syn !< specific yield, if not the current
    real(DP) :: vol !< stored volume
    ! local
    real(DP) :: tp, bt, sc1, sc2, sn, ssv, syv

    tp = this%dis%top(n)
    bt = this%dis%bot(n)
    if (this%iconvert(n) == 0) then
      sn = DONE
    else
      sn = sQuadraticSaturation(tp, bt, h, this%satomega)
    end if
    ssv = this%ss(n)
    syv = this%sy(n)
    if (present(ssn)) ssv = ssn
    if (present(syn)) syv = syn
    sc1 = SsCapacity(this%istor_coef, tp, bt, this%dis%area(n), ssv)
    sc2 = SyCapacity(this%dis%area(n), syv)
    vol = StoredVolume(this%iconvert(n), this%iorig_ss, this%iconf_ss, tp, bt, &
                       sc1, sc2, sn, h)
  end function stored_volume_default_sto

  !> @brief Water held in cell n at head h with the specific storage and
  !! yield of the previous time step
  !!
  !! Valid at the first time step of a stress period, after sto_rp has saved
  !! the previous values.
  !<
  function stored_volume_previous(this, n, h) result(vol)
    class(GwfStoType), intent(in) :: this !< GwfStoType object
    integer(I4B), intent(in) :: n !< reduced node number
    real(DP), intent(in) :: h !< head
    real(DP) :: vol !< stored volume
    ! local
    real(DP) :: ssv, syv
    !
    if (this%iformulation(n) /= DEFAULT_STORAGE .or. &
        this%integratechanges == 0) then
      vol = this%stored_volume(n, h)
      return
    end if
    ssv = this%ss(n)
    syv = this%sy(n)
    if (associated(this%oldss)) ssv = this%oldss(n)
    if (associated(this%oldsy)) syv = this%oldsy(n)
    vol = this%stored_volume_default_sto(n, h, ssv, syv)
  end function stored_volume_previous

  !> @brief Standard flow calculation for the storage
  !<
  subroutine cq_default_sto(this, n, flowja, hnew, hold)
    use TdisModule, only: delt
    class(GwfStoType), intent(inout) :: this
    integer(I4B), intent(in) :: n
    real(DP), dimension(:), intent(inout) :: flowja
    real(DP), dimension(:), intent(in) :: hnew
    real(DP), dimension(:), intent(in) :: hold
    ! local
    integer(I4B) :: idiag
    real(DP) :: rate
    real(DP) :: tled
    real(DP) :: sc1, sc2, rho1, rho2
    real(DP) :: sc1old, sc2old, rho1old, rho2old
    real(DP) :: tp, bt
    real(DP) :: snold, snnew
    real(DP) :: aterm, rhsterm
    !
    tled = DONE / delt
    !
    ! -- aquifer elevations and thickness
    tp = this%dis%top(n)
    bt = this%dis%bot(n)
    !
    ! -- aquifer saturation
    if (this%iconvert(n) == 0) then
      snold = DONE
      snnew = DONE
    else
      snold = sQuadraticSaturation(tp, bt, hold(n), this%satomega)
      snnew = sQuadraticSaturation(tp, bt, hnew(n), this%satomega)
    end if
    !
    ! -- primary storage coefficient
    sc1 = SsCapacity(this%istor_coef, tp, bt, this%dis%area(n), this%ss(n))
    rho1 = sc1 * tled
    !
    if (this%integratechanges /= 0) then
      ! -- Integration of storage changes (e.g. when using TVS):
      !    separate the old (start of time step) and new (end of time step)
      !    primary storage capacities
      sc1old = SsCapacity(this%istor_coef, tp, bt, this%dis%area(n), &
                          this%oldss(n))
      rho1old = sc1old * tled
    else
      ! -- No integration of storage changes: old and new values are
      !    identical => normal MF6 storage formulation
      rho1old = rho1
    end if
    !
    ! -- calculate specific storage terms and rate
    call SsTerms(this%iconvert(n), this%iorig_ss, this%iconf_ss, tp, bt, &
                 rho1, rho1old, snnew, snold, hnew(n), hold(n), &
                 aterm, rhsterm, rate)
    !
    ! -- save rate
    this%strgss(n) = rate
    !
    ! -- add storage term to flowja
    idiag = this%dis%con%ia(n)
    flowja(idiag) = flowja(idiag) + rate
    !
    ! -- specific yield
    rate = DZERO
    if (this%iconvert(n) /= 0) then
      !
      ! -- secondary storage coefficient
      sc2 = SyCapacity(this%dis%area(n), this%sy(n))
      rho2 = sc2 * tled
      !
      if (this%integratechanges /= 0) then
        ! -- Integration of storage changes (e.g. when using TVS):
        !    separate the old (start of time step) and new (end of time
        !    step) secondary storage capacities
        sc2old = SyCapacity(this%dis%area(n), this%oldsy(n))
        rho2old = sc2old * tled
      else
        ! -- No integration of storage changes: old and new values are
        !    identical => normal MF6 storage formulation
        rho2old = rho2
      end if
      !
      ! -- calculate specific yield storage terms and rate
      call SyTerms(tp, bt, rho2, rho2old, snnew, snold, &
                   aterm, rhsterm, rate)

    end if
    this%strgsy(n) = rate
    !
    ! -- add storage term to flowja
    idiag = this%dis%con%ia(n)
    flowja(idiag) = flowja(idiag) + rate

  end subroutine cq_default_sto

  !> @brief Model budget calculation for package
  !!
  !!  Budget calculation for the STO package components. Components include
  !!  specific storage and specific yield storage.
  !!
  !<
  subroutine sto_bd(this, isuppress_output, model_budget)
    ! -- modules
    use TdisModule, only: delt
    use BudgetModule, only: BudgetType, rate_accumulator
    ! -- dummy variables
    class(GwfStoType) :: this !< GwfStoType object
    integer(I4B), intent(in) :: isuppress_output !< flag to suppress model output
    type(BudgetType), intent(inout) :: model_budget !< model budget object
    ! -- local variables
    integer(I4B) :: i
    real(DP) :: rin
    real(DP) :: rout
    !
    ! -- Add external storage rates to model budget
    do i = 1, MAX_EXT_STO_FORMS
      if (this%sto_formulations(i)%is_active) then
        call this%sto_formulations(i)%form%bd(isuppress_output, model_budget)
      end if
    end do
    !
    ! -- Add confined storage rates to model budget
    call rate_accumulator(this%strgss, rin, rout)
    call model_budget%addentry(rin, rout, delt, budtxt(1), &
                               isuppress_output, '         STORAGE')
    !
    ! -- Add unconfined storage rates to model budget (TODO_UZR: extension as a separate entry?)
    if (this%iusesy == 1) then
      call rate_accumulator(this%strgsy, rin, rout)
      call model_budget%addentry(rin, rout, delt, budtxt(2), &
                                 isuppress_output, '         STORAGE')
    end if
  end subroutine sto_bd

  !> @brief Save model flows for package
  !!
  !!  Save cell-by-cell budget terms for the STO package.
  !!
  !<
  subroutine sto_save_model_flows(this, icbcfl, icbcun)
    ! -- dummy variables
    class(GwfStoType) :: this !< GwfStoType object
    integer(I4B), intent(in) :: icbcfl !< flag to output budget data
    integer(I4B), intent(in) :: icbcun !< cell-by-cell file unit number
    ! -- local variables
    integer(I4B) :: iform
    integer(I4B) :: ibinun
    integer(I4B) :: iprint, nvaluesp, nwidthp
    character(len=1) :: cdatafmp = ' ', editdesc = ' '
    real(DP) :: dinact
    !
    ! -- Set unit number for binary output
    if (this%ipakcb < 0) then
      ibinun = icbcun
    elseif (this%ipakcb == 0) then
      ibinun = 0
    else
      ibinun = this%ipakcb
    end if
    if (icbcfl == 0) ibinun = 0
    !
    ! -- Record the storage rates if requested
    if (ibinun /= 0) then
      iprint = 0
      dinact = DZERO
      !
      ! -- external formulations first
      do iform = 1, MAX_EXT_STO_FORMS
        if (this%sto_formulations(iform)%is_active) then
          call this%sto_formulations(iform)%form%save_flows(iprint, ibinun)
        end if
      end do
      !
      ! -- storage(ss)
      call this%dis%record_array(this%strgss, this%iout, iprint, -ibinun, &
                                 budtxt(1), cdatafmp, nvaluesp, &
                                 nwidthp, editdesc, dinact)
      !
      ! -- storage(sy)
      if (this%iusesy == 1) then
        call this%dis%record_array(this%strgsy, this%iout, iprint, -ibinun, &
                                   budtxt(2), cdatafmp, nvaluesp, &
                                   nwidthp, editdesc, dinact)
      end if
    end if
  end subroutine sto_save_model_flows

  !> @brief Deallocate package memory
  !!
  !!  Deallocate STO package scalars and arrays.
  !!
  !<
  subroutine sto_da(this)
    ! -- modules
    use MemoryManagerModule, only: mem_deallocate
    ! -- dummy variables
    class(GwfStoType) :: this !< GwfStoType object
    !
    ! -- TVS
    if (this%intvs /= 0) then
      call this%tvs%da()
      deallocate (this%tvs)
    end if
    !
    ! -- Deallocate arrays if package is active
    if (this%inunit > 0) then
      call mem_deallocate(this%iconvert)
      call mem_deallocate(this%ss)
      call mem_deallocate(this%sy)
      call mem_deallocate(this%strgss)
      call mem_deallocate(this%strgsy)
      call mem_deallocate(this%iformulation)
      !
      ! -- deallocate the default storage formulation
      if (associated(this%default_form)) then
        deallocate (this%default_form)
        this%default_form => null()
      end if
      !
      ! -- deallocate TVS arrays
      if (associated(this%oldss)) then
        call mem_deallocate(this%oldss)
      end if
      if (associated(this%oldsy)) then
        call mem_deallocate(this%oldsy)
      end if
      !
      ! -- nullify input context pointers
      nullify (this%iper)
      nullify (this%storage)
    end if
    !
    ! -- Deallocate scalars
    call mem_deallocate(this%istor_coef)
    call mem_deallocate(this%iconf_ss)
    call mem_deallocate(this%iorig_ss)
    call mem_deallocate(this%iusesy)
    call mem_deallocate(this%satomega)
    call mem_deallocate(this%integratechanges)
    call mem_deallocate(this%intvs)
    !
    ! -- deallocate parent
    call this%NumericalPackageType%da()
  end subroutine sto_da

  !> @brief Allocate scalars
  !!
  !! Allocate and initialize scalars for the STO package. The base numerical
  !! package allocate scalars method is also called.
  !!
  !<
  subroutine allocate_scalars(this)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate
    ! -- dummy variables
    class(GwfStoType) :: this !< GwfStoType object
    !
    ! -- allocate scalars in NumericalPackageType
    call this%NumericalPackageType%allocate_scalars()
    !
    ! -- allocate scalars
    call mem_allocate(this%istor_coef, 'ISTOR_COEF', this%memoryPath)
    call mem_allocate(this%iconf_ss, 'ICONF_SS', this%memoryPath)
    call mem_allocate(this%iorig_ss, 'IORIG_SS', this%memoryPath)
    call mem_allocate(this%iusesy, 'IUSESY', this%memoryPath)
    call mem_allocate(this%satomega, 'SATOMEGA', this%memoryPath)
    call mem_allocate(this%integratechanges, 'INTEGRATECHANGES', &
                      this%memoryPath)
    call mem_allocate(this%intvs, 'INTVS', this%memoryPath)
    !
    ! -- initialize scalars
    this%istor_coef = 0
    this%iconf_ss = 0
    this%iorig_ss = 0
    this%iusesy = 0
    this%satomega = DZERO
    this%integratechanges = 0
    this%intvs = 0
  end subroutine allocate_scalars

  !> @brief Allocate package arrays
  !!
  !!  Allocate and initialize STO package arrays.
  !!
  !<
  subroutine allocate_arrays(this, nodes)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate, mem_setptr
    ! -- dummy variables
    class(GwfStoType), target :: this !< GwfStoType object
    integer(I4B), intent(in) :: nodes !< active model nodes
    ! -- local variables
    integer(I4B) :: n
    !
    ! -- Allocate arrays
    call mem_allocate(this%iconvert, nodes, 'ICONVERT', this%memoryPath)
    call mem_allocate(this%ss, nodes, 'SS', this%memoryPath)
    call mem_allocate(this%sy, nodes, 'SY', this%memoryPath)
    call mem_allocate(this%strgss, nodes, 'STRGSS', this%memoryPath)
    call mem_allocate(this%strgsy, nodes, 'STRGSY', this%memoryPath)
    call mem_allocate(this%iformulation, nodes, 'IFORM', this%memoryPath)
    !
    ! -- set input context pointers
    if (this%inunit > 0) then
      call mem_setptr(this%iper, 'IPER', this%input_mempath)
      call mem_setptr(this%storage, 'STORAGE', this%input_mempath)
    end if
    !
    ! -- Initialize arrays
    this%iss = 0
    do n = 1, nodes
      this%iconvert(n) = 1
      this%ss(n) = DZERO
      this%sy(n) = DZERO
      this%strgss(n) = DZERO
      this%strgsy(n) = DZERO
      if (this%integratechanges /= 0) then
        this%oldss(n) = DZERO
        if (this%iusesy /= 0) then
          this%oldsy(n) = DZERO
        end if
      end if

      this%iformulation(n) = DEFAULT_STORAGE
    end do
    !
    ! -- create the default storage formulation and point it at this package
    allocate (DefaultStorageFormulationType :: this%default_form)
    select type (form => this%default_form)
    type is (DefaultStorageFormulationType)
      form%sto => this
    end select
  end subroutine allocate_arrays

  !> @brief Source input options for package
  !!
  !!  Source options block parameters for STO package.
  !!
  !<
  subroutine source_options(this)
    ! -- modules
    use ConstantsModule, only: LENMEMPATH
    use MemoryManagerModule, only: mem_setptr, get_isize
    use MemoryManagerExtModule, only: mem_set_value
    use CharacterStringModule, only: CharacterStringType
    use SourceCommonModule, only: filein_fname
    use GwfStoInputModule, only: GwfStoParamFoundType
    ! -- dummy variables
    class(GwfStoType) :: this !< GwfStoType object
    ! -- local variables
    type(GwfStoParamFoundType) :: found
    type(CharacterStringType), dimension(:), pointer, contiguous :: tvs6_mempaths
    character(len=LINELENGTH) :: tvs6_filename
    character(len=LENMEMPATH) :: tvs6_mempath
    !
    ! -- source package input
    call mem_set_value(this%ipakcb, 'IPAKCB', this%input_mempath, found%ipakcb)
    call mem_set_value(this%istor_coef, 'ISTOR_COEF', this%input_mempath, &
                       found%istor_coef)
    call mem_set_value(this%iconf_ss, 'SS_CONFINED_ONLY', this%input_mempath, &
                       found%ss_confined_only)
    call mem_set_value(this%iorig_ss, 'IORIG_SS', this%input_mempath, &
                       found%iorig_ss)
    call mem_set_value(this%iconf_ss, 'ICONF_SS', this%input_mempath, &
                       found%iconf_ss)
    !
    if (found%ipakcb) then
      this%ipakcb = -1
    end if
    !
    if (found%ss_confined_only) then
      this%iorig_ss = 0
    end if
    !
    ! -- TVS6 subpackage
    if (filein_fname(tvs6_filename, 'TVS6_FILENAME', &
                     this%input_mempath, this%input_fname)) then
      call mem_setptr(tvs6_mempaths, 'TVS6_MEMPATH', this%input_mempath)
      tvs6_mempath = tvs6_mempaths(1)
      this%intvs = 1 ! tvs active
      call tvs_cr(this%tvs, this%name_model, tvs6_mempath, this%intvs, this%iout)
    end if
    !
    if (found%iconf_ss) then
      this%iorig_ss = 0
    end if
    !
    ! -- log found options
    call this%log_options(found)
    !
    ! -- set omega value used for saturation calculations
    if (this%inewton > 0) then
      this%satomega = DEM6
    end if
  end subroutine source_options

  !> @brief Log found options for package
  !!
  !!  Log options block for STO package.
  !!
  !<
  subroutine log_options(this, found)
    ! -- modules
    use MemoryManagerExtModule, only: mem_set_value
    use GwfStoInputModule, only: GwfStoParamFoundType
    ! -- dummy variables
    class(GwfStoType) :: this !< GwfStoType object
    type(GwfStoParamFoundType), intent(in) :: found
    ! -- local variables
    ! -- formats
    character(len=*), parameter :: fmtisvflow = &
      "(4x,'CELL-BY-CELL FLOW INFORMATION WILL BE SAVED TO BINARY FILE &
      &WHENEVER ICBCFL IS NOT ZERO.')"
    character(len=*), parameter :: fmtflow = &
      &"(4x, 'FLOWS WILL BE SAVED TO FILE: ', a, /4x, 'OPENED ON UNIT: ', I7)"
    character(len=*), parameter :: fmtorigss = &
      "(4X,'ORIGINAL_SPECIFIC_STORAGE OPTION:',/, &
      &1X,'The original specific storage formulation will be used')"
    character(len=*), parameter :: fmtstoc = &
      "(4X,'STORAGECOEFFICIENT OPTION:',/, &
      &1X,'Read storage coefficient rather than specific storage')"
    character(len=*), parameter :: fmtconfss = &
      "(4X,'SS_CONFINED_ONLY OPTION:',/, &
      &1X,'Specific storage changes only occur under confined conditions')"
    !
    write (this%iout, '(1x,a)') 'PROCESSING STORAGE OPTIONS'
    !
    if (found%ipakcb) then
      write (this%iout, fmtisvflow)
    end if
    !
    if (found%istor_coef) then
      write (this%iout, fmtstoc)
    end if
    !
    if (found%ss_confined_only) then
      write (this%iout, fmtconfss)
    end if
    !
    if (found%iorig_ss) then
      write (this%iout, fmtorigss)
    end if
    !
    if (found%iconf_ss) then
      write (this%iout, fmtconfss)
    end if
    !
    write (this%iout, '(1x,a)') 'END OF STORAGE OPTIONS'
  end subroutine log_options

  !> @brief Source input data for package
  !!
  !!  Source griddata block parameters for STO package.
  !!
  !<
  subroutine source_data(this)
    ! -- modules
    use MemoryManagerExtModule, only: mem_set_value
    use GwfStoInputModule, only: GwfStoParamFoundType
    ! -- dummy variables
    class(GwfStotype) :: this !< GwfStoType object
    ! -- local variables
    character(len=LINELENGTH) :: cellstr
    logical(LGP) :: isconv
    character(len=24), dimension(4) :: aname
    integer(I4B) :: n
    integer(I4B), dimension(:), pointer, contiguous :: map
    type(GwfStoParamFoundType) :: found
    !
    ! -- initialize data
    data aname(1)/'                ICONVERT'/
    data aname(2)/'        SPECIFIC STORAGE'/
    data aname(3)/'          SPECIFIC YIELD'/
    !
    ! -- set map to reduce data input arrays
    map => null()
    if (this%dis%nodes < this%dis%nodesuser) map => this%dis%nodeuser
    !
    ! -- copy data from input context
    call mem_set_value(this%iconvert, 'ICONVERT', this%input_mempath, map, &
                       found%iconvert)
    call mem_set_value(this%ss, 'SS', this%input_mempath, map, found%ss)
    call mem_set_value(this%sy, 'SY', this%input_mempath, map, found%sy)
    !
    ! -- Check for ICONVERT
    if (found%iconvert) then
      isconv = .false.
      do n = 1, this%dis%nodes
        if (this%iconvert(n) /= 0) then
          isconv = .true.
          this%iusesy = 1
          exit
        end if
      end do
    else
      write (errmsg, '(a, a, a)') 'Error in GRIDDATA block: ', &
        trim(adjustl(aname(1))), ' not found.'
      call store_error(errmsg)
    end if
    !
    ! -- Check for SS
    if (found%ss) then
      ! no-op
    else
      write (errmsg, '(a, a, a)') 'Error in GRIDDATA block: ', &
        trim(adjustl(aname(2))), ' not found.'
      call store_error(errmsg)
    end if
    !
    ! -- Check for SY
    if (found%sy) then
      ! no-op
    else
      if (isconv) then
        write (errmsg, '(a, a, a)') 'Error in GRIDDATA block: ', &
          trim(adjustl(aname(3))), ' not found.'
        call store_error(errmsg)
      end if
    end if
    !
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if
    !
    ! -- Check SS and SY for negative values
    do n = 1, this%dis%nodes
      if (this%ss(n) < DZERO) then
        call this%dis%noder_to_string(n, cellstr)
        write (errmsg, '(a,2(1x,a),1x,g0,1x,a)') &
          'Error in SS DATA: SS value in cell', trim(adjustl(cellstr)), &
          'is less than zero (', this%ss(n), ').'
        call store_error(errmsg)
      end if
      if (found%sy) then
        if (this%sy(n) < DZERO) then
          call this%dis%noder_to_string(n, cellstr)
          write (errmsg, '(a,2(1x,a),1x,g0,1x,a)') &
            'Error in SY DATA: SY value in cell', trim(adjustl(cellstr)), &
            'is less than zero (', this%sy(n), ').'
          call store_error(errmsg)
        end if
      end if
    end do
  end subroutine source_data

  !> @brief Use the current specific storage and yield of cell n as its old
  !! values, so a cell that was not in the model has no property change
  !<
  subroutine reset_old_ss_sy(this, n)
    class(GwfStoType) :: this !< GwfStoType object
    integer(I4B), intent(in) :: n !< reduced node number
    !
    if (this%integratechanges == 0) return
    if (associated(this%oldss)) this%oldss(n) = this%ss(n)
    if (associated(this%oldsy)) this%oldsy(n) = this%sy(n)
  end subroutine reset_old_ss_sy

  !> @brief Save old storage property values
  !!
  !!  Save ss and sy values from the previous time step for use with storage
  !!  integration when integratechanges is non-zero.
  !!
  !<
  subroutine save_old_ss_sy(this)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate
    ! -- dummy variables
    class(GwfStoType) :: this !< GwfStoType object
    ! -- local variables
    integer(I4B) :: n
    !
    ! -- Allocate TVS arrays if needed
    if (.not. associated(this%oldss)) then
      call mem_allocate(this%oldss, this%dis%nodes, 'OLDSS', this%memoryPath)
    end if
    if (this%iusesy == 1 .and. .not. associated(this%oldsy)) then
      call mem_allocate(this%oldsy, this%dis%nodes, 'OLDSY', this%memoryPath)
    end if
    !
    ! -- Save current specific storage
    do n = 1, this%dis%nodes
      this%oldss(n) = this%ss(n)
    end do
    !
    ! -- Save current specific yield, if used
    if (this%iusesy == 1) then
      do n = 1, this%dis%nodes
        this%oldsy(n) = this%sy(n)
      end do
    end if
  end subroutine save_old_ss_sy

  subroutine add_sto_formulation(this, sto_form, form_id)
    class(GwfStoType), intent(inout) :: this !< this NPF instance
    class(GwfStoFormulationType), pointer :: sto_form !< the alternative storage calculator
    integer(I4B) :: form_id !< the id for the flow formulation

    this%sto_formulations(form_id)%is_active = .true.
    this%sto_formulations(form_id)%form => sto_form

  end subroutine add_sto_formulation

end module GwfStoModule
