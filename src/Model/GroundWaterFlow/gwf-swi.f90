!> @brief Seawater Intrusion (SWI) Package
!!
!! The SWI Package simulates a sharp interface between freshwater and
!! saltwater. It supplies NPF conductance and STO storage formulations that
!! are based on the saturated cell fraction of each fluid zone. The
!! interface elevation (zeta) is computed from the freshwater and saltwater
!! heads. In a single-fluid model the saltwater head is specified; in a
!! two-fluid simulation a SWI-SWI exchange couples a freshwater and a
!! saltwater GWF model.
!<
module GwfSwiModule

  use KindModule, only: DP, I4B, LGP
  use ConstantsModule, only: LINELENGTH, DONE, DZERO, DHALF, LENBUDTXT, &
                             MNORMAL, DHNOFLO, C3D_VERTICAL, C3D_STAGGERED, &
                             DEM6, DEM12, LENMEMPATH, DTWO
  use SimVariablesModule, only: errmsg, warnmsg
  use SimModule, only: store_error, store_error_filename, store_warning
  use NumericalPackageModule, only: NumericalPackageType
  use BaseDisModule, only: DisBaseType
  use GwfNpfModule, only: GwfNpfType
  use GwfStoModule, only: GwfStoType
  use SmoothingModule, only: sQuadraticSaturation, &
                             sQuadraticSaturationDerivative, sSCurve, &
                             sQSaturation, sQSaturationDerivative
  use MemoryManagerModule, only: mem_setptr, mem_allocate, mem_reallocate
  use MemoryHelperModule, only: create_mem_path
  use MatrixBaseModule
  use GwfConductanceUtilsModule, only: hcond, vcond
  use UtlTvgModule, only: UtlTvgType
  use GwfNpfFormulationModule, only: GwfNpfFormulationType, SWI_FLOW
  use GwfStoExtModule, only: GwfStoFormulationType, SWI_STORAGE
  use FlowReductionInterfaceModule, only: FlowReductionType

  implicit none
  private
  public :: GwfSwiType
  public :: swi_cr
  public :: swi_vfactor
  public :: swi_salt_condfrac
  public :: swi_at_minimum

  character(len=LENBUDTXT), dimension(1) :: budtxt = & !< text labels for budget terms
    &['         STORAGE']
  integer(I4B), parameter :: FRESHWATER_ONE_FLUID = 0 !< freshwater model without swi-swi exchange
  integer(I4B), parameter :: FRESHWATER_TWO_FLUID = 1 !< freshwater model with swi-swi exchange
  integer(I4B), parameter :: SALTWATER_TWO_FLUID = 3 !< saltwater model with swi-swi exchange
  real(DP), parameter :: DEFAULT_RELDENSDIFF = 0.025D0 !< default relative density difference, (rhos - rhof) / rhof, for 1000. and 1025.
  real(DP), parameter :: ZONE_MINIMUM_THICKNESS = 1.d-3 !< minimum thickness of saltwater or freshwater zone to avoid numerical issues
  real(DP), parameter :: VRESTRICT_SMOOTH_FRACTION = 1.0d-1 !< fraction of cell thickness over which the two-fluid vertical flow restriction is smoothed
  real(DP), parameter :: PKG_AVAIL_FRACTION = 1.0d-2 !< empty saltwater zone: thickness, as a fraction of the cell, over which a package's saltwater outflow rises from zero to the full rate
  real(DP), parameter :: EMPTY_SMOOTHING = 1.0d-12 !< empty saltwater zone: smoothing of the complementarity condition, as a saltwater head

  type, extends(NumericalPackageType) :: GwfSwiType

    integer(I4B), pointer :: iconfiguration => null() !< 0 is freshwater one fluid, 1 is freshwater two fluid, 3 is saltwater two fluid
    integer(I4B), pointer :: isaltwater => null() !< 0 is freshwater, 1 is saltwater
    integer(I4B), pointer :: izetaout => null() !< unit number for binary zeta output file
    integer(I4B), pointer :: intvg => null() !< flag: a TVG6 file supplies hsalt
    integer(I4B), pointer :: inhsalt => null() !< flag: SALTWATER_HEAD is specified in the OPTIONS block
    integer(I4B), pointer :: inoupstream => null() !< flag: average (do not upstream-weight) the fluid-zone conductance; dev option
    character(len=LENMEMPATH) :: tvg6_mempath = '' !< input memory path of the TVG subpackage
    real(DP), dimension(:), pointer, contiguous :: zeta => null() !< interface elevation from the converged heads
    real(DP), dimension(:), pointer, contiguous :: storage => null() !< calculated swi storage

    ! saltwater zone state switching (saltwater model of a two-fluid Newton run)
    integer(I4B), pointer :: izerozonethk => null() !< flag: zone state switching is active
    integer(I4B), pointer :: ivertnewton => null() !< flag: Newton terms for vertical connections (set by the exchange)
    real(DP), dimension(:), pointer, contiguous :: cempty => null() !< summed saturated conductance of the cell
    real(DP), dimension(:), pointer, contiguous :: cscale => null() !< scale of the empty-zone condition, fixed for the time step (set_scale)
    real(DP) :: tscale = -DONE !< time at which cscale was set
    real(DP) :: dtscale = -DONE !< time-step length at which cscale was set
    integer(I4B) :: nfixed = 0 !< cells whose saltwater head was fixed in the last call of swi_fc_empty
    integer(I4B), pointer :: ifreshoffset => null() !< solution offset of the freshwater model (two-fluid saltwater model)
    integer(I4B), dimension(:), pointer, contiguous :: ifreshpos => null() !< matrix position of the freshwater head of the same cell in a saltwater row (0 until first used)

    ! interface coefficients and heads
    real(DP), pointer :: reldensdiff => null() !< relative density difference, (rhos - rhof) / rhof; user input, default 0.025
    real(DP), pointer :: alphaf => null() !< rhof / (rhos - rhof), derived from reldensdiff, default is 40
    real(DP), pointer :: alphas => null() !< rhos / (rhos - rhof), default is 41
    real(DP), pointer :: hsalt_user => null() !< user specified head of saltwater (zero by default)
    real(DP), dimension(:), pointer, contiguous :: hfresh => null() !< head of freshwater
    real(DP), dimension(:), pointer, contiguous :: hsalt => null() !< head of saltwater
    real(DP), dimension(:), pointer, contiguous :: hfreshold => null() !< old head of freshwater
    real(DP), dimension(:), pointer, contiguous :: hsaltold => null() !< old head of saltwater
    integer(I4B), dimension(:), pointer, contiguous :: ibound => null() !< pointer to model ibound
    integer(I4B), dimension(:), pointer, contiguous :: icelltype => null() !< pointer to NPF cell type (0 confined, otherwise convertible)

    ! pointers for transient simulations
    integer(I4B), pointer :: insto => null() !< pointer to check of storage package is on
    integer(I4B), pointer :: iss => null() !< pointer to gwf steady state flag
    real(DP), dimension(:), pointer, contiguous :: sy => null() !< pointer to storage package specific yield
    real(DP), dimension(:), pointer, contiguous :: oldsy => null() !< pointer to storage package previous specific yield
    real(DP), dimension(:), pointer, contiguous :: oldss => null() !< pointer to storage package previous specific storage

    ! objects
    type(UtlTvgType) :: tvg_reader

    ! SWI flow formulation (replaces the default NPF conductance)
    class(GwfNpfFormulationType), pointer :: npf_form => null()
    ! SWI storage formulation (adds to or replaces the default STO terms;
    ! adds bd/save_flows)
    class(GwfStoFormulationType), pointer :: sto_form => null()
    ! SWI flow-reduction provider (answers stress packages that reduce a
    ! withdrawal, such as WEL AUTO_FLOW_REDUCE, with the fluid-zone factor)
    class(FlowReductionType), pointer :: flowred => null()

  contains

    procedure :: swi_df
    procedure :: swi_ar
    procedure :: swi_ar_bnd
    procedure :: swi_ad
    procedure :: swi_cq
    procedure :: swi_fc
    procedure :: swi_fc_empty
    procedure, private :: set_scale
    procedure :: swi_fc_avail
    procedure :: swi_bd
    procedure :: swi_ot_dv
    procedure :: swi_da
    procedure, private :: check_compatibility
    procedure, private :: check_sy
    procedure, private :: swi_load
    procedure :: allocate_scalars
    procedure, private :: allocate_arrays
    procedure, private :: source_options
    procedure, private :: log_options
    procedure, private :: set_alphas
    procedure :: set_configuration
    procedure :: set_head_pointers
    procedure :: get_zetanew
    procedure :: get_zetasat
    procedure :: get_zetasatold
    procedure :: get_dzetasat
    procedure, private :: update_zeta
    procedure, private :: fresh_pos

  end type GwfSwiType

  !> @brief NPF flow formulation for SWI. Replaces the default NPF connection
  !! conductance with the fluid-zone conductance (freshwater S^f = S^w - S^s, or
  !! saltwater S^s).
  !<
  type, extends(GwfNpfFormulationType) :: SwiNpfFormulationType
    class(GwfSwiType), pointer :: swi => null() !< owning SWI package
    type(GwfNpfType), pointer :: npf => null() !< the model NPF package
  contains
    procedure :: fc => swinpf_fc
    procedure :: fn => swinpf_fn
    procedure :: cq => swinpf_cq
  end type SwiNpfFormulationType

  !> @brief Flow-reduction provider for SWI. Answers a stress package that
  !! reduces a withdrawal (WEL AUTO_FLOW_REDUCE) with the factor for the fluid
  !! zone this model simulates, so the withdrawal is reduced as the zone thins
  !! rather than as the cell empties, in confined cells too. The interface
  !! moves with the head, and the derivative carries that dependence, so the
  !! well flow is consistent with the Newton formulation and needs no lag.
  !<
  type, extends(FlowReductionType) :: SwiFlowReductionType
    class(GwfSwiType), pointer :: swi => null() !< owning SWI package
    type(GwfNpfType), pointer :: npf => null() !< the model NPF package (cell type)
  contains
    procedure :: reduce => swi_reduce
  end type SwiFlowReductionType

  !> @brief STO storage formulation for SWI. In a freshwater model it assembles
  !! the freshwater storage as the water column (S^w, via the STO default) minus
  !! the salt column (S^s); in a saltwater model it supplies the salt-column
  !! storage. fc fills the residual-consistent terms, fn adds the smoothed
  !! interface tangent, and cq/bd/save_flows report the storage and the SWI
  !! storage budget term. Dispatched from sto_fc/fn/cq for every active cell;
  !! swi_ar flags the cells SWI_STORAGE only in a saltwater model, so that the
  !! STO default skips them.
  !<
  type, extends(GwfStoFormulationType) :: SwiStoFormulationType
    class(GwfSwiType), pointer :: swi => null() !< owning SWI package
    type(GwfStoType), pointer :: sto => null() !< the model STO package
  contains
    procedure :: is_active => swisto_is_active
    procedure :: fc => swisto_fc
    procedure :: fn => swisto_fn
    procedure :: cq => swisto_cq
    procedure :: bd => swisto_bd
    procedure :: save_flows => swisto_save_flows
    procedure :: stored_volume => swisto_stored_volume
  end type SwiStoFormulationType

contains

  !> @brief Create a new swi package object
  !<
  subroutine swi_cr(swi, name_model, input_mempath, inunit, iout, dis)
    ! dummy
    type(GwfSwiType), pointer :: swi
    character(len=*), intent(in) :: name_model
    character(len=*), intent(in) :: input_mempath
    integer(I4B), intent(in) :: inunit
    integer(I4B), intent(in) :: iout
    class(DisBaseType), pointer, intent(in) :: dis
    ! formats
    character(len=*), parameter :: fmtswi = &
      "(1x, /1x, 'SWI -- Seawater Intrusion Package, Version 1, 11/10/2026', &
      &' input read from mempath: ', A, //)"
    !
    ! create SWI object
    allocate (swi)
    !
    ! create name and memory path
    call swi%set_names(1, name_model, 'SWI', 'SWI', input_mempath)
    !
    ! allocate scalars
    call swi%allocate_scalars()
    !
    ! set variables
    swi%inunit = inunit
    swi%iout = iout
    !
    ! set pointers
    swi%dis => dis
    !
    ! check if pkg is enabled,
    if (inunit > 0) then
      ! print message identifying pkg
      write (swi%iout, fmtswi) input_mempath
    end if
    !
    ! return
    return
  end subroutine swi_cr

  !> @brief Allocate arrays, load from IDM, and assign head
  !<
  subroutine swi_df(this)
    ! dummy
    class(GwfSwiType), intent(inout) :: this

    ! allocate arrays
    call this%allocate_arrays(this%dis%nodes)

    ! load from IDM
    call this%swi_load()

    ! setup the tvg reader
    if (this%intvg > 0) then
      call this%tvg_reader%initialize(this%dis, this%tvg6_mempath, this%iout, &
                                      this%name_model, 'SWI')
      if (.not. this%tvg_reader%has('SALTWATER_HEAD')) then
        write (errmsg, '(a)') 'TVG Input file does not have SALTWATER_HEAD &
          &variable.  Specify SALTWATER_HEAD as a time varying grid array in &
          &the TVG input file.'
        call store_error(errmsg, terminate=.false.)
        call store_error_filename(this%input_fname)
      end if
    end if

  end subroutine swi_df

  !> @brief Setup pointers
  !<
  subroutine swi_ar(this, ibound, npf, sto)
    ! dummy
    class(GwfSwiType), target, intent(inout) :: this
    integer(I4B), dimension(:), pointer, contiguous :: ibound !< model ibound
    type(GwfNpfType), pointer, intent(inout) :: npf !< model NPF package
    type(GwfStoType), pointer, intent(inout) :: sto !< model STO package
    ! local
    integer(I4B) :: n
    integer(I4B) :: ipos
    type(SwiNpfFormulationType), pointer :: npf_form
    type(SwiStoFormulationType), pointer :: sto_form
    type(SwiFlowReductionType), pointer :: flowred

    ! set pointer to ibound
    this%ibound => ibound

    ! set pointer to the NPF cell type, used to place the saved zeta in a
    ! convertible cell at or below the water table
    this%icelltype => npf%icelltype

    ! stop if the model uses a package the SWI formulation does not support
    call this%check_compatibility(npf)

    ! set pointer to gwf steady state flag
    call mem_setptr(this%insto, 'INSTO', &
                    create_mem_path(this%name_model))
    call mem_setptr(this%iss, 'ISS', &
                    create_mem_path(this%name_model))
    if (this%insto > 0) then
      call mem_setptr(this%sy, 'SY', &
                      create_mem_path(this%name_model, 'STO'))
    end if

    ! Use this model's head as the freshwater head. In a two-fluid
    ! simulation the SWI-SWI Exchange, which is read after the models, sets
    ! the head pointers of both models (set_head_pointers).
    if (.not. associated(this%hfresh)) then
      call mem_setptr(this%hfresh, 'X', &
                      create_mem_path(this%name_model))
    end if
    if (.not. associated(this%hfreshold)) then
      call mem_setptr(this%hfreshold, 'XOLD', &
                      create_mem_path(this%name_model))
    end if

    ! the saltwater head is simulated in a two-fluid model, so it cannot also
    ! be supplied through TVG
    if (this%intvg > 0 .and. this%iconfiguration /= FRESHWATER_ONE_FLUID) then
      call store_error('A TVG file supplies SALTWATER_HEAD, but the model is &
                       &part of a two-fluid (SWI-SWI) simulation, in which the &
                       &saltwater head is simulated. Remove the TVG file.', &
                       terminate=.false.)
      call store_error_filename(this%input_fname)
    end if
    if (this%inhsalt > 0 .and. this%iconfiguration /= FRESHWATER_ONE_FLUID) then
      call store_error('The SALTWATER_HEAD option is specified, but the model &
                       &is part of a two-fluid (SWI-SWI) simulation, in which &
                       &the saltwater head is simulated. Remove the &
                       &SALTWATER_HEAD option.', terminate=.false.)
      call store_error_filename(this%input_fname)
    end if

    ! If this is a single-fluid freshwater model
    ! then memory needs to be allocated for hsalt
    if (this%iconfiguration == FRESHWATER_ONE_FLUID) then

      ! allocate saltwater head array
      call mem_allocate(this%hsalt, size(this%hfresh), 'HSALT', this%memoryPath)
      do n = 1, size(this%hsalt)
        this%hsalt(n) = this%hsalt_user
      end do

      ! allocate old saltwater head array
      call mem_allocate(this%hsaltold, size(this%hfresh), 'HSALTOLD', &
                        this%memoryPath)
      do n = 1, size(this%hsaltold)
        this%hsaltold(n) = this%hsalt_user
      end do
    end if

    ! register the SWI NPF flow formulation and flag ALL of its connections
    ! (horizontal and vertical) so NPF dispatches them to the SWI formulation;
    ! formulation applies the fluid-zone conductance for horizontal connections
    ! and the buoyancy-restricted conductance for vertical connections
    allocate (npf_form)
    npf_form%swi => this
    npf_form%npf => npf
    this%npf_form => npf_form
    call npf%add_flow_formulation(this%npf_form, SWI_FLOW)
    do n = 1, npf%dis%nodes
      do ipos = npf%dis%con%ia(n) + 1, npf%dis%con%ia(n + 1) - 1
        npf%iformulation(ipos) = SWI_FLOW
      end do
    end do

    ! empty saltwater zones (ZERO_ZONE_THICKNESS option of the SWI-SWI Exchange): a
    ! cell whose saltwater zone is empty has no saltwater mass balance, so its
    ! row is replaced by the condition that puts the interface at the cell
    ! bottom (swi_fc_empty). The exchange checks the requirements.
    if (this%izerozonethk /= 0) then
      call mem_reallocate(this%cempty, npf%dis%nodes, 'CEMPTY', &
                          this%memoryPath)
      call mem_reallocate(this%cscale, npf%dis%nodes, 'CSCALE', &
                          this%memoryPath)
      call mem_reallocate(this%ifreshpos, npf%dis%nodes, 'IFRESHPOS', &
                          this%memoryPath)
      do n = 1, npf%dis%nodes
        this%ifreshpos(n) = 0
        this%cempty(n) = DZERO
        do ipos = npf%dis%con%ia(n) + 1, npf%dis%con%ia(n + 1) - 1
          this%cempty(n) = this%cempty(n) + &
                           npf%condsat(npf%dis%con%jas(ipos))
        end do
        this%cempty(n) = max(this%cempty(n), DEM6)
      end do
    end if

    ! the flow-reduction provider; the model hands it to the stress packages
    allocate (flowred)
    flowred%swi => this
    flowred%npf => npf
    this%flowred => flowred

    ! register the SWI STO storage formulation. Storage formulations compose
    ! additively, so the claim mask is only set where SWI must replace the
    ! standard storage entirely. A freshwater model assembles its storage as
    ! the water column (S^w) minus the salt column (S^s): the default storage
    ! formulation supplies the water column and SWI leaves its cells unclaimed
    ! so that it runs, adding only the salt-column correction. A saltwater
    ! model has no water-column term of its own, so it claims its cells and the
    ! default skips them. The SWI storage budget term is the
    ! interface-movement (fresh<->salt conversion) volume.
    if (this%insto > 0) then
      allocate (sto_form)
      sto_form%swi => this
      sto_form%sto => sto
      this%sto_form => sto_form
      call sto%add_sto_formulation(this%sto_form, SWI_STORAGE)
      if (this%isaltwater == 1) then
        do n = 1, sto%dis%nodes
          sto%iformulation(n) = SWI_STORAGE
        end do
      end if
    end if

  end subroutine swi_ar

  !> @brief Advance
  !<
  subroutine swi_ad(this, irestore)
    use TdisModule, only: kper, kstp
    ! dummy
    class(GwfSwiType), intent(inout) :: this
    integer(I4B), intent(in) :: irestore
    ! local
    integer(I4B) :: n

    if (this%insto > 0) then
      if (this%iss == 0 .and. kstp == 1) call this%check_sy()
    end if

    if (this%iconfiguration == FRESHWATER_ONE_FLUID) then
      if (irestore == 0) then
        ! advance hsaltold
        do n = 1, size(this%hsalt)
          this%hsaltold(n) = this%hsalt(n)
        end do
      else
        ! redoing time step so reset hsalt to hsaltold
        do n = 1, size(this%hsalt)
          this%hsalt(n) = this%hsaltold(n)
        end do
      end if
    end if

    ! the Input Data Model has loaded this period's arrays; copy the
    ! saltwater head into the package's own array
    if (this%intvg > 0) then
      if (this%iconfiguration == FRESHWATER_ONE_FLUID) then
        call this%tvg_reader%fill(this%hsalt, 'SALTWATER_HEAD')
        ! the first saltwater head is the initial condition, so the
        ! starting interface is computed from it rather than from the
        ! scalar SALTWATER_HEAD
        if (kper == 1 .and. kstp == 1) then
          do n = 1, size(this%hsalt)
            this%hsaltold(n) = this%hsalt(n)
          end do
        end if
      end if
    end if

  end subroutine swi_ad

  !> @brief Stop if specific yield was not specified (transient periods)
  !!
  !! The SWI Package uses specific yield (SY) as the drainable porosity for
  !! the interface-movement storage. A moving interface changes the freshwater
  !! and saltwater storage even where the aquifer is confined, so SY is
  !! required in a transient stress period. STO zero-fills SY when it is not
  !! provided, so an all-zero SY means it was not specified.
  !<
  subroutine check_sy(this)
    ! dummy
    class(GwfSwiType), intent(inout) :: this
    !
    if (maxval(this%sy) <= DZERO) then
      write (errmsg, '(a)') &
        'The SWI Package requires that specific yield (SY) be specified in '// &
        'the STO Package for a transient stress period. A moving interface '// &
        'produces a drainable (specific-yield) storage change in both the '// &
        'freshwater and saltwater zones, even where the aquifer is confined.'
      call store_error(errmsg, terminate=.false.)
      call store_error_filename(this%input_fname)
    end if
  end subroutine check_sy

  !> @brief Set up a stress package for SWI, called after the package is
  !! allocated and read.
  !!
  !! A well that reduces its withdrawal (WEL AUTO_FLOW_REDUCE) gets the
  !! reduction factor from SWI, so the reduction follows the fluid zone. With
  !! the ZERO_ZONE_THICKNESS option, a package whose saltwater outflow is
  !! limited by availability cannot use the MOVER option, because the outflow
  !! is limited after the package calculates its flows and the mover would
  !! receive the unlimited flow. The advanced packages cannot be used with
  !! that option, because their own rows are coupled to the saltwater cells.
  !! Otherwise they give a warning, because they are correct only where their
  !! cells hold none of the other fluid.
  !<
  subroutine swi_ar_bnd(this, packobj)
    use BndModule, only: BndType
    use WelModule, only: WelType
    class(GwfSwiType), intent(inout) :: this
    class(BndType), pointer, intent(inout) :: packobj
    !
    select type (p => packobj)
    class is (WelType)
      p%flowred_provider => this%flowred
    end select
    if (this%izerozonethk /= 0 .and. packobj%isadvpak /= 0) then
      call store_error('Package '//trim(packobj%packName)//' is an advanced &
                       &stress package, which cannot be used in the saltwater &
                       &model with the ZERO_ZONE_THICKNESS option of the &
                       &SWI-SWI Exchange.')
      call store_error_filename(packobj%input_fname)
    else if (packobj%isadvpak /= 0) then
      write (warnmsg, '(a)') &
        'Package '//trim(packobj%packName)//' in model '// &
        trim(this%name_model)//' is an advanced stress package, which does '// &
        'not account for the position of the interface calculated by the '// &
        'SWI Package. Its flows are correct only where the connected cells '// &
        'contain none of the other fluid. This is not checked.'
      call store_warning(warnmsg)
    end if
    if (this%izerozonethk /= 0 .and. packobj%imover /= 0) then
      if (swi_avail_applies(packobj)) then
        call store_error('The MOVER option of package '// &
                         trim(packobj%packName)//' cannot be used &
                         &with the ZERO_ZONE_THICKNESS option of the &
                         &SWI-SWI Exchange.')
        call store_error_filename(packobj%input_fname)
      end if
    end if
  end subroutine swi_ar_bnd

  !> @brief Availability of saltwater for a package outflow from cell n, and
  !! its derivatives with respect to the two heads: zero when the saltwater
  !! zone is empty, rising to one over PKG_AVAIL_FRACTION of the cell above
  !! its bottom. In a convertible cell without freshwater the saltwater zone
  !! extends to the saltwater head (see get_zetasat).
  !<
  subroutine swi_avail(this, n, g, dgdhs, dgdhf)
    class(GwfSwiType), intent(in) :: this
    integer(I4B), intent(in) :: n
    real(DP), intent(out) :: g
    real(DP), intent(out) :: dgdhs
    real(DP), intent(out) :: dgdhf
    real(DP) :: bt, band, z, dgdz
    bt = this%dis%bot(n)
    band = PKG_AVAIL_FRACTION * (this%dis%top(n) - bt)
    z = this%get_zetasat(n, this%icelltype(n))
    g = sQuadraticSaturation(bt + band, bt, z)
    dgdz = sQuadraticSaturationDerivative(bt + band, bt, z)
    dgdhs = dgdz * this%get_dzetasat(n, this%icelltype(n))
    dgdhf = -dgdz * this%alphaf
    if (z < this%get_zetanew(n)) dgdhf = DZERO
  end subroutine swi_avail

  !> @brief True if the saltwater outflow of this package should be limited
  !! by saltwater availability: the simple stress packages, except WEL
  !! entries that AUTO_FLOW_REDUCE already reduces. The advanced packages
  !! (MAW, SFR, LAK, UZF) are not allowed with the option (swi_ar_bnd).
  !<
  function swi_avail_applies(packobj) result(applies)
    use BndModule, only: BndType
    use WelModule, only: WelType
    class(BndType), pointer, intent(in) :: packobj
    logical(LGP) :: applies
    applies = (packobj%isadvpak == 0)
    select type (packobj)
    class is (WelType)
      if (packobj%iflowred /= 0) applies = .false.
    end select
  end function swi_avail_applies

  !> @brief Fill the SWI terms that are formed after the model has assembled
  !! every row (saltwater model with the ZERO_ZONE_THICKNESS option): first
  !! the limit on stress-package saltwater outflow, then the complementarity
  !! rows of the saltwater cells.
  !<
  subroutine swi_fc(this, bndlist, matrix_sln, rhs, moffset)
    use ListModule, only: ListType
    class(GwfSwiType), intent(inout) :: this
    type(ListType), intent(inout) :: bndlist
    class(MatrixBaseType), pointer, intent(inout) :: matrix_sln
    real(DP), dimension(:), intent(inout) :: rhs
    integer(I4B), intent(in) :: moffset
    !
    if (this%izerozonethk == 0) return
    call this%swi_fc_avail(bndlist, matrix_sln, rhs, moffset)
    call this%swi_fc_empty(bndlist, matrix_sln, rhs, moffset)
  end subroutine swi_fc

  !> @brief Limit stress-package saltwater outflow from cells whose saltwater
  !! zone is empty or thin (saltwater model tracking empty zones).
  !!
  !! A package's flow into cell n is q = hcof h - rhs. Where q < 0 it is
  !! replaced by g q, with g the saltwater availability of the cell, so a
  !! package cannot draw saltwater the cell does not hold. Inflow is left as
  !! it is, so a package can bring saltwater into an empty cell. The Newton
  !! row includes the derivative of g through the interface, with respect to
  !! the saltwater head and, at the exchange position, the freshwater head.
  !! Called after the packages have filled their terms and before the
  !! empty-zone rows are formed.
  !<
  subroutine swi_fc_avail(this, bndlist, matrix_sln, rhs, moffset)
    use ListModule, only: ListType
    use BndModule, only: BndType, GetBndFromList
    class(GwfSwiType), intent(inout) :: this
    type(ListType), intent(inout) :: bndlist
    class(MatrixBaseType), pointer, intent(inout) :: matrix_sln
    real(DP), dimension(:), intent(inout) :: rhs
    integer(I4B), intent(in) :: moffset
    ! local
    class(BndType), pointer :: packobj
    integer(I4B) :: ip, i, n, irow, ipos
    real(DP) :: q, g, dgdhs, dgdhf, term
    !
    do ip = 1, bndlist%Count()
      packobj => GetBndFromList(bndlist, ip)
      if (.not. swi_avail_applies(packobj)) cycle
      do i = 1, packobj%nbound
        n = packobj%nodelist(i)
        if (n <= 0) cycle
        if (this%ibound(n) <= 0) cycle
        q = packobj%hcof(i) * this%hsalt(n) - packobj%rhs(i)
        if (q >= DZERO) cycle
        call swi_avail(this, n, g, dgdhs, dgdhf)
        irow = moffset + n
        ! -- scale the package's terms by g
        ipos = matrix_sln%get_position_diag(irow)
        call matrix_sln%add_value_pos(ipos, -(DONE - g) * packobj%hcof(i))
        rhs(n) = rhs(n) - (DONE - g) * packobj%rhs(i)
        ! -- Newton: q dg/dhs on the diagonal, q dg/dhf at the exchange
        term = q * dgdhs
        call matrix_sln%add_value_pos(ipos, term)
        rhs(n) = rhs(n) + term * this%hsalt(n)
        term = q * dgdhf
        ipos = this%fresh_pos(matrix_sln, irow, n)
        call matrix_sln%add_value_pos(ipos, term)
        rhs(n) = rhs(n) + term * this%hfresh(n)
      end do
    end do
  end subroutine swi_fc_avail

  !> @brief Report the limited package outflows (see swi_fc_avail): correct
  !! each package's simulated flow and the cell residual held in the flowja
  !! diagonal. Called after csr_diagsum and before the budgets are formed.
  !! The small residual left in cells with no saltwater (it decreases with
  !! the solver closure) is reported in the percent discrepancy.
  !<
  subroutine swi_bd(this, bndlist, flowja)
    use ListModule, only: ListType
    use BndModule, only: BndType, GetBndFromList
    class(GwfSwiType), intent(inout) :: this
    type(ListType), intent(inout) :: bndlist
    real(DP), dimension(:), intent(inout) :: flowja
    ! local
    class(BndType), pointer :: packobj
    integer(I4B) :: ip, i, n
    real(DP) :: q, g, dgdhs, dgdhf, delta
    !
    if (this%izerozonethk == 0) return
    do ip = 1, bndlist%Count()
      packobj => GetBndFromList(bndlist, ip)
      if (.not. swi_avail_applies(packobj)) cycle
      do i = 1, packobj%nbound
        n = packobj%nodelist(i)
        if (n <= 0) cycle
        if (this%ibound(n) <= 0) cycle
        q = packobj%simvals(i)
        if (q >= DZERO) cycle
        call swi_avail(this, n, g, dgdhs, dgdhf)
        delta = (g - DONE) * q
        packobj%simvals(i) = packobj%simvals(i) + delta
        flowja(this%dis%con%ia(n)) = flowja(this%dis%con%ia(n)) + delta
      end do
    end do
  end subroutine swi_bd

  !> @brief Scale c of the empty-zone condition of each cell: the summed
  !! saturated conductance, plus the interface storage coefficient
  !! Sy A alphas / delt in a transient period, plus the head coefficients of
  !! the stress packages in the cell. a = c (hs - hb) then responds to the
  !! saltwater head about as the cell balance does, also where storage or a
  !! boundary dominates the balance (short time steps, low-conductance
  !! layers); with the conductance alone, a cell with a thin zone can be
  !! taken for an empty one and Newton alternates between the two rows. The
  !! scale is set at the first call of each time step (or after the time step
  !! length changes) and held fixed for it, so the Newton row stays exact. The
  !! derivatives of the availability and restriction factors are left out on
  !! purpose: they are large in nearly empty zones and change between
  !! iterations.
  !<
  subroutine set_scale(this, bndlist)
    use ListModule, only: ListType
    use BndModule, only: BndType, GetBndFromList
    use TdisModule, only: totim, delt
    class(GwfSwiType), intent(inout) :: this
    type(ListType), intent(inout) :: bndlist
    ! local
    class(BndType), pointer :: packobj
    integer(I4B) :: ip, i, n
    !
    if (totim == this%tscale .and. delt == this%dtscale) return
    this%tscale = totim
    this%dtscale = delt
    do n = 1, this%dis%nodes
      this%cscale(n) = this%cempty(n)
    end do
    if (this%insto > 0 .and. this%iss == 0) then
      do n = 1, this%dis%nodes
        this%cscale(n) = this%cscale(n) + &
                         this%sy(n) * this%dis%area(n) * this%alphas / delt
      end do
    end if
    do ip = 1, bndlist%Count()
      packobj => GetBndFromList(bndlist, ip)
      do i = 1, packobj%nbound
        n = packobj%nodelist(i)
        if (n <= 0) cycle
        this%cscale(n) = this%cscale(n) + abs(packobj%hcof(i))
      end do
    end do
  end subroutine set_scale

  !> @brief Empty saltwater zones (saltwater model of a two-fluid simulation).
  !!
  !! Called after the model has assembled every row. Each cell satisfies the
  !! complementarity condition a >= 0, b >= 0, a b = 0, written with the
  !! Fischer-Burmeister function phi(a, b) = a + b - sqrt(a**2 + b**2) = 0
  !! and solved by Newton. a = c (hs - hb) is positive when the cell holds
  !! saltwater, where hb is the saltwater head that puts the interface at the
  !! cell bottom and c the scale of the cell (set_scale).
  !! b = -F, where F is the cell balance (net inflow) of the assembled row. A
  !! present zone has b = 0 (the cell balances); an empty zone has a = 0 and
  !! no net saltwater arriving. The Newton row is a blend of the assembled
  !! row and the row of a, weighted by the derivatives of phi, so a zone that
  !! is thin or nearly empty keeps a well-defined row.
  !<
  subroutine swi_fc_empty(this, bndlist, matrix_sln, rhs, moffset)
    use ListModule, only: ListType
    class(GwfSwiType), intent(inout) :: this
    type(ListType), intent(inout) :: bndlist
    class(MatrixBaseType), pointer, intent(inout) :: matrix_sln
    real(DP), dimension(:), intent(inout) :: rhs
    integer(I4B), intent(in) :: moffset
    ! local
    integer(I4B) :: n, irow, ipos, icol, nodes
    real(DP) :: c, hb, a, b, f, ax, hcol, r, wa, wb, phi, val, mu

    !
    call this%set_scale(bndlist)
    this%nfixed = 0
    nodes = this%dis%nodes
    do n = 1, nodes
      if (this%ibound(n) < 1) cycle
      irow = moffset + n
      c = this%cscale(n)
      hb = (this%dis%bot(n) + this%alphaf * this%hfresh(n)) / this%alphas
      a = c * (this%hsalt(n) - hb)
      ! -- assembled row times the current heads, and the cell balance
      ax = DZERO
      do ipos = matrix_sln%get_first_col_pos(irow), &
        matrix_sln%get_last_col_pos(irow)
        icol = matrix_sln%get_column(ipos)
        if (icol > moffset .and. icol <= moffset + nodes) then
          hcol = this%hsalt(icol - moffset)
        else if (icol > this%ifreshoffset .and. &
                 icol <= this%ifreshoffset + nodes) then
          hcol = this%hfresh(icol - this%ifreshoffset)
        else
          call store_error('ZERO_ZONE_THICKNESS: saltwater model '// &
                           trim(this%name_model)//' is coupled to a model &
                           &other than its freshwater model, which the &
                           &option does not support.', terminate=.true.)
        end if
        ax = ax + matrix_sln%get_value_pos(ipos) * hcol
      end do
      f = ax - rhs(n)
      b = -f
      ! -- smoothed: phi = 0 gives a b = mu**2, so an empty zone keeps an
      !    interface within about alphas * EMPTY_SMOOTHING of the cell bottom
      mu = EMPTY_SMOOTHING * c
      r = sqrt(a * a + b * b + DTWO * mu * mu)
      ! -- evaluated without cancellation: where a + b > 0 the direct form
      !    a + b - r subtracts nearly equal numbers, and where a (or b) is
      !    positive so does 1 - a / r (1 - b / r)
      if (a + b > DZERO) then
        phi = DTWO * (a * b - mu * mu) / (a + b + r)
      else
        phi = a + b - r
      end if
      if (a > DZERO) then
        wa = (b * b + DTWO * mu * mu) / (r * (r + a))
      else
        wa = DONE - a / r
      end if
      if (b > DZERO) then
        wb = (a * a + DTWO * mu * mu) / (r * (r + b))
      else
        wb = DONE - b / r
      end if
      ! -- a cell that holds saltwater but has no conductance, storage, or
      !    head-dependent stress at all (every connection closed by empty
      !    neighbors or the vertical restriction) and no net inflow has a zero
      !    row, and the blend below weights the row of a by only about
      !    (mu / a)**2, leaving it nearly singular; no saltwater can enter or
      !    leave, so hold its head. Where saltwater enters (a well injecting
      !    into an empty cell) the weight of a is order one and the blended
      !    row is well defined.
      if (abs(wb * matrix_sln%get_diag_value(irow) - wa * c) <= &
          DEM12 * c) then
        this%nfixed = this%nfixed + 1
        call matrix_sln%zero_row_offdiag(irow)
        call matrix_sln%set_diag_value(irow, -c)
        rhs(n) = -c * this%hsalt(n)
        cycle
      end if
      ! -- Newton row of phi, sign-flipped to keep the model's convention
      !    (negative diagonal): wb * A - wa * da/dx, with
      !    da/dhs = c and da/dhf = -c alphaf / alphas
      do ipos = matrix_sln%get_first_col_pos(irow), &
        matrix_sln%get_last_col_pos(irow)
        val = matrix_sln%get_value_pos(ipos)
        call matrix_sln%set_value_pos(ipos, wb * val)
      end do
      call matrix_sln%add_diag_value(irow, -wa * c)
      ipos = this%fresh_pos(matrix_sln, irow, n)
      val = matrix_sln%get_value_pos(ipos)
      call matrix_sln%set_value_pos(ipos, &
                                    val + wa * c * this%alphaf / this%alphas)
      rhs(n) = wb * ax - wa * (a + c * this%dis%bot(n) / this%alphas) + phi
    end do
  end subroutine swi_fc_empty

  !> @brief Matrix position of the freshwater head of cell n in saltwater row
  !! irow, found on first use and kept (the sparsity pattern is fixed)
  !<
  function fresh_pos(this, matrix_sln, irow, n) result(ipos)
    class(GwfSwiType), intent(inout) :: this
    class(MatrixBaseType), pointer, intent(inout) :: matrix_sln
    integer(I4B), intent(in) :: irow
    integer(I4B), intent(in) :: n
    integer(I4B) :: ipos
    if (this%ifreshpos(n) == 0) then
      this%ifreshpos(n) = matrix_sln%get_position(irow, this%ifreshoffset + n)
    end if
    ipos = this%ifreshpos(n)
  end function fresh_pos

  !> @brief Calculate flows and storages for SWI package and adjust flowja
  !!
  !<
  subroutine swi_cq(this)
    ! dummy variables
    class(GwfSwiType), intent(inout) :: this !< GwfSwiType object
    ! local
    integer(I4B) :: n
    !
    ! Refresh the stored zeta array from the converged heads. zeta is not used by
    ! the solve (it is computed on the fly via get_zetanew wherever needed); the
    ! stored array is a derived quantity kept current here -- once per time step,
    ! post-convergence, before the budget/output phases -- so it can be written to
    ! the zeta output file (swi_ot_dv) and inspected by API/BMI users.
    call this%update_zeta()
    !
    ! The STO Package skips the storage formulations in a steady-state period,
    ! so clear the SWI storage term rather than report the last transient one.
    if (this%insto > 0) then
      if (this%iss == 1) then
        do n = 1, size(this%storage)
          this%storage(n) = DZERO
        end do
      end if
    end if
    !
    ! Intercell freshwater/saltwater flows (FLOW-JA-FACE) are assembled by the SWI
    ! NPF formulation (swinpf_cq, dispatched from npf_cq), consistent with the
    ! matrix fill in swinpf_fc; storage flows by the SWI STO formulation
    ! (swisto_cq). Both horizontal and vertical connections are handled: swinpf_cq
    ! shares swinpf_condf with swinpf_fc, which routes vertical connections to the
    ! buoyancy-restricted conductance.
  end subroutine swi_cq

  !> @brief Save zeta array to binary file
  !<
  subroutine swi_ot_dv(this, idvfl)
    ! dummy
    class(GwfSwiType), intent(inout) :: this
    integer(I4B), intent(in) :: idvfl
    ! local
    character(len=1) :: cdatafmp = ' ', editdesc = ' '
    integer(I4B) :: ibinun
    integer(I4B) :: iprint
    integer(I4B) :: nvaluesp
    integer(I4B) :: nwidthp
    real(DP) :: dinact
    !
    ! report the cells whose saltwater head was fixed in the final iteration
    ! (swi_fc_empty): they hold saltwater but have no conductance, storage,
    ! or stress, and receive no saltwater
    if (this%izerozonethk /= 0 .and. this%nfixed > 0) then
      write (this%iout, '(/,1x,a,i0,a)') 'ZERO_ZONE_THICKNESS: the saltwater &
        &head was fixed in ', this%nfixed, ' cell(s) that hold saltwater but &
        &have no conductance, storage, or stress, and receive no saltwater.'
    end if
    !
    ! Set unit number for zeta output
    if (this%izetaout /= 0) then
      ibinun = 1
    else
      ibinun = 0
    end if
    if (idvfl == 0) ibinun = 0
    !
    ! save zeta array
    if (ibinun /= 0) then
      iprint = 0
      dinact = DHNOFLO
      !
      ! write zeta to binary file
      if (this%izetaout /= 0) then
        ibinun = this%izetaout
        call this%dis%record_array(this%zeta, this%iout, iprint, ibinun, &
                                   '            ZETA', cdatafmp, nvaluesp, &
                                   nwidthp, editdesc, dinact)
      end if
    end if
    !
    ! Return
    return
  end subroutine swi_ot_dv

  !> @brief Deallocate
  !<
  subroutine swi_da(this)
    ! modules
    use MemoryManagerModule, only: mem_deallocate
    use MemoryManagerExtModule, only: memorystore_remove
    use SimVariablesModule, only: idm_context
    ! dummy
    class(GwfSwiType), intent(inout) :: this

    ! deallocate IDM memory
    call memorystore_remove(this%name_model, 'SWI', idm_context)

    if (this%intvg > 0) then
      call this%tvg_reader%tvg_da()
    end if

    ! deallocate arrays
    call mem_deallocate(this%zeta)
    call mem_deallocate(this%storage)
    call mem_deallocate(this%cempty)
    call mem_deallocate(this%cscale)
    call mem_deallocate(this%ifreshpos)

    if (this%iconfiguration == FRESHWATER_ONE_FLUID) then
      call mem_deallocate(this%hsalt)
      call mem_deallocate(this%hsaltold)
    end if

    ! deallocate scalars
    call mem_deallocate(this%iconfiguration)
    call mem_deallocate(this%isaltwater)
    call mem_deallocate(this%izetaout)
    call mem_deallocate(this%intvg)
    call mem_deallocate(this%inhsalt)
    call mem_deallocate(this%inoupstream)
    call mem_deallocate(this%izerozonethk)
    call mem_deallocate(this%ivertnewton)
    call mem_deallocate(this%ifreshoffset)
    call mem_deallocate(this%reldensdiff)
    call mem_deallocate(this%alphaf)
    call mem_deallocate(this%alphas)
    call mem_deallocate(this%hsalt_user)

    ! deallocate parent
    call this%NumericalPackageType%da()

    ! the flow and storage formulation objects; NPF and STO keep pointers to
    ! them only, so they are freed here
    if (associated(this%npf_form)) then
      deallocate (this%npf_form)
      nullify (this%npf_form)
    end if
    if (associated(this%sto_form)) then
      deallocate (this%sto_form)
      nullify (this%sto_form)
    end if

    ! the flow-reduction provider
    if (associated(this%flowred)) then
      deallocate (this%flowred)
      nullify (this%flowred)
    end if

    ! nullify pointers
    nullify (this%hfresh)
    nullify (this%icelltype)
    nullify (this%hsalt)
    nullify (this%hfreshold)
    nullify (this%hsaltold)
    nullify (this%oldss)
    nullify (this%oldsy)

  end subroutine swi_da

  !> @brief Store an error for each model package the SWI formulation
  !! does not support.
  !!
  !! XT3D replaces the NPF conductance terms, so the SWI fluid-zone
  !! conductance would be dropped. GNC and HFB adjust the standard NPF
  !! conductance, and BUY and VSC change the density and viscosity terms
  !! that SWI already represents with its own formulation.
  !<
  subroutine check_compatibility(this, npf)
    ! dummy
    class(GwfSwiType), intent(inout) :: this
    type(GwfNpfType), pointer, intent(in) :: npf
    ! local
    integer(I4B), pointer :: inpkg => null()
    character(len=4), dimension(5) :: pkgs = ['GNC ', 'HFB ', 'BUY ', 'VSC ', &
                                              'CSUB']
    integer(I4B) :: i
    logical(LGP) :: found
    !
    found = .false.
    if (npf%ixt3d /= 0) then
      found = .true.
      call store_error('The SWI Package cannot be used with XT3D in the '// &
                       'NPF Package.', terminate=.false.)
    end if
    if (npf%ihighcellsat /= 0) then
      found = .true.
      call store_error('The SWI Package cannot be used with the '// &
                       'HIGHEST_CELL_SATURATION option of the NPF '// &
                       'Package.', terminate=.false.)
    end if
    do i = 1, size(pkgs)
      call mem_setptr(inpkg, 'IN'//trim(pkgs(i)), &
                      create_mem_path(this%name_model))
      if (inpkg > 0) then
        found = .true.
        call store_error('The SWI Package cannot be used with the '// &
                         trim(pkgs(i))//' Package.', terminate=.false.)
      end if
    end do
    ! -- vertical-conductance options the SWI formulation does not apply:
    !    PERCHED in any mode (SWI computes the vertical faces itself), and
    !    VARIABLECV and DEWATERED in two-fluid mode, where the vertical
    !    conductance is the saturated conductance times the buoyancy restriction
    if (npf%iperched /= 0) then
      found = .true.
      call store_error('The SWI Package cannot be used with the PERCHED '// &
                       'option of the NPF Package.', terminate=.false.)
    end if
    if (this%iconfiguration /= FRESHWATER_ONE_FLUID) then
      if (npf%ivarcv /= 0) then
        found = .true.
        call store_error('In a two-fluid (SWI-SWI) simulation, the SWI '// &
                         'Package cannot be used with the VARIABLECV '// &
                         'option of the NPF Package.', terminate=.false.)
      end if
    end if
    if (found) call store_error_filename(this%input_fname)
  end subroutine check_compatibility

  !> @brief Load data from IDM into package
  !<
  subroutine swi_load(this)
    ! dummy
    class(GwfSwiType), intent(inout) :: this

    call this%source_options()

  end subroutine swi_load

  !> @brief Allocate scalars
  !!
  !! Allocate and initialize scalars for the SWI package. The base model
  !! allocate scalars method is also called.
  !<
  subroutine allocate_scalars(this)
    ! dummy
    class(GwfSwiType) :: this

    ! allocate scalars in NumericalPackageType
    call this%NumericalPackageType%allocate_scalars()

    ! Allocate scalars
    call mem_allocate(this%iconfiguration, 'ICONFIGURATION', this%memoryPath)
    call mem_allocate(this%isaltwater, 'ISALTWATER', this%memoryPath)
    call mem_allocate(this%izetaout, 'IZETAOUT', this%memoryPath)
    call mem_allocate(this%intvg, 'INTVG', this%memoryPath)
    call mem_allocate(this%inhsalt, 'INHSALT', this%memoryPath)
    call mem_allocate(this%inoupstream, 'INOUPSTREAM', this%memoryPath)
    call mem_allocate(this%izerozonethk, 'IZEROZONETHK', this%memoryPath)
    call mem_allocate(this%ivertnewton, 'IVERTNEWTON', this%memoryPath)
    call mem_allocate(this%ifreshoffset, 'IFRESHOFFSET', this%memoryPath)
    call mem_allocate(this%alphaf, 'ALPHAF', this%memoryPath)
    call mem_allocate(this%alphas, 'ALPHAS', this%memoryPath)
    call mem_allocate(this%reldensdiff, 'RELDENSDIFF', this%memoryPath)
    call mem_allocate(this%hsalt_user, 'HSALT_USER', this%memoryPath)

    ! Initialize value
    this%izetaout = 0
    this%intvg = 0
    this%inhsalt = 0
    this%inoupstream = 0
    this%izerozonethk = 0
    this%ivertnewton = 0
    this%ifreshoffset = 0
    this%reldensdiff = DEFAULT_RELDENSDIFF
    call this%set_alphas()
    this%hsalt_user = DZERO

    ! initialize iconfiguration and isaltwater
    call this%set_configuration("FRESHWATER_ONE_FLUID")

  end subroutine allocate_scalars

  !> @brief Allocate arrays
  !<
  subroutine allocate_arrays(this, nodes)
    ! dummy
    class(GwfSwiType), intent(inout) :: this
    integer(I4B), intent(in) :: nodes
    ! local
    integer(I4B) :: n

    ! Allocate
    call mem_allocate(this%zeta, nodes, 'ZETA', this%memoryPath)
    call mem_allocate(this%storage, nodes, 'STORAGE', this%memoryPath)
    ! empty-zone arrays: sized in swi_ar if the exchange turns the option on
    call mem_allocate(this%cempty, 0, 'CEMPTY', this%memoryPath)
    call mem_allocate(this%cscale, 0, 'CSCALE', this%memoryPath)
    call mem_allocate(this%ifreshpos, 0, 'IFRESHPOS', this%memoryPath)

    ! initialize
    do n = 1, nodes
      this%zeta(n) = DZERO
      this%storage(n) = DZERO
    end do

  end subroutine allocate_arrays

  !> @brief Update simulation options from input mempath
  !<
  subroutine source_options(this)
    ! modules
    use SourceCommonModule, only: filein_fname
    use OpenSpecModule, only: access, form
    use InputOutputModule, only: getunit, openfile
    use MemoryManagerExtModule, only: mem_set_value
    use CharacterStringModule, only: CharacterStringType
    use GwfSwiInputModule, only: GwfSwiParamFoundType
    ! dummy
    class(GwfSwiType), intent(inout) :: this
    character(len=LINELENGTH) :: zeta_fname
    character(len=LINELENGTH) :: tvg_fname
    type(CharacterStringType), dimension(:), pointer, contiguous :: tvg6_mempaths
    ! locals
    type(GwfSwiParamFoundType) :: found

    ! update defaults with idm sourced values
    zeta_fname = ''
    call mem_set_value(zeta_fname, 'ZETAFILE', this%input_mempath, &
                       found%zetafile)
    call mem_set_value(this%hsalt_user, 'HSALT_USER', this%input_mempath, &
                       found%hsalt_user)
    if (found%hsalt_user) this%inhsalt = 1
    call mem_set_value(this%reldensdiff, 'RELDENSDIFF', this%input_mempath, &
                       found%reldensdiff)
    call mem_set_value(this%inoupstream, 'INOUPSTREAM', this%input_mempath, &
                       found%inoupstream)

    ! the interface coefficients follow from the relative density difference
    if (found%reldensdiff) then
      if (this%reldensdiff <= DZERO) then
        write (errmsg, '(a,G0,a)') &
          'RELATIVE_DENSITY_DIFFERENCE must be greater than zero. Value &
          &specified is ', this%reldensdiff, '.'
        call store_error(errmsg, terminate=.false.)
        call store_error_filename(this%input_fname)
      end if
      call this%set_alphas()
    end if

    ! open zeta file
    if (zeta_fname /= '') then
      this%izetaout = getunit()
      call openfile(this%izetaout, this%iout, zeta_fname, 'DATA(BINARY)', &
                    form, access, 'REPLACE', MNORMAL)
      write (this%iout, '(4x,a,a)') &
        'ZETA information will be written to ', trim(zeta_fname)
    end if

    ! TVG6 subpackage. The Input Data Model loads the file and records its
    ! memory path here; the reader is attached to that path in swi_df.
    tvg_fname = ''
    if (filein_fname(tvg_fname, 'TVG6_FILENAME', this%input_mempath, &
                     this%input_fname)) then
      call mem_setptr(tvg6_mempaths, 'TVG6_MEMPATH', this%input_mempath)
      this%tvg6_mempath = tvg6_mempaths(1)
      this%intvg = 1
      write (this%iout, '(4x,a,a)') &
        'Time varying grid array information will be read from ', trim(tvg_fname)
    end if

    ! log options
    if (this%iout > 0) then
      call this%log_options(found)
    end if

  end subroutine source_options

  !> @brief Log options sourced from the input mempath
  !<
  subroutine log_options(this, found)
    ! modules
    use GwfSwiInputModule, only: GwfSwiParamFoundType
    ! dummy
    class(GwfSwiType), intent(inout) :: this
    ! locals
    type(GwfSwiParamFoundType), intent(in) :: found

    write (this%iout, '(1x,a)') 'Setting SWI Options'
    if (found%zetafile) then
      write (this%iout, '(4x,a)') &
        'Zeta will be written to a binary output file.'
    end if
    if (found%hsalt_user) then
      write (this%iout, '(4x,a,G0,a)') &
        'Saltwater head was set to ', this%hsalt_user, '.'
    end if
    if (found%reldensdiff) then
      write (this%iout, '(4x,a,G0,a)') &
        'Relative density difference was set to ', this%reldensdiff, '.'
    end if
    if (found%inoupstream) then
      write (this%iout, '(4x,a)') &
        'Upstream weighting of the fluid-zone conductance is DISABLED &
        &(dev option). The NPF cell-averaging method is used instead and &
        &the flow-term Newton derivatives are omitted.'
    end if
    write (this%iout, '(1x,a,/)') 'End Setting SWI Options'

  end subroutine log_options

  !> @brief Set the interface coefficients from the relative density difference
  !!
  !! alphaf = rhof / (rhos - rhof) = 1 / reldensdiff, and alphas = alphaf + 1.
  !! The two differ by exactly one, so the formulation has a single degree of
  !! freedom and the relative density difference is the only density input
  !! needed. The guard keeps a non-positive user value, which is reported as an
  !! input error, from dividing by zero before the run terminates.
  !<
  subroutine set_alphas(this)
    ! dummy
    class(GwfSwiType), intent(inout) :: this

    if (this%reldensdiff > DZERO) then
      this%alphaf = DONE / this%reldensdiff
      this%alphas = this%alphaf + DONE
    end if

  end subroutine set_alphas

  !> @brief Set this model configuration.
  !! This can be called from an exchange, such as the
  !! SwiSwi exchange, which knows which model/swi package
  !! is the saltwater model.
  !<
  subroutine set_configuration(this, config)
    ! dummy
    class(GwfSwiType), intent(inout) :: this
    character(len=*), intent(in) :: config

    select case (config)
    case ("FRESHWATER_ONE_FLUID")
      this%iconfiguration = FRESHWATER_ONE_FLUID
      this%isaltwater = 0
    case ("FRESHWATER_TWO_FLUID")
      this%iconfiguration = FRESHWATER_TWO_FLUID
      this%isaltwater = 0
    case ("SALTWATER_TWO_FLUID")
      this%iconfiguration = SALTWATER_TWO_FLUID
      this%isaltwater = 1
    end select
  end subroutine set_configuration

  !> @brief Set head pointers
  !! This will likely be called from the SWI-SWI exchange
  !! which has access to both fresh and salt models.
  !<
  subroutine set_head_pointers(this, hfresh, hsalt, hfreshold, hsaltold)
    class(GwfSwiType), intent(inout) :: this
    real(DP), dimension(:), target, intent(in) :: hfresh
    real(DP), dimension(:), target, intent(in) :: hsalt
    real(DP), dimension(:), target, intent(in) :: hfreshold
    real(DP), dimension(:), target, intent(in) :: hsaltold
    this%hfresh => hfresh
    this%hsalt => hsalt
    this%hfreshold => hfreshold
    this%hsaltold => hsaltold
  end subroutine set_head_pointers

  !> @brief Get new value for zeta
  !!
  !! Include hsalt contribution if available and use perturbations if
  !! provided.
  !!
  !<
  function get_zetanew(this, n, eps_fresh, eps_salt) result(zetanew)
    ! dummy
    class(GwfSwiType), intent(in) :: this !< this instance
    integer(I4B), intent(in) :: n !< cell number
    real(DP), optional, intent(in) :: eps_fresh !< perturbation for fresh head
    real(DP), optional, intent(in) :: eps_salt !< perturbation for salt head
    ! return
    real(DP) :: zetanew
    ! locals
    real(DP) :: eps_f
    real(DP) :: eps_s
    ! The head perturbations are used only by the two-fluid exchange when it forms
    ! the numerical cross-derivatives; in single-fluid mode they are never passed
    ! (eps_s stays zero and hsalt holds the prescribed saltwater head), so the
    ! same expression serves both configurations. zeta is the unclamped
    ! Ghyben-Herzberg map -- a vanished fluid zone is handled by the smoothed
    ! saturated cell fraction and by the lower limit that the minimum zone
    ! thickness places on the conductance, not by clamping zeta.
    eps_f = DZERO
    eps_s = DZERO
    if (present(eps_fresh)) eps_f = eps_fresh
    if (present(eps_salt)) eps_s = eps_salt
    zetanew = calc_zeta(this%alphaf, this%hfresh(n) + eps_f, &
                        this%alphas, this%hsalt(n) + eps_s)
  end function get_zetanew

  !> @brief Interface elevation used for the saturated cell fractions
  !!
  !! In a convertible cell the saltwater zone cannot extend above the water
  !! table. Where the freshwater head is at or above the saltwater head the
  !! interface is at or below both heads and is used as is. Where the
  !! saltwater head is above the freshwater head the cell holds no freshwater
  !! and the interface is above both heads; the saltwater zone then extends
  !! to the head of this model: the saltwater head in the saltwater model, so
  !! the saltwater column has a water table at its own head, and the
  !! freshwater head in the freshwater model, so the salt column equals the
  !! water column and the freshwater zone is empty. Both limits meet the
  !! interface where the two heads are equal. Confined cells (iconv = 0) are
  !! saturated to the top and use the interface as is.
  !<
  function get_zetasat(this, n, iconv, eps_fresh, eps_salt) result(zeta)
    class(GwfSwiType), intent(in) :: this !< this instance
    integer(I4B), intent(in) :: n !< cell number
    integer(I4B), intent(in) :: iconv !< 0 confined, otherwise convertible
    real(DP), optional, intent(in) :: eps_fresh !< perturbation for fresh head
    real(DP), optional, intent(in) :: eps_salt !< perturbation for salt head
    real(DP) :: zeta
    ! local
    real(DP) :: eps_f, eps_s
    !
    eps_f = DZERO
    eps_s = DZERO
    if (present(eps_fresh)) eps_f = eps_fresh
    if (present(eps_salt)) eps_s = eps_salt
    zeta = calc_zeta(this%alphaf, this%hfresh(n) + eps_f, &
                     this%alphas, this%hsalt(n) + eps_s)
    if (iconv /= 0) then
      if (this%isaltwater == 1) then
        zeta = min(zeta, this%hsalt(n) + eps_s)
      else
        zeta = min(zeta, this%hfresh(n) + eps_f)
      end if
    end if
  end function get_zetasat

  !> @brief Interface elevation used for the saturated cell fractions, from
  !! the previous time-step heads (see get_zetasat)
  !<
  function get_zetasatold(this, n, iconv) result(zeta)
    class(GwfSwiType), intent(in) :: this !< this instance
    integer(I4B), intent(in) :: n !< cell number
    integer(I4B), intent(in) :: iconv !< 0 confined, otherwise convertible
    real(DP) :: zeta
    !
    zeta = calc_zeta(this%alphaf, this%hfreshold(n), &
                     this%alphas, this%hsaltold(n))
    if (iconv /= 0) then
      if (this%isaltwater == 1) then
        zeta = min(zeta, this%hsaltold(n))
      else
        zeta = min(zeta, this%hfreshold(n))
      end if
    end if
  end function get_zetasatold

  !> @brief Derivative of get_zetasat with respect to the head of this model:
  !! -alphaf (freshwater) or alphas (saltwater) where the interface is used
  !! as is, and one where it is limited to the head of this model
  !<
  function get_dzetasat(this, n, iconv) result(dz)
    class(GwfSwiType), intent(in) :: this !< this instance
    integer(I4B), intent(in) :: n !< cell number
    integer(I4B), intent(in) :: iconv !< 0 confined, otherwise convertible
    real(DP) :: dz
    ! local
    real(DP) :: zeta, hown
    !
    if (this%isaltwater == 1) then
      dz = this%alphas
      hown = this%hsalt(n)
    else
      dz = -this%alphaf
      hown = this%hfresh(n)
    end if
    if (iconv /= 0) then
      zeta = calc_zeta(this%alphaf, this%hfresh(n), this%alphas, this%hsalt(n))
      if (zeta > hown) dz = DONE
    end if
  end function get_dzetasat

  !> @brief Calculate zeta surface
  !<
  subroutine update_zeta(this)
    ! dummy
    class(GwfSwiType), intent(inout) :: this
    ! locals
    integer(I4B) :: n
    real(DP) :: top

    ! Loop through each node and calculate zeta
    do n = 1, this%dis%nodes
      ! inactive cells are written as no-flow cells
      if (this%ibound(n) == 0) then
        this%zeta(n) = DHNOFLO
        cycle
      end if

      ! Calculate zeta
      this%zeta(n) = this%get_zetanew(n)

      ! The saved zeta is limited to the saturated part of the cell: the top
      ! of the saturated column (the cell top, or the water table in a
      ! convertible cell where the freshwater head is below the cell top) and
      ! the cell bottom. Where zeta is above the top of the saturated column
      ! the cell holds no freshwater and saltwater fills the column, so the
      ! interface is reported at the water table rather than the cell top.
      ! Only the saved value is limited; the solve uses the unlimited zeta.
      top = this%dis%top(n)
      if (this%icelltype(n) /= 0) top = min(top, this%hfresh(n))
      if (this%zeta(n) > top) then
        this%zeta(n) = top
      end if
      if (this%zeta(n) < this%dis%bot(n)) then
        this%zeta(n) = this%dis%bot(n)
      end if

    end do

  end subroutine update_zeta

  !> @brief Interface elevation from the freshwater and saltwater heads
  !!
  !! zeta = -alphaf * hf + alphas * hs. The result is not limited to the
  !! cell; callers limit it where needed.
  !<
  function calc_zeta(alphaf, hf, alphas, hs) result(zeta)
    real(DP), intent(in) :: alphaf
    real(DP), intent(in) :: hf
    real(DP), intent(in) :: alphas
    real(DP), intent(in) :: hs
    real(DP) :: zeta
    zeta = -alphaf * hf + alphas * hs
  end function calc_zeta

  !> @brief Fraction of the cell below the interface (saltwater fraction)
  !<
  subroutine swi_thksat(top, bot, zeta, thksat, inewton)
    ! dummy
    real(DP), intent(in) :: top
    real(DP), intent(in) :: bot
    real(DP), intent(in) :: zeta
    real(DP), intent(inout) :: thksat
    integer(I4B), intent(in) :: inewton
    !
    ! Standard Formulation
    if (zeta >= top) then
      thksat = DONE
    else if (zeta <= bot) then
      thksat = DZERO
    else
      thksat = (zeta - bot) / (top - bot)
    end if
    !
    ! Smoothed thickness
    if (inewton /= 0) then
      thksat = sQuadraticSaturation(top, bot, zeta)
    end if
    !
    ! Return
    return
  end subroutine swi_thksat

  !> @brief SWI NPF formulation: fill coefficients over all SWI connections.
  !!
  !! The formulation owns its traversal: it visits every connection and
  !! contributes only on the faces SWI claims through npf%iformulation, which
  !! the default conductance formulation skips.
  !<
  subroutine swinpf_fc(this, kiter, matrix_sln, idxglo, rhs, hnew)
    class(SwiNpfFormulationType), intent(inout) :: this
    integer(I4B), intent(in) :: kiter
    class(MatrixBaseType), pointer, intent(inout) :: matrix_sln
    integer(I4B), dimension(:), intent(in) :: idxglo
    real(DP), dimension(:), intent(inout) :: rhs
    real(DP), dimension(:), intent(inout) :: hnew
    ! local
    type(GwfNpfType), pointer :: npf
    integer(I4B) :: n, m, ipos
    !
    npf => this%npf
    do n = 1, npf%dis%nodes
      do ipos = npf%dis%con%ia(n) + 1, npf%dis%con%ia(n + 1) - 1
        if (npf%dis%con%mask(ipos) == 0) cycle
        m = npf%dis%con%ja(ipos)
        if (m < n) cycle
        if (npf%iformulation(ipos) /= SWI_FLOW) cycle
        call swinpf_fc_conn(this, n, m, ipos, matrix_sln, rhs, idxglo, hnew)
      end do
    end do
  end subroutine swinpf_fc

  !> @brief SWI NPF formulation: Newton terms over all SWI connections.
  !<
  subroutine swinpf_fn(this, kiter, matrix_sln, idxglo, rhs, hnew)
    class(SwiNpfFormulationType), intent(inout) :: this
    integer(I4B), intent(in) :: kiter
    class(MatrixBaseType), pointer, intent(inout) :: matrix_sln
    integer(I4B), dimension(:), intent(in) :: idxglo
    real(DP), dimension(:), intent(inout) :: rhs
    real(DP), dimension(:), intent(inout) :: hnew
    ! local
    type(GwfNpfType), pointer :: npf
    integer(I4B) :: n, m, ipos
    !
    npf => this%npf
    do n = 1, npf%dis%nodes
      do ipos = npf%dis%con%ia(n) + 1, npf%dis%con%ia(n + 1) - 1
        if (npf%dis%con%mask(ipos) == 0) cycle
        m = npf%dis%con%ja(ipos)
        if (m < n) cycle
        if (npf%iformulation(ipos) /= SWI_FLOW) cycle
        call swinpf_fn_conn(this, n, m, ipos, matrix_sln, rhs, idxglo, hnew)
      end do
    end do
  end subroutine swinpf_fn

  !> @brief SWI NPF formulation: flows over all SWI connections.
  !!
  !! Masked connections are visited here, matching the default flow
  !! formulation, which does not apply the connection mask in cq.
  !<
  subroutine swinpf_cq(this, hnew, flowja)
    class(SwiNpfFormulationType), intent(inout) :: this
    real(DP), dimension(:), intent(inout) :: hnew
    real(DP), dimension(:), intent(inout) :: flowja
    ! local
    type(GwfNpfType), pointer :: npf
    integer(I4B) :: n, m, ipos
    !
    npf => this%npf
    do n = 1, npf%dis%nodes
      do ipos = npf%dis%con%ia(n) + 1, npf%dis%con%ia(n + 1) - 1
        m = npf%dis%con%ja(ipos)
        if (m < n) cycle
        if (npf%iformulation(ipos) /= SWI_FLOW) cycle
        call swinpf_cq_conn(this, n, m, ipos, flowja, hnew)
      end do
    end do
  end subroutine swinpf_cq

  !> @brief SWI NPF formulation: fill the matrix for connection ipos.
  !!
  !! Adds the fluid-zone conductance from swinpf_condf to the off-diagonal and
  !! diagonal positions of both cells of the connection.
  !<
  subroutine swinpf_fc_conn(this, n, m, ipos, matrix_sln, rhs, idxglo, hnew)
    class(SwiNpfFormulationType), intent(inout) :: this
    integer(I4B), intent(in) :: n
    integer(I4B), intent(in) :: m
    integer(I4B), intent(in) :: ipos
    class(MatrixBaseType), pointer, intent(inout) :: matrix_sln
    real(DP), dimension(:), intent(inout) :: rhs
    integer(I4B), dimension(:), intent(in) :: idxglo
    real(DP), dimension(:), intent(in) :: hnew
    ! local
    type(GwfNpfType), pointer :: npf
    integer(I4B) :: idiag, isymcon, idiagm
    real(DP) :: condf
    !
    npf => this%npf
    condf = swinpf_condf(this, n, m, ipos, hnew)
    idiag = npf%dis%con%ia(n)
    isymcon = npf%dis%con%isym(ipos)
    idiagm = npf%dis%con%ia(m)
    call matrix_sln%add_value_pos(idxglo(ipos), condf)
    call matrix_sln%add_value_pos(idxglo(idiag), -condf)
    call matrix_sln%add_value_pos(idxglo(isymcon), condf)
    call matrix_sln%add_value_pos(idxglo(idiagm), -condf)
  end subroutine swinpf_fc_conn

  !> @brief SWI NPF formulation: Newton terms for connection ipos.
  !! Mirrors fn_default_flow but uses the derivative of the fluid-zone saturated
  !! cell fraction of the upstream cell: dS^f/dh^f = S'(h) + alphaf*S'(zeta) in
  !! a freshwater model and dS^s/dh^s = alphas*S'(zeta) in a saltwater model.
  !! Horizontal connections only.
  !<
  subroutine swinpf_fn_conn(this, n, m, ipos, matrix_sln, rhs, idxglo, hnew)
    class(SwiNpfFormulationType), intent(inout) :: this
    integer(I4B), intent(in) :: n
    integer(I4B), intent(in) :: m
    integer(I4B), intent(in) :: ipos
    class(MatrixBaseType), pointer, intent(inout) :: matrix_sln
    real(DP), dimension(:), intent(inout) :: rhs
    integer(I4B), dimension(:), intent(in) :: idxglo
    real(DP), dimension(:), intent(in) :: hnew
    ! local
    type(GwfNpfType), pointer :: npf
    integer(I4B) :: isymcon, idiag, idiagm, iups, idn, jas
    real(DP) :: cond, consterm, derv, term, topup, botup, zetaup, satup, dz
    !
    npf => this%npf
    if (npf%ibound(n) == 0 .or. npf%ibound(m) == 0) return
    jas = npf%dis%con%jas(ipos)
    ! Vertical connections have no Newton contribution, except in a two-fluid
    ! simulation whose saltwater model tracks empty zones
    if (npf%dis%con%ihc(jas) == C3D_VERTICAL) then
      if (this%swi%ivertnewton /= 0) then
        call swinpf_fn_vert(this, n, m, ipos, matrix_sln, rhs, idxglo, hnew)
      end if
      return
    end if
    ! DEV_NO_UPSTREAM_WEIGHTING: the derivative below is the upstream cell's
    ! fraction derivative. An averaged conductance depends on both cells'
    ! fractions; that derivative is not implemented, so the flow term is
    ! Picard and only the (weighting-independent) storage Newton terms remain.
    if (this%swi%inoupstream /= 0) return
    idiag = npf%dis%con%ia(n)
    isymcon = npf%dis%con%isym(ipos)
    ! determine upstream node (by freshwater head)
    iups = m
    if (hnew(m) < hnew(n)) iups = n
    idn = n
    if (iups == n) idn = m
    topup = npf%dis%top(iups)
    botup = npf%dis%bot(iups)
    if (npf%dis%con%ihc(jas) == C3D_STAGGERED) then
      topup = min(npf%dis%top(n), npf%dis%top(m))
      botup = max(npf%dis%bot(n), npf%dis%bot(m))
    end if
    ! a conductance held at its lower limit does not vary with head
    if (swi_at_minimum(this%swi, npf, iups, idn)) return
    ! saturated conductance and the derivative of the fluid-zone saturated cell
    ! fraction of the upstream cell: freshwater
    ! dS^f/dh^f = S'(h) + alphaf*S'(zeta); saltwater dS^s/dh^s = alphas*S'(zeta)
    cond = npf%condsat(jas)
    consterm = -cond * (hnew(iups) - hnew(idn))
    zetaup = this%swi%get_zetasat(iups, npf%icelltype(iups))
    dz = this%swi%get_dzetasat(iups, npf%icelltype(iups))
    if (this%swi%isaltwater == 1) then
      if (this%swi%izerozonethk /= 0) then
        call swi_salt_condfrac(topup, botup, zetaup, satup, derv)
        derv = dz * derv
      else
        derv = dz * &
               sQuadraticSaturationDerivative(topup, botup, zetaup, &
                                              npf%satomega)
      end if
    else
      ! -- the water-table term S'(h) applies only to a convertible upstream
      !    cell; a confined cell's water column is its full thickness (S^w = 1)
      derv = -dz * &
             sQuadraticSaturationDerivative(topup, botup, zetaup, npf%satomega)
      if (npf%icelltype(iups) /= 0) then
        derv = derv + sQuadraticSaturationDerivative(topup, botup, &
                                                     hnew(iups), npf%satomega)
      end if
    end if
    idiagm = npf%dis%con%ia(m)
    if (iups == n) then
      term = consterm * derv
      rhs(n) = rhs(n) + term * hnew(n)
      rhs(m) = rhs(m) - term * hnew(n)
      call matrix_sln%add_value_pos(idxglo(idiag), term)
      if (npf%ibound(m) > 0) then
        call matrix_sln%add_value_pos(idxglo(isymcon), -term)
      end if
    else
      term = -consterm * derv
      rhs(n) = rhs(n) + term * hnew(m)
      rhs(m) = rhs(m) - term * hnew(m)
      if (npf%ibound(n) > 0) then
        call matrix_sln%add_value_pos(idxglo(ipos), term)
      end if
      call matrix_sln%add_value_pos(idxglo(idiagm), -term)
    end if
  end subroutine swinpf_fn_conn

  !> @brief True if the horizontal conductance between two cells is held at
  !! the conductance of a minimum-thickness zone (see swinpf_condf, Newton)
  !<
  function swi_at_minimum(swi, npf, iups, idn) result(atmin)
    class(GwfSwiType), intent(in) :: swi !< SWI Package of the model
    type(GwfNpfType), intent(in) :: npf !< NPF Package of the model
    integer(I4B), intent(in) :: iups !< upstream cell
    integer(I4B), intent(in) :: idn !< downstream cell
    logical(LGP) :: atmin
    ! local
    real(DP) :: sat, satw, thkmin
    !
    atmin = .false.
    if (swi%izerozonethk /= 0) return
    call swi_thksat(npf%dis%top(iups), npf%dis%bot(iups), &
                    swi%get_zetasat(iups, npf%icelltype(iups)), sat, 1)
    if (swi%isaltwater == 0) then
      satw = DONE
      if (npf%icelltype(iups) /= 0) satw = npf%sat(iups)
      sat = satw - sat
    end if
    thkmin = min(npf%dis%top(iups) - npf%dis%bot(iups), &
                 npf%dis%top(idn) - npf%dis%bot(idn))
    atmin = (sat <= ZONE_MINIMUM_THICKNESS / thkmin)
  end function swi_at_minimum

  !> @brief SWI NPF formulation: Newton terms for a vertical connection
  !! (ZERO_ZONE_THICKNESS). The conductance factor from swi_vfactor depends on the
  !! interfaces of the two cells; its derivatives with respect to this
  !! model's heads in the two cells are added here. The derivatives with
  !! respect to the other model's heads are added by the SWI-SWI Exchange
  !! (swi_fn_cross_vert).
  !<
  subroutine swinpf_fn_vert(this, n, m, ipos, matrix_sln, rhs, idxglo, hnew)
    class(SwiNpfFormulationType), intent(inout) :: this
    integer(I4B), intent(in) :: n
    integer(I4B), intent(in) :: m
    integer(I4B), intent(in) :: ipos
    class(MatrixBaseType), pointer, intent(inout) :: matrix_sln
    real(DP), dimension(:), intent(inout) :: rhs
    integer(I4B), dimension(:), intent(in) :: idxglo
    real(DP), dimension(:), intent(in) :: hnew
    ! local
    type(GwfNpfType), pointer :: npf
    integer(I4B) :: iu, il, jas
    real(DP) :: factor, dfhfu, dfhfl, dfhsu, dfhsl, dfu, dfl
    real(DP) :: dcdn, dcdm, dhd, csat
    !
    npf => this%npf
    jas = npf%dis%con%jas(ipos)
    if (npf%ibound(n) == 0 .or. npf%ibound(m) == 0) return
    if (npf%dis%bot(n) > npf%dis%bot(m)) then
      iu = n
      il = m
    else
      iu = m
      il = n
    end if
    csat = npf%condsat(jas)
    call swi_vfactor(this%swi, npf, iu, il, factor, dfhfu, dfhfl, dfhsu, dfhsl)
    ! -- a freshwater factor held at its lower limit does not vary
    if (this%swi%izerozonethk == 0 .and. factor < DEM6) return
    if (this%swi%isaltwater == 0) then
      dfu = dfhfu
      dfl = dfhfl
    else
      dfu = dfhsu
      dfl = dfhsl
    end if
    if (n == il) then
      dcdn = csat * dfl
      dcdm = csat * dfu
    else
      dcdn = csat * dfu
      dcdm = csat * dfl
    end if
    dhd = hnew(m) - hnew(n)
    ! row n: q = c (h(m) - h(n)); row m: -q. Constant-head rows are not
    ! changed (as in swinpf_fn_conn).
    if (npf%ibound(n) > 0) then
      call matrix_sln%add_value_pos(idxglo(npf%dis%con%ia(n)), dcdn * dhd)
      call matrix_sln%add_value_pos(idxglo(ipos), dcdm * dhd)
      rhs(n) = rhs(n) + dcdn * dhd * hnew(n) + dcdm * dhd * hnew(m)
    end if
    if (npf%ibound(m) > 0) then
      call matrix_sln%add_value_pos(idxglo(npf%dis%con%ia(m)), -dcdm * dhd)
      call matrix_sln%add_value_pos(idxglo(npf%dis%con%isym(ipos)), &
                                    -dcdn * dhd)
      rhs(m) = rhs(m) - dcdm * dhd * hnew(m) - dcdn * dhd * hnew(n)
    end if
  end subroutine swinpf_fn_vert

  !> @brief SWI NPF formulation: intercell (FLOW-JA-FACE) flow for connection
  !! ipos, using the same fluid-zone conductance as swinpf_fc so the cell-by-cell
  !! flows are consistent with the matrix fill (and hence the CHD/GHB budgets,
  !! which are recovered from the flowja residual). Handles both horizontal and
  !! vertical connections: swinpf_condf routes vertical connections to the
  !! buoyancy-restricted conductance (swinpf_vcondf).
  !<
  subroutine swinpf_cq_conn(this, n, m, ipos, flowja, h_new)
    class(SwiNpfFormulationType), intent(inout) :: this
    integer(I4B), intent(in) :: n
    integer(I4B), intent(in) :: m
    integer(I4B), intent(in) :: ipos
    real(DP), dimension(:), intent(inout) :: flowja
    real(DP), dimension(:), intent(in) :: h_new
    ! local
    type(GwfNpfType), pointer :: npf
    real(DP) :: condf, qnm
    !
    npf => this%npf
    condf = swinpf_condf(this, n, m, ipos, h_new)
    qnm = condf * (h_new(m) - h_new(n))
    flowja(ipos) = qnm
    flowja(npf%dis%con%isym(ipos)) = -qnm
  end subroutine swinpf_cq_conn

  !> @brief SWI NPF formulation: fluid-zone conductance for connection ipos.
  !! Freshwater zone (S^w - S^s, between zeta and the water table) or saltwater
  !! zone (S^s, between the bottom and zeta). The conductance follows the model's
  !! Newton setting (via hcond): the NPF cell averaging for Picard, upstream
  !! weighting for Newton. Limited from below by the conductance of a
  !! minimum-thickness zone so that a vanished fluid zone keeps a nonzero
  !! conductance. Vertical connections are passed to
  !! swinpf_vcondf. Shared by fc and cq so the matrix fill and the cell-by-cell
  !! flow use the same conductance.
  !<
  function swinpf_condf(this, n, m, ipos, hnew) result(condf)
    class(SwiNpfFormulationType), intent(inout) :: this
    integer(I4B), intent(in) :: n
    integer(I4B), intent(in) :: m
    integer(I4B), intent(in) :: ipos
    real(DP), dimension(:), intent(in) :: hnew
    real(DP) :: condf
    ! local
    type(GwfNpfType), pointer :: npf
    integer(I4B) :: ihc, jas, ictn, ictm
    real(DP) :: hyn, hym, cond, condsw
    real(DP) :: satn_s, satm_s, tn, tm, bn, bm, tthkn, tthkm
    real(DP) :: satn_f, satm_f, swn, swm, dsdz
    !
    npf => this%npf
    ! -- no flow to or from an inactive cell, as in hcond and vcond; the lower
    !    limit below must not connect one
    condf = DZERO
    if (npf%ibound(n) == 0 .or. npf%ibound(m) == 0) return
    jas = npf%dis%con%jas(ipos)
    ihc = npf%dis%con%ihc(jas)
    if (ihc == C3D_VERTICAL) then
      condf = swinpf_vcondf(this, n, m, ipos, hnew)
      return
    end if
    tn = npf%dis%top(n)
    tm = npf%dis%top(m)
    bn = npf%dis%bot(n)
    bm = npf%dis%bot(m)
    tthkn = tn - bn
    tthkm = tm - bm
    hyn = npf%hy_eff(n, m, ihc, ipos=ipos)
    hym = npf%hy_eff(m, n, ihc, ipos=ipos)
    !
    ! -- DEV_NO_UPSTREAM_WEIGHTING: average the fluid-zone fraction of the two
    !    cells with the NPF cell-averaging method (ICELLAVG) instead of taking
    !    the upstream cell's fraction. The fraction is averaged directly rather
    !    than as the water-column minus salt-column difference used below,
    !    because that difference equals the fluid-zone conductance only for
    !    upstream (or arithmetic-mean) weighting; a harmonic mean of the two
    !    columns is not the harmonic mean of their difference. Cell type is
    !    forced convertible so the fraction is honored for confined cells too.
    !    Smoothing follows the Newton setting, as elsewhere.
    if (this%swi%inoupstream /= 0) then
      call swi_thksat(tn, bn, this%swi%get_zetasat(n, npf%icelltype(n)), &
                      satn_s, npf%inewton)
      call swi_thksat(tm, bm, this%swi%get_zetasat(m, npf%icelltype(m)), &
                      satm_s, npf%inewton)
      if (this%swi%isaltwater == 1) then
        satn_f = satn_s
        satm_f = satm_s
      else
        swn = DONE
        swm = DONE
        if (npf%icelltype(n) /= 0) swn = npf%sat(n)
        if (npf%icelltype(m) /= 0) swm = npf%sat(m)
        satn_f = max(swn - satn_s, DZERO)
        satm_f = max(swm - satm_s, DZERO)
      end if
      condf = hcond(npf%ibound(n), npf%ibound(m), 1, 1, 0, ihc, &
                    npf%icellavg, npf%condsat(jas), hnew(n), hnew(m), &
                    satn_f, satm_f, hyn, hym, tn, tm, bn, bm, &
                    npf%dis%con%cl1(jas), npf%dis%con%cl2(jas), &
                    npf%dis%con%hwva(jas))
      condf = max(condf, npf%condsat(jas) * ZONE_MINIMUM_THICKNESS / &
                  min(tthkn, tthkm))
      return
    end if
    !
    ! -- full water-column (S^w) conductance, as in fc_default_flow
    cond = hcond(npf%ibound(n), npf%ibound(m), &
                 npf%icelltype(n), npf%icelltype(m), npf%inewton, ihc, &
                 npf%icellavg, npf%condsat(jas), hnew(n), hnew(m), &
                 npf%sat(n), npf%sat(m), hyn, hym, tn, tm, bn, bm, &
                 npf%dis%con%cl1(jas), npf%dis%con%cl2(jas), &
                 npf%dis%con%hwva(jas))
    !
    ! -- saltwater-column (S^s) conductance below the interface (zeta); celltype
    !    forced to 1 so zeta acts as the top surface. zeta is recomputed on the
    !    fly from the current heads (get_zetanew) so the conductance is consistent
    !    with the storage terms and not lagged.
    ictn = 1
    ictm = 1
    if (this%swi%isaltwater == 1 .and. this%swi%izerozonethk /= 0) then
      call swi_salt_condfrac(tn, bn, this%swi%get_zetasat(n, npf%icelltype(n)), &
                             satn_s, dsdz)
      call swi_salt_condfrac(tm, bm, this%swi%get_zetasat(m, npf%icelltype(m)), &
                             satm_s, dsdz)
    else
      call swi_thksat(tn, bn, this%swi%get_zetasat(n, npf%icelltype(n)), &
                      satn_s, npf%inewton)
      call swi_thksat(tm, bm, this%swi%get_zetasat(m, npf%icelltype(m)), &
                      satm_s, npf%inewton)
    end if
    condsw = hcond(npf%ibound(n), npf%ibound(m), ictn, ictm, npf%inewton, ihc, &
                   npf%icellavg, npf%condsat(jas), hnew(n), hnew(m), &
                   satn_s, satm_s, hyn, hym, tn, tm, bn, bm, &
                   npf%dis%con%cl1(jas), npf%dis%con%cl2(jas), &
                   npf%dis%con%hwva(jas))
    !
    if (this%swi%isaltwater == 1) then
      condf = condsw
    else
      condf = cond - condsw
    end if
    ! -- limit the model's own fluid-zone conductance from below by the
    !    conductance of a minimum-thickness zone (condsat scaled by
    !    ZONE_MINIMUM_THICKNESS/tthk).
    !    Symmetric for both models, it keeps a fully drained fluid zone from
    !    producing a zero/negative row -- a singular system, or an unphysical
    !    negative conductance where S^s > S^w -- without perturbing normally
    !    saturated cells.
    if (this%swi%izerozonethk == 0) then
      condf = max(condf, npf%condsat(jas) * ZONE_MINIMUM_THICKNESS / &
                  min(tthkn, tthkm))
    end if
  end function swinpf_condf

  !> @brief SWI NPF formulation: vertical conductance for a connection between an
  !! upper and a lower cell.
  !!
  !! Single-fluid (freshwater-only): the interface is a diagnostic derived from a
  !! continuous freshwater potential, so the standard (unrestricted) vertical
  !! conductance is returned; the connection is handled by the SWI formulation
  !! but the conductance is not adjusted. Restricting the vertical flow
  !! here would decouple the deep cells below the interface and leave the head
  !! field underdetermined.
  !!
  !! Two-fluid (buoyancy-restricted): each fluid moves freely in its buoyant
  !! direction -- freshwater up, saltwater down -- and is restricted in the other
  !! by the fluid present at the shared face: freshwater flows down only if the
  !! interface is below the face (fresh at the face); saltwater flows up only if
  !! the interface is above the face (salt at the face). Both switches -- the
  !! interface position and the flow direction -- are smoothed with sSCurve and
  !! combined with a smooth OR, so the conductance stays differentiable as the
  !! interface crosses the face. The smoothing band is a fraction of the thickness
  !! of the cell whose interface is being tested (the upper cell for freshwater,
  !! the lower cell for saltwater), so it is meaningful when the two cells differ
  !! in thickness. The restricted case is reduced to a residual (1e-6)
  !! conductance rather than zero, to avoid a singular row.
  !<
  function swinpf_vcondf(this, n, m, ipos, hnew) result(condf)
    class(SwiNpfFormulationType), intent(inout) :: this
    integer(I4B), intent(in) :: n
    integer(I4B), intent(in) :: m
    integer(I4B), intent(in) :: ipos
    real(DP), dimension(:), intent(in) :: hnew
    real(DP) :: condf
    ! local
    type(GwfNpfType), pointer :: npf
    integer(I4B) :: iu, il, jas, ihc
    real(DP) :: factor, hyn, hym, d1, d2, d3, d4
    !
    npf => this%npf
    jas = npf%dis%con%jas(ipos)
    !
    ! -- single-fluid: standard (unrestricted) vertical conductance
    if (this%swi%iconfiguration == FRESHWATER_ONE_FLUID) then
      ihc = npf%dis%con%ihc(jas)
      hyn = npf%hy_eff(n, m, ihc, ipos=ipos)
      hym = npf%hy_eff(m, n, ihc, ipos=ipos)
      condf = vcond(npf%ibound(n), npf%ibound(m), &
                    npf%icelltype(n), npf%icelltype(m), npf%inewton, &
                    npf%ivarcv, npf%idewatcv, npf%condsat(jas), &
                    hnew(n), hnew(m), hyn, hym, npf%sat(n), npf%sat(m), &
                    npf%dis%top(n), npf%dis%top(m), &
                    npf%dis%bot(n), npf%dis%bot(m), npf%dis%con%hwva(jas))
      return
    end if
    ! -- no flow to or from an inactive cell, as in vcond
    condf = DZERO
    if (npf%ibound(n) == 0 .or. npf%ibound(m) == 0) return
    ! -- identify the upper (iu) and lower (il) cell; the shared face is at
    !    bot(iu) = top(il)
    if (npf%dis%bot(n) > npf%dis%bot(m)) then
      iu = n
      il = m
    else
      iu = m
      il = n
    end if
    call swi_vfactor(this%swi, npf, iu, il, factor, d1, d2, d3, d4)
    ! -- reduce (not zero) to avoid a singular row where a fluid is blocked
    if (this%swi%izerozonethk == 0) then
      condf = npf%condsat(jas) * max(factor, DEM6)
    else
      condf = npf%condsat(jas) * factor
    end if
  end function swinpf_vcondf

  !> @brief Saltwater fraction used for horizontal conductance, and its
  !! derivative with respect to the interface elevation (the smoothed
  !! saturated cell fraction). Shared by the conductance, its Newton terms,
  !! and the exchange cross-flow derivative so that they stay consistent.
  !<
  subroutine swi_salt_condfrac(top, bot, zeta, sat, dsatdz)
    real(DP), intent(in) :: top
    real(DP), intent(in) :: bot
    real(DP), intent(in) :: zeta
    real(DP), intent(out) :: sat
    real(DP), intent(out) :: dsatdz
    sat = sQuadraticSaturation(top, bot, zeta)
    dsatdz = sQuadraticSaturationDerivative(top, bot, zeta)
  end subroutine swi_salt_condfrac

  !> @brief Two-fluid vertical conductance factor and its derivatives.
  !!
  !! For the connection between upper cell iu and lower cell il, returns the
  !! factor that multiplies the saturated vertical conductance in the model
  !! that owns swi, and its derivatives with respect to the freshwater and
  !! saltwater heads of the two cells. The interface depends on both heads
  !! (zeta = -alphaf hf + alphas hs).
  !!
  !! Default: each fluid passes if it is at the face or flows in its buoyant
  !! direction, combined with a smoothed upflow indicator sup. Freshwater
  !! 1 - (1 - sface) (1 - sup); saltwater 1 - (1 - sface) sup.
  !!
  !! Empty zones (ZERO_ZONE_THICKNESS): the factor is taken from the donor cell by
  !! the sign of the head difference, without smoothing of the direction.
  !! Freshwater: 1 for upward flow, sface for downward flow. Saltwater:
  !! sface for upward flow (interface in the lower cell at or above the
  !! face), sdown for downward flow (saltwater in the upper cell). At zero
  !! head difference the upward side is used for the value and derivatives.
  !!
  !! sface is smoothed over VRESTRICT_SMOOTH_FRACTION of the thickness of the
  !! cell whose interface is tested; sdown over the same fraction of the upper
  !! cell.
  !<
  subroutine swi_vfactor(swi, npf, iu, il, factor, dfhfu, dfhfl, dfhsu, &
                         dfhsl)
    class(GwfSwiType), intent(in) :: swi
    type(GwfNpfType), pointer, intent(in) :: npf
    integer(I4B), intent(in) :: iu
    integer(I4B), intent(in) :: il
    real(DP), intent(out) :: factor
    real(DP), intent(out) :: dfhfu, dfhfl, dfhsu, dfhsl
    ! local
    real(DP) :: zface, band, bandu, hband, sup, dsup, sface, dsface
    real(DP) :: sdown, dsdown, ziu, zil, shift
    !
    ! with empty zones tracked, the interface S-curves are shifted so that an
    ! interface exactly at the face leaves the face fully open; otherwise they
    ! are centred half a band from the face
    shift = DHALF
    if (swi%ivertnewton /= 0) shift = DONE
    zface = npf%dis%bot(iu)
    ziu = calc_zeta(swi%alphaf, swi%hfresh(iu), swi%alphas, swi%hsalt(iu))
    zil = calc_zeta(swi%alphaf, swi%hfresh(il), swi%alphas, swi%hsalt(il))
    if (swi%isaltwater == 0) then
      band = VRESTRICT_SMOOTH_FRACTION * (npf%dis%top(iu) - npf%dis%bot(iu))
      hband = band / swi%alphaf
      call sSCurve((zface - ziu) + shift * band, band, dsface, sface)
      dsface = -dsface / band ! d(sface)/d(zeta(iu))
      if (swi%ivertnewton /= 0) then
        ! directional: upward flow passes; downward flow needs freshwater at
        ! the face of the upper cell
        if (swi%hfresh(il) - swi%hfresh(iu) >= DZERO) then
          factor = DONE
          dfhfu = DZERO
          dfhsu = DZERO
        else
          factor = sface
          dfhfu = dsface * (-swi%alphaf)
          dfhsu = dsface * swi%alphas
        end if
        dfhfl = DZERO
        dfhsl = DZERO
      else
        call sSCurve((swi%hfresh(il) - swi%hfresh(iu)) + DHALF * hband, &
                     hband, dsup, sup)
        dsup = dsup / hband
        factor = DONE - (DONE - sface) * (DONE - sup)
        dfhfu = (DONE - sup) * dsface * (-swi%alphaf) - &
                (DONE - sface) * dsup
        dfhfl = (DONE - sface) * dsup
        dfhsu = (DONE - sup) * dsface * swi%alphas
        dfhsl = DZERO
      end if
    else
      band = VRESTRICT_SMOOTH_FRACTION * (npf%dis%top(il) - npf%dis%bot(il))
      hband = band / swi%alphas
      call sSCurve((zil - zface) + shift * band, band, dsface, sface)
      dsface = dsface / band ! d(sface)/d(zeta(il))
      if (swi%izerozonethk /= 0) then
        ! directional donor-phase flux: upward flow comes from the lower
        ! cell (needs saltwater at the face), downward flow from the upper
        ! cell (needs saltwater in it); no smoothing of the direction
        if (swi%hsalt(il) - swi%hsalt(iu) >= DZERO) then
          factor = sface
          dfhsl = dsface * swi%alphas
          dfhfl = dsface * (-swi%alphaf)
          dfhsu = DZERO
          dfhfu = DZERO
        else
          bandu = VRESTRICT_SMOOTH_FRACTION * (npf%dis%top(iu) - zface)
          call sSCurve(ziu - zface, bandu, dsdown, sdown)
          dsdown = dsdown / bandu ! d(sdown)/d(zeta(iu))
          factor = sdown
          dfhsu = dsdown * swi%alphas
          dfhfu = dsdown * (-swi%alphaf)
          dfhsl = DZERO
          dfhfl = DZERO
        end if
      else
        call sSCurve((swi%hsalt(il) - swi%hsalt(iu)) + DHALF * hband, &
                     hband, dsup, sup)
        dsup = dsup / hband
        factor = DONE - (DONE - sface) * sup
        dfhsl = -(DONE - sface) * dsup + sup * dsface * swi%alphas
        dfhsu = (DONE - sface) * dsup
        dfhfl = sup * dsface * (-swi%alphaf)
        dfhfu = DZERO
      end if
    end if
  end subroutine swi_vfactor

  !> @brief SWI flow-reduction provider: factor for a withdrawal from cell n,
  !! and its derivative with respect to this model's head.
  !!
  !! Freshwater model: the freshwater zone runs from the interface, or the cell
  !! bottom where the interface is below it, up to the water table or the cell
  !! top. The factor rises from zero at the zone bottom to one at the zone
  !! bottom plus the reduction interval (argument taper), and is evaluated at
  !! the zone top, so a confined cell whose head is far above the cell top is
  !! still reduced as the interface fills the cell. The interface moves with
  !! the head (dzeta/dh^f = -alphaf), so where it is the zone bottom the
  !! derivative carries 1 + alphaf; where the water table is above the cell
  !! top the zone top is fixed and the head drops out of the derivative.
  !!
  !! Saltwater model: the saltwater zone runs from the cell bottom up to the
  !! interface, the saltwater head in a convertible cell without freshwater,
  !! or the cell top. The factor rises from the cell bottom and is evaluated
  !! at the zone top, whose derivative is alphas, one, or zero.
  !<
  subroutine swi_reduce(this, n, h, taper, f, dfdh)
    class(SwiFlowReductionType), intent(in) :: this
    integer(I4B), intent(in) :: n
    real(DP), intent(in) :: h
    real(DP), intent(in) :: taper
    real(DP), intent(out) :: f
    real(DP), intent(out) :: dfdh
    ! local
    real(DP) :: tp, bt, zeta, x, dxdh, bz, dbzdh
    f = DONE
    dfdh = DZERO
    if (taper <= DZERO) return
    tp = this%npf%dis%top(n)
    bt = this%npf%dis%bot(n)
    zeta = this%swi%get_zetanew(n)
    if (this%swi%isaltwater == 0) then
      ! freshwater zone: bottom at the interface (or the cell bottom), top at
      ! the water table (or the cell top)
      if (zeta > bt) then
        bz = zeta
        dbzdh = -this%swi%alphaf
      else
        bz = bt
        dbzdh = DZERO
      end if
      if (this%npf%icelltype(n) /= 0 .and. h < tp) then
        x = h
        dxdh = DONE
      else
        x = tp
        dxdh = DZERO
      end if
    else
      ! saltwater zone: bottom at the cell bottom, top at the interface, the
      ! saltwater head, or the cell top
      bz = bt
      dbzdh = DZERO
      zeta = this%swi%get_zetasat(n, this%npf%icelltype(n))
      if (zeta < tp) then
        x = zeta
        dxdh = this%swi%get_dzetasat(n, this%npf%icelltype(n))
      else
        x = tp
        dxdh = DZERO
      end if
    end if
    f = sQSaturation(bz + taper, bz, x)
    dfdh = sQSaturationDerivative(bz + taper, bz, x) * (dxdh - dbzdh)
  end subroutine swi_reduce

  !> @brief SWI STO formulation: is this cell handled by SWI storage?
  !<
  function swisto_is_active(this, n) result(is_active)
    class(SwiStoFormulationType), intent(inout) :: this
    integer(I4B), intent(in) :: n
    logical(LGP) :: is_active
    is_active = .true.
  end function swisto_is_active

  !> @brief SWI STO formulation: storage coefficients over all SWI cells.
  !!
  !! The formulation owns its traversal. A freshwater model leaves its cells
  !! unclaimed so the default storage formulation assembles the water column
  !! first and SWI adds the salt-column correction; a saltwater model claims
  !! its cells, so the default skips them and SWI supplies the salt column.
  !<
  subroutine swisto_fc(this, kiter, matrix_sln, rhs, idxglo, h_old, h_new)
    class(SwiStoFormulationType), intent(inout) :: this
    integer(I4B), intent(in) :: kiter
    class(MatrixBaseType), pointer, intent(inout) :: matrix_sln
    real(DP), dimension(:), intent(inout) :: rhs
    integer(I4B), dimension(:), intent(in) :: idxglo
    real(DP), dimension(:), intent(in) :: h_old
    real(DP), dimension(:), intent(in) :: h_new
    ! local
    integer(I4B) :: n
    !
    call swisto_set_old_ss_sy(this)
    do n = 1, this%sto%dis%nodes
      if (.not. this%is_active(n)) cycle
      call swisto_fc_node(this, n, matrix_sln, rhs, idxglo, h_old, h_new)
    end do
  end subroutine swisto_fc

  !> @brief SWI STO formulation: storage Newton terms over all SWI cells.
  !<
  subroutine swisto_fn(this, kiter, matrix_sln, rhs, idxglo, h_old, h_new)
    class(SwiStoFormulationType), intent(inout) :: this
    integer(I4B), intent(in) :: kiter
    class(MatrixBaseType), pointer, intent(inout) :: matrix_sln
    real(DP), dimension(:), intent(inout) :: rhs
    integer(I4B), dimension(:), intent(in) :: idxglo
    real(DP), dimension(:), intent(in) :: h_old
    real(DP), dimension(:), intent(in) :: h_new
    ! local
    integer(I4B) :: n
    !
    call swisto_set_old_ss_sy(this)
    do n = 1, this%sto%dis%nodes
      if (.not. this%is_active(n)) cycle
      call swisto_fn_node(this, n, matrix_sln, rhs, idxglo, h_old, h_new)
    end do
  end subroutine swisto_fn

  !> @brief SWI STO formulation: storage flows over all SWI cells.
  !<
  subroutine swisto_cq(this, flowja, h_new, h_old)
    class(SwiStoFormulationType), intent(inout) :: this
    real(DP), dimension(:), intent(inout) :: flowja
    real(DP), dimension(:), intent(in) :: h_new
    real(DP), dimension(:), intent(in) :: h_old
    ! local
    integer(I4B) :: n
    !
    call swisto_set_old_ss_sy(this)
    do n = 1, this%sto%dis%nodes
      if (.not. this%is_active(n)) cycle
      call swisto_cq_node(this, n, flowja, h_new, h_old)
    end do
  end subroutine swisto_cq

  !> @brief SWI STO formulation: add SWI storage to the model budget
  !<
  subroutine swisto_bd(this, isuppress_output, model_budget)
    use TdisModule, only: delt
    use BudgetModule, only: BudgetType, rate_accumulator
    class(SwiStoFormulationType), intent(inout) :: this
    integer(I4B), intent(in) :: isuppress_output
    type(BudgetType), intent(inout) :: model_budget
    real(DP) :: rin, rout
    call rate_accumulator(this%swi%storage, rin, rout)
    call model_budget%addentry(rin, rout, delt, budtxt(1), &
                               isuppress_output, '     SWI')
  end subroutine swisto_bd

  !> @brief SWI STO formulation: save SWI storage cell-by-cell flows
  !<
  subroutine swisto_save_flows(this, iprint, ibinun)
    class(SwiStoFormulationType), intent(inout) :: this
    integer(I4B), intent(in) :: iprint
    integer(I4B), intent(in) :: ibinun
    integer(I4B) :: nvaluesp, nwidthp
    character(len=1) :: cdatafmp = ' ', editdesc = ' '
    real(DP) :: dinact
    if (ibinun /= 0) then
      dinact = DZERO
      call this%swi%dis%record_array(this%swi%storage, this%swi%iout, iprint, &
                                     -ibinun, budtxt(1), cdatafmp, nvaluesp, &
                                     nwidthp, editdesc, dinact)
    end if
  end subroutine swisto_save_flows

  !> @brief SWI STO formulation: releasable stored volume (L3) in cell n
  !!
  !! Not available for cells that use the SWI formulation. SWI storage
  !! depends on the freshwater and saltwater heads together, so it cannot be
  !! calculated from the head of one model alone. Stops with an error.
  !<
  function swisto_stored_volume(this, n, h) result(vol)
    class(SwiStoFormulationType), intent(in) :: this
    integer(I4B), intent(in) :: n !< reduced node number
    real(DP), intent(in) :: h !< head
    real(DP) :: vol !< stored volume
    ! local
    character(len=LINELENGTH) :: cellstr
    !
    vol = DZERO
    call this%swi%dis%noder_to_string(n, cellstr)
    write (errmsg, '(a,a,a)') 'The stored volume of cell ', &
      trim(adjustl(cellstr)), ' is not available because the cell uses the &
      &SWI formulation.'
    call store_error(errmsg, terminate=.true.)
  end function swisto_stored_volume

  !> @brief SWI STO formulation: point at the STO Package's previous SS and SY
  !!
  !! When storage changes are integrated (TVS), STO keeps the previous time
  !! step's SS and SY in arrays it allocates on first use, during sto_rp, so
  !! the pointers are set here rather than in swi_ar.
  !<
  subroutine swisto_set_old_ss_sy(this)
    class(SwiStoFormulationType), intent(inout) :: this
    if (this%sto%integratechanges == 0) return
    if (.not. associated(this%swi%oldss)) then
      call mem_setptr(this%swi%oldss, 'OLDSS', this%sto%memoryPath)
    end if
    if (.not. associated(this%swi%oldsy)) then
      ! STO keeps a previous SY only when some cell is convertible; otherwise
      ! SY is used by SWI alone and does not change between time steps
      if (this%sto%iusesy == 1) then
        call mem_setptr(this%swi%oldsy, 'OLDSY', this%sto%memoryPath)
      else
        this%swi%oldsy => this%swi%sy
      end if
    end if
  end subroutine swisto_set_old_ss_sy

  !> @brief Saltwater share of the water column, S^s / S^w
  !!
  !! The freshwater compressible storage is the water-column (S^w) term less
  !! the saltwater share of it, so the freshwater part is S^f / S^w of the
  !! water-column term. In a confined cell S^w = 1 and the share is S^s.
  !! S^s does not exceed S^w (get_zetasat), but the share is limited to one
  !! for safety; an empty water column has no compressible storage.
  !<
  pure function salt_share(ssat, wsat) result(share)
    real(DP), intent(in) :: ssat !< saltwater saturated cell fraction S^s
    real(DP), intent(in) :: wsat !< water-column saturated cell fraction S^w
    real(DP) :: share
    if (wsat > DZERO) then
      share = min(ssat / wsat, DONE)
    else
      share = DONE
    end if
  end function salt_share

  !> @brief SWI STO formulation: freshwater storage fill for cell n.
  !! The freshwater storage is the difference of two bottom-referenced
  !! columns, S^f = S^w - S^s: the water column (S^w) is filled by the STO
  !! default, and the salt column (S^s) is subtracted here. Each contribution is
  !! residual-consistent (its aterm*h - rhsterm equals the smoothed storage rate),
  !! so it converges under Picard on its own; the smoothed-tangent upgrade for the
  !! interface-movement (drainable) term is added in swisto_fn (Newton only).
  !<
  subroutine swisto_fc_node(this, n, matrix_sln, rhs, idxglo, h_old, h_new)
    use TdisModule, only: delt
    use GwfStorageUtilsModule, only: SsCapacity, SyCapacity, SsTerms
    class(SwiStoFormulationType), intent(inout) :: this
    integer(I4B), intent(in) :: n
    class(MatrixBaseType), pointer, intent(inout) :: matrix_sln
    real(DP), dimension(:), intent(inout) :: rhs
    integer(I4B), dimension(:), intent(in) :: idxglo
    real(DP), dimension(:), intent(in) :: h_old
    real(DP), dimension(:), intent(in) :: h_new
    ! local
    type(GwfStoType), pointer :: sto
    integer(I4B) :: idiag
    real(DP) :: tled, tp, bt, tthk
    real(DP) :: sc1, rho1, rho1old, sc2, rho2, rho2old
    real(DP) :: snew, sold, ssnew, ssold, aterm, rhsterm, rate_s, fsalt
    !
    sto => this%sto
    if (this%swi%ibound(n) < 1) return
    ! -- saltwater model: storage over the salt column S^s (driven by h^s)
    if (this%swi%isaltwater == 1) then
      call swisto_fc_salt(this, n, matrix_sln, rhs, idxglo, h_old, h_new)
      return
    end if
    tled = DONE / delt
    idiag = sto%dis%con%ia(n)
    tp = sto%dis%top(n)
    bt = sto%dis%bot(n)
    tthk = tp - bt
    !
    ! -- water column (S^w) is assembled by the default storage formulation,
    !    which runs first because a freshwater model does not claim its cells;
    !    SWI adds only the salt-column correction below
    !
    ! -- salt column (S^s) smoothed saturated cell fractions: S^s = sat(zeta)
    ssnew = sQuadraticSaturation(tp, bt, &
                                 this%swi%get_zetasat(n, sto%iconvert(n)), &
                                 sto%satomega)
    ssold = sQuadraticSaturation(tp, bt, &
                                 this%swi%get_zetasatold(n, sto%iconvert(n)), &
                                 sto%satomega)
    !
    ! -- compressible (Ss): subtract the saltwater share of the S^w term
    if (sto%iconvert(n) == 0) then
      sold = DONE
      snew = DONE
    else
      sold = sQuadraticSaturation(tp, bt, h_old(n), sto%satomega)
      snew = sQuadraticSaturation(tp, bt, h_new(n), sto%satomega)
    end if
    sc1 = SsCapacity(sto%istor_coef, tp, bt, sto%dis%area(n), sto%ss(n))
    rho1 = sc1 * tled
    if (sto%integratechanges /= 0) then
      rho1old = SsCapacity(sto%istor_coef, tp, bt, sto%dis%area(n), &
                           this%swi%oldss(n)) * tled
    else
      rho1old = rho1
    end if
    call SsTerms(sto%iconvert(n), sto%iorig_ss, sto%iconf_ss, tp, bt, &
                 rho1, rho1old, snew, sold, h_new(n), h_old(n), aterm, rhsterm)
    fsalt = salt_share(ssnew, snew)
    aterm = aterm * fsalt
    rhsterm = rhsterm * fsalt
    call matrix_sln%add_value_pos(idxglo(idiag), -aterm)
    rhs(n) = rhs(n) - rhsterm
    !
    ! -- drainable (Sy) salt column, residual-consistent chord. The residual
    !    contribution is -rate_s (freshwater = water - salt), applied always;
    !    the chord diagonal d(-rate_s)/dh ~ -alphaf*rho2 (interior) is applied
    !    only while the interface is within the cell. swisto_fn upgrades this
    !    chord to the smoothed interface tangent under Newton.
    sc2 = SyCapacity(sto%dis%area(n), this%swi%sy(n))
    rho2 = sc2 * tled
    if (sto%integratechanges /= 0) then
      rho2old = SyCapacity(sto%dis%area(n), this%swi%oldsy(n)) * tled
    else
      rho2old = rho2
    end if
    rate_s = rho2old * tthk * ssold - rho2 * tthk * ssnew
    if (ssnew > DZERO .and. ssnew < DONE) then
      aterm = rho2 * this%swi%get_dzetasat(n, sto%iconvert(n))
    else
      aterm = DZERO
    end if
    rhsterm = aterm * h_new(n) + rate_s
    call matrix_sln%add_value_pos(idxglo(idiag), aterm)
    rhs(n) = rhs(n) + rhsterm
  end subroutine swisto_fc_node

  !> @brief SWI STO formulation: storage Newton terms for cell n. Upgrades the
  !! residual-consistent chord diagonals filled in swisto_fc to the exact smoothed
  !! tangents: the water column via the STO default, and the salt column via the
  !! interface-movement delta. The delta cancels at convergence (the residual is
  !! set in swisto_fc), so it only sharpens the Jacobian. Called only when Newton
  !! is active (sto_fn dispatch).
  !<
  subroutine swisto_fn_node(this, n, matrix_sln, rhs, idxglo, h_old, h_new)
    use TdisModule, only: delt
    use GwfStorageUtilsModule, only: SyCapacity
    class(SwiStoFormulationType), intent(inout) :: this
    integer(I4B), intent(in) :: n
    class(MatrixBaseType), pointer, intent(inout) :: matrix_sln
    real(DP), dimension(:), intent(inout) :: rhs
    integer(I4B), dimension(:), intent(in) :: idxglo
    real(DP), dimension(:), intent(in) :: h_old
    real(DP), dimension(:), intent(in) :: h_new
    ! local
    type(GwfStoType), pointer :: sto
    integer(I4B) :: idiag
    real(DP) :: tled, tp, bt, tthk
    real(DP) :: sc2, rho2, ssnew, sderiv, a_fn, zsat, dz
    !
    sto => this%sto
    if (this%swi%ibound(n) < 1) return
    ! -- saltwater model: salt-column interface tangent (driven by h^s)
    if (this%swi%isaltwater == 1) then
      call swisto_fn_salt(this, n, matrix_sln, rhs, idxglo, h_new)
      return
    end if
    !
    ! -- water column (S^w) Newton tangent comes from the default storage
    !    formulation; SWI adds only the salt-column tangent below
    !
    ! -- salt column (S^s): smoothed interface tangent delta over the chord in
    !    swisto_fc, applied only while the interface is within the cell
    tled = DONE / delt
    idiag = sto%dis%con%ia(n)
    tp = sto%dis%top(n)
    bt = sto%dis%bot(n)
    tthk = tp - bt
    zsat = this%swi%get_zetasat(n, sto%iconvert(n))
    ssnew = sQuadraticSaturation(tp, bt, zsat, sto%satomega)
    if (ssnew > DZERO .and. ssnew < DONE) then
      sc2 = SyCapacity(sto%dis%area(n), this%swi%sy(n))
      rho2 = sc2 * tled
      sderiv = sQuadraticSaturationDerivative(tp, bt, zsat, sto%satomega)
      dz = this%swi%get_dzetasat(n, sto%iconvert(n))
      ! net salt tangent d(-rate_s)/dh = dz*rho2*tthk*sderiv, with dz the
      ! derivative of the interface used for the fraction (-alphaf, or one
      ! where it is limited to the head); the fc chord was dz*rho2, so the fn
      ! delta is -dz*rho2*(1 - tthk*sderiv)
      a_fn = -dz * rho2 * (DONE - tthk * sderiv)
      call matrix_sln%add_value_pos(idxglo(idiag), a_fn)
      rhs(n) = rhs(n) + a_fn * h_new(n)
    end if
  end subroutine swisto_fn_node

  !> @brief SWI STO formulation: freshwater storage rate for cell n.
  !! The water column (S^w) rate comes from the STO default (fills
  !! strgss/strgsy and flowja); the salt-column (S^s) correction is subtracted
  !! here. The interface-movement (drainable) rate is reported separately as the
  !! SWI storage term (swi%storage) -- the fresh<->salt conversion volume -- and
  !! also added to flowja.
  !<
  subroutine swisto_cq_node(this, n, flowja, h_new, h_old)
    use TdisModule, only: delt
    use GwfStorageUtilsModule, only: SsCapacity, SyCapacity, SsTerms
    class(SwiStoFormulationType), intent(inout) :: this
    integer(I4B), intent(in) :: n
    real(DP), dimension(:), intent(inout) :: flowja
    real(DP), dimension(:), intent(in) :: h_new
    real(DP), dimension(:), intent(in) :: h_old
    ! local
    type(GwfStoType), pointer :: sto
    integer(I4B) :: idiag
    real(DP) :: tled, tp, bt, tthk
    real(DP) :: sc1, rho1, rho1old, sc2, rho2, rho2old
    real(DP) :: snew, sold, ssnew, ssold, aterm, rhsterm, rate, rate_s
    !
    sto => this%sto
    this%swi%storage(n) = DZERO
    ! -- saltwater model: storage over the salt column S^s (driven by h^s)
    if (this%swi%isaltwater == 1) then
      call swisto_cq_salt(this, n, flowja, h_new, h_old)
      return
    end if
    ! -- water column (S^w) rate (strgss/strgsy) is filled by the default
    !    storage formulation; SWI accumulates its salt-column correction
    if (sto%iss == 1) return
    if (this%swi%ibound(n) < 1) return
    tled = DONE / delt
    idiag = sto%dis%con%ia(n)
    tp = sto%dis%top(n)
    bt = sto%dis%bot(n)
    tthk = tp - bt
    ssnew = sQuadraticSaturation(tp, bt, &
                                 this%swi%get_zetasat(n, sto%iconvert(n)), &
                                 sto%satomega)
    ssold = sQuadraticSaturation(tp, bt, &
                                 this%swi%get_zetasatold(n, sto%iconvert(n)), &
                                 sto%satomega)
    !
    ! -- compressible (Ss): subtract the saltwater share from strgss and flowja
    if (sto%iconvert(n) == 0) then
      sold = DONE
      snew = DONE
    else
      sold = sQuadraticSaturation(tp, bt, h_old(n), sto%satomega)
      snew = sQuadraticSaturation(tp, bt, h_new(n), sto%satomega)
    end if
    sc1 = SsCapacity(sto%istor_coef, tp, bt, sto%dis%area(n), sto%ss(n))
    rho1 = sc1 * tled
    if (sto%integratechanges /= 0) then
      rho1old = SsCapacity(sto%istor_coef, tp, bt, sto%dis%area(n), &
                           this%swi%oldss(n)) * tled
    else
      rho1old = rho1
    end if
    call SsTerms(sto%iconvert(n), sto%iorig_ss, sto%iconf_ss, tp, bt, &
                 rho1, rho1old, snew, sold, h_new(n), h_old(n), &
                 aterm, rhsterm, rate)
    rate = salt_share(ssnew, snew) * rate
    sto%strgss(n) = sto%strgss(n) - rate
    flowja(idiag) = flowja(idiag) - rate
    !
    ! -- drainable (Sy): interface-movement storage. The SWI storage budget term
    !    is the salt-column rate (the fresh<->salt conversion volume), which is
    !    also added to flowja to complete the freshwater storage.
    sc2 = SyCapacity(sto%dis%area(n), this%swi%sy(n))
    rho2 = sc2 * tled
    if (sto%integratechanges /= 0) then
      rho2old = SyCapacity(sto%dis%area(n), this%swi%oldsy(n)) * tled
    else
      rho2old = rho2
    end if
    rate_s = rho2old * tthk * ssold - rho2 * tthk * ssnew
    this%swi%storage(n) = -rate_s
    flowja(idiag) = flowja(idiag) + this%swi%storage(n)
  end subroutine swisto_cq_node

  !> @brief SWI STO formulation (saltwater model): storage fill for cell n. The
  !! saltwater storage is over the salt column S^s = sat(zeta), which is
  !! bottom-referenced and driven by h^s (dzeta/dh^s = alphas).
  !! Residual-consistent chord in fc; the smoothed interface tangent is added
  !! in swisto_fn_salt.
  !<
  subroutine swisto_fc_salt(this, n, matrix_sln, rhs, idxglo, h_old, h_new)
    use TdisModule, only: delt
    use GwfStorageUtilsModule, only: SsCapacity, SyCapacity, SsTerms
    class(SwiStoFormulationType), intent(inout) :: this
    integer(I4B), intent(in) :: n
    class(MatrixBaseType), pointer, intent(inout) :: matrix_sln
    real(DP), dimension(:), intent(inout) :: rhs
    integer(I4B), dimension(:), intent(in) :: idxglo
    real(DP), dimension(:), intent(in) :: h_old
    real(DP), dimension(:), intent(in) :: h_new
    ! local
    type(GwfStoType), pointer :: sto
    integer(I4B) :: idiag
    real(DP) :: tled, tp, bt, tthk
    real(DP) :: sc1, rho1, rho1old, sc2, rho2, rho2old
    real(DP) :: ssnew, ssold, aterm, rhsterm, rate_s
    !
    sto => this%sto
    tled = DONE / delt
    idiag = sto%dis%con%ia(n)
    tp = sto%dis%top(n)
    bt = sto%dis%bot(n)
    tthk = tp - bt
    ssnew = sQuadraticSaturation(tp, bt, &
                                 this%swi%get_zetasat(n, sto%iconvert(n)), &
                                 sto%satomega)
    ssold = sQuadraticSaturation(tp, bt, &
                                 this%swi%get_zetasatold(n, sto%iconvert(n)), &
                                 sto%satomega)
    !
    ! -- compressible (Ss) over the salt column, driven by h^s. The saltwater
    !    zone is always fully saturated, so Ss applies over its whole thickness:
    !    the confined form for a full cell, scaled by S^s, as for the freshwater
    !    correction. The rate is then Ss x zone thickness x change in h^s and
    !    does not depend on the elevation datum; interface movement is carried
    !    by the Sy term below. SS_CONFINED_ONLY and ORIGINAL_SPECIFIC_STORAGE
    !    therefore do not apply in the saltwater model.
    sc1 = SsCapacity(sto%istor_coef, tp, bt, sto%dis%area(n), sto%ss(n))
    rho1 = sc1 * tled
    if (sto%integratechanges /= 0) then
      rho1old = SsCapacity(sto%istor_coef, tp, bt, sto%dis%area(n), &
                           this%swi%oldss(n)) * tled
    else
      rho1old = rho1
    end if
    call SsTerms(0, 0, 0, tp, bt, rho1, rho1old, DONE, DONE, &
                 h_new(n), h_old(n), aterm, rhsterm)
    aterm = aterm * ssnew
    rhsterm = rhsterm * ssnew
    call matrix_sln%add_value_pos(idxglo(idiag), aterm)
    rhs(n) = rhs(n) + rhsterm
    !
    ! -- drainable (Sy) over the salt column, residual-consistent chord. The
    !    residual contribution is +rate_s (the saltwater's own storage); the
    !    chord diagonal d(rate_s)/dh^s ~ -alphas*rho2 (interior) is applied only
    !    while the interface is within the cell.
    sc2 = SyCapacity(sto%dis%area(n), this%swi%sy(n))
    rho2 = sc2 * tled
    if (sto%integratechanges /= 0) then
      rho2old = SyCapacity(sto%dis%area(n), this%swi%oldsy(n)) * tled
    else
      rho2old = rho2
    end if
    rate_s = rho2old * tthk * ssold - rho2 * tthk * ssnew
    if (ssnew > DZERO .and. ssnew < DONE) then
      aterm = -rho2 * this%swi%get_dzetasat(n, sto%iconvert(n))
    else
      aterm = DZERO
    end if
    rhsterm = aterm * h_new(n) - rate_s
    call matrix_sln%add_value_pos(idxglo(idiag), aterm)
    rhs(n) = rhs(n) + rhsterm
  end subroutine swisto_fc_salt

  !> @brief SWI STO formulation (saltwater model): storage Newton tangent for
  !! cell n. Upgrades the salt-column chord diagonal in swisto_fc_salt to the
  !! smoothed interface tangent (alphas chain rule). Newton only.
  !<
  subroutine swisto_fn_salt(this, n, matrix_sln, rhs, idxglo, h_new)
    use TdisModule, only: delt
    use GwfStorageUtilsModule, only: SyCapacity
    class(SwiStoFormulationType), intent(inout) :: this
    integer(I4B), intent(in) :: n
    class(MatrixBaseType), pointer, intent(inout) :: matrix_sln
    real(DP), dimension(:), intent(inout) :: rhs
    integer(I4B), dimension(:), intent(in) :: idxglo
    real(DP), dimension(:), intent(in) :: h_new
    ! local
    type(GwfStoType), pointer :: sto
    integer(I4B) :: idiag
    real(DP) :: tled, tp, bt, tthk
    real(DP) :: sc2, rho2, ssnew, sderiv, a_fn, zsat, dz
    !
    sto => this%sto
    tled = DONE / delt
    idiag = sto%dis%con%ia(n)
    tp = sto%dis%top(n)
    bt = sto%dis%bot(n)
    tthk = tp - bt
    zsat = this%swi%get_zetasat(n, sto%iconvert(n))
    ssnew = sQuadraticSaturation(tp, bt, zsat, sto%satomega)
    if (ssnew > DZERO .and. ssnew < DONE) then
      sc2 = SyCapacity(sto%dis%area(n), this%swi%sy(n))
      rho2 = sc2 * tled
      sderiv = sQuadraticSaturationDerivative(tp, bt, zsat, sto%satomega)
      dz = this%swi%get_dzetasat(n, sto%iconvert(n))
      ! net salt tangent d(rate_s)/dh^s = -dz*rho2*tthk*sderiv, with dz the
      ! derivative of the interface used for the fraction (alphas, or one
      ! where it is limited to the head); the fc chord was -dz*rho2, so the fn
      ! delta is dz*rho2*(1 - tthk*sderiv)
      a_fn = dz * rho2 * (DONE - tthk * sderiv)
      call matrix_sln%add_value_pos(idxglo(idiag), a_fn)
      rhs(n) = rhs(n) + a_fn * h_new(n)
    end if
  end subroutine swisto_fn_salt

  !> @brief SWI STO formulation (saltwater model): storage rate for cell n. The
  !! salt-column storage is the saltwater model's own storage. It is reported
  !! through the SWI storage term (swi%storage) and flowja; the STO storage
  !! arrays (strgss/strgsy) are set to zero for the cell.
  !<
  subroutine swisto_cq_salt(this, n, flowja, h_new, h_old)
    use TdisModule, only: delt
    use GwfStorageUtilsModule, only: SsCapacity, SyCapacity, SsTerms
    class(SwiStoFormulationType), intent(inout) :: this
    integer(I4B), intent(in) :: n
    real(DP), dimension(:), intent(inout) :: flowja
    real(DP), dimension(:), intent(in) :: h_new
    real(DP), dimension(:), intent(in) :: h_old
    ! local
    type(GwfStoType), pointer :: sto
    integer(I4B) :: idiag
    real(DP) :: tled, tp, bt, tthk
    real(DP) :: sc1, rho1, rho1old, sc2, rho2, rho2old
    real(DP) :: ssnew, ssold, aterm, rhsterm, ratess, ratesy
    !
    sto => this%sto
    sto%strgss(n) = DZERO
    sto%strgsy(n) = DZERO
    if (sto%iss == 1) return
    if (this%swi%ibound(n) < 1) return
    tled = DONE / delt
    idiag = sto%dis%con%ia(n)
    tp = sto%dis%top(n)
    bt = sto%dis%bot(n)
    tthk = tp - bt
    ssnew = sQuadraticSaturation(tp, bt, &
                                 this%swi%get_zetasat(n, sto%iconvert(n)), &
                                 sto%satomega)
    ssold = sQuadraticSaturation(tp, bt, &
                                 this%swi%get_zetasatold(n, sto%iconvert(n)), &
                                 sto%satomega)
    !
    ! -- compressible (Ss) rate
    sc1 = SsCapacity(sto%istor_coef, tp, bt, sto%dis%area(n), sto%ss(n))
    rho1 = sc1 * tled
    if (sto%integratechanges /= 0) then
      rho1old = SsCapacity(sto%istor_coef, tp, bt, sto%dis%area(n), &
                           this%swi%oldss(n)) * tled
    else
      rho1old = rho1
    end if
    ! -- same full-zone form as swisto_fc_salt
    call SsTerms(0, 0, 0, tp, bt, rho1, rho1old, DONE, DONE, &
                 h_new(n), h_old(n), aterm, rhsterm, ratess)
    ratess = ratess * ssnew
    !
    ! -- drainable (Sy) rate over the salt column
    sc2 = SyCapacity(sto%dis%area(n), this%swi%sy(n))
    rho2 = sc2 * tled
    if (sto%integratechanges /= 0) then
      rho2old = SyCapacity(sto%dis%area(n), this%swi%oldsy(n)) * tled
    else
      rho2old = rho2
    end if
    ratesy = rho2old * tthk * ssold - rho2 * tthk * ssnew
    !
    ! -- the saltwater storage is reported through the always-on SWI budget term
    !    (matches how the freshwater interface storage is reported), so it does
    !    not depend on the STO iusesy flag
    this%swi%storage(n) = ratess + ratesy
    flowja(idiag) = flowja(idiag) + this%swi%storage(n)
  end subroutine swisto_cq_salt

end module GwfSwiModule
