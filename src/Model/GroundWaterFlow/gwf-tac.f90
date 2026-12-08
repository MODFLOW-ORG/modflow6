!> @brief Transient active cell (TAC) package
!!
!! Deactivate and reactivate cells of a GWF model during a simulation.
!<
module GwfTacModule
  use KindModule, only: DP, I4B, LGP
  use ConstantsModule, only: DZERO, DONE, DNODATA, DHDRY, LINELENGTH, &
                             LENVARNAME
  use SimVariablesModule, only: errmsg
  use SimModule, only: store_error, store_error_filename, count_errors
  use NumericalPackageModule, only: NumericalPackageType
  use BaseDisModule, only: DisBaseType
  use GwfNpfModule, only: GwfNpfType
  use MemoryManagerModule, only: mem_allocate, mem_deallocate, mem_setptr
  use CharacterStringModule, only: CharacterStringType
  use StorageProviderModule, only: StorageProviderType
  use GwfStoModule, only: GwfStoType
  use TdisModule, only: kper, kstp

  implicit none

  private
  public :: GwfTacType
  public :: tac_cr
  public :: tac_action, tac_check_change
  public :: TAC_INACTIVE, TAC_HEAD, TAC_HEADPREVIOUS
  public :: TAC_HEADNEIGHBOR, TAC_HEADNBR_WEIGHTED
  public :: TAC_OK, TAC_ERR_INACTIVE, TAC_ERR_ACTIVE, TAC_ERR_NOPREVIOUS

  ! -- period actions
  integer(I4B), parameter :: TAC_INACTIVE = 1
  integer(I4B), parameter :: TAC_HEAD = 2
  integer(I4B), parameter :: TAC_HEADPREVIOUS = 3
  integer(I4B), parameter :: TAC_HEADNEIGHBOR = 4
  integer(I4B), parameter :: TAC_HEADNBR_WEIGHTED = 5

  ! -- results of checking a change against the cell status
  integer(I4B), parameter :: TAC_OK = 0
  integer(I4B), parameter :: TAC_ERR_INACTIVE = 1
  integer(I4B), parameter :: TAC_ERR_ACTIVE = 2
  integer(I4B), parameter :: TAC_ERR_NOPREVIOUS = 3

  type, extends(NumericalPackageType) :: GwfTacType
    integer(I4B), pointer :: npending => null() !< number of changes waiting for advance
    integer(I4B), pointer :: iinitsat => null() !< saturation of starting inactive cells set
    integer(I4B), pointer :: icellstatusout => null() !< unit of the cell status file
    integer(I4B), pointer :: iinitstatus => null() !< starting status written
    real(DP), dimension(:), pointer, contiguous :: dstatus => null() !< cell status written to the file
    integer(I4B), dimension(:), pointer, contiguous :: ibound => null() !< model ibound
    real(DP), dimension(:), pointer, contiguous :: hnew => null() !< model head
    real(DP), dimension(:), pointer, contiguous :: hold => null() !< model head at the end of the previous time step
    type(GwfNpfType), pointer :: npf => null() !< model NPF package
    integer(I4B), dimension(:), pointer, contiguous :: istatus => null() !< model TAC cell status: 1 active, 0 inactive
    real(DP), dimension(:), pointer, contiguous :: hprevious => null() !< head saved at deactivation
    real(DP), dimension(:), pointer, contiguous :: satprevious => null() !< saturation saved at deactivation
    integer(I4B), dimension(:), pointer, contiguous :: pendnode => null() !< reduced node of each change
    integer(I4B), dimension(:), pointer, contiguous :: pendnodeu => null() !< user node of each change
    integer(I4B), dimension(:), pointer, contiguous :: pendaction => null() !< action of each change
    integer(I4B), dimension(:), pointer, contiguous :: imark => null() !< period a cell was last listed
    ! -- water account
    class(StorageProviderType), pointer :: provider => null() !< model storage provider, if STO is active
    type(GwfStoType), pointer :: sto => null() !< model STO package, if active
    integer(I4B), pointer :: iss => null() !< model steady-state flag
    integer(I4B), pointer :: nchg => null() !< number of cells changed this time step
    integer(I4B), pointer :: ncelladd => null() !< cells reactivated this time step
    integer(I4B), pointer :: ncellrem => null() !< cells deactivated this time step
    integer(I4B), pointer :: ncumadd => null() !< cells reactivated since the start
    integer(I4B), pointer :: ncumrem => null() !< cells deactivated since the start
    real(DP), pointer :: voladd => null() !< water added this time step
    real(DP), pointer :: volrem => null() !< water removed this time step
    real(DP), pointer :: cumadd => null() !< water added since the start
    real(DP), pointer :: cumrem => null() !< water removed since the start
    integer(I4B), dimension(:), pointer, contiguous :: chgnode => null() !< cells changed this time step
    integer(I4B), dimension(:), pointer, contiguous :: chgheadu => null() !< user node of a change made with HEAD, or 0
    real(DP), dimension(:), pointer, contiguous :: chgadd => null() !< water added to each changed cell
    real(DP), dimension(:), pointer, contiguous :: chgrem => null() !< water removed from each changed cell
  contains
    procedure :: tac_ar
    procedure :: tac_rp
    procedure :: tac_ad
    procedure :: tac_da
    procedure :: tac_ot_account
    procedure :: tac_save_model_flows
    procedure :: tac_ot_cellstatus
    procedure :: allocate_scalars => tac_allocate_scalars
    procedure, private :: tac_allocate_arrays
    procedure, private :: source_options
    procedure, private :: source_griddata
    procedure, private :: cellid_to_nodeu
    procedure, private :: apply_change
    procedure, private :: reactivate
    procedure, private :: set_head
    procedure, private :: retry_added_volume
    procedure, private :: fill_neighbors
    procedure, private :: stored_volume
    procedure, private :: record_change
    procedure, private :: write_cellstatus
  end type GwfTacType

contains

  !> @brief Create a new TAC package object
  !<
  subroutine tac_cr(tacobj, name_model, mempath, inunit, iout)
    type(GwfTacType), pointer :: tacobj !< TAC package object
    character(len=*), intent(in) :: name_model !< name of model
    character(len=*), intent(in) :: mempath !< input context memory path
    integer(I4B), intent(in) :: inunit !< package input flag
    integer(I4B), intent(in) :: iout !< model listing file unit
    !
    allocate (tacobj)
    call tacobj%set_names(1, name_model, 'TAC', 'TAC', mempath)
    call tacobj%allocate_scalars()
    tacobj%inunit = inunit
    tacobj%iout = iout
  end subroutine tac_cr

  !> @brief Allocate and read, and apply the starting status
  !!
  !! Called before NPF allocates and reads its input.
  !<
  subroutine tac_ar(this, dis, ibound, hnew, hold, npf, tacstatus, iss)
    class(GwfTacType) :: this !< TAC package object
    class(DisBaseType), pointer, intent(in) :: dis !< model discretization
    integer(I4B), dimension(:), pointer, contiguous :: ibound !< model ibound
    real(DP), dimension(:), pointer, contiguous :: hnew !< model head
    real(DP), dimension(:), pointer, contiguous :: hold !< model previous head
    type(GwfNpfType), pointer, intent(in) :: npf !< model NPF package
    integer(I4B), dimension(:), pointer, contiguous :: tacstatus !< model TAC cell status
    integer(I4B), pointer, intent(in) :: iss !< model steady-state flag
    ! -- local
    integer(I4B) :: n
    character(len=LINELENGTH) :: cellstr
    !
    write (this%iout, '(/,1x,a,/,1x,a)') &
      'TAC -- TRANSIENT ACTIVE CELL PACKAGE', &
      'INPUT READ FROM MEMPATH: '//trim(this%input_mempath)
    !
    this%dis => dis
    this%ibound => ibound
    this%hnew => hnew
    this%hold => hold
    this%npf => npf
    this%istatus => tacstatus
    this%iss => iss
    call this%tac_allocate_arrays(dis%nodes)
    call this%source_options()
    call this%source_griddata()
    !
    ! -- cells inactive at the start have no head and no previous head
    do n = 1, dis%nodes
      if (this%istatus(n) == 0) then
        this%ibound(n) = 0
        this%hnew(n) = this%npf%hnoflo
        !
        ! -- THICKSTRT needs a starting head, which an inactive cell lacks
        if (this%npf%ithickstrt /= 0 .and. this%npf%icelltype(n) < 0) then
          call this%dis%noder_to_string(n, cellstr)
          write (errmsg, '(a,a,a)') 'Cell ', trim(adjustl(cellstr)), &
            ' is inactive at the start (ISTATUS) and uses THICKSTRT, &
            &which needs a starting head. Start the cell active or set &
            &its ICELLTYPE to be positive.'
          call store_error(errmsg)
        end if
      end if
    end do
    !
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if
  end subroutine tac_ar

  !> @brief Read the period entries and check them against the cell status
  !<
  subroutine tac_rp(this)
    class(GwfTacType) :: this !< TAC package object
    ! -- local
    integer(I4B), pointer :: iper
    integer(I4B), pointer :: nbound
    type(CharacterStringType), dimension(:), pointer, contiguous :: settings
    integer(I4B), dimension(:, :), pointer, contiguous :: cellid
    integer(I4B) :: i, k, n, nodeu, iaction
    character(len=LENVARNAME) :: setting
    character(len=LINELENGTH) :: cellstr
    !
    call mem_setptr(iper, 'IPER', this%input_mempath)
    if (iper /= kper) return
    call mem_setptr(nbound, 'NBOUND', this%input_mempath)
    call mem_setptr(settings, 'SETTING', this%input_mempath)
    call mem_setptr(cellid, 'CELLID', this%input_mempath)
    !
    if (this%iprpak /= 0) then
      write (this%iout, '(/,1x,a,i0)') &
        'TAC CELL STATUS CHANGES FOR PERIOD ', kper
    end if
    !
    this%npending = 0
    do i = 1, nbound
      nodeu = this%cellid_to_nodeu(i)
      n = 0
      if (nodeu > 0 .and. nodeu <= this%dis%nodesuser) then
        n = this%dis%get_nodenumber(nodeu, 0)
      end if
      if (n < 1) then
        write (cellstr, '(*(i0,:,1x))') (cellid(k, i), k=1, this%dis%ndim)
        write (errmsg, '(a,a,a,i0,a)') 'CELLID (', &
          trim(cellstr), ') at PERIOD row ', i, ' is not a cell of the &
          &model grid: it is outside the grid or removed with IDOMAIN.'
        call store_error(errmsg)
        cycle
      end if
      call this%dis%noder_to_string(n, cellstr)
      !
      ! -- a cell can be listed once in a period
      if (this%imark(n) == kper) then
        write (errmsg, '(a,a,a)') 'Cell ', trim(adjustl(cellstr)), &
          ' is listed more than once in the TAC PERIOD block.'
        call store_error(errmsg)
        cycle
      end if
      this%imark(n) = kper
      !
      ! -- the input reader accepts only the PERIOD settings
      setting = settings(i)
      iaction = tac_action(setting)
      if (iaction == TAC_INACTIVE .and. this%ibound(n) < 0) then
        write (errmsg, '(a,a,a,i0,a)') 'Cell ', trim(adjustl(cellstr)), &
          ' is made INACTIVE but a CHD package lists it in stress period ', &
          kper, '. Remove the cell from the CHD PERIOD data first.'
        call store_error(errmsg)
      end if
      if (iaction == TAC_HEADNBR_WEIGHTED .and. this%npf%ixt3d /= 0) then
        write (errmsg, '(a,a,a)') 'HEADNBR_WEIGHTED for cell ', &
          trim(adjustl(cellstr)), ' cannot be used with XT3D.'
        call store_error(errmsg)
      end if
      select case (tac_check_change(this%istatus(n), iaction, &
                                    this%hprevious(n) /= DNODATA))
      case (TAC_ERR_INACTIVE)
        write (errmsg, '(a,a,a,i0,a)') 'Cell ', trim(adjustl(cellstr)), &
          ' is made INACTIVE but is already inactive in stress period ', &
          kper, '.'
        call store_error(errmsg)
      case (TAC_ERR_ACTIVE)
        write (errmsg, '(a,a,a,a,a,i0,a)') 'Cell ', trim(adjustl(cellstr)), &
          ' is reactivated with ', trim(setting), &
          ' but is already active in stress period ', kper, '.'
        call store_error(errmsg)
      case (TAC_ERR_NOPREVIOUS)
        write (errmsg, '(a,a,a)') 'Cell ', trim(adjustl(cellstr)), &
          ' has no previous head because it was inactive from the start. &
          &Reactivate it with HEAD or HEADNEIGHBOR.'
        call store_error(errmsg)
      end select
      !
      this%npending = this%npending + 1
      this%pendnode(this%npending) = n
      this%pendnodeu(this%npending) = nodeu
      this%pendaction(this%npending) = iaction
      if (this%iprpak /= 0) then
        write (this%iout, '(4x,a,1x,a)') trim(adjustl(cellstr)), trim(setting)
      end if
    end do
    !
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if
  end subroutine tac_rp

  !> @brief Apply the period's changes at the first time step of the period
  !!
  !! Called after NPF and STO advance, so a reactivated cell takes this time
  !! step's properties. An ATS retry applies no change again; it recomputes
  !! the water added for the retried time step.
  !<
  subroutine tac_ad(this)
    use SimVariablesModule, only: iFailedStepRetry
    class(GwfTacType) :: this !< TAC package object
    ! -- local
    integer(I4B) :: i, n, nneighbor
    character(len=LINELENGTH) :: cellstr
    !
    ! -- a retried time step keeps the changes, and the account, of the try
    if (iFailedStepRetry > 0) call this%retry_added_volume()
    if (iFailedStepRetry == 0) then
      this%nchg = 0
      this%ncelladd = 0
      this%ncellrem = 0
      this%voladd = DZERO
      this%volrem = DZERO
    end if
    !
    ! -- cells inactive from the start have no saturated thickness
    if (this%iinitsat == 0) then
      this%iinitsat = 1
      do n = 1, this%dis%nodes
        if (this%istatus(n) == 0) then
          this%satprevious(n) = this%npf%tac_deactivate_cell(n)
        end if
      end do
    end if
    !
    ! -- explicit changes first, so a HEAD cell can seed a neighbor fill
    nneighbor = 0
    do i = 1, this%npending
      if (this%pendaction(i) == TAC_HEADNEIGHBOR .or. &
          this%pendaction(i) == TAC_HEADNBR_WEIGHTED) then
        nneighbor = nneighbor + 1
        cycle
      end if
      call this%apply_change(this%pendnode(i), this%pendnodeu(i), &
                             this%pendaction(i))
    end do
    if (nneighbor > 0) call this%fill_neighbors(nneighbor)
    !
    ! -- CHD may not list a cell TAC holds inactive
    if (kstp == 1 .and. iFailedStepRetry == 0) then
      do n = 1, this%dis%nodes
        if (this%istatus(n) == 0 .and. this%ibound(n) < 0) then
          call this%dis%noder_to_string(n, cellstr)
          write (errmsg, '(a,a,a,i0,a)') 'A CHD package lists cell ', &
            trim(adjustl(cellstr)), ', which the TAC package holds &
            &inactive, in stress period ', kper, '. Reactivate the cell in &
            &this stress period or remove it from the CHD PERIOD data.'
          call store_error(errmsg)
        end if
      end do
    end if
    !
    ! -- XT3D caches terms of confined connections between active cells
    if (this%npending > 0) call this%npf%tac_update_xt3d()
    this%npending = 0
    !
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if
  end subroutine tac_ad

  !> @brief Recompute the water added to cells reactivated in a retried step
  !!
  !! TVS may give the retried, shorter time step other properties, and a
  !! time-series HEAD another value.
  !<
  subroutine retry_added_volume(this)
    class(GwfTacType) :: this !< TAC package object
    ! -- local
    real(DP), dimension(:), pointer, contiguous :: headinput
    integer(I4B) :: i, n
    real(DP) :: vol
    !
    call mem_setptr(headinput, 'HEAD', this%input_mempath)
    do i = 1, this%nchg
      n = this%chgnode(i)
      if (this%istatus(n) == 0) cycle
      ! -- HEAD may be a time series, now advanced for the retried step
      if (this%chgheadu(i) > 0 .and. this%ibound(n) >= 0) then
        call this%set_head(n, headinput(this%chgheadu(i)))
        if (associated(this%sto)) call this%sto%reset_old_ss_sy(n)
        vol = this%stored_volume(n, this%hold(n))
        this%voladd = this%voladd + vol - this%chgadd(i)
        this%cumadd = this%cumadd + vol - this%chgadd(i)
        this%chgadd(i) = vol
        cycle
      end if
      ! -- a CHD cell and a cell reactivated dry hold no recorded water, and
      !    a zero volume is zero with any storage properties
      if (this%chgadd(i) == DZERO) cycle
      if (associated(this%sto)) call this%sto%reset_old_ss_sy(n)
      vol = this%stored_volume(n, this%hold(n))
      this%voladd = this%voladd + vol - this%chgadd(i)
      this%cumadd = this%cumadd + vol - this%chgadd(i)
      this%chgadd(i) = vol
    end do
  end subroutine retry_added_volume

  !> @brief Deactivate or reactivate one cell
  !<
  subroutine apply_change(this, n, nodeu, iaction)
    class(GwfTacType) :: this !< TAC package object
    integer(I4B), intent(in) :: n !< reduced node number
    integer(I4B), intent(in) :: nodeu !< user node number
    integer(I4B), intent(in) :: iaction !< TAC action
    ! -- local
    real(DP), dimension(:), pointer, contiguous :: headinput
    real(DP) :: h
    !
    select case (iaction)
    case (TAC_INACTIVE)
      call this%record_change(n, .false., &
                              this%stored_volume(n, this%hnew(n), .true.))
      this%hprevious(n) = this%hnew(n)
      this%satprevious(n) = this%npf%tac_deactivate_cell(n)
      this%ibound(n) = 0
      call this%set_head(n, this%npf%hnoflo)
      this%istatus(n) = 0
    case (TAC_HEAD, TAC_HEADPREVIOUS)
      if (iaction == TAC_HEAD) then
        call mem_setptr(headinput, 'HEAD', this%input_mempath)
        h = headinput(nodeu)
      else
        h = this%hprevious(n)
      end if
      call this%reactivate(n, h)
      ! -- an ATS retry reads a time-series HEAD again for the shorter step
      if (iaction == TAC_HEAD) this%chgheadu(this%nchg) = nodeu
    end select
  end subroutine apply_change

  !> @brief Set the head and previous head of cell n
  !!
  !! TAC runs after the head is copied to the previous head, so storage in
  !! the time step starts from h.
  !<
  subroutine set_head(this, n, h)
    class(GwfTacType) :: this !< TAC package object
    integer(I4B), intent(in) :: n !< reduced node number
    real(DP), intent(in) :: h !< head
    !
    this%hnew(n) = h
    this%hold(n) = h
  end subroutine set_head

  !> @brief Make an inactive cell active with head h
  !!
  !! A head of HDRY leaves the cell dry, as NPF leaves a convertible cell
  !! that drains.
  !<
  subroutine reactivate(this, n, h)
    class(GwfTacType) :: this !< TAC package object
    integer(I4B), intent(in) :: n !< reduced node number
    real(DP), intent(in) :: h !< reactivation head
    !
    this%istatus(n) = 1
    ! -- a CHD cell takes the CHD head, so is not left dry
    call this%npf%tac_reactivate_cell(n, this%satprevious(n), &
                                      this%ibound(n) >= 0 .and. h == DHDRY)
    !
    ! -- a cell CHD starts listing takes the CHD head, set by CHD after TAC,
    !    and has no storage
    if (this%ibound(n) < 0) then
      if (h /= DHDRY) call this%set_head(n, h)
      call this%record_change(n, .true., DZERO)
      return
    end if
    call this%set_head(n, h)
    if (h == DHDRY) then
      ! -- NPF has already advanced, so set the old head it would have set
      this%hold(n) = this%npf%tac_dry_hold(n)
      call this%record_change(n, .true., DZERO)
      return
    end if
    !
    ! -- storage starts from the cell's current properties (TVS)
    if (associated(this%sto)) call this%sto%reset_old_ss_sy(n)
    call this%record_change(n, .true., this%stored_volume(n, h))
    this%ibound(n) = 1
  end subroutine reactivate

  !> @brief Reactivate HEADNEIGHBOR cells from their wet active neighbors
  !!
  !! Unreached convertible cells next to a dry cell start dry; others are
  !! an error.
  !<
  subroutine fill_neighbors(this, nneighbor)
    use NeighborFillModule, only: fill_from_neighbors
    class(GwfTacType) :: this !< TAC package object
    integer(I4B), intent(in) :: nneighbor !< number of neighbor reactivations
    ! -- local
    integer(I4B), dimension(:), allocatable :: targets
    integer(I4B), dimension(:), allocatable :: isource
    integer(I4B), dimension(:), allocatable :: iring
    integer(I4B), dimension(:), allocatable :: idry
    integer(I4B), dimension(:), allocatable :: iringdry
    real(DP), dimension(:), allocatable :: wgt
    real(DP), dimension(:), allocatable :: xdry
    integer(I4B), dimension(:), allocatable :: unreached
    integer(I4B) :: i, k, n, ipos, nunreached, nweighted
    character(len=LINELENGTH) :: cellstr
    !
    allocate (targets(nneighbor))
    allocate (unreached(nneighbor))
    allocate (isource(this%dis%nodes))
    allocate (iring(this%dis%nodes))
    allocate (idry(this%dis%nodes))
    allocate (iringdry(this%dis%nodes))
    allocate (xdry(this%dis%nodes))
    !
    ! -- wet active cells are sources
    do n = 1, this%dis%nodes
      isource(n) = 0
      if (this%ibound(n) == 0) cycle
      if (this%istatus(n) == 0) cycle
      if (this%npf%icelltype(n) /= 0 .and. &
          this%hnew(n) <= this%dis%bot(n)) cycle
      isource(n) = 1
    end do
    !
    ! -- targets, and the number weighted by conductance
    k = 0
    nweighted = 0
    do i = 1, this%npending
      if (this%pendaction(i) /= TAC_HEADNEIGHBOR .and. &
          this%pendaction(i) /= TAC_HEADNBR_WEIGHTED) cycle
      k = k + 1
      targets(k) = this%pendnode(i)
      if (this%pendaction(i) == TAC_HEADNBR_WEIGHTED) nweighted = nweighted + 1
    end do
    !
    if (nweighted == 0) then
      call fill_from_neighbors(this%dis%con%ia, this%dis%con%ja, isource, &
                               targets, this%hnew, iring)
    else
      allocate (wgt(this%dis%con%nja))
      do ipos = 1, this%dis%con%nja
        wgt(ipos) = DONE
      end do
      do i = 1, this%npending
        if (this%pendaction(i) /= TAC_HEADNBR_WEIGHTED) cycle
        n = this%pendnode(i)
        do ipos = this%dis%con%ia(n) + 1, this%dis%con%ia(n + 1) - 1
          wgt(ipos) = this%npf%condsat(this%dis%con%jas(ipos))
        end do
      end do
      call fill_from_neighbors(this%dis%con%ia, this%dis%con%ja, isource, &
                               targets, this%hnew, iring, wgt)
      deallocate (wgt)
    end if
    !
    ! -- unreached cells connected to a dry cell outside TAC start dry
    do n = 1, this%dis%nodes
      idry(n) = 0
      xdry(n) = DZERO
      if (this%istatus(n) /= 0 .and. isource(n) == 0) idry(n) = 1
    end do
    nunreached = 0
    do k = 1, nneighbor
      if (iring(targets(k)) == 0) then
        nunreached = nunreached + 1
        unreached(nunreached) = targets(k)
      end if
    end do
    call fill_from_neighbors(this%dis%con%ia, this%dis%con%ja, idry, &
                             unreached(1:nunreached), xdry, iringdry)
    !
    do k = 1, nneighbor
      n = targets(k)
      if (iring(n) > 0) then
        call this%reactivate(n, this%hnew(n))
      else if (iringdry(n) > 0 .and. this%npf%icelltype(n) /= 0) then
        !
        ! -- with Newton-Raphson a dry cell stays active at its bottom
        if (this%npf%inewton /= 0) then
          call this%reactivate(n, this%dis%bot(n))
        else
          call this%reactivate(n, DHDRY)
        end if
      else
        call this%dis%noder_to_string(n, cellstr)
        write (errmsg, '(a,a,a)') 'Cell ', trim(adjustl(cellstr)), &
          ' is reactivated from its neighbors but has no wet active &
          &neighbor to take a head from. Reactivate a cell next to it &
          &with HEAD.'
        call store_error(errmsg)
      end if
    end do
    !
    deallocate (targets, unreached, isource, iring, idry, iringdry, xdry)
  end subroutine fill_neighbors

  !> @brief Water held in cell n at head h, relative to an empty cell
  !!
  !! Zero without STO and in steady-state periods, which simulate no storage.
  !<
  function stored_volume(this, n, h, previous) result(vol)
    class(GwfTacType) :: this !< TAC package object
    integer(I4B), intent(in) :: n !< reduced node number
    real(DP), intent(in) :: h !< head
    logical(LGP), intent(in), optional :: previous !< use the properties of the previous time step
    real(DP) :: vol
    !
    vol = DZERO
    if (.not. associated(this%provider)) return
    if (this%iss /= 0) return
    if (present(previous)) then
      if (previous .and. associated(this%sto)) then
        vol = this%sto%stored_volume_previous(n, h)
        return
      end if
    end if
    vol = this%provider%stored_volume(n, h)
  end function stored_volume

  !> @brief Add a change of cell n to the TAC water account
  !<
  subroutine record_change(this, n, reactivated, vol)
    class(GwfTacType) :: this !< TAC package object
    integer(I4B), intent(in) :: n !< reduced node number
    logical(LGP), intent(in) :: reactivated !< reactivated, or deactivated
    real(DP), intent(in) :: vol !< water added or removed
    !
    this%nchg = this%nchg + 1
    this%chgnode(this%nchg) = n
    this%chgheadu(this%nchg) = 0
    if (reactivated) then
      this%chgrem(this%nchg) = DZERO
      this%chgadd(this%nchg) = vol
      this%ncelladd = this%ncelladd + 1
      this%ncumadd = this%ncumadd + 1
      this%voladd = this%voladd + vol
      this%cumadd = this%cumadd + vol
    else
      this%chgrem(this%nchg) = vol
      this%chgadd(this%nchg) = DZERO
      this%ncellrem = this%ncellrem + 1
      this%ncumrem = this%ncumrem + 1
      this%volrem = this%volrem + vol
      this%cumrem = this%cumrem + vol
    end if
  end subroutine record_change

  !> @brief Write the TAC water account to the listing file
  !<
  subroutine tac_ot_account(this, ibudfl)
    class(GwfTacType) :: this !< TAC package object
    integer(I4B), intent(in) :: ibudfl !< print flag
    ! -- local
    character(len=24) :: label
    ! -- formats
    character(len=*), parameter :: fmthdr = &
      "(/,2x,'TAC WATER ACCOUNT FOR TIME STEP ',i0,', STRESS PERIOD ',i0,/,2x,&
      &64('-'),/,2x,a24,2a20,/,2x,64('-'))"
    character(len=*), parameter :: fmtvol = "(2x,a24,2(1x,es19.6))"
    character(len=*), parameter :: fmtcnt = "(2x,a24,2(1x,i19))"
    !
    if (ibudfl == 0) return
    label = 'VOLUME (L**3)'
    write (this%iout, fmthdr) kstp, kper, label, '      THIS TIME STEP', &
      '          CUMULATIVE'
    label = 'ADDED BY REACTIVATION'
    write (this%iout, fmtvol) label, this%voladd, this%cumadd
    label = 'REMOVED BY DEACTIVATION'
    write (this%iout, fmtvol) label, this%volrem, this%cumrem
    label = 'CELLS REACTIVATED'
    write (this%iout, fmtcnt) label, this%ncelladd, this%ncumadd
    label = 'CELLS DEACTIVATED'
    write (this%iout, fmtcnt) label, this%ncellrem, this%ncumrem
    write (this%iout, '(2x,64("-"))')
  end subroutine tac_ot_account

  !> @brief Write the DATA-TAC record of the cells changed this time step
  !!
  !! Written in every saved time step, with no entries when nothing changed;
  !! the flow column is zero and the volumes are auxiliary values.
  !<
  subroutine tac_save_model_flows(this, icbcfl, icbcun)
    class(GwfTacType) :: this !< TAC package object
    integer(I4B), intent(in) :: icbcfl !< save flag
    integer(I4B), intent(in) :: icbcun !< budget file unit
    ! -- local
    character(len=16) :: text
    character(len=16), dimension(2) :: auxtxt
    real(DP), dimension(2) :: a
    integer(I4B) :: i, n
    !
    if (icbcfl == 0 .or. icbcun == 0) return
    text = '        DATA-TAC'
    auxtxt(1) = '      VOLREMOVED'
    auxtxt(2) = '        VOLADDED'
    call this%dis%record_srcdst_list_header(text, this%name_model, &
                                            this%packName, this%name_model, &
                                            this%packName, 2, auxtxt, icbcun, &
                                            this%nchg, this%iout)
    do i = 1, this%nchg
      n = this%chgnode(i)
      a(1) = this%chgrem(i)
      a(2) = this%chgadd(i)
      call this%dis%record_mf6_list_entry(icbcun, n, n, DZERO, 2, a)
    end do
  end subroutine tac_save_model_flows

  !> @brief Write the cell status file at the end of the first time step and
  !! of each time step in which a status changed
  !<
  subroutine tac_ot_cellstatus(this)
    class(GwfTacType) :: this !< TAC package object
    !
    if (this%icellstatusout == 0) return
    if (this%iinitstatus /= 0 .and. this%nchg == 0) return
    this%iinitstatus = 1
    call this%write_cellstatus()
  end subroutine tac_ot_cellstatus

  !> @brief Write the status of every cell to the cell status file
  !!
  !! Cells removed from the grid (IDOMAIN) are written as inactive.
  !<
  subroutine write_cellstatus(this)
    class(GwfTacType) :: this !< TAC package object
    ! -- local
    integer(I4B) :: n
    !
    do n = 1, this%dis%nodes
      this%dstatus(n) = real(this%istatus(n), DP)
    end do
    call this%dis%record_array(this%dstatus, this%iout, 0, &
                               this%icellstatusout, '      CELLSTATUS', &
                               '(1X,1PG13.5)', 10, 13, 'G', DZERO)
  end subroutine write_cellstatus

  !> @brief Return the action for a PERIOD setting, or 0 if unrecognized
  !<
  pure function tac_action(setting) result(iaction)
    character(len=*), intent(in) :: setting !< PERIOD setting keyword
    integer(I4B) :: iaction
    !
    select case (trim(setting))
    case ('INACTIVE')
      iaction = TAC_INACTIVE
    case ('HEAD')
      iaction = TAC_HEAD
    case ('HEADPREVIOUS')
      iaction = TAC_HEADPREVIOUS
    case ('HEADNEIGHBOR')
      iaction = TAC_HEADNEIGHBOR
    case ('HEADNBR_WEIGHTED')
      iaction = TAC_HEADNBR_WEIGHTED
    case default
      iaction = 0
    end select
  end function tac_action

  !> @brief Check a change against the status of the cell
  !<
  pure function tac_check_change(istatus, iaction, has_previous) result(ierr)
    integer(I4B), intent(in) :: istatus !< 1 active, 0 inactive
    integer(I4B), intent(in) :: iaction !< TAC action
    logical(LGP), intent(in) :: has_previous !< a head was saved at deactivation
    integer(I4B) :: ierr
    !
    ierr = TAC_OK
    if (iaction == TAC_INACTIVE) then
      if (istatus == 0) ierr = TAC_ERR_INACTIVE
    else
      if (istatus /= 0) then
        ierr = TAC_ERR_ACTIVE
      else if (iaction == TAC_HEADPREVIOUS .and. .not. has_previous) then
        ierr = TAC_ERR_NOPREVIOUS
      end if
    end if
  end function tac_check_change

  !> @brief Source options from the input memory path
  !<
  subroutine source_options(this)
    use MemoryManagerExtModule, only: mem_set_value
    use InputOutputModule, only: openfile, assign_iounit
    use MemoryManagerModule, only: mem_reallocate
    use ConstantsModule, only: MNORMAL
    use OpenSpecModule, only: access, form
    class(GwfTacType) :: this !< TAC package object
    ! -- local
    logical(LGP) :: found
    character(len=LINELENGTH) :: fname
    !
    write (this%iout, '(1x,a)') 'PROCESSING TAC OPTIONS'
    ! -- mem_set_value sets found only when the input has the option
    found = .false.
    call mem_set_value(this%iprpak, 'PRINT_INPUT', this%input_mempath, found)
    if (found) then
      write (this%iout, '(4x,a)') 'CELL STATUS CHANGES WILL BE PRINTED.'
    end if
    found = .false.
    fname = ''
    call mem_set_value(fname, 'CELLSTATUSFILE', this%input_mempath, found)
    if (found) then
      call assign_iounit(this%icellstatusout, this%inunit, &
                         "CELLSTATUS fileout")
      call openfile(this%icellstatusout, this%iout, fname, 'DATA(BINARY)', &
                    form, access, 'REPLACE', mode_opt=MNORMAL)
      write (this%iout, '(4x,a,1x,a)') 'CELL STATUS WILL BE SAVED TO FILE:', &
        trim(adjustl(fname))
      call mem_reallocate(this%dstatus, this%dis%nodes, 'DSTATUS', &
                          this%memoryPath)
    end if
    write (this%iout, '(1x,a)') 'END OF TAC OPTIONS'
  end subroutine source_options

  !> @brief Source the starting status from the input memory path
  !<
  subroutine source_griddata(this)
    use MemoryManagerExtModule, only: mem_set_value
    class(GwfTacType) :: this !< TAC package object
    ! -- local
    integer(I4B), dimension(:), pointer, contiguous :: map
    logical(LGP) :: found
    integer(I4B) :: n
    character(len=LINELENGTH) :: cellstr
    !
    map => null()
    if (this%dis%nodes < this%dis%nodesuser) map => this%dis%nodeuser
    found = .false.
    call mem_set_value(this%istatus, 'ISTATUS', this%input_mempath, map, found)
    if (found) then
      write (this%iout, '(4x,a)') 'ISTATUS set from input file'
    end if
    do n = 1, this%dis%nodes
      if (this%istatus(n) /= 0 .and. this%istatus(n) /= 1) then
        call this%dis%noder_to_string(n, cellstr)
        write (errmsg, '(a,a,a)') 'ISTATUS for cell ', &
          trim(adjustl(cellstr)), ' must be 0 or 1.'
        call store_error(errmsg)
      end if
    end do
  end subroutine source_griddata

  !> @brief Return the user node number for CELLID row i
  !<
  function cellid_to_nodeu(this, i) result(nodeu)
    use GeomUtilModule, only: get_node
    class(GwfTacType) :: this !< TAC package object
    integer(I4B), intent(in) :: i !< row of the period block
    integer(I4B) :: nodeu
    ! -- local
    integer(I4B), dimension(:, :), pointer, contiguous :: cellid
    !
    ! -- get_node returns -1 for an index outside the grid
    call mem_setptr(cellid, 'CELLID', this%input_mempath)
    if (this%dis%ndim == 1) then
      nodeu = cellid(1, i)
    elseif (this%dis%ndim == 2) then
      nodeu = get_node(cellid(1, i), 1, cellid(2, i), &
                       this%dis%mshape(1), 1, this%dis%mshape(2))
    else
      nodeu = get_node(cellid(1, i), cellid(2, i), cellid(3, i), &
                       this%dis%mshape(1), this%dis%mshape(2), &
                       this%dis%mshape(3))
    end if
  end function cellid_to_nodeu

  !> @brief Allocate scalars
  !<
  subroutine tac_allocate_scalars(this)
    class(GwfTacType) :: this !< TAC package object
    !
    call this%NumericalPackageType%allocate_scalars()
    call mem_allocate(this%npending, 'NPENDING', this%memoryPath)
    call mem_allocate(this%iinitsat, 'IINITSAT', this%memoryPath)
    call mem_allocate(this%icellstatusout, 'ICELLSTATUSOUT', this%memoryPath)
    call mem_allocate(this%iinitstatus, 'IINITSTATUS', this%memoryPath)
    call mem_allocate(this%nchg, 'NCHG', this%memoryPath)
    call mem_allocate(this%ncelladd, 'NCELLADD', this%memoryPath)
    call mem_allocate(this%ncellrem, 'NCELLREM', this%memoryPath)
    call mem_allocate(this%ncumadd, 'NCUMADD', this%memoryPath)
    call mem_allocate(this%ncumrem, 'NCUMREM', this%memoryPath)
    call mem_allocate(this%voladd, 'VOLADD', this%memoryPath)
    call mem_allocate(this%volrem, 'VOLREM', this%memoryPath)
    call mem_allocate(this%cumadd, 'CUMADD', this%memoryPath)
    call mem_allocate(this%cumrem, 'CUMREM', this%memoryPath)
    this%npending = 0
    this%iinitsat = 0
    this%icellstatusout = 0
    this%iinitstatus = 0
    this%nchg = 0
    this%ncelladd = 0
    this%ncellrem = 0
    this%ncumadd = 0
    this%ncumrem = 0
    this%voladd = DZERO
    this%volrem = DZERO
    this%cumadd = DZERO
    this%cumrem = DZERO
  end subroutine tac_allocate_scalars

  !> @brief Allocate arrays
  !<
  subroutine tac_allocate_arrays(this, nodes)
    class(GwfTacType) :: this !< TAC package object
    integer(I4B), intent(in) :: nodes !< number of reduced nodes
    ! -- local
    integer(I4B) :: n
    !
    call mem_allocate(this%hprevious, nodes, 'HPREVIOUS', this%memoryPath)
    call mem_allocate(this%satprevious, nodes, 'SATPREVIOUS', this%memoryPath)
    call mem_allocate(this%pendnode, nodes, 'PENDNODE', this%memoryPath)
    call mem_allocate(this%pendnodeu, nodes, 'PENDNODEU', this%memoryPath)
    call mem_allocate(this%pendaction, nodes, 'PENDACTION', this%memoryPath)
    call mem_allocate(this%imark, nodes, 'IMARK', this%memoryPath)
    call mem_allocate(this%chgnode, nodes, 'CHGNODE', this%memoryPath)
    call mem_allocate(this%chgheadu, nodes, 'CHGHEADU', this%memoryPath)
    call mem_allocate(this%dstatus, 0, 'DSTATUS', this%memoryPath)
    call mem_allocate(this%chgadd, nodes, 'CHGADD', this%memoryPath)
    call mem_allocate(this%chgrem, nodes, 'CHGREM', this%memoryPath)
    do n = 1, nodes
      this%istatus(n) = 1
      this%hprevious(n) = DNODATA
      this%satprevious(n) = DZERO
      this%pendnode(n) = 0
      this%pendnodeu(n) = 0
      this%pendaction(n) = 0
      this%imark(n) = 0
      this%chgnode(n) = 0
      this%chgheadu(n) = 0
      this%chgadd(n) = DZERO
      this%chgrem(n) = DZERO
    end do
  end subroutine tac_allocate_arrays

  !> @brief Deallocate package memory
  !<
  subroutine tac_da(this)
    class(GwfTacType) :: this !< TAC package object
    !
    if (this%inunit > 0) then
      this%istatus => null()
      call mem_deallocate(this%hprevious)
      call mem_deallocate(this%satprevious)
      call mem_deallocate(this%pendnode)
      call mem_deallocate(this%pendnodeu)
      call mem_deallocate(this%pendaction)
      call mem_deallocate(this%imark)
      call mem_deallocate(this%chgnode)
      call mem_deallocate(this%chgheadu)
      call mem_deallocate(this%dstatus)
      call mem_deallocate(this%chgadd)
      call mem_deallocate(this%chgrem)
      this%provider => null()
      this%sto => null()
      this%iss => null()
      this%ibound => null()
      this%hnew => null()
      this%hold => null()
      this%npf => null()
    end if
    call mem_deallocate(this%npending)
    call mem_deallocate(this%iinitsat)
    if (this%icellstatusout > 0) close (this%icellstatusout)
    call mem_deallocate(this%icellstatusout)
    call mem_deallocate(this%iinitstatus)
    call mem_deallocate(this%nchg)
    call mem_deallocate(this%ncelladd)
    call mem_deallocate(this%ncellrem)
    call mem_deallocate(this%ncumadd)
    call mem_deallocate(this%ncumrem)
    call mem_deallocate(this%voladd)
    call mem_deallocate(this%volrem)
    call mem_deallocate(this%cumadd)
    call mem_deallocate(this%cumrem)
    call this%NumericalPackageType%da()
  end subroutine tac_da

end module GwfTacModule
