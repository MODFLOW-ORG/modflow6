!> -- @brief Mobile Storage and Transfer (MST) Module
!!
!!    The GwtMstModule contains the GwtMstType, which is the
!!    derived type responsible for adding the effects of
!!      1. Changes in dissolved solute mass
!!      2. Decay of dissolved solute mass
!!      3. Sorption
!!      4. Decay of sorbed solute mass
!<
module GwtMstModule

  use KindModule, only: DP, I4B, LGP
  use ConstantsModule, only: DONE, DZERO, IZERO, DTWO, DHALF, DEM6, &
                             LENBUDTXT, MAXCHARLEN, MNORMAL, LINELENGTH, &
                             DHNOFLO, DNODATA
  use SimVariablesModule, only: errmsg, warnmsg
  use SimModule, only: store_error, count_errors, store_warning, &
                       store_note, store_error_filename, deprecation_warning
  use MatrixBaseModule
  use NumericalPackageModule, only: NumericalPackageType
  use BaseDisModule, only: DisBaseType
  use TspFmiModule, only: TspFmiType
  use TspSsmModule, only: TspSsmType
  use IsothermInterfaceModule, only: IsothermType
  use IsothermFactoryModule, only: create_isotherm
  use IsothermEnumModule
  use StrandedMassModule, only: StrandedMassType
  use BudgetModule, only: BudgetType, budget_cr

  implicit none
  public :: GwtMstType
  public :: mst_cr
  !
  integer(I4B), parameter :: NBDITEMS = 5
  character(len=LENBUDTXT), dimension(NBDITEMS) :: budtxt
  data budtxt/' STORAGE-AQUEOUS', '   DECAY-AQUEOUS', &
    '  STORAGE-SORBED', '    DECAY-SORBED', 'STORAGE-STRANDED'/
  !
  ! -- budget of the stranded mass reservoirs, which is reported separately
  !    because decay of stranded mass never passes through the concentration
  !    equation; only the terms the model can produce are reported
  integer(I4B), parameter :: NBDITEMS_STRAND = 9
  character(len=LENBUDTXT), dimension(NBDITEMS_STRAND) :: budtxt_strand
  data budtxt_strand/' STORAGE-AQUEOUS', '  STORAGE-SORBED', &
    '   DECAY-AQUEOUS', '    DECAY-SORBED', '   MOBILE-DOMAIN', &
    '      STORAGE-ET', '        DECAY-ET', '      ET-DEPOSIT', &
    '  RECHARGE-FLUSH'/
  !
  ! -- records of the stranded mass state file: masses, then the water volume
  !    and drained fractions the reservoirs hold
  integer(I4B), parameter :: NSTRANDSTATE = 6
  character(len=LENBUDTXT), dimension(NSTRANDSTATE) :: txtstrandstate
  data txtstrandstate/'DATA-STRAND-DSLV', ' DATA-STRAND-SRB', &
    '  DATA-STRAND-ET', '   DATA-RETAINED', '   DATA-HELD-SRB', &
    '    DATA-HELD-ET'/

  !> @brief Enumerator that defines the decay options
  !<
  ENUM, BIND(C)
    ENUMERATOR :: DECAY_OFF = 0 !< Decay (or production) of mass inactive (default)
    ENUMERATOR :: DECAY_FIRST_ORDER = 1 !< First-order decay
    ENUMERATOR :: DECAY_ZERO_ORDER = 2 !< Zeroth-order decay
  END ENUM

  !> @brief Mobile storage and transfer
  !!
  !!  Data and methods for handling changes in solute storage,
  !!  decay of dissolved solute mass, sorption, and decay of
  !!  sorbed mass.
  !<
  type, extends(NumericalPackageType) :: GwtMstType
    !
    ! -- storage
    real(DP), dimension(:), pointer, contiguous :: porosity => null() !< mobile porosity defined as volume mobile voids per volume of mobile domain
    real(DP), dimension(:), pointer, contiguous :: thetam => null() !< mobile porosity defined as volume mobile voids per volume of aquifer
    real(DP), dimension(:), pointer, contiguous :: volfracim => null() !< sum of all immobile domain volume fractions
    real(DP), dimension(:), pointer, contiguous :: ratesto => null() !< rate of mobile storage
    !
    ! -- decay
    integer(I4B), pointer :: idcy => null() !< order of decay rate (0:none, 1:first, 2:zero)
    real(DP), dimension(:), pointer, contiguous :: decay => null() !< first or zero order decay rate (aqueous)
    real(DP), dimension(:), pointer, contiguous :: decay_sorbed => null() !< first or zero order decay rate (sorbed)
    real(DP), dimension(:), pointer, contiguous :: ratedcy => null() !< rate of decay
    real(DP), dimension(:), pointer, contiguous :: decaylast => null() !< decay rate used for last iteration (needed for zero order decay)
    real(DP), dimension(:), pointer, contiguous :: decayslast => null() !< sorbed decay rate used for last iteration (needed for zero order decay)
    !
    ! -- sorption
    integer(I4B), pointer :: isrb => null() !< sorption active flag (0:off, 1:linear, 2:freundlich, 3:langmuir)
    integer(I4B), pointer :: ioutsorbate => null() !< unit number for sorbate concentration output
    real(DP), dimension(:), pointer, contiguous :: bulk_density => null() !< bulk density of mobile domain; mass of mobile domain solid per aquifer volume
    real(DP), dimension(:), pointer, contiguous :: distcoef => null() !< kd distribution coefficient
    real(DP), dimension(:), pointer, contiguous :: sp2 => null() !< second sorption parameter
    real(DP), dimension(:), pointer, contiguous :: ratesrb => null() !< rate of sorption
    real(DP), dimension(:), pointer, contiguous :: ratedcys => null() !< rate of sorbed mass decay
    real(DP), dimension(:), pointer, contiguous :: csrb => null() !< sorbate concentration
    class(IsothermType), pointer :: isotherm => null() !< pointer to isotherm object
    !
    ! -- stranded mass
    integer(I4B), pointer :: istrand => null() !< stranded mass active flag
    integer(I4B), pointer :: ioutstranded => null() !< unit number for stranded mass output
    integer(I4B), pointer :: ioutstrandstate => null() !< unit number for stranded mass state output
    integer(I4B), pointer :: instrandstate => null() !< unit number for stranded mass state input
    logical :: warned_sy = .false. !< specific yield above the mobile porosity has been reported
    logical :: warned_drysy = .false. !< a cell that went dry without the specific yield has been reported
    logical :: uzt_active = .false. !< the model has a UZT Package, which turns stranded mass off
    logical :: held_pending = .false. !< the initial stranded mass is checked in the first time step
    logical :: warned_firststep = .false. !< a first time step without a stored saturation has been reported
    real(DP), dimension(:), pointer, contiguous :: cstrand => null() !< stranded mass held in each cell
    type(StrandedMassType), pointer :: strand => null() !< stranded mass reservoirs
    type(BudgetType), pointer :: strandbudget => null() !< budget of the reservoirs
    integer(I4B) :: nbditems_strand_out = 0 !< number of reservoir budget terms reported
    integer(I4B) :: istrandterm(NBDITEMS_STRAND) = 0 !< reservoir budget terms reported
    logical :: strand_budget_on = .false. !< a cell has been partly saturated, so the reservoir budget is reported
    real(DP) :: budterm_strand(2, NBDITEMS_STRAND) !< reservoir mass summaries
    ! -- misc
    integer(I4B), dimension(:), pointer, contiguous :: ibound => null() !< pointer to model ibound
    type(TspFmiType), pointer :: fmi => null() !< pointer to fmi object
    type(TspSsmType), pointer :: ssm => null() !< pointer to ssm object, for sinks that leave solute behind
    real(DP), dimension(:), pointer, contiguous :: qfree => null() !< water leaving each cell through sinks that leave solute behind
    real(DP), dimension(:), pointer, contiguous :: cqfree => null() !< solute that those sinks carry out of each cell
    real(DP), dimension(:), pointer, contiguous :: qrch => null() !< recharge entering each cell

  contains

    procedure :: mst_ar
    procedure, private :: strand_fallback
    procedure, private :: mst_decay_strand
    procedure :: mst_strand_budget_df
    procedure :: mst_fc
    procedure :: mst_fc_sto
    procedure :: mst_vold
    procedure :: mst_fc_dcy
    procedure :: mst_fc_srb
    procedure :: mst_fc_dcy_srb
    procedure :: mst_fc_strand
    procedure, private :: mst_solute_free
    procedure :: mst_cq
    procedure :: mst_cq_sto
    procedure :: mst_cq_dcy
    procedure :: mst_cq_srb
    procedure :: mst_cq_dcy_srb
    procedure :: mst_cq_strand
    procedure :: mst_ad
    procedure, private :: mst_check_initial
    procedure, private :: mst_read_strand_state
    procedure, private :: mst_save_strand_state
    procedure, private :: strand_state_array
    procedure :: mst_calc_stranded
    procedure :: mst_ot_bdsummary
    procedure :: mst_calc_csrb
    procedure :: mst_bd
    procedure :: mst_ot_flow
    procedure :: mst_ot_dv
    procedure :: mst_da
    procedure :: allocate_scalars
    procedure :: addto_volfracim
    procedure :: get_volfracm
    procedure, private :: allocate_arrays
    procedure, private :: mst_vnew
    procedure, private :: log_options
    procedure, private :: log_data
    procedure, private :: source_options
    procedure, private :: source_data

  end type GwtMstType

contains

  !> @brief Create a new package object
  !!
  !!  Create a new MST object
  !<
  subroutine mst_cr(mstobj, name_model, input_mempath, inunit, iout, fmi)
    ! -- dummy
    type(GwtMstType), pointer :: mstobj !< unallocated new mst object to create
    character(len=*), intent(in) :: name_model !< name of the model
    character(len=*), intent(in) :: input_mempath !< memory path of input
    integer(I4B), intent(in) :: inunit !< unit number of WEL package input file
    integer(I4B), intent(in) :: iout !< unit number of model listing file
    type(TspFmiType), intent(in), target :: fmi !< fmi package for this GWT model
    !
    ! -- Create the object
    allocate (mstobj)
    !
    ! -- create name and memory path
    call mstobj%set_names(1, name_model, 'MST', 'MST', input_mempath)
    !
    ! -- Allocate scalars
    call mstobj%allocate_scalars()
    !
    ! -- Set variables
    mstobj%inunit = inunit
    mstobj%iout = iout
    mstobj%fmi => fmi
  end subroutine mst_cr

  !> @brief Allocate and read method for package
  !!
  !!  Method to allocate and read static data for the package.
  !<
  subroutine mst_ar(this, dis, ibound)
    ! -- modules
    ! -- dummy
    class(GwtMstType), intent(inout) :: this !< GwtMstType object
    class(DisBaseType), pointer, intent(in) :: dis !< pointer to dis package
    integer(I4B), dimension(:), pointer, contiguous :: ibound !< pointer to GWT ibound array
    ! -- local
    ! -- formats
    character(len=*), parameter :: fmtmst = &
      "(1x,/1x,'MST -- MOBILE STORAGE AND TRANSFER PACKAGE, VERSION 1, &
      &7/29/2020 INPUT READ FROM MEMPATH: ', A, //)"
    !
    ! --print a message identifying the mobile storage and transfer package.
    write (this%iout, fmtmst) this%input_mempath
    !
    ! -- Source options
    call this%source_options()
    !
    ! -- the storage formulation of earlier versions is used where stranded
    !    mass has not been implemented
    call this%strand_fallback()

    !
    ! -- store pointers to arguments that were passed in
    this%dis => dis
    this%ibound => ibound
    !
    ! -- Allocate arrays
    call this%allocate_arrays(dis%nodes)
    !
    ! -- Create the stranded mass reservoirs if the option is active, before
    !    the data block, which can give the mass they hold at the start
    if (this%istrand /= IZERO) then
      allocate (this%strand)
      call this%strand%init(this%name_model, 'MST-STRND', dis%nodes)
    end if
    !
    ! -- source the data block
    call this%source_data()
    !
    ! -- stranded mass at the start of the simulation
    if (this%instrandstate /= 0) call this%mst_read_strand_state()
    !
    ! -- Create isotherm object if sorption is active
    this%isotherm => create_isotherm(this%isrb, this%distcoef, this%sp2)
  end subroutine mst_ar

  !> @brief Create the stranded mass budget
  !!
  !! Sorption and decay terms are reported only if the options are active,
  !! and the evapotranspiration terms only if a sink can leave solute behind
  !! or the starting stranded mass includes deposited solute.
  !<
  subroutine mst_strand_budget_df(this)
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    ! -- local
    logical(LGP) :: ldeposit, lsrb, ldcy
    logical(LGP), dimension(NBDITEMS_STRAND) :: active
    integer(I4B) :: i, ip, n
    !
    ldeposit = .false.
    if (associated(this%ssm)) then
      do ip = 1, size(this%ssm%isrctype)
        if (this%ssm%isrctype(ip) == 2 .or. this%ssm%isrctype(ip) == 4) then
          ldeposit = .true.
        end if
      end do
    end if
    do n = 1, this%dis%nodes
      if (this%strand%stranded_et(n) > DZERO) ldeposit = .true.
      if (this%strand%total(n) > DZERO) this%strand_budget_on = .true.
    end do
    !
    ! -- terms in the order of budtxt_strand; zero-order decay leaves the
    !    deposited solute alone
    lsrb = this%isrb /= SORPTION_OFF
    ldcy = this%idcy /= DECAY_OFF
    active(1) = .true.
    active(2) = lsrb
    active(3) = ldcy
    active(4) = ldcy .and. lsrb
    active(5) = .true.
    active(6) = ldeposit
    active(7) = ldeposit .and. this%idcy == DECAY_FIRST_ORDER
    active(8) = ldeposit
    active(9) = ldeposit
    this%nbditems_strand_out = 0
    do i = 1, NBDITEMS_STRAND
      if (active(i)) then
        this%nbditems_strand_out = this%nbditems_strand_out + 1
        this%istrandterm(this%nbditems_strand_out) = i
      end if
    end do
    !
    call budget_cr(this%strandbudget, this%memoryPath)
    call this%strandbudget%budget_df(this%nbditems_strand_out, 'MASS', 'M', &
                                     bdzone='STRANDED MASS')
    do i = 1, NBDITEMS_STRAND
      this%budterm_strand(1, i) = DZERO
      this%budterm_strand(2, i) = DZERO
    end do
  end subroutine mst_strand_budget_df

  !> @brief Use the storage formulation of earlier versions where stranded
  !! mass has not been implemented
  !<
  subroutine strand_fallback(this)
    ! -- dummy
    class(GwtMstType), intent(inout) :: this !< GwtMstType object
    ! -- local
    character(len=LINELENGTH) :: reason
    !
    if (this%istrand == IZERO) then
      reason = ''
    else if (this%uzt_active) then
      reason = 'a UZT Package is active in the same model'
    else
      write (this%iout, '(4x,a)') 'STRANDED MASS IS ACTIVE.'
      return
    end if
    if (reason /= '') then
      this%istrand = IZERO
      write (warnmsg, '(a)') 'Stranded mass is not simulated in the MST &
        &Package because '//trim(reason)//'. The storage formulation of &
        &earlier versions is used.'
      call store_note(warnmsg)
      write (this%iout, '(4x,a)') 'STRANDED MASS IS NOT SIMULATED BECAUSE '// &
        trim(reason)//'.'
    end if
    !
    ! -- stranded mass output requires stranded mass
    if (this%ioutstranded /= 0 .or. this%ioutstrandstate /= 0 .or. &
        this%instrandstate /= 0) then
      call store_error('STRANDED FILEOUT, STRANDED_STATE FILEOUT, or &
                       &STRANDED_STATE FILEIN was specified but stranded mass &
                       &is not simulated.')
      call store_error_filename(this%input_fname)
    end if
  end subroutine strand_fallback

  !> @brief Fill coefficient method for package
  !!
  !!  Method to calculate and fill coefficients for the package.
  !<
  subroutine mst_fc(this, nodes, cold, nja, matrix_sln, idxglo, cnew, &
                    rhs, kiter)
    ! -- modules
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    integer, intent(in) :: nodes !< number of nodes
    real(DP), intent(in), dimension(nodes) :: cold !< concentration at end of last time step
    integer(I4B), intent(in) :: nja !< number of GWT connections
    class(MatrixBaseType), pointer :: matrix_sln !< solution matrix
    integer(I4B), intent(in), dimension(nja) :: idxglo !< mapping vector for model (local) to solution (global)
    real(DP), intent(inout), dimension(nodes) :: rhs !< right-hand side vector for model
    real(DP), intent(in), dimension(nodes) :: cnew !< concentration at end of this time step
    integer(I4B), intent(in) :: kiter !< solution outer iteration number
    !
    ! -- storage contribution
    call this%mst_fc_sto(nodes, cold, nja, matrix_sln, idxglo, rhs)
    !
    ! -- decay contribution
    if (this%idcy /= DECAY_OFF) then
      call this%mst_fc_dcy(nodes, cold, cnew, nja, matrix_sln, idxglo, &
                           rhs, kiter)
    end if
    !
    ! -- sorption contribution
    if (this%isrb /= SORPTION_OFF) then
      call this%mst_fc_srb(nodes, cold, nja, matrix_sln, idxglo, rhs, cnew)
    end if
    !
    ! -- decay sorbed contribution
    if (this%isrb /= SORPTION_OFF .and. this%idcy /= DECAY_OFF) then
      call this%mst_fc_dcy_srb(nodes, cold, nja, matrix_sln, idxglo, rhs, &
                               cnew, kiter)
    end if
    !
    ! -- stranded mass contribution
    if (this%istrand /= IZERO) then
      call this%mst_fc_strand(nodes, nja, matrix_sln, idxglo, rhs, cnew)
    end if
  end subroutine mst_fc

  !> @brief Fill stranded mass coefficient method for package
  !<
  subroutine mst_fc_strand(this, nodes, nja, matrix_sln, idxglo, rhs, cnew)
    ! -- modules
    use TdisModule, only: delt
    use StrandedMassModule, only: return_fraction, exchange_volume, &
                                  flush_fraction, deposit_fraction
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    integer, intent(in) :: nodes !< number of nodes
    integer(I4B), intent(in) :: nja !< number of GWT connections
    class(MatrixBaseType), pointer :: matrix_sln !< solution coefficient matrix
    integer(I4B), intent(in), dimension(nja) :: idxglo !< mapping vector for model (local) to solution (global)
    real(DP), intent(inout), dimension(nodes) :: rhs !< right-hand side vector for model
    real(DP), intent(in), dimension(nodes) :: cnew !< concentration at end of this time step
    ! -- local
    integer(I4B) :: n, idiag
    real(DP) :: tled
    real(DP) :: hhcof, rrhs
    real(DP) :: vcell, volfracm, rhobm
    real(DP) :: sat_new, sat_old, ds, dw
    real(DP) :: vex, released, fret, mret, vdrained, gdep
    !
    tled = DONE / delt
    call this%mst_solute_free()
    if (this%held_pending) call this%mst_check_initial()
    !
    do n = 1, this%dis%nodes
      !
      ! -- skip if transport inactive
      if (this%ibound(n) <= 0) cycle
      !
      vcell = this%dis%area(n) * (this%dis%top(n) - this%dis%bot(n))
      volfracm = this%get_volfracm(n)
      rhobm = DZERO
      if (this%isrb /= SORPTION_OFF) rhobm = this%bulk_density(n)
      sat_new = this%fmi%gwfsat(n)
      sat_old = this%fmi%gwfsatold(n, delt, this%thetam(n))
      released = DZERO
      if (this%fmi%igwfstrgsy /= 0) released = this%fmi%gwfstrgsy(n) * delt
      !
      ! -- a sink that carries no solute, such as evapotranspiration, leaves
      !    solute behind; the share in the drained part of the cell is
      !    deposited there rather than added to the water.  Recharge flushes
      !    the drained pore volume, including part of what is deposited during
      !    the time step.
      vdrained = this%thetam(n) * (DONE - sat_new) * vcell
      gdep = (DONE - sat_new) * deposit_fraction(this%qrch(n), delt, vdrained)
      idiag = this%dis%con%ia(n)
      call matrix_sln%add_value_pos(idxglo(idiag), -gdep * this%qfree(n))
      rhs(n) = rhs(n) - gdep * this%cqfree(n)
      !
      ! -- deposited solute returns as the water table rises into it and as
      !    recharge flushes it, from the mass the time step started with, so
      !    the return is explicit
      fret = DZERO
      if (sat_new > sat_old) then
        fret = return_fraction(sat_new - sat_old, this%strand%held_et0(n))
      end if
      mret = this%strand%stranded_et0(n) * &
             (fret + (DONE - fret) * &
              flush_fraction(this%qrch(n), delt, vdrained))
      rhs(n) = rhs(n) - mret * tled
      !
      ! -- water left behind in the drained part of the cell keeps its
      !    solute; water taken back from it returns the share of the dissolved
      !    reservoir it holds, which is known from the previous time step and
      !    so is explicit
      vex = exchange_volume(sat_old - sat_new, vcell, this%thetam(n), released)
      hhcof = DZERO
      rrhs = DZERO
      if (vex > DZERO) then
        hhcof = -vex * tled
      else if (vex < DZERO) then
        rrhs = -this%strand%stranded_dissolved0(n) * &
               return_fraction(-vex, this%strand%vol_retained0(n)) * tled
      end if
      !
      if (sat_new < sat_old) then
        !
        ! -- draining: all of the sorbed mass of the drained part is held out
        !    of the mobile domain.  The isotherm is linearized about cnew in
        !    the same way as the sorption term, and the isotherm is not
        !    created unless sorption is active.
        ds = sat_old - sat_new
        if (this%isrb /= SORPTION_OFF) then
          hhcof = hhcof - ds * vcell * volfracm * rhobm * &
                  this%isotherm%derivative(cnew, n) * tled
          rrhs = rrhs + ds * vcell * volfracm * rhobm * &
                 (this%isotherm%value(cnew, n) - &
                  this%isotherm%derivative(cnew, n) * cnew(n)) * tled
        end if
      else if (sat_new > sat_old) then
        !
        ! -- rewetting: the share of the sorbed reservoir that the newly
        !    wetted part holds returns as an explicit mass source
        dw = sat_new - sat_old
        rrhs = rrhs - this%strand%stranded_sorbed0(n) * &
               return_fraction(dw, this%strand%held_srb0(n)) * tled
      end if
      idiag = this%dis%con%ia(n)
      call matrix_sln%add_value_pos(idxglo(idiag), hhcof)
      rhs(n) = rhs(n) + rrhs
    end do
  end subroutine mst_fc_strand

  !> @brief Check the initial stranded mass against the starting saturation
  !<
  subroutine mst_check_initial(this)
    ! -- modules
    use TdisModule, only: delt
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    ! -- local
    integer(I4B) :: n
    real(DP) :: sat0
    character(len=LINELENGTH) :: cellid
    !
    do n = 1, this%dis%nodes
      if (this%strand%total(n) <= DZERO) cycle
      sat0 = this%fmi%gwfsatold(n, delt, this%thetam(n))
      if (sat0 >= DONE - DEM6) then
        call this%dis%noder_to_string(n, cellid)
        write (errmsg, '(a)') 'Cell '//trim(adjustl(cellid))//' holds &
          &initial stranded mass but is fully saturated at the start of the &
          &simulation, so it has no drained part to hold it in.'
        call store_error(errmsg)
      end if
    end do
    this%held_pending = .false.
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if
  end subroutine mst_check_initial

  !> @brief Read the stranded mass state at the last time step of a file
  !<
  subroutine mst_read_strand_state(this)
    ! -- modules
    use BudgetFileReaderModule, only: BudgetFileReaderType, &
                                      BudgetFileHeaderType
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    ! -- local
    type(BudgetFileReaderType) :: bfr
    integer(I4B) :: i, irec, n, nu
    integer(I4B) :: kstp, kper
    logical :: success
    logical, dimension(NSTRANDSTATE) :: found
    real(DP), dimension(:), pointer, contiguous :: dst
    character(len=LINELENGTH) :: cellid
    !
    ! -- keep the records of the last time step in the file
    kstp = 0
    kper = 0
    do i = 1, NSTRANDSTATE
      found(i) = .false.
    end do
    bfr%inunit = this%instrandstate
    call bfr%rewind()
    do
      call bfr%read_record(success)
      if (.not. success) exit
      select type (h => bfr%header)
      type is (BudgetFileHeaderType)
        if (h%kstp /= kstp .or. h%kper /= kper) then
          kstp = h%kstp
          kper = h%kper
          do i = 1, NSTRANDSTATE
            found(i) = .false.
          end do
        end if
        irec = 0
        do i = 1, NSTRANDSTATE
          if (adjustl(h%budtxt) == adjustl(txtstrandstate(i))) irec = i
        end do
        if (irec == 0) cycle
        if (h%imeth /= 6 .or. h%naux < 1 .or. h%nlist /= this%dis%nodes) then
          write (errmsg, '(a,i0,a)') 'STRANDED_STATE FILEIN record '// &
            trim(adjustl(h%budtxt))//' does not have one value for each of &
            &the ', this%dis%nodes, ' cells of the model.'
          call store_error(errmsg)
          exit
        end if
        dst => this%strand_state_array(irec)
        do i = 1, h%nlist
          nu = bfr%nodesrc(i)
          n = this%dis%get_nodenumber(nu, 0)
          if (n <= 0) then
            write (errmsg, '(a,i0,a)') 'STRANDED_STATE FILEIN record '// &
              trim(adjustl(h%budtxt))//' has a value for cell ', nu, &
              ', which is not a cell of the model.'
            call store_error(errmsg)
            exit
          end if
          dst(n) = bfr%auxvar(1, i)
        end do
        found(irec) = .true.
      end select
      if (count_errors() > 0) exit
    end do
    call bfr%finalize()
    this%instrandstate = 0
    !
    ! -- every record must be in the last time step
    if (count_errors() == 0 .and. kper == 0) then
      call store_error('STRANDED_STATE FILEIN file has no records.')
    else if (count_errors() == 0) then
      do i = 1, NSTRANDSTATE
        if (.not. found(i)) then
          write (errmsg, '(a,i0,a,i0,a)') 'STRANDED_STATE FILEIN record '// &
            trim(adjustl(txtstrandstate(i)))//' was not found for the last &
            &time step in the file (time step ', kstp, ' of stress period ', &
            kper, ').'
          call store_error(errmsg)
        end if
      end do
    end if
    !
    ! -- masses and the retained water volume cannot be negative and held
    !    fractions are between 0 and 1
    if (count_errors() == 0) then
      do n = 1, this%dis%nodes
        if (this%strand%stranded_dissolved(n) < DZERO .or. &
            this%strand%stranded_sorbed(n) < DZERO .or. &
            this%strand%stranded_et(n) < DZERO .or. &
            this%strand%vol_retained(n) < DZERO .or. &
            this%strand%held_srb(n) < DZERO .or. &
            this%strand%held_srb(n) > DONE .or. &
            this%strand%held_et(n) < DZERO .or. &
            this%strand%held_et(n) > DONE) then
          call this%dis%noder_to_string(n, cellid)
          write (errmsg, '(a)') 'STRANDED_STATE FILEIN gives a negative &
           &stranded mass or retained water volume, or a held fraction outside 0 &
            &to 1, for cell '// &
            trim(adjustl(cellid))//'.'
          call store_error(errmsg)
          exit
        end if
      end do
      !
      ! -- dissolved stranded mass is dissolved in the water the reservoir holds
      do n = 1, this%dis%nodes
        if (this%strand%stranded_dissolved(n) > DZERO .and. &
            this%strand%vol_retained(n) <= DZERO) then
          call this%dis%noder_to_string(n, cellid)
          write (errmsg, '(a)') 'STRANDED_STATE FILEIN gives dissolved &
            &stranded mass but no retained water volume for cell '// &
            trim(adjustl(cellid))//'.'
          call store_error(errmsg)
          exit
        end if
      end do
      if (this%isrb == SORPTION_OFF) then
        do n = 1, this%dis%nodes
          if (this%strand%stranded_sorbed(n) > DZERO) then
            write (errmsg, '(a)') 'STRANDED_STATE FILEIN gives sorbed &
              &stranded mass but sorption is not active.  Specify SORPTION &
              &in the OPTIONS block.'
            call store_error(errmsg)
            exit
          end if
        end do
      end if
    end if
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if
    !
    ! -- the state read is also where the first time step starts from
    call this%strand%advance()
    this%held_pending = .true.
  end subroutine mst_read_strand_state

  !> @brief Return the stranded mass state array for a record
  !<
  function strand_state_array(this, irec) result(arr)
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    integer(I4B), intent(in) :: irec !< stranded mass state record number
    ! -- return
    real(DP), dimension(:), pointer, contiguous :: arr
    !
    select case (irec)
    case (1)
      arr => this%strand%stranded_dissolved
    case (2)
      arr => this%strand%stranded_sorbed
    case (3)
      arr => this%strand%stranded_et
    case (4)
      arr => this%strand%vol_retained
    case (5)
      arr => this%strand%held_srb
    case default
      arr => this%strand%held_et
    end select
  end function strand_state_array

  !> @brief Save the stranded mass state to a budget-format file
  !<
  subroutine mst_save_strand_state(this, ibinun)
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    integer(I4B), intent(in) :: ibinun !< unit number of the stranded mass state file
    ! -- local
    character(len=16), dimension(1) :: auxtxt
    real(DP), dimension(1) :: a
    real(DP), dimension(:), pointer, contiguous :: src
    integer(I4B) :: irec, n
    integer(I4B) :: naux
    !
    naux = 1
    do irec = 1, NSTRANDSTATE
      if (irec <= 3) then
        auxtxt(1) = '            mass'
      else
        auxtxt(1) = '            held'
      end if
      call this%dis%record_srcdst_list_header(txtstrandstate(irec), &
                                              this%name_model, &
                                              this%packName, &
                                              this%name_model, &
                                              this%packName, naux, auxtxt, &
                                              ibinun, this%dis%nodes, &
                                              this%iout)
      src => this%strand_state_array(irec)
      do n = 1, this%dis%nodes
        a(1) = src(n)
        call this%dis%record_mf6_list_entry(ibinun, n, n, DZERO, naux, a)
      end do
    end do
  end subroutine mst_save_strand_state

  !> @brief Water leaving each cell through sinks that carry no solute
  !<
  subroutine mst_solute_free(this)
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    ! -- local
    integer(I4B) :: n
    !
    if (associated(this%ssm)) then
      call this%ssm%ssm_solute_free(this%qfree, this%cqfree, this%qrch)
    else
      do n = 1, this%dis%nodes
        this%qfree(n) = DZERO
        this%cqfree(n) = DZERO
        this%qrch(n) = DZERO
      end do
    end if
  end subroutine mst_solute_free

  !> @brief Water volume of a cell at the end of the previous time step
  !!
  !!  Calculated from the stored saturation and compressible storage volume
  !!  when stranded mass is active, and reconstructed from the storage flow
  !!  otherwise.
  !<
  function mst_vold(this, n, vnew, delt) result(vold)
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    integer(I4B), intent(in) :: n !< cell number
    real(DP), intent(in) :: vnew !< water volume at the end of this time step
    real(DP), intent(in) :: delt !< length of the time step
    ! -- return
    real(DP) :: vold
    ! -- local
    real(DP) :: vcell

    !
    if (this%istrand /= IZERO) then
      vcell = this%dis%area(n) * (this%dis%top(n) - this%dis%bot(n))
      vold = vcell * this%fmi%gwfsatold(n, delt, this%thetam(n)) * &
             this%thetam(n)
      ! -- compressible storage at the end of the previous time step
      if (this%fmi%igwfstovol /= 0) vold = vold + this%fmi%gwfvss(n)
      if (this%fmi%igwfstrgss /= 0) vold = vold + this%fmi%gwfstrgss(n) * delt
      return
    end if

    vold = vnew
    if (this%fmi%igwfstrgss /= 0) vold = vold + this%fmi%gwfstrgss(n) * delt
    if (this%fmi%igwfstrgsy /= 0) vold = vold + this%fmi%gwfstrgsy(n) * delt
  end function mst_vold

  !> @brief Fill storage coefficient method for package
  !!
  !!  Method to calculate and fill storage coefficients for the package.
  !<
  subroutine mst_fc_sto(this, nodes, cold, nja, matrix_sln, idxglo, rhs)
    ! -- modules
    use TdisModule, only: delt
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    integer, intent(in) :: nodes !< number of nodes
    real(DP), intent(in), dimension(nodes) :: cold !< concentration at end of last time step
    integer(I4B), intent(in) :: nja !< number of GWT connections
    class(MatrixBaseType), pointer :: matrix_sln !< solution coefficient matrix
    integer(I4B), intent(in), dimension(nja) :: idxglo !< mapping vector for model (local) to solution (global)
    real(DP), intent(inout), dimension(nodes) :: rhs !< right-hand side vector for model
    ! -- local
    integer(I4B) :: n, idiag
    real(DP) :: tled
    real(DP) :: hhcof, rrhs
    real(DP) :: vnew, vold
    !
    ! -- set variables
    tled = DONE / delt
    !
    ! -- loop through and calculate storage contribution to hcof and rhs
    do n = 1, this%dis%nodes
      !
      ! -- skip if transport inactive
      if (this%ibound(n) <= 0) cycle
      !
      ! -- calculate new and old water volumes
      vnew = this%mst_vnew(n)
      vold = this%mst_vold(n, vnew, delt)
      !
      ! -- add terms to diagonal and rhs accumulators
      hhcof = -vnew * tled
      rrhs = -vold * tled * cold(n)
      idiag = this%dis%con%ia(n)
      call matrix_sln%add_value_pos(idxglo(idiag), hhcof)
      rhs(n) = rhs(n) + rrhs
    end do
  end subroutine mst_fc_sto

  !> @brief Water volume of the mobile domain at the end of the time step
  !<
  function mst_vnew(this, n) result(vnew)
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    integer(I4B), intent(in) :: n !< cell number
    ! -- return
    real(DP) :: vnew
    ! -- local
    real(DP) :: vcell
    !
    vcell = this%dis%area(n) * (this%dis%top(n) - this%dis%bot(n))
    vnew = vcell * this%fmi%gwfsat(n) * this%thetam(n)
    ! -- stranded mass: include compressible storage when it is available
    if (this%istrand /= IZERO .and. this%fmi%igwfstovol /= 0) then
      vnew = vnew + this%fmi%gwfvss(n)
    end if
  end function mst_vnew

  !> @brief Fill decay coefficient method for package
  !!
  !!  Method to calculate and fill decay coefficients for the package.
  !<
  subroutine mst_fc_dcy(this, nodes, cold, cnew, nja, matrix_sln, &
                        idxglo, rhs, kiter)
    ! -- modules
    use TdisModule, only: delt
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    integer, intent(in) :: nodes !< number of nodes
    real(DP), intent(in), dimension(nodes) :: cold !< concentration at end of last time step
    real(DP), intent(in), dimension(nodes) :: cnew !< concentration at end of this time step
    integer(I4B), intent(in) :: nja !< number of GWT connections
    class(MatrixBaseType), pointer :: matrix_sln !< solution coefficient matrix
    integer(I4B), intent(in), dimension(nja) :: idxglo !< mapping vector for model (local) to solution (global)
    real(DP), intent(inout), dimension(nodes) :: rhs !< right-hand side vector for model
    integer(I4B), intent(in) :: kiter !< solution outer iteration number
    ! -- local
    integer(I4B) :: n, idiag
    real(DP) :: hhcof, rrhs
    real(DP) :: swtpdt
    real(DP) :: vcell
    real(DP) :: decay_rate
    !
    ! -- loop through and calculate decay contribution to hcof and rhs
    do n = 1, this%dis%nodes
      !
      ! -- skip if transport inactive
      if (this%ibound(n) <= 0) cycle
      !
      ! -- calculate new and old water volumes
      vcell = this%dis%get_cell_volume(n)
      swtpdt = this%fmi%gwfsat(n)
      !
      ! -- add decay rate terms to accumulators
      idiag = this%dis%con%ia(n)
      select case (this%idcy)
      case (DECAY_FIRST_ORDER)
        !
        ! -- first order decay rate is a function of concentration, so add
        !    to left hand side
        if (cnew(n) > DZERO) then
          hhcof = -this%decay(n) * this%mst_vnew(n)
          call matrix_sln%add_value_pos(idxglo(idiag), hhcof)
        end if
      case (DECAY_ZERO_ORDER)
        !
        ! -- Call function to get zero-order decay rate, which may be changed
        !    from the user-specified rate to prevent negative concentrations
        decay_rate = get_zero_order_decay(this%decay(n), this%decaylast(n), &
                                          kiter, cold(n), cnew(n), delt)
        this%decaylast(n) = decay_rate
        rrhs = decay_rate * this%mst_vnew(n)
        rhs(n) = rhs(n) + rrhs
      end select
      !
    end do
  end subroutine mst_fc_dcy

  !> @brief Fill sorption coefficient method for package
  !!
  !!  Method to calculate and fill sorption coefficients for the package.
  !<
  subroutine mst_fc_srb(this, nodes, cold, nja, matrix_sln, idxglo, rhs, &
                        cnew)
    ! -- modules
    use TdisModule, only: delt
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    integer, intent(in) :: nodes !< number of nodes
    real(DP), intent(in), dimension(nodes) :: cold !< concentration at end of last time step
    integer(I4B), intent(in) :: nja !< number of GWT connections
    class(MatrixBaseType), pointer :: matrix_sln !< solution coefficient matrix
    integer(I4B), intent(in), dimension(nja) :: idxglo !< mapping vector for model (local) to solution (global)
    real(DP), intent(inout), dimension(nodes) :: rhs !< right-hand side vector for model
    real(DP), intent(in), dimension(nodes) :: cnew !< concentration at end of this time step
    ! -- local
    integer(I4B) :: n, idiag
    real(DP) :: tled
    real(DP) :: hhcof, rrhs
    real(DP) :: vcell
    real(DP) :: volfracm
    real(DP) :: rhobm
    real(DP) :: sat_new, sat_old
    !
    ! -- set variables
    tled = DONE / delt
    !
    ! -- loop through and calculate sorption contribution to hcof and rhs
    do n = 1, this%dis%nodes
      !
      ! -- skip if transport inactive
      if (this%ibound(n) <= 0) cycle
      !
      ! -- assign variables
      vcell = this%dis%get_cell_volume(n)
      volfracm = this%get_volfracm(n)
      rhobm = this%bulk_density(n)
      sat_new = this%fmi%gwfsat(n)
      sat_old = this%fmi%gwfsatold(n, delt, this%thetam(n))

      ! -- Matrix contribution for sorption term
      hhcof = -volfracm * rhobm * sat_new * this%isotherm%derivative(cnew, n) &
              * Vcell * tled
      idiag = this%dis%con%ia(n)
      call matrix_sln%add_value_pos(idxglo(idiag), hhcof)

      ! -- Right-hand side contribution due to linearization
      rrhs = -volfracm * rhobm * sat_new * this%isotherm%derivative(cnew, n) &
             * cnew(n) * Vcell * tled
      rhs(n) = rhs(n) + rrhs

      rrhs = volfracm * rhobm * sat_new * this%isotherm%value(cnew, n) * &
             Vcell * tled
      rhs(n) = rhs(n) + rrhs

      ! -- Right-hand side contribution from previous time step
      rrhs = -volfracm * rhobm * sat_old * this%isotherm%value(cold, n) * &
             Vcell * tled
      rhs(n) = rhs(n) + rrhs

    end do
  end subroutine mst_fc_srb

  !> @brief Fill sorption-decay coefficient method for package
  !!
  !!  Method to calculate and fill sorption-decay coefficients for the package.
  !<
  subroutine mst_fc_dcy_srb(this, nodes, cold, nja, matrix_sln, idxglo, &
                            rhs, cnew, kiter)
    ! -- modules
    use TdisModule, only: delt
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    integer, intent(in) :: nodes !< number of nodes
    real(DP), intent(in), dimension(nodes) :: cold !< concentration at end of last time step
    integer(I4B), intent(in) :: nja !< number of GWT connections
    class(MatrixBaseType), pointer :: matrix_sln !< solution coefficient matrix
    integer(I4B), intent(in), dimension(nja) :: idxglo !< mapping vector for model (local) to solution (global)
    real(DP), intent(inout), dimension(nodes) :: rhs !< right-hand side vector for model
    real(DP), intent(in), dimension(nodes) :: cnew !< concentration at end of this time step
    integer(I4B), intent(in) :: kiter !< solution outer iteration number
    ! -- local
    integer(I4B) :: n, idiag
    real(DP) :: hhcof, rrhs
    real(DP) :: vcell
    real(DP) :: swnew
    real(DP) :: distcoef
    real(DP) :: volfracm
    real(DP) :: rhobm
    real(DP) :: term
    real(DP) :: csrb
    real(DP) :: decay_rate
    real(DP) :: csrbold
    real(DP) :: csrbnew
    !
    ! -- loop through and calculate sorption contribution to hcof and rhs
    do n = 1, this%dis%nodes
      !
      ! -- skip if transport inactive
      if (this%ibound(n) <= 0) cycle
      !
      ! -- set variables
      hhcof = DZERO
      rrhs = DZERO
      vcell = this%dis%get_cell_volume(n)
      swnew = this%fmi%gwfsat(n)
      distcoef = this%distcoef(n)
      idiag = this%dis%con%ia(n)
      volfracm = this%get_volfracm(n)
      rhobm = this%bulk_density(n)
      term = this%decay_sorbed(n) * volfracm * rhobm * swnew * vcell
      !
      ! -- add sorbed mass decay rate terms to accumulators
      select case (this%idcy)
      case (DECAY_FIRST_ORDER)
        select case (this%isrb)
        case (SORPTION_LINEAR)
          !
          ! -- first order decay rate is a function of concentration, so add
          !    to left hand side
          if (cnew(n) > DZERO) then
            hhcof = -term * distcoef
          end if
        case (SORPTION_FREUND)
          !
          ! -- nonlinear Freundlich sorption, so add to RHS
          csrb = this%isotherm%value(cnew, n)
          rrhs = term * csrb
        case (SORPTION_LANG)
          !
          ! -- nonlinear Lanmuir sorption, so add to RHS
          csrb = this%isotherm%value(cnew, n)
          rrhs = term * csrb
        end select
      case (DECAY_ZERO_ORDER)
        !
        ! -- call function to get zero-order decay rate, which may be changed
        !    from the user-specified rate to prevent negative concentrations
        if (distcoef > DZERO) then
          csrbold = this%isotherm%value(cold, n)
          csrbnew = this%isotherm%value(cnew, n)
          !
          decay_rate = get_zero_order_decay(this%decay_sorbed(n), &
                                            this%decayslast(n), &
                                            kiter, csrbold, csrbnew, delt)
          this%decayslast(n) = decay_rate
          rrhs = decay_rate * volfracm * rhobm * swnew * vcell
        end if
      end select
      !
      ! -- Add hhcof to diagonal and rrhs to right-hand side
      call matrix_sln%add_value_pos(idxglo(idiag), hhcof)
      rhs(n) = rhs(n) + rrhs
      !
    end do
  end subroutine mst_fc_dcy_srb

  !> @brief Calculate flows for package
  !!
  !!  Method to calculate flows for the package.
  !<
  subroutine mst_cq(this, nodes, cnew, cold, flowja)
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    integer(I4B), intent(in) :: nodes !< number of nodes
    real(DP), intent(in), dimension(nodes) :: cnew !< concentration at end of this time step
    real(DP), intent(in), dimension(nodes) :: cold !< concentration at end of last time step
    real(DP), dimension(:), contiguous, intent(inout) :: flowja !< flow between two connected control volumes
    !
    ! - storage
    call this%mst_cq_sto(nodes, cnew, cold, flowja)
    !
    ! -- decay
    if (this%idcy /= DECAY_OFF) then
      call this%mst_cq_dcy(nodes, cnew, cold, flowja)
    end if
    !
    ! -- sorption
    if (this%isrb /= SORPTION_OFF) then
      call this%mst_cq_srb(nodes, cnew, cold, flowja)
    end if
    !
    ! -- decay sorbed
    if (this%isrb /= SORPTION_OFF .and. this%idcy /= DECAY_OFF) then
      call this%mst_cq_dcy_srb(nodes, cnew, cold, flowja)
    end if
    !
    ! -- stranded mass
    if (this%istrand /= IZERO) then
      call this%mst_cq_strand(nodes, cnew, cold, flowja)
    end if
    !
    ! -- calculate csrb
    if (this%isrb /= SORPTION_OFF) then
      call this%mst_calc_csrb(cnew)
    end if
  end subroutine mst_cq

  !> @brief Calculate stranded mass terms for package
  !!
  !!  The reservoirs are updated from the quantities reported to the budget.
  !<
  subroutine mst_cq_strand(this, nodes, cnew, cold, flowja)
    ! -- modules
    use TdisModule, only: delt
    use StrandedMassModule, only: strand_rate_sorbed, return_fraction, &
                                  exchange_volume, flush_fraction, &
                                  deposit_fraction
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    integer(I4B), intent(in) :: nodes !< number of nodes
    real(DP), intent(in), dimension(nodes) :: cnew !< concentration at end of this time step
    real(DP), intent(in), dimension(nodes) :: cold !< concentration at end of last time step
    real(DP), dimension(:), contiguous, intent(inout) :: flowja !< flow between two connected control volumes
    ! -- local
    integer(I4B) :: n, idiag
    real(DP) :: rate, tled
    real(DP) :: mdslv, msrb
    real(DP) :: ddslv, dsrb, det
    real(DP) :: vcell, volfracm, rhobm
    real(DP) :: sat_new, sat_old, ds, dw
    real(DP) :: released, vdrain, vex
    real(DP) :: mdep, mret, mflush, met, fret, vdrained
    character(len=LINELENGTH) :: cellid
    !
    tled = DONE / delt
    call this%mst_solute_free()
    !
    ! -- reset the reservoir budget summaries for this time step
    this%budterm_strand(:, :) = DZERO
    !
    do n = 1, this%dis%nodes
      !
      ! -- initialize rates
      this%strand%ratestrand(n) = DZERO
      this%strand%ratedcystrand(n) = DZERO
      this%strand%ratedcystrands(n) = DZERO
      !
      ! -- every pass through a time step starts from the reservoirs the
      !    previous time step ended with, so repeating it changes nothing
      this%strand%stranded_dissolved(n) = this%strand%stranded_dissolved0(n)
      this%strand%stranded_sorbed(n) = this%strand%stranded_sorbed0(n)
      this%strand%vol_retained(n) = this%strand%vol_retained0(n)
      this%strand%held_srb(n) = this%strand%held_srb0(n)
      this%strand%stranded_et(n) = this%strand%stranded_et0(n)
      this%strand%held_et(n) = this%strand%held_et0(n)
      !
      ! -- a dry cell keeps the mass its reservoirs hold, and records the
      !    saturation it now has, so that the step in which it becomes active
      !    again is seen as the rewetting it is.  Leaving the stored
      !    saturation at the value from before the cell went dry makes a cell
      !    that comes back wetter than that look as though it had drained.
      if (this%ibound(n) == 0) then
        mdslv = DZERO
        msrb = DZERO
        sat_new = this%fmi%gwfsat(n)
        sat_old = this%fmi%gwfsatold(n, delt, this%thetam(n))
        if (sat_old > sat_new) this%strand_budget_on = .true.
        !
        ! -- the flow model reports no storage for a cell that goes dry, so
        !    whether it drained during the first time step cannot be told
        !    from a budget file
        if (this%fmi%satold(n) == DNODATA .and. .not. this%warned_firststep) then
          write (warnmsg, '(a)') 'At least one cell was dry at the end of &
            &the first time step and the saturation the simulation started &
            &from was not available, so no mass was stranded if the cell &
            &drained then. The saturation is supplied by a flow model solved &
            &in the same simulation; a transport model that reads its flows &
            &from a file should begin with a stress period during which the &
            &water table does not move.'
          call store_warning(warnmsg)
          this%warned_firststep = .true.
        end if
        !
        ! -- a cell that becomes dry during this time step drains the rest
        !    of the way, and nothing in the flow solution carries its solute
        !    out, so the solute of that part, at the concentration the time
        !    step started with, is held as well; the mobile domain releases
        !    it from storage, so the model budget closes
        if (sat_old > sat_new) then
          ds = sat_old - sat_new
          vcell = this%dis%area(n) * (this%dis%top(n) - this%dis%bot(n))
          mdslv = ds * vcell * this%thetam(n) * cold(n)
          !
          ! -- the reservoir holds the retained part of that water.  The flow
          !    model reports no specific yield storage flow for the time step
          !    in which a cell goes dry, so the water it releases is taken
          !    from the specific yield, which a budget file holds only if the
          !    storage volumes were saved; otherwise the solute of the
          !    released water returns only in part when the cell rewets.
          released = DZERO
          if (this%fmi%igwfsy /= 0) then
            released = this%fmi%gwfsy(n) * ds * vcell
          else if (.not. this%warned_drysy) then
            write (warnmsg, '(a)') 'At least one cell went dry while flows &
              &were read from a budget file without the specific yield. The &
              &solute of the water the cell held is stranded, and only the &
              &share carried by water retained against drainage returns when &
              &the cell rewets. Save the storage volumes with the &
              &SAVE_STORAGE_VOLUME option of the STO Package.'
            call store_warning(warnmsg)
            this%warned_drysy = .true.
          end if
          vex = exchange_volume(ds, vcell, this%thetam(n), released)
          if (mdslv > DZERO) then
            this%strand%vol_retained(n) = &
              this%strand%vol_retained(n) + max(vex, DZERO)
          end if
          this%ratesto(n) = this%ratesto(n) + mdslv * tled
          if (this%isrb /= SORPTION_OFF) then
            volfracm = this%get_volfracm(n)
            msrb = strand_rate_sorbed(ds, vcell, volfracm, this%bulk_density(n), &
                                      this%isotherm%value(cold, n), delt) * delt
            this%ratesrb(n) = this%ratesrb(n) + msrb * tled
          end if
          if (msrb > DZERO) this%strand%held_srb(n) = this%strand%held_srb(n) + ds
          this%strand%stranded_dissolved(n) = &
            this%strand%stranded_dissolved(n) + mdslv
          this%strand%stranded_sorbed(n) = this%strand%stranded_sorbed(n) + msrb
          rate = -(mdslv + msrb) * tled
          this%strand%ratestrand(n) = rate
          call accumulate_strandterm(this%budterm_strand, 5, -rate)
        end if
        call this%mst_decay_strand(n, delt, tled, ddslv, dsrb, det)
        call accumulate_strandterm(this%budterm_strand, 1, &
                                   -(mdslv - ddslv) * tled)
        call accumulate_strandterm(this%budterm_strand, 2, -(msrb - dsrb) * tled)
        call accumulate_strandterm(this%budterm_strand, 6, det * tled)
        cycle
      end if
      !
      vcell = this%dis%area(n) * (this%dis%top(n) - this%dis%bot(n))
      volfracm = this%get_volfracm(n)
      rhobm = DZERO
      if (this%isrb /= SORPTION_OFF) rhobm = this%bulk_density(n)
      sat_new = this%fmi%gwfsat(n)
      sat_old = this%fmi%gwfsatold(n, delt, this%thetam(n))
      if (sat_new < DONE .or. sat_old < DONE) this%strand_budget_on = .true.
      released = DZERO
      if (this%fmi%igwfstrgsy /= 0) released = this%fmi%gwfstrgsy(n) * delt
      !
      ! -- mdslv and msrb are the mass added to each reservoir over the step,
      !    negative when mass returns to the mobile domain
      mdslv = DZERO
      msrb = DZERO
      fret = DZERO
      !
      ! -- water left behind in the drained part of the cell takes its solute
      !    into the dissolved reservoir; a constant concentration cell has no
      !    storage term, so it strands nothing.  Water taken back from the
      !    drained part returns the share of the reservoir it holds; water
      !    beyond what the reservoir holds returns without solute.
      vex = exchange_volume(sat_old - sat_new, vcell, this%thetam(n), released)
      if (vex > DZERO .and. this%ibound(n) > 0) then
        mdslv = vex * cnew(n)
        if (mdslv > DZERO) then
          this%strand%vol_retained(n) = this%strand%vol_retained(n) + vex
        end if
      else if (vex < DZERO) then
        mdslv = -this%strand%stranded_dissolved(n) * &
                return_fraction(-vex, this%strand%vol_retained(n))
        this%strand%vol_retained(n) = &
          max(this%strand%vol_retained(n) + vex, DZERO)
      end if
      !
      if (sat_new < sat_old .and. this%ibound(n) > 0) then
        !
        ! -- draining, sorbed mass leaves the mobile domain
        ds = sat_old - sat_new
        !
        ! -- the flow model cannot drain more water than the mobile domain
        !    holds; if it does, the specific yield exceeds the mobile porosity
        vdrain = ds * vcell * this%thetam(n)
        if (.not. this%warned_sy .and. this%fmi%satold(n) /= DNODATA .and. &
            ds > DEM6 .and. released > vdrain * (DONE + DEM6)) then
          call this%dis%noder_to_string(n, cellid)
          write (warnmsg, '(a)') 'Specific yield is greater than the mobile &
            &porosity in cell '//trim(adjustl(cellid))//', and possibly in &
            &other cells, so the flow model releases more water from storage &
            &than the mobile domain holds. No solute is held back from &
            &retained water in those cells. Sorbed mass is stranded as usual.'
          call store_warning(warnmsg)
          this%warned_sy = .true.
        end if
        if (this%isrb /= SORPTION_OFF) then
          msrb = strand_rate_sorbed(ds, vcell, volfracm, rhobm, &
                                    this%isotherm%value(cnew, n), delt) * delt
        end if
        if (msrb > DZERO) this%strand%held_srb(n) = this%strand%held_srb(n) + ds
      else if (sat_new > sat_old) then
        !
        ! -- rewetting, sorbed and deposited mass returns to the mobile domain
        dw = sat_new - sat_old
        msrb = -this%strand%stranded_sorbed(n) * &
               return_fraction(dw, this%strand%held_srb(n))
        this%strand%held_srb(n) = max(this%strand%held_srb(n) - dw, DZERO)
        fret = return_fraction(dw, this%strand%held_et(n))
        this%strand%held_et(n) = max(this%strand%held_et(n) - dw, DZERO)
      end if
      this%strand%stranded_dissolved(n) = &
        this%strand%stranded_dissolved(n) + mdslv
      this%strand%stranded_sorbed(n) = this%strand%stranded_sorbed(n) + msrb
      !
      ! -- a sink that carries no solute, such as evapotranspiration, leaves
      !    solute behind; the share in the drained part of the cell is
      !    deposited there, returns as the water table rises into it, and is
      !    flushed by recharge passing through the drained pore volume
      vdrained = this%thetam(n) * (DONE - sat_new) * vcell
      mdep = (DONE - sat_new) * &
             deposit_fraction(this%qrch(n), delt, vdrained) * &
             (this%qfree(n) * cnew(n) - this%cqfree(n)) * delt
      mret = this%strand%stranded_et(n) * fret
      mflush = (this%strand%stranded_et(n) - mret) * &
               flush_fraction(this%qrch(n), delt, vdrained)
      if (mdep > DZERO) then
        this%strand%held_et(n) = max(this%strand%held_et(n), DONE - sat_new)
      end if
      met = mdep - mret - mflush
      this%strand%stranded_et(n) = this%strand%stranded_et(n) + met
      !
      ! -- the mobile domain gains what the reservoirs lose; in a constant
      !    concentration cell the CNC Package takes it out again
      rate = -(mdslv + msrb + met) * tled
      this%strand%ratestrand(n) = rate
      idiag = this%dis%con%ia(n)
      flowja(idiag) = flowja(idiag) + rate
      call accumulate_strandterm(this%budterm_strand, 5, &
                                 (mdslv + msrb - mret) * tled)
      call accumulate_strandterm(this%budterm_strand, 8, mdep * tled)
      call accumulate_strandterm(this%budterm_strand, 9, -mflush * tled)
      !
      ! -- decay of the reservoirs, which leaves the simulation entirely and
      !    so is reported here rather than in the model budget
      call this%mst_decay_strand(n, delt, tled, ddslv, dsrb, det)
      !
      ! -- storage is what the transfer and the decay leave behind, so the
      !    reservoir budget closes by construction
      call accumulate_strandterm(this%budterm_strand, 1, &
                                 -(mdslv - ddslv) * tled)
      call accumulate_strandterm(this%budterm_strand, 2, -(msrb - dsrb) * tled)
      call accumulate_strandterm(this%budterm_strand, 6, -(met - det) * tled)
      !
      ! -- the saturation the simulation started from is supplied by a flow
      !    model solved in the same simulation or saved with the storage
      !    volumes; otherwise it is reconstructed with the specific yield taken
      !    as the mobile porosity
      if (this%fmi%satold(n) == DNODATA .and. .not. this%warned_firststep) then
        !
        ! -- the water table moved if water was released to or taken from
        !    specific yield storage, which leaves out specific storage
        if (abs(released) > DEM6 * vcell) then
          write (warnmsg, '(a)') 'The water table moved during the first time &
            &step and the saturation the simulation started from was &
            &reconstructed from the specific yield storage flow, taking the &
            &specific yield as the mobile porosity, so no solute was held back &
            &from water retained against drainage then. The saturation is &
            &supplied by a flow model solved in the same simulation or saved &
            &with the SAVE_STORAGE_VOLUME option of the STO Package; &
            &otherwise, a transport model that reads its flows from a file &
            &should begin with a stress period during which the water table &
            &does not move.'
          call store_warning(warnmsg)
          this%warned_firststep = .true.
        end if
      end if
    end do
  end subroutine mst_cq_strand

  !> @brief Advance the stranded mass reservoirs to a new time step
  !!
  !! Every pass through a time step starts from the reservoirs the previous
  !! time step ended with, and a time step that is repeated starts from them
  !! again, as the IST Package does for its immobile concentration.
  !<
  subroutine mst_ad(this)
    ! -- modules
    use SimVariablesModule, only: iFailedStepRetry
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    !
    if (this%istrand == IZERO) return
    if (iFailedStepRetry == 0) then
      call this%strand%advance()
    else
      call this%strand%restore()
    end if
  end subroutine mst_ad

  !> @brief Decay the stranded mass reservoirs of one cell
  !!
  !!  Reservoirs decay whether or not the cell is active.
  !<
  subroutine mst_decay_strand(this, n, delt, tled, ddslv, dsrb, det)
    ! -- modules
    use StrandedMassModule, only: decay_amount, zero_order_amount
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    integer(I4B), intent(in) :: n !< cell number
    real(DP), intent(in) :: delt !< length of the time step
    real(DP), intent(in) :: tled !< reciprocal of the time step length
    real(DP), intent(out) :: ddslv !< mass lost from the dissolved reservoir
    real(DP), intent(out) :: dsrb !< mass lost from the sorbed reservoir
    real(DP), intent(out) :: det !< mass lost from the evapotranspiration reservoir
    ! -- local
    real(DP) :: lambda_dslv, lambda_srb
    real(DP) :: vcell, msolid
    !
    ddslv = DZERO
    dsrb = DZERO
    det = DZERO
    select case (this%idcy)
    case (DECAY_FIRST_ORDER)
      ! -- first-order decay requires DECAY, and with sorption DECAY_SORBED;
      !    without sorption the sorbed reservoir is empty
      lambda_dslv = this%decay(n)
      lambda_srb = DZERO
      if (this%isrb /= SORPTION_OFF) lambda_srb = this%decay_sorbed(n)
      ddslv = decay_amount(this%strand%stranded_dissolved(n), lambda_dslv, delt)
      dsrb = decay_amount(this%strand%stranded_sorbed(n), lambda_srb, delt)
      !
      ! -- solute deposited by evapotranspiration decays as the dissolved phase
      det = decay_amount(this%strand%stranded_et(n), lambda_dslv, delt)
    case (DECAY_ZERO_ORDER)
      ! -- zero-order rates are per volume of water and per mass of aquifer
      !    material: the dissolved reservoir decays in its retained water and
      !    the sorbed reservoir on the aquifer material of the drained part it
      !    represents.  Solute deposited by evapotranspiration is in neither
      !    and does not decay.
      ddslv = zero_order_amount(this%strand%stranded_dissolved(n), &
                                this%decay(n) * this%strand%vol_retained(n), &
                                delt)
      if (this%isrb /= SORPTION_OFF) then
        vcell = this%dis%area(n) * (this%dis%top(n) - this%dis%bot(n))
        msolid = this%strand%held_srb(n) * vcell * this%get_volfracm(n) * &
                 this%bulk_density(n)
        dsrb = zero_order_amount(this%strand%stranded_sorbed(n), &
                                 this%decay_sorbed(n) * msolid, delt)
      end if
    end select
    this%strand%stranded_dissolved(n) = this%strand%stranded_dissolved(n) - ddslv
    this%strand%stranded_sorbed(n) = this%strand%stranded_sorbed(n) - dsrb
    this%strand%stranded_et(n) = this%strand%stranded_et(n) - det
    this%strand%ratedcystrand(n) = -(ddslv + det) * tled
    this%strand%ratedcystrands(n) = -dsrb * tled
    call accumulate_strandterm(this%budterm_strand, 3, -ddslv * tled)
    call accumulate_strandterm(this%budterm_strand, 4, -dsrb * tled)
    call accumulate_strandterm(this%budterm_strand, 7, -det * tled)
  end subroutine mst_decay_strand

  !> @brief Accumulate an in or out rate into a reservoir budget term
  !<
  subroutine accumulate_strandterm(budterm, i, rate)
    real(DP), dimension(:, :), intent(inout) :: budterm !< reservoir budget summaries
    integer(I4B), intent(in) :: i !< budget term number
    real(DP), intent(in) :: rate !< rate, positive into the reservoirs

    if (rate > DZERO) then
      budterm(1, i) = budterm(1, i) + rate
    else
      budterm(2, i) = budterm(2, i) - rate
    end if
  end subroutine accumulate_strandterm

  !> @brief Calculate storage terms for package
  !!
  !!  Method to calculate storage terms for the package.
  !<
  subroutine mst_cq_sto(this, nodes, cnew, cold, flowja)
    ! -- modules
    use TdisModule, only: delt
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    integer(I4B), intent(in) :: nodes !< number of nodes
    real(DP), intent(in), dimension(nodes) :: cnew !< concentration at end of this time step
    real(DP), intent(in), dimension(nodes) :: cold !< concentration at end of last time step
    real(DP), dimension(:), contiguous, intent(inout) :: flowja !< flow between two connected control volumes
    ! -- local
    integer(I4B) :: n
    integer(I4B) :: idiag
    real(DP) :: rate
    real(DP) :: tled
    real(DP) :: vnew, vold
    real(DP) :: hhcof, rrhs
    !
    ! -- initialize
    tled = DONE / delt
    !
    ! -- Calculate storage change
    do n = 1, nodes
      this%ratesto(n) = DZERO
      !
      ! -- skip if transport inactive
      if (this%ibound(n) <= 0) cycle
      !
      ! -- calculate new and old water volumes
      vnew = this%mst_vnew(n)
      vold = this%mst_vold(n, vnew, delt)
      !
      ! -- calculate rate
      hhcof = -vnew * tled
      rrhs = -vold * tled * cold(n)
      rate = hhcof * cnew(n) - rrhs
      this%ratesto(n) = rate
      idiag = this%dis%con%ia(n)
      flowja(idiag) = flowja(idiag) + rate
    end do
  end subroutine mst_cq_sto

  !> @brief Calculate decay terms for package
  !!
  !!  Method to calculate decay terms for the package.
  !<
  subroutine mst_cq_dcy(this, nodes, cnew, cold, flowja)
    ! -- modules
    use TdisModule, only: delt
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    integer(I4B), intent(in) :: nodes !< number of nodes
    real(DP), intent(in), dimension(nodes) :: cnew !< concentration at end of this time step
    real(DP), intent(in), dimension(nodes) :: cold !< concentration at end of last time step
    real(DP), dimension(:), contiguous, intent(inout) :: flowja !< flow between two connected control volumes
    ! -- local
    integer(I4B) :: n
    integer(I4B) :: idiag
    real(DP) :: rate
    real(DP) :: swtpdt
    real(DP) :: hhcof, rrhs
    real(DP) :: vcell
    real(DP) :: decay_rate
    !
    ! -- initialize
    !
    ! -- Calculate decay change
    do n = 1, nodes
      !
      ! -- skip if transport inactive
      this%ratedcy(n) = DZERO
      if (this%ibound(n) <= 0) cycle
      !
      ! -- calculate new and old water volumes
      vcell = this%dis%get_cell_volume(n)
      swtpdt = this%fmi%gwfsat(n)
      !
      ! -- calculate decay gains and losses
      rate = DZERO
      hhcof = DZERO
      rrhs = DZERO
      if (this%idcy == DECAY_FIRST_ORDER) then
        if (cnew(n) > DZERO) then
          hhcof = -this%decay(n) * this%mst_vnew(n)
        end if
      elseif (this%idcy == DECAY_ZERO_ORDER) then
        decay_rate = get_zero_order_decay(this%decay(n), this%decaylast(n), &
                                          0, cold(n), cnew(n), delt)
        rrhs = decay_rate * this%mst_vnew(n)
      end if
      rate = hhcof * cnew(n) - rrhs
      this%ratedcy(n) = rate
      idiag = this%dis%con%ia(n)
      flowja(idiag) = flowja(idiag) + rate
      !
    end do
  end subroutine mst_cq_dcy

  !> @brief Calculate sorption terms for package
  !!
  !!  Method to calculate sorption terms for the package.
  !<
  subroutine mst_cq_srb(this, nodes, cnew, cold, flowja)
    ! -- modules
    use TdisModule, only: delt
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    integer(I4B), intent(in) :: nodes !< number of nodes
    real(DP), intent(in), dimension(nodes) :: cnew !< concentration at end of this time step
    real(DP), intent(in), dimension(nodes) :: cold !< concentration at end of last time step
    real(DP), dimension(:), contiguous, intent(inout) :: flowja !< flow between two connected control volumes
    ! -- local
    integer(I4B) :: n
    integer(I4B) :: idiag
    real(DP) :: rate
    real(DP) :: tled
    real(DP) :: vcell
    real(DP) :: volfracm
    real(DP) :: rhobm
    real(DP) :: sat_new, sat_old
    real(DP) :: contribution
    !
    ! -- initialize
    tled = DONE / delt
    !
    ! -- Calculate sorption change
    do n = 1, nodes
      !
      ! -- initialize rates
      this%ratesrb(n) = DZERO
      rate = 0.0_dp
      !
      ! -- skip if transport inactive
      if (this%ibound(n) <= 0) cycle
      !
      ! -- assign variables
      Vcell = this%dis%get_cell_volume(n)

      rhobm = this%bulk_density(n)
      volfracm = this%get_volfracm(n)
      sat_new = this%fmi%gwfsat(n)
      sat_old = this%fmi%gwfsatold(n, delt, this%thetam(n))

      ! -- Matrix contribution for sorption term
      contribution = -volfracm * rhobm * sat_new &
                     * this%isotherm%derivative(cnew, n) * cnew(n) * Vcell * tled
      rate = rate + contribution

      ! -- Right-hand side contribution due to linearization
      ! -- Note: this contribution should cancel with the matrix contribution when the outer loop is converged
      contribution = -volfracm * rhobm * sat_new * &
                     this%isotherm%derivative(cnew, n) * cnew(n) * Vcell * tled
      rate = rate - contribution

      contribution = volfracm * rhobm * sat_new * this%isotherm%value(cnew, n) &
                     * Vcell * tled
      rate = rate - contribution

      ! -- Right-hand side contribution from previous time step
      contribution = -volfracm * rhobm * sat_old * this%isotherm%value(cold, n) &
                     * Vcell * tled
      rate = rate - contribution

      this%ratesrb(n) = rate
      idiag = this%dis%con%ia(n)
      flowja(idiag) = flowja(idiag) + rate
      !
    end do
  end subroutine mst_cq_srb

  !> @brief Calculate decay-sorption terms for package
  !!
  !!  Method to calculate decay-sorption terms for the package.
  !<
  subroutine mst_cq_dcy_srb(this, nodes, cnew, cold, flowja)
    ! -- modules
    use TdisModule, only: delt
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    integer(I4B), intent(in) :: nodes !< number of nodes
    real(DP), intent(in), dimension(nodes) :: cnew !< concentration at end of this time step
    real(DP), intent(in), dimension(nodes) :: cold !< concentration at end of last time step
    real(DP), dimension(:), contiguous, intent(inout) :: flowja !< flow between two connected control volumes
    ! -- local
    integer(I4B) :: n
    integer(I4B) :: idiag
    real(DP) :: rate
    real(DP) :: hhcof, rrhs
    real(DP) :: vcell
    real(DP) :: swnew
    real(DP) :: distcoef
    real(DP) :: volfracm
    real(DP) :: rhobm
    real(DP) :: term
    real(DP) :: csrb
    real(DP) :: csrbnew
    real(DP) :: csrbold
    real(DP) :: decay_rate
    !
    ! -- Calculate sorbed decay change
    !    This routine will only be called if sorption and decay are active
    do n = 1, nodes
      !
      ! -- initialize rates
      this%ratedcys(n) = DZERO
      !
      ! -- skip if transport inactive
      if (this%ibound(n) <= 0) cycle
      !
      ! -- set variables
      hhcof = DZERO
      rrhs = DZERO
      vcell = this%dis%get_cell_volume(n)
      swnew = this%fmi%gwfsat(n)
      distcoef = this%distcoef(n)
      volfracm = this%get_volfracm(n)
      rhobm = this%bulk_density(n)
      term = this%decay_sorbed(n) * volfracm * rhobm * swnew * vcell
      !
      ! -- add sorbed mass decay rate terms to accumulators
      select case (this%idcy)
      case (DECAY_FIRST_ORDER)

        !
        select case (this%isrb)
        case (SORPTION_LINEAR)
          !
          ! -- first order decay rate is a function of concentration, so add
          !    to left hand side
          if (cnew(n) > DZERO) then
            hhcof = -term * distcoef
          end if
        case (SORPTION_FREUND)
          !
          ! -- nonlinear Freundlich sorption, so add to RHS
          csrb = this%isotherm%value(cnew, n)
          rrhs = term * csrb
        case (SORPTION_LANG)
          !
          ! -- nonlinear Lanmuir sorption, so add to RHS
          csrb = this%isotherm%value(cnew, n)
          rrhs = term * csrb
        end select
      case (DECAY_ZERO_ORDER)
        !
        ! -- Call function to get zero-order decay rate, which may be changed
        !    from the user-specified rate to prevent negative concentrations
        if (distcoef > DZERO) then
          csrbold = this%isotherm%value(cold, n)
          csrbnew = this%isotherm%value(cnew, n)

          decay_rate = get_zero_order_decay(this%decay_sorbed(n), &
                                            this%decayslast(n), &
                                            0, csrbold, csrbnew, delt)
          rrhs = decay_rate * volfracm * rhobm * swnew * vcell
        end if
      end select
      !
      ! -- calculate rate
      rate = hhcof * cnew(n) - rrhs
      this%ratedcys(n) = rate
      idiag = this%dis%con%ia(n)
      flowja(idiag) = flowja(idiag) + rate
      !
    end do
  end subroutine mst_cq_dcy_srb

  !> @brief Calculate sorbed concentration
  !<
  subroutine mst_calc_csrb(this, cnew)
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    real(DP), intent(in), dimension(:) :: cnew !< concentration at end of this time step
    ! -- local
    integer(I4B) :: n
    real(DP) :: csrb

    ! Calculate sorbed concentration
    do n = 1, size(cnew)
      csrb = DZERO
      if (this%ibound(n) > 0 .and. this%isrb /= SORPTION_OFF) then
        csrb = this%isotherm%value(cnew, n)
      end if
      this%csrb(n) = csrb
    end do

  end subroutine mst_calc_csrb

  !> @brief Calculate budget terms for package
  !<
  subroutine mst_bd(this, isuppress_output, model_budget)
    ! -- modules
    use TdisModule, only: delt
    use BudgetModule, only: BudgetType, rate_accumulator
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    integer(I4B), intent(in) :: isuppress_output !< flag to suppress output
    type(BudgetType), intent(inout) :: model_budget !< model budget object
    ! -- local
    real(DP) :: rin
    real(DP) :: rout
    !
    ! -- sto
    call rate_accumulator(this%ratesto, rin, rout)
    call model_budget%addentry(rin, rout, delt, budtxt(1), &
                               isuppress_output, rowlabel=this%packName)
    !
    ! -- dcy
    if (this%idcy /= DECAY_OFF) then
      call rate_accumulator(this%ratedcy, rin, rout)
      call model_budget%addentry(rin, rout, delt, budtxt(2), &
                                 isuppress_output, rowlabel=this%packName)
    end if
    !
    ! -- srb
    if (this%isrb /= SORPTION_OFF) then
      call rate_accumulator(this%ratesrb, rin, rout)
      call model_budget%addentry(rin, rout, delt, budtxt(3), &
                                 isuppress_output, rowlabel=this%packName)
    end if
    !
    ! -- srb dcy
    if (this%isrb /= SORPTION_OFF .and. this%idcy /= DECAY_OFF) then
      call rate_accumulator(this%ratedcys, rin, rout)
      call model_budget%addentry(rin, rout, delt, budtxt(4), &
                                 isuppress_output, rowlabel=this%packName)
    end if
    !
    ! -- strand.  Only the transfer between the mobile domain and the
    !    reservoirs belongs in the model budget; decay of the reservoirs never
    !    passes through the concentration equation and is reported separately.
    if (this%istrand /= IZERO) then
      call rate_accumulator(this%strand%ratestrand, rin, rout)
      call model_budget%addentry(rin, rout, delt, budtxt(5), &
                                 isuppress_output, rowlabel=this%packName)
    end if
  end subroutine mst_bd

  !> @brief Output flow terms for package
  !!
  !!  Method to output terms for the package.
  !<
  subroutine mst_ot_flow(this, icbcfl, icbcun)
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    integer(I4B), intent(in) :: icbcfl !< flag and unit number for cell-by-cell output
    integer(I4B), intent(in) :: icbcun !< flag indication if cell-by-cell data should be saved
    ! -- local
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
    ! -- Record the storage rate if requested
    if (ibinun /= 0) then
      iprint = 0
      dinact = DZERO
      !
      ! -- sto
      call this%dis%record_array(this%ratesto, this%iout, iprint, -ibinun, &
                                 budtxt(1), cdatafmp, nvaluesp, &
                                 nwidthp, editdesc, dinact)
      !
      ! -- dcy
      if (this%idcy /= DECAY_OFF) &
        call this%dis%record_array(this%ratedcy, this%iout, iprint, -ibinun, &
                                   budtxt(2), cdatafmp, nvaluesp, &
                                   nwidthp, editdesc, dinact)
      !
      ! -- srb
      if (this%isrb /= SORPTION_OFF) &
        call this%dis%record_array(this%ratesrb, this%iout, iprint, -ibinun, &
                                   budtxt(3), cdatafmp, nvaluesp, &
                                   nwidthp, editdesc, dinact)
      !
      ! -- dcy srb
      if (this%isrb /= SORPTION_OFF .and. this%idcy /= DECAY_OFF) &
        call this%dis%record_array(this%ratedcys, this%iout, iprint, -ibinun, &
                                   budtxt(4), cdatafmp, nvaluesp, &
                                   nwidthp, editdesc, dinact)
      !
      ! -- strand
      if (this%istrand /= IZERO) &
        call this%dis%record_array(this%strand%ratestrand, this%iout, iprint, &
                                   -ibinun, budtxt(5), cdatafmp, nvaluesp, &
                                   nwidthp, editdesc, dinact)
    end if
  end subroutine mst_ot_flow

  !> @brief Save sorbate concentration array to binary file
  !<
  subroutine mst_ot_dv(this, idvsave)
    ! -- dummy
    class(GwtMstType) :: this
    integer(I4B), intent(in) :: idvsave
    ! -- local
    character(len=1) :: cdatafmp = ' ', editdesc = ' '
    integer(I4B) :: ibinun
    integer(I4B) :: iprint
    integer(I4B) :: nvaluesp
    integer(I4B) :: nwidthp
    real(DP) :: dinact

    ! Set unit number for sorbate output
    if (this%ioutsorbate /= 0) then
      ibinun = 1
    else
      ibinun = 0
    end if
    if (idvsave == 0) ibinun = 0

    ! save sorbate concentration array
    if (ibinun /= 0) then
      iprint = 0
      dinact = DHNOFLO
      if (this%ioutsorbate /= 0) then
        ibinun = this%ioutsorbate
        call this%dis%record_array(this%csrb, this%iout, iprint, ibinun, &
                                   '         SORBATE', cdatafmp, nvaluesp, &
                                   nwidthp, editdesc, dinact)
      end if
    end if

    ! save stranded mass array
    if (this%ioutstranded /= 0 .and. idvsave /= 0) then
      iprint = 0
      dinact = DHNOFLO
      call this%mst_calc_stranded()
      call this%dis%record_array(this%cstrand, this%iout, iprint, &
                                 this%ioutstranded, '        STRANDED', &
                                 cdatafmp, nvaluesp, nwidthp, editdesc, dinact)
    end if
    !
    ! -- save the stranded mass state, which a later simulation can start from
    if (this%ioutstrandstate /= 0 .and. idvsave /= 0) then
      call this%mst_save_strand_state(this%ioutstrandstate)
    end if

  end subroutine mst_ot_dv

  !> @brief Sum the stranded mass reservoirs of each cell
  !<
  subroutine mst_calc_stranded(this)
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    ! -- local
    integer(I4B) :: n

    do n = 1, this%dis%nodes
      this%cstrand(n) = this%strand%total(n)
    end do
  end subroutine mst_calc_stranded

  !> @brief Output the budget of the stranded mass reservoirs
  !!
  !!  The reservoirs are their own budget zone because their decay never
  !!  passes through the concentration equation.
  !<
  subroutine mst_ot_bdsummary(this, kstp, kper, iout, ibudfl)
    ! -- modules
    use TdisModule, only: delt
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    integer(I4B), intent(in) :: kstp !< time step number
    integer(I4B), intent(in) :: kper !< period number
    integer(I4B), intent(in) :: iout !< unit number of the model listing file
    integer(I4B), intent(in) :: ibudfl !< flag indicating budget should be written
    ! -- local
    integer(I4B) :: isuppress_output = 0
    integer(I4B) :: i, j, nbd
    real(DP), dimension(2, NBDITEMS_STRAND) :: budterm
    character(len=LENBUDTXT), dimension(NBDITEMS_STRAND) :: budtxt

    if (this%istrand == IZERO) return
    !
    ! -- nothing can be stranded until a cell is partly saturated
    if (.not. this%strand_budget_on) return

    call this%strandbudget%reset()
    nbd = this%nbditems_strand_out
    do i = 1, nbd
      j = this%istrandterm(i)
      budterm(1, i) = this%budterm_strand(1, j)
      budterm(2, i) = this%budterm_strand(2, j)
      budtxt(i) = budtxt_strand(j)
    end do
    call this%strandbudget%addentry(budterm(:, 1:nbd), delt, budtxt(1:nbd), &
                                    isuppress_output)
    call this%strandbudget%finalize_step(delt)
    if (ibudfl /= 0) then
      call this%strandbudget%budget_ot(kstp, kper, iout)
    end if
  end subroutine mst_ot_bdsummary

  !> @brief Deallocate
  !!
  !!  Method to deallocate memory for the package.
  !<
  subroutine mst_da(this)
    ! -- modules
    use MemoryManagerModule, only: mem_deallocate
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    !
    ! -- Deallocate arrays if package was active
    if (this%inunit > 0) then
      call mem_deallocate(this%porosity)
      call mem_deallocate(this%thetam)
      call mem_deallocate(this%volfracim)
      call mem_deallocate(this%ratesto)
      call mem_deallocate(this%idcy)
      call mem_deallocate(this%decay)
      call mem_deallocate(this%decay_sorbed)
      call mem_deallocate(this%ratedcy)
      call mem_deallocate(this%decaylast)
      call mem_deallocate(this%decayslast)
      call mem_deallocate(this%isrb)
      call mem_deallocate(this%ioutsorbate)
      call mem_deallocate(this%bulk_density)
      call mem_deallocate(this%distcoef)
      call mem_deallocate(this%sp2)
      call mem_deallocate(this%ratesrb)
      call mem_deallocate(this%csrb)
      call mem_deallocate(this%ratedcys)
      call mem_deallocate(this%istrand)
      call mem_deallocate(this%ioutstranded)
      call mem_deallocate(this%ioutstrandstate)
      call mem_deallocate(this%instrandstate)
      call mem_deallocate(this%cstrand)
      this%ibound => null()
      this%fmi => null()
      this%ssm => null()
      call mem_deallocate(this%qfree)
      call mem_deallocate(this%cqfree)
      call mem_deallocate(this%qrch)
    end if
    !
    ! -- Scalars
    !
    ! -- Objects
    if (associated(this%isotherm)) then
      deallocate (this%isotherm)
      nullify (this%isotherm)
    end if
    if (associated(this%strand)) then
      call this%strand%da()
      deallocate (this%strand)
      nullify (this%strand)
    end if
    if (associated(this%strandbudget)) then
      call this%strandbudget%budget_da()
      deallocate (this%strandbudget)
      nullify (this%strandbudget)
    end if
    !
    ! -- deallocate parent
    call this%NumericalPackageType%da()
  end subroutine mst_da

  !> @brief Allocate scalar variables for package
  !!
  !!  Method to allocate scalar variables for the package.
  !<
  subroutine allocate_scalars(this)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate, mem_setptr
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    !
    ! -- Allocate scalars in NumericalPackageType
    call this%NumericalPackageType%allocate_scalars()
    !
    ! -- Allocate
    call mem_allocate(this%isrb, 'ISRB', this%memoryPath)
    call mem_allocate(this%ioutsorbate, 'IOUTSORBATE', this%memoryPath)
    call mem_allocate(this%idcy, 'IDCY', this%memoryPath)
    call mem_allocate(this%istrand, 'ISTRAND', this%memoryPath)
    call mem_allocate(this%ioutstranded, 'IOUTSTRANDED', this%memoryPath)
    call mem_allocate(this%ioutstrandstate, 'IOUTSTRANDSTATE', this%memoryPath)
    call mem_allocate(this%instrandstate, 'INSTRANDSTATE', this%memoryPath)
    !
    ! -- Initialize
    this%isrb = IZERO
    this%ioutsorbate = 0
    this%idcy = IZERO
    this%istrand = 1
    this%ioutstranded = 0
    this%ioutstrandstate = 0
    this%instrandstate = 0
  end subroutine allocate_scalars

  !> @brief Allocate arrays for package
  !!
  !!  Method to allocate arrays for the package.
  !<
  subroutine allocate_arrays(this, nodes)
    ! -- modules
    use MemoryManagerModule, only: mem_allocate
    use ConstantsModule, only: DZERO
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    integer(I4B), intent(in) :: nodes !< number of nodes
    ! -- local
    integer(I4B) :: n
    !
    ! -- Allocate
    ! -- sto
    call mem_allocate(this%porosity, nodes, 'POROSITY', this%memoryPath)
    call mem_allocate(this%thetam, nodes, 'THETAM', this%memoryPath)
    call mem_allocate(this%volfracim, nodes, 'VOLFRACIM', this%memoryPath)
    call mem_allocate(this%ratesto, nodes, 'RATESTO', this%memoryPath)
    !
    ! -- dcy
    if (this%idcy == DECAY_OFF) then
      call mem_allocate(this%ratedcy, 1, 'RATEDCY', this%memoryPath)
      call mem_allocate(this%decay, 1, 'DECAY', this%memoryPath)
      call mem_allocate(this%decaylast, 1, 'DECAYLAST', this%memoryPath)
    else
      call mem_allocate(this%ratedcy, this%dis%nodes, 'RATEDCY', this%memoryPath)
      call mem_allocate(this%decay, nodes, 'DECAY', this%memoryPath)
      call mem_allocate(this%decaylast, nodes, 'DECAYLAST', this%memoryPath)
    end if
    if (this%idcy /= DECAY_OFF .and. this%isrb /= SORPTION_OFF) then
      call mem_allocate(this%ratedcys, this%dis%nodes, 'RATEDCYS', &
                        this%memoryPath)
      call mem_allocate(this%decayslast, this%dis%nodes, 'DECAYSLAST', &
                        this%memoryPath)
    else
      call mem_allocate(this%ratedcys, 1, 'RATEDCYS', this%memoryPath)
      call mem_allocate(this%decayslast, 1, 'DECAYSLAST', this%memoryPath)
    end if
    call mem_allocate(this%decay_sorbed, 1, 'DECAY_SORBED', &
                      this%memoryPath)
    !
    ! -- strand
    if (this%istrand == IZERO) then
      call mem_allocate(this%cstrand, 1, 'CSTRAND', this%memoryPath)
      call mem_allocate(this%qfree, 1, 'QFREE', this%memoryPath)
      call mem_allocate(this%cqfree, 1, 'CQFREE', this%memoryPath)
      call mem_allocate(this%qrch, 1, 'QRCH', this%memoryPath)
    else
      call mem_allocate(this%cstrand, nodes, 'CSTRAND', this%memoryPath)
      call mem_allocate(this%qfree, nodes, 'QFREE', this%memoryPath)
      call mem_allocate(this%cqfree, nodes, 'CQFREE', this%memoryPath)
      call mem_allocate(this%qrch, nodes, 'QRCH', this%memoryPath)
    end if
    !
    ! -- srb
    if (this%isrb == SORPTION_OFF) then
      call mem_allocate(this%bulk_density, 1, 'BULK_DENSITY', this%memoryPath)
      call mem_allocate(this%sp2, 1, 'SP2', this%memoryPath)
      call mem_allocate(this%distcoef, 1, 'DISTCOEF', this%memoryPath)
      call mem_allocate(this%ratesrb, 1, 'RATESRB', this%memoryPath)
      call mem_allocate(this%csrb, 1, 'CSRB', this%memoryPath)
    else
      call mem_allocate(this%bulk_density, nodes, 'BULK_DENSITY', this%memoryPath)
      call mem_allocate(this%distcoef, nodes, 'DISTCOEF', this%memoryPath)
      call mem_allocate(this%ratesrb, nodes, 'RATESRB', this%memoryPath)
      call mem_allocate(this%csrb, nodes, 'CSRB', this%memoryPath)
      if (this%isrb == SORPTION_LINEAR) then
        call mem_allocate(this%sp2, 1, 'SP2', this%memoryPath)
      else
        call mem_allocate(this%sp2, nodes, 'SP2', this%memoryPath)
      end if
    end if
    !
    ! -- Initialize
    do n = 1, nodes
      this%porosity(n) = DZERO
      this%thetam(n) = DZERO
      this%volfracim(n) = DZERO
      this%ratesto(n) = DZERO
    end do
    do n = 1, size(this%decay)
      this%decay(n) = DZERO
      this%ratedcy(n) = DZERO
      this%decaylast(n) = DZERO
    end do
    do n = 1, size(this%bulk_density)
      this%bulk_density(n) = DZERO
      this%distcoef(n) = DZERO
      this%ratesrb(n) = DZERO
      this%csrb(n) = DZERO
    end do
    do n = 1, size(this%sp2)
      this%sp2(n) = DZERO
    end do
    do n = 1, size(this%ratedcys)
      this%ratedcys(n) = DZERO
      this%decayslast(n) = DZERO
    end do
    do n = 1, size(this%cstrand)
      this%cstrand(n) = DZERO
      this%qfree(n) = DZERO
      this%cqfree(n) = DZERO
      this%qrch(n) = DZERO
    end do
  end subroutine allocate_arrays

  !> @brief Source options for package
  !!
  !!  Method to source options for the package.
  !<
  subroutine source_options(this)
    ! -- modules
    use ConstantsModule, only: LENVARNAME
    use OpenSpecModule, only: access, form
    use InputOutputModule, only: getunit, openfile
    use MemoryManagerExtModule, only: mem_set_value
    use GwtMstInputModule, only: GwtMstParamFoundType
    use SourceCommonModule, only: filein_fname
    ! -- dummy
    class(GwtMstType) :: this
    ! -- locals
    type(GwtMstParamFoundType) :: found
    character(len=LENVARNAME), dimension(3) :: sorption_method = &
      &[character(len=LENVARNAME) :: 'LINEAR', 'FREUNDLICH', 'LANGMUIR']
    character(len=LINELENGTH) :: fname
    character(len=LINELENGTH) :: strandfname
    character(len=LINELENGTH) :: stateoutfname
    character(len=LINELENGTH) :: stateinfname
    integer(I4B), pointer :: ilegacy
    !
    ! -- update defaults with memory sourced values
    call mem_set_value(this%ipakcb, 'SAVE_FLOWS', this%input_mempath, &
                       found%save_flows)
    call mem_set_value(this%idcy, 'ORDER1_DECAY', this%input_mempath, &
                       found%order1_decay)
    call mem_set_value(this%idcy, 'ORDER0_DECAY', this%input_mempath, &
                       found%order0_decay)
    call mem_set_value(this%isrb, 'SORPTION', this%input_mempath, &
                       sorption_method, found%sorption)
    call mem_set_value(fname, 'SORBATEFILE', this%input_mempath, &
                       found%sorbatefile)
    allocate (ilegacy)
    ilegacy = 0
    call mem_set_value(ilegacy, 'ILEGACY', this%input_mempath, &
                       found%ilegacy)
    deallocate (ilegacy)
    call mem_set_value(strandfname, 'STRANDEDFILE', this%input_mempath, &
                       found%strandedfile)
    call mem_set_value(stateoutfname, 'STRANDOUTFILE', this%input_mempath, &
                       found%strandoutfile)
    found%strandinfile = filein_fname(stateinfname, 'STRANDINFILE', &
                                      this%input_mempath, this%input_fname)

    ! -- found side effects
    if (found%save_flows) this%ipakcb = -1
    if (found%order1_decay) this%idcy = DECAY_FIRST_ORDER
    if (found%order0_decay) this%idcy = DECAY_ZERO_ORDER
    if (found%sorption) then
      if (this%isrb == IZERO) then
        call store_error('Unknown sorption type was specified. &
                         &Sorption must be specified as LINEAR, &
                         &FREUNDLICH, or LANGMUIR.')
        call store_error_filename(this%input_fname)
      end if
    end if
    if (found%sorbatefile) then
      this%ioutsorbate = getunit()
      call openfile(this%ioutsorbate, this%iout, fname, 'DATA(BINARY)', &
                    form, access, 'REPLACE', mode_opt=MNORMAL)
    end if
    if (found%ilegacy) then
      this%istrand = IZERO
      call deprecation_warning('OPTIONS', 'LEGACY_STORAGE', '6.9.0', &
                               'Stranded mass is simulated by default')
    end if
    if (found%strandedfile) then
      this%ioutstranded = getunit()
      call openfile(this%ioutstranded, this%iout, strandfname, 'DATA(BINARY)', &
                    form, access, 'REPLACE', mode_opt=MNORMAL)
    end if
    if (found%strandinfile) then
      if (found%strandoutfile) then
        if (stateinfname == stateoutfname) then
          call store_error('STRANDED_STATE FILEIN and STRANDED_STATE FILEOUT &
                           &cannot be the same file.')
          call store_error_filename(this%input_fname)
        end if
      end if
      this%instrandstate = getunit()
      call openfile(this%instrandstate, this%iout, stateinfname, &
                    'DATA(BINARY)', form, access, 'OLD')
    end if
    if (found%strandoutfile) then
      this%ioutstrandstate = getunit()
      call openfile(this%ioutstrandstate, this%iout, stateoutfname, &
                    'DATA(BINARY)', form, access, 'REPLACE', mode_opt=MNORMAL)
    end if
    !
    ! -- log options
    if (this%iout > 0) then
      call this%log_options(found, fname, strandfname, stateoutfname, &
                            stateinfname)
    end if
  end subroutine source_options

  !> @brief Log user options to list file
  !<
  subroutine log_options(this, found, sorbate_fname, stranded_fname, &
                         stateout_fname, statein_fname)
    use GwtMstInputModule, only: GwtMstParamFoundType
    class(GwTMstType) :: this
    type(GwtMstParamFoundType), intent(in) :: found
    character(len=*), intent(in) :: sorbate_fname
    character(len=*), intent(in) :: stranded_fname
    character(len=*), intent(in) :: stateout_fname
    character(len=*), intent(in) :: statein_fname
    ! -- formats
    character(len=*), parameter :: fmtisvflow = &
      "(4x,'CELL-BY-CELL FLOW INFORMATION WILL BE SAVED TO BINARY FILE &
      &WHENEVER ICBCFL IS NOT ZERO.')"
    character(len=*), parameter :: fmtlinear = &
      &"(4x,'LINEAR SORPTION IS ACTIVE. ')"
    character(len=*), parameter :: fmtfreundlich = &
      &"(4x,'FREUNDLICH SORPTION IS ACTIVE. ')"
    character(len=*), parameter :: fmtlangmuir = &
      &"(4x,'LANGMUIR SORPTION IS ACTIVE. ')"
    character(len=*), parameter :: fmtidcy1 = &
      &"(4x,'FIRST-ORDER DECAY IS ACTIVE. ')"
    character(len=*), parameter :: fmtidcy2 = &
      &"(4x,'ZERO-ORDER DECAY IS ACTIVE. ')"
    character(len=*), parameter :: fmtlegacy = &
      &"(4x,'LEGACY STORAGE IS ACTIVE; STRANDED MASS IS NOT SIMULATED. ')"
    character(len=*), parameter :: fmtfileout = &
      "(4x,'MST ',1x,a,1x,' WILL BE SAVED TO FILE: ',a,/4x,&
      &'OPENED ON UNIT: ',I7)"

    write (this%iout, '(1x,a)') 'PROCESSING MOBILE STORAGE AND TRANSFER OPTIONS'
    if (found%save_flows) then
      write (this%iout, fmtisvflow)
    end if
    if (found%order1_decay) then
      write (this%iout, fmtidcy1)
    end if
    if (found%order0_decay) then
      write (this%iout, fmtidcy2)
    end if
    if (found%sorption) then
      select case (this%isrb)
      case (SORPTION_LINEAR)
        write (this%iout, fmtlinear)
      case (SORPTION_FREUND)
        write (this%iout, fmtfreundlich)
      case (SORPTION_LANG)
        write (this%iout, fmtlangmuir)
      end select
    end if
    if (found%sorbatefile) then
      write (this%iout, fmtfileout) &
        'SORBATE', sorbate_fname, this%ioutsorbate
    end if
    if (found%ilegacy) then
      write (this%iout, fmtlegacy)
    end if
    if (found%strandedfile) then
      write (this%iout, fmtfileout) &
        'STRANDED', stranded_fname, this%ioutstranded
    end if
    if (found%strandoutfile) then
      write (this%iout, fmtfileout) &
        'STRANDED_STATE', stateout_fname, this%ioutstrandstate
    end if
    if (found%strandinfile) then
      write (this%iout, '(4x,a,1x,a,/4x,a,i7)') &
        'MST STRANDED_STATE WILL BE READ FROM FILE:', trim(statein_fname), &
        'OPENED ON UNIT: ', this%instrandstate
    end if
    write (this%iout, '(1x,a)') 'END OF MOBILE STORAGE AND TRANSFER OPTIONS'
  end subroutine log_options

  !> @brief Source data for package
  !!
  !!  Method to source data for the package.
  !<
  subroutine source_data(this)
    ! -- modules
    use MemoryManagerModule, only: get_isize, mem_reallocate
    use MemoryManagerExtModule, only: mem_set_value
    use GwtMstInputModule, only: GwtMstParamFoundType
    ! -- dummy
    class(GwtMsttype) :: this
    ! -- locals
    character(len=LINELENGTH) :: errmsg
    type(GwtMstParamFoundType) :: found
    integer(I4B) :: n, asize
    integer(I4B), dimension(:), pointer, contiguous :: map
    !
    ! -- set map to convert user input data into reduced data
    map => null()
    if (this%dis%nodes < this%dis%nodesuser) map => this%dis%nodeuser
    !
    ! -- reallocate
    if (this%isrb == SORPTION_OFF) then
      call get_isize('BULK_DENSITY', this%input_mempath, asize)
      if (asize > 0) &
        call mem_reallocate(this%bulk_density, this%dis%nodes, &
                            'BULK_DENSITY', this%memoryPath)
      call get_isize('DISTCOEF', this%input_mempath, asize)
      if (asize > 0) &
        call mem_reallocate(this%distcoef, this%dis%nodes, 'DISTCOEF', &
                            this%memoryPath)
    end if
    if (this%idcy == DECAY_OFF) then
      call get_isize('DECAY', this%input_mempath, asize)
      if (asize > 0) &
        call mem_reallocate(this%decay, this%dis%nodes, 'DECAY', this%memoryPath)
    end if
    call get_isize('DECAY_SORBED', this%input_mempath, asize)
    if (asize > 0) then
      call mem_reallocate(this%decay_sorbed, this%dis%nodes, &
                          'DECAY_SORBED', this%memoryPath)
    end if
    if (this%isrb == SORPTION_OFF .or. this%isrb == SORPTION_LINEAR) then
      call get_isize('SP2', this%input_mempath, asize)
      if (asize > 0) &
        call mem_reallocate(this%sp2, this%dis%nodes, 'SP2', this%memoryPath)
    end if
    !
    ! -- update defaults with memory sourced values
    call mem_set_value(this%porosity, 'POROSITY', this%input_mempath, map, &
                       found%porosity)
    call mem_set_value(this%decay, 'DECAY', this%input_mempath, map, &
                       found%decay)
    call mem_set_value(this%decay_sorbed, 'DECAY_SORBED', this%input_mempath, &
                       map, found%decay_sorbed)
    call mem_set_value(this%bulk_density, 'BULK_DENSITY', this%input_mempath, &
                       map, found%bulk_density)
    call mem_set_value(this%distcoef, 'DISTCOEF', this%input_mempath, map, &
                       found%distcoef)
    call mem_set_value(this%sp2, 'SP2', this%input_mempath, map, &
                       found%sp2)

    ! -- log options
    if (this%iout > 0) then
      call this%log_data(found)
    end if

    ! -- Check for required porosity
    if (.not. found%porosity) then
      write (errmsg, '(a)') 'POROSITY not specified in GRIDDATA block.'
      call store_error(errmsg)
    end if

    ! -- Check for required sorption variables
    if (this%isrb == SORPTION_LINEAR .or. this%isrb == SORPTION_FREUND .or. &
        this%isrb == SORPTION_LANG) then
      if (.not. found%bulk_density) then
        write (errmsg, '(a)') 'Sorption is active but BULK_DENSITY &
          &not specified.  BULK_DENSITY must be specified in GRIDDATA block.'
        call store_error(errmsg)
      end if
      if (.not. found%distcoef) then
        write (errmsg, '(a)') 'Sorption is active but distribution &
          &coefficient not specified.  DISTCOEF must be specified in &
          &GRIDDATA block.'
        call store_error(errmsg)
      end if
      if (this%isrb == SORPTION_FREUND .or. this%isrb == SORPTION_LANG) then
        if (.not. found%sp2) then
          write (errmsg, '(a)') 'Freundlich or langmuir sorption is active &
            &but SP2 not specified.  SP2 must be specified in &
            &GRIDDATA block.'
          call store_error(errmsg)
        end if
      end if
    else
      if (found%bulk_density) then
        write (warnmsg, '(a)') 'Sorption is not active but &
          &BULK_DENSITY was specified.  BULK_DENSITY will have no affect on &
          &simulation results.'
        call store_warning(warnmsg)
        write (this%iout, '(1x,a)') 'WARNING.  '//warnmsg
      end if
      if (found%distcoef) then
        write (warnmsg, '(a)') 'Sorption is not active but &
          &distribution coefficient was specified.  DISTCOEF will have &
          &no affect on simulation results.'
        call store_warning(warnmsg)
        write (this%iout, '(1x,a)') 'WARNING.  '//warnmsg
      end if
      if (found%sp2) then
        write (warnmsg, '(a)') 'Sorption is not active but &
          &SP2 was specified.  SP2 will have &
          &no affect on simulation results.'
        call store_warning(warnmsg)
        write (this%iout, '(1x,a)') 'WARNING.  '//warnmsg
      end if
    end if

    ! -- Check for required decay/production rate coefficients
    if (this%idcy /= DECAY_OFF) then
      if (.not. found%decay) then
        write (errmsg, '(a)') 'First or zero order decay is &
          &active but the first rate coefficient is not specified.  DECAY &
          &must be specified in GRIDDATA block.'
        call store_error(errmsg)
      end if
      if (.not. found%decay_sorbed) then
        !
        ! -- If DECAY_SORBED not specified and sorption is active, then
        !    terminate with an error
        if (this%isrb == SORPTION_LINEAR .or. this%isrb == SORPTION_FREUND .or. &
            this%isrb == SORPTION_LANG) then
          write (errmsg, '(a)') 'DECAY_SORBED not provided in GRIDDATA &
            &block but decay and sorption are active.  Specify DECAY_SORBED &
            &in GRIDDATA block.'
          call store_error(errmsg)
        end if
      end if
    else
      if (found%decay) then
        write (warnmsg, '(a)') 'First- or zero-order decay &
          &is not active but decay was specified.  DECAY will &
          &have no affect on simulation results.'
        call store_warning(warnmsg)
        write (this%iout, '(1x,a)') 'WARNING.  '//warnmsg
      end if
      if (found%decay_sorbed) then
        write (warnmsg, '(a)') 'First- or zero-order decay &
          &is not active but DECAY_SORBED was specified.  &
          &DECAY_SORBED will have no affect on simulation results.'
        call store_warning(warnmsg)
        write (this%iout, '(1x,a)') 'WARNING.  '//warnmsg
      end if
    end if

    ! -- terminate if errors
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if

    ! -- initialize thetam from porosity
    do n = 1, size(this%porosity)
      this%thetam(n) = this%porosity(n)
    end do
  end subroutine source_data

  !> @brief Log user data to list file
  !<
  subroutine log_data(this, found)
    use GwtMstInputModule, only: GwtMstParamFoundType
    class(GwTMstType) :: this
    type(GwtMstParamFoundType), intent(in) :: found

    write (this%iout, '(1x,a)') 'PROCESSING GRIDDATA'
    if (found%porosity) then
      write (this%iout, '(4x,a)') 'MOBILE DOMAIN POROSITY set from input file'
    end if
    if (found%decay) then
      write (this%iout, '(4x,a)') 'DECAY RATE set from input file'
    end if
    if (found%decay_sorbed) then
      write (this%iout, '(4x,a)') 'DECAY SORBED RATE set from input file'
    end if
    if (found%bulk_density) then
      write (this%iout, '(4x,a)') 'BULK DENSITY set from input file'
    end if
    if (found%distcoef) then
      write (this%iout, '(4x,a)') 'DISTRIBUTION COEFFICIENT set from input file'
    end if
    if (found%sp2) then
      write (this%iout, '(4x,a)') 'SECOND SORPTION PARAM set from input file'
    end if
    write (this%iout, '(1x,a)') 'END PROCESSING GRIDDATA'
  end subroutine log_data

  !> @brief Add volfrac values to volfracim
  !!
  !!  Method to add immobile domain volume fracions, which are stored as a
  !!  cumulative value in volfracim.
  !<
  subroutine addto_volfracim(this, volfracim)
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    real(DP), dimension(:), intent(in) :: volfracim !< immobile domain volume fraction that contributes to total immobile volume fraction
    ! -- local
    integer(I4B) :: n
    !
    ! -- Add to volfracim
    do n = 1, this%dis%nodes
      this%volfracim(n) = this%volfracim(n) + volfracim(n)
    end do
    !
    ! -- An immobile domain is adding a volume fraction, so update thetam
    !    accordingly.
    do n = 1, this%dis%nodes
      this%thetam(n) = this%get_volfracm(n) * this%porosity(n)
    end do
  end subroutine addto_volfracim

  !> @brief Return mobile domain volume fraction
  !!
  !!  Calculate and return the volume fraction of the aquifer that is mobile
  !<
  function get_volfracm(this, node) result(volfracm)
    ! -- dummy
    class(GwtMstType) :: this !< GwtMstType object
    integer(I4B), intent(in) :: node !< node number
    ! -- return
    real(DP) :: volfracm
    !
    volfracm = DONE - this%volfracim(node)
  end function get_volfracm

  !> @brief Calculate zero-order decay rate and constrain if necessary
  !!
  !!  Function to calculate the zero-order decay rate from the user specified
  !!  decay rate.  If the decay rate is positive, then the decay rate must
  !!  be constrained so that more mass is not removed than is available.
  !!  Without this constraint, negative concentrations could result from
  !!  zero-order decay.
  !<
  function get_zero_order_decay(decay_rate_usr, decay_rate_last, kiter, &
                                cold, cnew, delt) result(decay_rate)
    ! -- dummy
    real(DP), intent(in) :: decay_rate_usr !< user-entered decay rate
    real(DP), intent(in) :: decay_rate_last !< decay rate used for last iteration
    integer(I4B), intent(in) :: kiter !< Picard iteration counter
    real(DP), intent(in) :: cold !< concentration at end of last time step
    real(DP), intent(in) :: cnew !< concentration at end of this time step
    real(DP), intent(in) :: delt !< length of time step
    ! -- return
    real(DP) :: decay_rate !< returned value for decay rate
    !
    ! -- Return user rate if production, otherwise constrain, if necessary
    if (decay_rate_usr < DZERO) then
      !
      ! -- Production, no need to limit rate
      decay_rate = decay_rate_usr
    else
      !
      ! -- Need to ensure decay does not result in negative
      !    concentration, so reduce the rate if it would result in
      !    removing more mass than is in the cell.
      if (kiter == 1) then
        decay_rate = min(decay_rate_usr, cold / delt)
      else
        decay_rate = decay_rate_last
        if (cnew < DZERO) then
          decay_rate = decay_rate_last + cnew / delt
        else if (cnew > cold) then
          decay_rate = decay_rate_last + cnew / delt
        end if
        decay_rate = min(decay_rate_usr, decay_rate)
      end if
      decay_rate = max(decay_rate, DZERO)
    end if
  end function get_zero_order_decay

end module GwtMstModule
