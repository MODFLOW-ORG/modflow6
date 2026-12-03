!> @brief Transient active cell (TAC) package
!!
!! Deactivate and reactivate cells of a GWF model during a simulation.
!<
module GwfTacModule
  use KindModule, only: DP, I4B, LGP
  use ConstantsModule, only: DZERO, DNODATA, LINELENGTH, LENVARNAME
  use SimVariablesModule, only: errmsg
  use SimModule, only: store_error, store_error_filename, count_errors
  use NumericalPackageModule, only: NumericalPackageType
  use BaseDisModule, only: DisBaseType
  use GwfNpfModule, only: GwfNpfType
  use MemoryManagerModule, only: mem_allocate, mem_deallocate, mem_setptr
  use CharacterStringModule, only: CharacterStringType
  use TdisModule, only: kper

  implicit none

  private
  public :: GwfTacType
  public :: tac_cr
  public :: tac_action, tac_check_change
  public :: TAC_INACTIVE, TAC_HEAD, TAC_HEADPREVIOUS
  public :: TAC_OK, TAC_ERR_INACTIVE, TAC_ERR_ACTIVE, TAC_ERR_NOPREVIOUS

  ! -- period actions
  integer(I4B), parameter :: TAC_INACTIVE = 1
  integer(I4B), parameter :: TAC_HEAD = 2
  integer(I4B), parameter :: TAC_HEADPREVIOUS = 3

  ! -- results of checking a change against the cell status
  integer(I4B), parameter :: TAC_OK = 0
  integer(I4B), parameter :: TAC_ERR_INACTIVE = 1
  integer(I4B), parameter :: TAC_ERR_ACTIVE = 2
  integer(I4B), parameter :: TAC_ERR_NOPREVIOUS = 3

  type, extends(NumericalPackageType) :: GwfTacType
    integer(I4B), pointer :: npending => null() !< number of changes waiting for advance
    integer(I4B), pointer :: iinitsat => null() !< saturation of starting inactive cells set
    integer(I4B), dimension(:), pointer, contiguous :: ibound => null() !< model ibound
    real(DP), dimension(:), pointer, contiguous :: hnew => null() !< model head
    type(GwfNpfType), pointer :: npf => null() !< model NPF package
    integer(I4B), dimension(:), pointer, contiguous :: istatus => null() !< 1 active, 0 inactive
    real(DP), dimension(:), pointer, contiguous :: hprevious => null() !< head saved at deactivation
    real(DP), dimension(:), pointer, contiguous :: satprevious => null() !< saturation saved at deactivation
    integer(I4B), dimension(:), pointer, contiguous :: pendnode => null() !< reduced node of each change
    integer(I4B), dimension(:), pointer, contiguous :: pendnodeu => null() !< user node of each change
    integer(I4B), dimension(:), pointer, contiguous :: pendaction => null() !< action of each change
    integer(I4B), dimension(:), pointer, contiguous :: imark => null() !< period a cell was last listed
  contains
    procedure :: tac_ar
    procedure :: tac_rp
    procedure :: tac_ad
    procedure :: tac_da
    procedure :: allocate_scalars => tac_allocate_scalars
    procedure, private :: tac_allocate_arrays
    procedure, private :: source_options
    procedure, private :: source_griddata
    procedure, private :: cellid_to_nodeu
    procedure, private :: apply_change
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
  !! Called before NPF allocates and reads, so cells inactive at the start
  !! are inactive when NPF processes the starting heads.
  !<
  subroutine tac_ar(this, dis, ibound, hnew, npf)
    class(GwfTacType) :: this !< TAC package object
    class(DisBaseType), pointer, intent(in) :: dis !< model discretization
    integer(I4B), dimension(:), pointer, contiguous :: ibound !< model ibound
    real(DP), dimension(:), pointer, contiguous :: hnew !< model head
    type(GwfNpfType), pointer, intent(in) :: npf !< model NPF package
    ! -- local
    integer(I4B) :: n
    !
    write (this%iout, '(/,1x,a,/,1x,a)') &
      'TAC -- TRANSIENT ACTIVE CELL PACKAGE', &
      'INPUT READ FROM MEMPATH: '//trim(this%input_mempath)
    !
    this%dis => dis
    this%ibound => ibound
    this%hnew => hnew
    this%npf => npf
    call this%tac_allocate_arrays(dis%nodes)
    call this%source_options()
    call this%source_griddata()
    !
    ! -- cells inactive at the start have no head and no previous head
    do n = 1, dis%nodes
      if (this%istatus(n) == 0) then
        this%ibound(n) = 0
        this%hnew(n) = this%npf%hnoflo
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
    integer(I4B), pointer :: iper => null()
    integer(I4B), pointer :: nbound => null()
    type(CharacterStringType), dimension(:), pointer, contiguous :: settings
    integer(I4B) :: i, n, nodeu, iaction
    character(len=LENVARNAME) :: setting
    character(len=LINELENGTH) :: cellstr
    !
    call mem_setptr(iper, 'IPER', this%input_mempath)
    if (iper /= kper) return
    call mem_setptr(nbound, 'NBOUND', this%input_mempath)
    call mem_setptr(settings, 'SETTING', this%input_mempath)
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
        write (errmsg, '(a,i0,a)') &
          'CELLID at PERIOD row ', i, ' is not a cell of the model grid.'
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
      setting = settings(i)
      iaction = tac_action(setting)
      if (iaction == 0) then
        write (errmsg, '(a,a,a)') 'Unrecognized TAC setting "', &
          trim(setting), '".'
        call store_error(errmsg)
        cycle
      end if
      select case (tac_check_change(this%istatus(n), iaction, &
                                    this%hprevious(n) /= DNODATA))
      case (TAC_ERR_INACTIVE)
        write (errmsg, '(a,a,a)') 'Cell ', trim(adjustl(cellstr)), &
          ' is made INACTIVE but is already inactive.'
        call store_error(errmsg)
      case (TAC_ERR_ACTIVE)
        write (errmsg, '(a,a,a,a,a)') 'Cell ', trim(adjustl(cellstr)), &
          ' is reactivated with ', trim(setting), ' but is already active.'
        call store_error(errmsg)
      case (TAC_ERR_NOPREVIOUS)
        write (errmsg, '(a,a,a)') 'Cell ', trim(adjustl(cellstr)), &
          ' has no previous head because it was inactive from the start.'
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
  !! Called before the model copies the head to the previous head, so a
  !! reactivated cell starts the time step from its reactivation head. An
  !! ATS retry finds no changes waiting.
  !<
  subroutine tac_ad(this)
    class(GwfTacType) :: this !< TAC package object
    ! -- local
    integer(I4B) :: i, n
    !
    ! -- cells inactive from the start have no saturated thickness
    if (this%iinitsat == 0) then
      this%iinitsat = 1
      do n = 1, this%dis%nodes
        if (this%istatus(n) == 0) then
          this%satprevious(n) = this%npf%sat(n)
          this%npf%sat(n) = DZERO
        end if
      end do
    end if
    !
    do i = 1, this%npending
      call this%apply_change(this%pendnode(i), this%pendnodeu(i), &
                             this%pendaction(i))
    end do
    this%npending = 0
    !
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if
  end subroutine tac_ad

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
    character(len=LINELENGTH) :: cellstr
    !
    select case (iaction)
    case (TAC_INACTIVE)
      this%hprevious(n) = this%hnew(n)
      this%satprevious(n) = this%npf%sat(n)
      this%ibound(n) = 0
      this%hnew(n) = this%npf%hnoflo
      this%npf%sat(n) = DZERO
      this%istatus(n) = 0
    case (TAC_HEAD, TAC_HEADPREVIOUS)
      if (iaction == TAC_HEAD) then
        call mem_setptr(headinput, 'HEAD', this%input_mempath)
        h = headinput(nodeu)
        if (h == DNODATA) then
          call this%dis%noder_to_string(n, cellstr)
          write (errmsg, '(a,a,a)') 'No HEAD value for cell ', &
            trim(adjustl(cellstr)), '.'
          call store_error(errmsg)
          return
        end if
      else
        h = this%hprevious(n)
      end if
      this%ibound(n) = 1
      this%hnew(n) = h
      !
      ! -- the saturation of a confined cell is not recalculated
      if (this%npf%icelltype(n) == 0) then
        this%npf%sat(n) = this%satprevious(n)
      end if
      this%istatus(n) = 1
    end select
  end subroutine apply_change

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
    class(GwfTacType) :: this !< TAC package object
    ! -- local
    logical(LGP) :: found
    !
    write (this%iout, '(1x,a)') 'PROCESSING TAC OPTIONS'
    call mem_set_value(this%iprpak, 'PRINT_INPUT', this%input_mempath, found)
    if (found) then
      write (this%iout, '(4x,a)') 'CELL STATUS CHANGES WILL BE PRINTED.'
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
    this%npending = 0
    this%iinitsat = 0
  end subroutine tac_allocate_scalars

  !> @brief Allocate arrays
  !<
  subroutine tac_allocate_arrays(this, nodes)
    class(GwfTacType) :: this !< TAC package object
    integer(I4B), intent(in) :: nodes !< number of reduced nodes
    ! -- local
    integer(I4B) :: n
    !
    call mem_allocate(this%istatus, nodes, 'ISTATUS', this%memoryPath)
    call mem_allocate(this%hprevious, nodes, 'HPREVIOUS', this%memoryPath)
    call mem_allocate(this%satprevious, nodes, 'SATPREVIOUS', this%memoryPath)
    call mem_allocate(this%pendnode, nodes, 'PENDNODE', this%memoryPath)
    call mem_allocate(this%pendnodeu, nodes, 'PENDNODEU', this%memoryPath)
    call mem_allocate(this%pendaction, nodes, 'PENDACTION', this%memoryPath)
    call mem_allocate(this%imark, nodes, 'IMARK', this%memoryPath)
    do n = 1, nodes
      this%istatus(n) = 1
      this%hprevious(n) = DNODATA
      this%satprevious(n) = DZERO
      this%pendnode(n) = 0
      this%pendnodeu(n) = 0
      this%pendaction(n) = 0
      this%imark(n) = 0
    end do
  end subroutine tac_allocate_arrays

  !> @brief Deallocate package memory
  !<
  subroutine tac_da(this)
    class(GwfTacType) :: this !< TAC package object
    !
    if (this%inunit > 0) then
      call mem_deallocate(this%istatus)
      call mem_deallocate(this%hprevious)
      call mem_deallocate(this%satprevious)
      call mem_deallocate(this%pendnode)
      call mem_deallocate(this%pendnodeu)
      call mem_deallocate(this%pendaction)
      call mem_deallocate(this%imark)
      this%ibound => null()
      this%hnew => null()
      this%npf => null()
    end if
    call mem_deallocate(this%npending)
    call mem_deallocate(this%iinitsat)
    call this%NumericalPackageType%da()
  end subroutine tac_da

end module GwfTacModule
