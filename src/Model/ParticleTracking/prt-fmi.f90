module PrtFmiModule

  use KindModule, only: DP, I4B, LGP
  use ErrorUtilModule, only: pstop
  use ConstantsModule, only: DZERO, LENAUXNAME, LENPACKAGENAME, LENVARNAME
  use SimModule, only: store_error, store_warning, count_errors, ustop
  use SimVariablesModule, only: errmsg, warnmsg, iFailedStepRetry
  use FlowModelInterfaceModule, only: FlowModelInterfaceType, &
                                      is_csub_storage
  use BudgetObjectModule, only: BudgetObjectType
  use MemoryManagerModule, only: mem_allocate, mem_deallocate

  implicit none
  private
  public :: PrtFmiType
  public :: fmi_cr
  public :: IFLOWFACE_TOP, IFLOWFACE_BOTTOM

  character(len=LENPACKAGENAME) :: text = '    PRTFMI'

  !> @brief IFLOWFACE numbers for top and bottom faces
  enum, bind(c)
    enumerator :: IFLOWFACE_TOP = -1
    enumerator :: IFLOWFACE_BOTTOM = -2
  end enum

  type, extends(FlowModelInterfaceType) :: PrtFmiType
    private
    integer(I4B), pointer, public :: max_faces => null() !< max number of 3d cell faces
    real(DP), dimension(:), pointer, contiguous, public :: &
      SourceFlows => null() !< cell source flows array
    real(DP), dimension(:), pointer, contiguous, public :: &
      SinkFlows => null() !< cell sink flows array
    real(DP), dimension(:), pointer, contiguous, public :: &
      StorageFlows => null() !< cell storage flows array
    real(DP), dimension(:, :), pointer, contiguous, public :: &
      BoundaryFlows => null() !< cell boundary flows array
    integer(I4B), dimension(:), pointer, contiguous, public :: &
      BoundaryFaces => null() !< bitmask of assigned boundary faces
    integer(I4B), dimension(:), pointer, contiguous, public :: &
      irecharged => null() !< 1 if water entered the cell from outside the model through the water table in the last step tracked, backward mode only
    logical(LGP), pointer, public :: backward => null() !< whether fmi should run backward in time

  contains

    procedure :: fmi_ad
    procedure :: fmi_da => prtfmi_da
    procedure :: allocate_scalars => prtfmi_allocate_scalars
    procedure :: allocate_arrays => prtfmi_allocate_arrays
    procedure :: source_options => prtfmi_source_options
    procedure :: initialize_hfr => prtfmi_initialize_hfr
    procedure :: initialize_bfr => prtfmi_initialize_bfr
    procedure, private :: accumulate_flows
    procedure, private :: warn_recharge_without_face
    procedure :: mark_boundary_face
    procedure :: is_boundary_face
    procedure :: is_net_out_boundary_face
    procedure, private :: iflowface_to_icellface
    procedure :: get_cell_above
    procedure :: find_source_above
    procedure, private :: mark_recharged

  end type PrtFmiType

contains

  !> @brief Create a new PrtFmi object
  subroutine fmi_cr(fmiobj, name_model, input_mempath, inunit, iout)
    ! dummy
    type(PrtFmiType), pointer :: fmiobj
    character(len=*), intent(in) :: name_model
    character(len=*), intent(in) :: input_mempath
    integer(I4B), intent(inout) :: inunit
    integer(I4B), intent(in) :: iout

    ! Create the object
    allocate (fmiobj)

    ! create name and memory path
    call fmiobj%set_names(1, name_model, 'FMI', 'FMI', input_mempath)
    fmiobj%text = text

    ! Allocate scalars
    call fmiobj%allocate_scalars()

    ! Set variables
    fmiobj%inunit = inunit
    fmiobj%iout = iout

    ! Assign dependent variable label
    fmiobj%depvartype = 'TRACKS          '

  end subroutine fmi_cr

  !> @brief Time step advance
  subroutine fmi_ad(this)
    ! modules
    use ConstantsModule, only: DHDRY
    use TdisModule, only: kper, kstp
    ! dummy
    class(PrtFmiType) :: this
    ! local
    integer(I4B) :: n
    character(len=15) :: nodestr
    character(len=*), parameter :: fmtdry = &
     &"(/1X,'WARNING: DRY CELL ENCOUNTERED AT ',a,';  RESET AS INACTIVE')"
    character(len=*), parameter :: fmtrewet = &
     &"(/1X,'DRY CELL REACTIVATED AT ', a)"

    ! Read flows and heads for this time step, unless this is a retry of
    ! a failed time step. A retry is for the same time step and stress
    ! period, so the records read on the first attempt still apply.
    if (iFailedStepRetry == 0) then
      ! Remember where water entered in the step just tracked
      if (this%backward .and. kper + kstp > 2) call this%mark_recharged()

      ! Set flag to indicated that flows are being updated.  For the case where
      ! flows may be reused (only when flows are read from a file) then set
      ! the flag to zero to indicated that flows were not updated
      this%iflowsupdated = 1

      ! If reading flows from a budget file, read the next set of records
      if (this%iubud /= 0) call this%advance_bfr()

      ! If reading heads from a head file, read the next set of records
      if (this%iuhds /= 0) call this%advance_hfr()

      ! If mover flows are being read from file, read the next set of records
      if (this%iumvr /= 0) &
        call this%mvrbudobj%bfr_advance(this%dis, this%iout)

      ! If running backward, negate the flows just read. If records were
      ! reused, the arrays still hold negated values. Boundary and storage
      ! flows are negated in accumulate_flows.
      if (this%backward .and. this%iflowsupdated /= 0) then
        this%gwfflowja = -this%gwfflowja
        this%gwfspdis = -this%gwfspdis
      end if
    end if

    ! Accumulate flows
    call this%accumulate_flows()

    ! if flow cell is dry, then set this%ibound = 0
    do n = 1, this%dis%nodes
      ! Calculate the ibound-like array that has 0 if saturation
      ! is zero and 1 otherwise
      if (this%gwfsat(n) > DZERO) then
        this%ibdgwfsat0(n) = 1
      else
        this%ibdgwfsat0(n) = 0
      end if

      ! Check if active model cell is inactive for flow
      if (this%ibound(n) > 0) then
        if (this%gwfhead(n) == DHDRY) then
          ! cell should be made inactive
          this%ibound(n) = 0
          call this%dis%noder_to_string(n, nodestr)
          write (this%iout, fmtdry) trim(nodestr)
        end if
      end if

      ! Convert dry model cell to active if flow has rewet
      if (this%ibound(n) == 0) then
        if (this%gwfhead(n) /= DHDRY) then
          ! cell is now wet
          this%ibound(n) = 1
          call this%dis%noder_to_string(n, nodestr)
          write (this%iout, fmtrewet) trim(nodestr)
        end if
      end if
    end do

  end subroutine fmi_ad

  !> @brief Allocate scalars
  subroutine prtfmi_allocate_scalars(this)
    class(PrtFmiType) :: this

    call this%FlowModelInterfaceType%allocate_scalars()

    call mem_allocate(this%max_faces, 'MAX_FACES', this%memoryPath)
    this%max_faces = 0
    call mem_allocate(this%backward, 'BACKWARD', this%memoryPath)
    this%backward = .false.

  end subroutine prtfmi_allocate_scalars

  !> @brief Allocate arrays
  !!
  !! Sets max_faces here rather than in an fmi_df override. Calling the
  !! parent fmi_df through the parent component would bind the procedures
  !! it calls (source_options, initialize_bfr/hfr) to the parent versions.
  !<
  subroutine prtfmi_allocate_arrays(this, nodes)
    class(PrtFmiType) :: this
    integer(I4B), intent(in) :: nodes
    ! local
    integer(I4B) :: n

    this%max_faces = this%dis%get_max_npolyverts() + 2
    if (this%max_faces > 32) then
      write (errmsg, '(a,i0,a)') &
        'DISV grid contains a cell with ', this%max_faces - 2, &
        ' lateral faces. Cells may have at most 30 lateral faces.'
      call store_error(errmsg, terminate=.true.)
    end if

    ! allocate parent arrays
    call this%FlowModelInterfaceType%allocate_arrays(nodes)

    call mem_allocate(this%StorageFlows, nodes, &
                      'STORAGEFLOWS', this%memoryPath)
    call mem_allocate(this%SourceFlows, nodes, &
                      'SOURCEFLOWS', this%memoryPath)
    call mem_allocate(this%SinkFlows, nodes, &
                      'SINKFLOWS', this%memoryPath)
    call mem_allocate(this%BoundaryFlows, nodes, this%max_faces, &
                      'BOUNDARYFLOWS', this%memoryPath)
    call mem_allocate(this%BoundaryFaces, nodes, &
                      'BOUNDARYFACES', this%memoryPath)
    call mem_allocate(this%irecharged, nodes, &
                      'IRECHARGED', this%memoryPath)
    do n = 1, nodes
      this%irecharged(n) = 0
    end do

  end subroutine prtfmi_allocate_arrays

  !> @brief Deallocate memory
  subroutine prtfmi_da(this)
    class(PrtFmiType) :: this

    call mem_deallocate(this%max_faces)
    call mem_deallocate(this%backward)
    call mem_deallocate(this%StorageFlows)
    call mem_deallocate(this%SourceFlows)
    call mem_deallocate(this%SinkFlows)
    call mem_deallocate(this%BoundaryFlows)
    call mem_deallocate(this%BoundaryFaces)
    call mem_deallocate(this%irecharged)

    call this%FlowModelInterfaceType%fmi_da()

  end subroutine prtfmi_da

  !> @brief Source input options for package
  subroutine prtfmi_source_options(this)
    use MemoryManagerExtModule, only: mem_set_value
    class(PrtFmiType) :: this
    ! local
    logical(LGP) :: found_ipakcb, found_backward
    character(len=*), parameter :: fmtisvflow = &
      "(4x,'CELL-BY-CELL FLOW INFORMATION WILL BE SAVED TO BINARY FILE &
      &WHENEVER ICBCFL IS NOT ZERO AND FLOW IMBALANCE CORRECTION ACTIVE.')"

    call mem_set_value(this%ipakcb, 'SAVE_FLOWS', this%input_mempath, &
                       found_ipakcb)
    call mem_set_value(this%backward, 'BACKWARD', this%input_mempath, &
                       found_backward)

    write (this%iout, '(1x,a)') 'PROCESSING FMI OPTIONS'

    if (found_ipakcb) then
      this%ipakcb = -1
      write (this%iout, fmtisvflow)
    end if

    if (found_backward) then
      this%backward = .true.
      write (this%iout, '(4x,a)') 'FMI WILL RUN BACKWARD IN TIME.'
    end if

    write (this%iout, '(1x,a)') 'END OF FMI OPTIONS'
  end subroutine prtfmi_source_options

  !> @brief Initialize the budget file reader
  subroutine prtfmi_initialize_bfr(this)
    class(PrtFmiType) :: this
    this%bfr%backward = this%backward
    call this%FlowModelInterfaceType%initialize_bfr()
  end subroutine prtfmi_initialize_bfr

  !> @brief Initialize the head file reader
  subroutine prtfmi_initialize_hfr(this)
    class(PrtFmiType) :: this
    this%hfr%backward = this%backward
    call this%FlowModelInterfaceType%initialize_hfr()
  end subroutine prtfmi_initialize_hfr

  !> @brief Accumulate flows
  subroutine accumulate_flows(this)
    ! dummy
    class(PrtFmiType) :: this
    ! local
    integer(I4B) :: j, i, ip, ib
    integer(I4B) :: iflowface, iauxiflowface, icellface
    integer(I4B) :: nlatfaces
    character(len=15) :: nodestr
    real(DP) :: qbnd
    character(len=LENAUXNAME) :: auxname
    integer(I4B) :: naux
    logical(LGP) :: noface

    this%StorageFlows = DZERO
    if (this%igwfstrgss /= 0) &
      this%StorageFlows = this%StorageFlows + this%gwfstrgss
    if (this%igwfstrgsy /= 0) &
      this%StorageFlows = this%StorageFlows + this%gwfstrgsy
    if (this%igwfstrgcsub /= 0) &
      this%StorageFlows = this%StorageFlows + this%gwfstrgcsub

    this%SourceFlows = DZERO
    this%SinkFlows = DZERO
    this%BoundaryFlows = DZERO
    this%BoundaryFaces = 0
    do ip = 1, this%nflowpack
      ! CSUB flows are storage, not sources or sinks
      if (is_csub_storage(this%gwfpackages(ip)%budtxt)) cycle
      iauxiflowface = 0
      noface = .false.
      naux = this%gwfpackages(ip)%naux
      if (naux > 0) then
        do j = 1, naux
          auxname = this%gwfpackages(ip)%auxname(j)
          if (trim(adjustl(auxname)) == "IFLOWFACE") then
            iauxiflowface = j
            exit
          end if
        end do
      end if
      do ib = 1, this%gwfpackages(ip)%nbound
        i = this%gwfpackages(ip)%nodelist(ib)
        if (i <= 0) cycle
        if (this%ibound(i) <= 0) cycle

        ! get iflowface and convert to cell face numbering
        ! todo, after initial release: default iflowface values for different packages
        iflowface = 0
        icellface = 0
        if (iauxiflowface > 0) then
          iflowface = NINT(this%gwfpackages(ip)%auxvar(iauxiflowface, ib))
          nlatfaces = this%dis%get_npolyverts(i)
          if (iflowface < IFLOWFACE_BOTTOM .or. iflowface > nlatfaces) then
            call this%dis%noder_to_string(i, nodestr)
            write (errmsg, '(a,i0,5a,i0,a)') &
              'Invalid IFLOWFACE value ', iflowface, ' for package ', &
              trim(this%gwfpackages(ip)%name), ' in cell ', trim(nodestr), &
              '. Valid values are -2 to ', nlatfaces, '.'
            call store_error(errmsg)
            cycle
          end if
          icellface = this%iflowface_to_icellface(iflowface)
        end if

        qbnd = this%gwfpackages(ip)%get_flow(ib)
        if (this%backward) qbnd = -qbnd
        if (icellface > 0) then
          call this%mark_boundary_face(i, icellface)
          this%BoundaryFlows(i, icellface) = &
            this%BoundaryFlows(i, icellface) + qbnd
        else if (qbnd .gt. DZERO) then
          this%SourceFlows(i) = this%SourceFlows(i) + qbnd
        else if (qbnd .lt. DZERO) then
          this%SinkFlows(i) = this%SinkFlows(i) + qbnd
          noface = .true.
        end if
      end do
      ! Sinks are inflows to the flow model when running backward
      if (this%backward .and. noface) call this%warn_recharge_without_face(ip)
    end do

    if (count_errors() > 0) call ustop()

    if (this%backward) this%StorageFlows = -this%StorageFlows

  end subroutine accumulate_flows

  !> @brief Warn, once per package, of recharge not assigned to a cell face.
  !!
  !! Only for backward mode. Recharge without a face is spread through the
  !! cell, so tracks can't end where it entered.
  !<
  subroutine warn_recharge_without_face(this, ip)
    class(PrtFmiType) :: this
    integer(I4B), intent(in) :: ip !< flow package index

    if (adjustl(this%gwfpackages(ip)%budtxt) /= 'RCH') return
    write (warnmsg, '(5a)') &
      "Recharge package '", trim(adjustl(this%gwfpackages(ip)%name)), &
      "' has recharge without IFLOWFACE. Particles in PRT model '", &
      trim(this%name_model), "' will not terminate where this recharge entered. To &
      &assign recharge to the top face, give the package an IFLOWFACE &
      &auxiliary variable with value -1."
    call store_warning(warnmsg, substring=trim(warnmsg))
  end subroutine warn_recharge_without_face

  !> @brief Mark a face as a boundary face.
  subroutine mark_boundary_face(this, ic, icellface)
    class(PrtFmiType) :: this
    integer(I4B), intent(in) :: ic !< node number (reduced)
    integer(I4B), intent(in) :: icellface !< cell face number
    ! local
    integer(I4B) :: bit_pos

    if (ic <= 0 .or. ic > this%dis%nodes) then
      print *, 'Invalid cell number: ', ic
      print *, 'Expected a value in range [1, ', this%dis%nodes, ']'
      call pstop(1)
    end if
    if (icellface <= 0) then
      print *, 'Invalid face number: ', icellface
      print *, 'Expected a value in range [1, ', this%max_faces, ']'
      call pstop(1)
    end if
    bit_pos = icellface - 1 ! bit position 0-based
    if (bit_pos < 0 .or. bit_pos > 31) then
      print *, 'Invalid bitmask position: ', bit_pos
      print *, 'Expected a value in range [0, 31]'
      call pstop(1)
    end if
    this%BoundaryFaces(ic) = ibset(this%BoundaryFaces(ic), bit_pos)
  end subroutine mark_boundary_face

  !> @brief Check if a face is assigned to a boundary package.
  function is_boundary_face(this, ic, icellface) result(is_boundary)
    class(PrtFmiType) :: this
    integer(I4B), intent(in) :: ic !< node number (reduced)
    integer(I4B), intent(in) :: icellface !< cell face number
    logical(LGP) :: is_boundary
    ! local
    integer(I4B) :: bit_pos

    is_boundary = .false.
    if (ic <= 0 .or. ic > this%dis%nodes) then
      print *, 'Invalid cell number: ', ic
      print *, 'Expected a value in range [1, ', this%dis%nodes, ']'
      call pstop(1)
    end if
    if (icellface <= 0) then
      print *, 'Invalid face number: ', icellface
      print *, 'Expected a value in range [1, ', this%max_faces, ']'
      call pstop(1)
    end if
    bit_pos = icellface - 1 ! bit position 0-based
    if (bit_pos < 0 .or. bit_pos > 31) then
      print *, 'Invalid bitmask position: ', bit_pos
      print *, 'Expected a value in range [0, 31]'
      call pstop(1)
    end if
    is_boundary = btest(this%BoundaryFaces(ic), bit_pos)
  end function is_boundary_face

  !> @brief Check if a face is an assigned boundary with net outflow.
  function is_net_out_boundary_face(this, ic, icellface) &
    result(is_net_out_boundary)
    class(PrtFmiType) :: this
    integer(I4B), intent(in) :: ic !< node number (reduced)
    integer(I4B), intent(in) :: icellface !< cell face number
    logical(LGP) :: is_net_out_boundary

    is_net_out_boundary = .false.
    if (.not. this%is_boundary_face(ic, icellface)) return
    if (this%BoundaryFlows(ic, icellface) < DZERO) &
      is_net_out_boundary = .true.
  end function is_net_out_boundary_face

  !> @brief Get the cell above a cell, or 0 if there is none.
  function get_cell_above(this, ic) result(icabove)
    class(PrtFmiType) :: this
    integer(I4B), intent(in) :: ic !< node number (reduced)
    integer(I4B) :: icabove
    ! local
    integer(I4B) :: ipos

    icabove = 0
    associate (con => this%dis%con)
      do ipos = con%ia(ic) + 1, con%ia(ic + 1) - 1
        if (con%ihc(con%jas(ipos)) == 0 .and. con%ja(ipos) < ic) then
          icabove = con%ja(ipos)
          return
        end if
      end do
    end associate
  end function get_cell_above

  !> @brief Find where water entering a cell from above came from.
  !!
  !! Only for backward mode, where flows are negated. If the cell above
  !! is dry, take the largest of its inflows: from outside the model,
  !! from a wet cell beside it, or from the cell above it. In the last
  !! case repeat for that cell.
  !!
  !! The source is a wet cell, or 0 if water came from outside the model.
  !! The last cell is the one the water passed into from the source: the
  !! given cell, or a dry cell above it.
  !<
  subroutine find_source_above(this, ic, icsource, iclast)
    class(PrtFmiType) :: this
    integer(I4B), intent(in) :: ic !< node number (reduced)
    integer(I4B), intent(out) :: icsource !< wet cell the water came from, or 0
    integer(I4B), intent(out) :: iclast !< cell the water entered from the source
    ! local
    integer(I4B) :: icabove, icn, ipos
    real(DP) :: q, qmax

    icsource = 0
    iclast = ic
    icabove = this%get_cell_above(ic)
    do while (icabove > 0)
      if (this%ibdgwfsat0(icabove) /= 0) then
        icsource = icabove
        return
      end if

      iclast = icabove
      icabove = 0
      qmax = -this%SinkFlows(iclast) - &
             sum(min(this%BoundaryFlows(iclast, :), DZERO))
      associate (con => this%dis%con)
        do ipos = con%ia(iclast) + 1, con%ia(iclast + 1) - 1
          icn = con%ja(ipos)
          q = -this%gwfflowja(ipos)
          if (q <= qmax) cycle
          if (con%ihc(con%jas(ipos)) == 0) then
            if (icn > iclast) cycle ! below
            icabove = icn
            icsource = 0
          else
            if (this%ibdgwfsat0(icn) == 0) cycle
            icabove = 0
            icsource = icn
          end if
          qmax = q
        end do
      end associate
    end do
  end subroutine find_source_above

  !> @brief Mark cells where water entered from outside the model
  !! through the water table, by the flows currently loaded. Only
  !! for backward mode, where flows are negated.
  subroutine mark_recharged(this)
    class(PrtFmiType) :: this
    ! local
    integer(I4B) :: ic, icabove, icsource, iclast

    do ic = 1, this%dis%nodes
      this%irecharged(ic) = 0
      if (this%ibdgwfsat0(ic) == 0) cycle
      if (this%is_net_out_boundary_face(ic, this%max_faces)) then
        this%irecharged(ic) = 1
        cycle
      end if
      icabove = this%get_cell_above(ic)
      if (icabove == 0) cycle
      if (this%ibdgwfsat0(icabove) /= 0) cycle
      if (this%gwfflowja(this%dis%con%getjaindex(ic, icabove)) >= DZERO) cycle
      call this%find_source_above(ic, icsource, iclast)
      if (icsource == 0) this%irecharged(ic) = 1
    end do
  end subroutine mark_recharged

  !> @brief Convert an iflowface number to a cell face number.
  !! Maps bottom (-2) -> max_faces - 1, top (-1) -> max_faces.
  function iflowface_to_icellface(this, iflowface) result(icellface)
    class(PrtFmiType), intent(inout) :: this
    integer(I4B), intent(in) :: iflowface
    integer(I4B) :: icellface

    icellface = iflowface
    if (icellface < 0) icellface = icellface + this%max_faces - IFLOWFACE_TOP
  end function iflowface_to_icellface

end module PrtFmiModule
