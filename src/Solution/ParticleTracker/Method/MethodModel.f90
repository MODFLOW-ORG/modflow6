module MethodModelModule
  use KindModule, only: DP, I4B, LGP
  use ConstantsModule, only: DZERO, DHALF, DONE
  use MethodModule, only: MethodType, LEVEL_MODEL, LEVEL_FEATURE, &
                          LEVEL_SUBFEATURE
  use ParticleModule, only: ParticleType, TERM_BOUNDARY, TERM_INACTIVE
  use CellDefnModule, only: CellDefnType, SATURATION_DRY, &
                            SATURATION_WATERTABLE, &
                            SATURATION_SATURATED
  use CellModule, only: CellType
  use CellPolyModule, only: CellPolyType
  use CellRectModule, only: CellRectType
  use CellRectQuadModule, only: CellRectQuadType
  use CellUtilModule, only: cell_poly_to_rect, cell_poly_to_quad
  use MethodCellPollockModule, only: MethodCellPollockType
  use MethodCellPollockQuadModule, only: MethodCellPollockQuadType
  use MethodCellTernaryModule, only: MethodCellTernaryType
  use MethodCellPassToBotModule, only: MethodCellPassToBotType
  use ArrayHandlersModule, only: ExpandArray
  use ParticleEventModule, only: ParticleEventType
  use MathUtilModule, only: is_close
  use ErrorUtilModule, only: pstop

  private
  public :: MethodModelType

  type, abstract, extends(MethodType) :: MethodModelType
    ! cell methods, created by the grid types that use them
    type(MethodCellPollockType), pointer :: method_cell_plck => null()
    type(MethodCellPollockQuadType), pointer :: method_cell_quad => null()
    type(MethodCellTernaryType), pointer :: method_cell_tern => null()
    type(MethodCellPassToBotType), pointer :: method_cell_ptb => null()
  contains
    procedure, public :: assess
    procedure, public :: get_level
    procedure, public :: pass => pass_to_neighbor
    ! cell transfer utilities
    procedure :: update_flowja
    procedure :: load_particle
    procedure(load_cell_defn), deferred :: load_cell_defn !< load cell definition from the grid
    procedure :: at_water_table
    procedure :: leave_water
    ! cell load utilities
    procedure :: load_cell_properties
    procedure :: cap_cell_wt_flow
    procedure :: has_sink_above
    procedure :: load_cell_no_exit_face
    procedure :: load_cell_saturation_status
    procedure :: load_cell_flags
    procedure :: load_cell_flows
    procedure :: load_cell_boundary_flows
    procedure :: load_cell_face_flows
    procedure :: load_cell_method
  end type MethodModelType

  abstract interface
    subroutine load_cell_defn(this, ic, defn)
      import MethodModelType
      import CellDefnType
      import I4B
      class(MethodModelType), intent(inout) :: this
      integer(I4B), intent(in) :: ic
      type(CellDefnType), pointer, intent(inout) :: defn
    end subroutine load_cell_defn
  end interface

contains

  !> @brief Check particle reporting/termination status
  subroutine assess(this, particle, cell_defn, tmax)
    ! dummy
    class(MethodModelType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    type(CellDefnType), pointer, intent(inout) :: cell_defn
    real(DP), intent(in) :: tmax
    ! noop
  end subroutine assess

  !> @brief Get the model method's level.
  function get_level(this) result(level)
    class(MethodModelType), intent(in) :: this
    integer(I4B) :: level
    level = LEVEL_MODEL
  end function get_level

  !> @brief Load cell properties from the grid, FMI and MIP.
  !! The cell top is the top of the saturated part of the cell.
  subroutine load_cell_properties(this, ic, defn)
    ! dummy
    class(MethodModelType), intent(inout) :: this
    integer(I4B), intent(in) :: ic
    type(CellDefnType), pointer, intent(inout) :: defn
    ! local
    real(DP) :: top, bot

    top = this%fmi%dis%top(ic)
    bot = this%fmi%dis%bot(ic)
    defn%icell = ic
    defn%top = bot + this%fmi%gwfsat(ic) * (top - bot)
    defn%bot = bot
    defn%porosity = this%porosity(ic)
    defn%retfactor = this%retfactor(ic)
    defn%izone = this%izone(ic)
  end subroutine load_cell_properties

  !> @brief Pass a particle to the next cell, if there is one.
  subroutine pass_to_neighbor(this, particle)
    ! dummy
    class(MethodModelType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    ! local
    integer(I4B) :: inbr
    integer(I4B) :: ipos

    associate (defn => this%cell%defn)
      inbr = defn%facenbr(particle%iboundary(LEVEL_FEATURE))

      ! todo AMP: reconsider when multiple models supported
      if (inbr == 0) then
        call this%terminate(particle, status=TERM_BOUNDARY)
        return
      end if

      if (this%at_water_table(defn, particle%iboundary(LEVEL_FEATURE))) then
        call this%leave_water(particle)
        return
      end if

      ipos = this%fmi%dis%con%ia(defn%icell) + inbr
      call this%update_flowja(ipos)
      call this%load_particle(particle, this%fmi%dis%con%ja(ipos))
    end associate
  end subroutine pass_to_neighbor

  !> @brief Check if a particle leaving a cell through the given
  !! face leaves the water through the water table.
  function at_water_table(this, defn, iface)
    ! dummy
    class(MethodModelType), intent(inout) :: this
    type(CellDefnType), intent(in) :: defn
    integer(I4B), intent(in) :: iface
    ! return
    logical(LGP) :: at_water_table

    at_water_table = iface == defn%npolyverts + 3 .and. &
                     defn%isatstat == SATURATION_WATERTABLE
  end function at_water_table

  !> @brief Move a particle out of the water through the water table.
  !!
  !! In forward mode, the particle is carried up by flow to a boundary
  !! package in a dry cell, and terminates.
  !!
  !! In backward mode, a particle reaches the water table where it
  !! entered the water. If the water came from outside the model, the
  !! particle terminates. If it came from a wet cell, through any dry
  !! cells in between, pass the particle to that cell:
  !!
  !!   - if the wet cell is above, to its bottom
  !!   - if the wet cell is beside a dry cell, to the nearest point on
  !!     the face between them, halfway up the wet cell's saturated
  !!     thickness. Forward, particles leaving that face at any height
  !!     drop to the same point on the water table, so the height is
  !!     not known.
  !<
  subroutine leave_water(this, particle)
    ! modules
    use TdisModule, only: backward
    ! dummy
    class(MethodModelType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    ! local
    type(CellDefnType), pointer :: defn
    integer(I4B) :: ic, icnext, icsource, iclast, inbr, m
    real(DP) :: f, v(2), d(2)

    if (.not. backward) then
      call this%terminate(particle, status=TERM_BOUNDARY)
      return
    end if

    defn => this%cell%defn
    call this%fmi%find_source_above(defn%icell, icsource, iclast)
    if (icsource == 0) then
      call this%dropped(particle)
      call this%terminate(particle, status=TERM_BOUNDARY)
      return
    end if
    if (iclast /= defn%icell) then
      if (particle%idrymeth == 1) then
        call this%terminate(particle, status=TERM_INACTIVE)
        return
      else if (particle%idrymeth == 2) then
        icnext = this%fmi%get_cell_above(defn%icell)
        m = this%fmi%dis%con%getjaindex(defn%icell, icnext)
        call this%update_flowja(m)
        call this%load_cell_defn(icnext, defn)
        particle%z = defn%bot
        particle%itrdomain(LEVEL_FEATURE) = icnext
        particle%itrdomain(LEVEL_SUBFEATURE:) = 0
        particle%iboundary(LEVEL_FEATURE:) = 0
        particle%icu = this%fmi%dis%get_nodeuser(icnext)
        particle%ilay = (particle%icu - 1) / this%fmi%dis%get_ncpl() + 1
        particle%izone = defn%izone
        call this%dropped(particle)
        return
      end if
    end if

    associate (con => this%fmi%dis%con)
      ! update cell-cell flows of particle mass
      ic = defn%icell
      do while (ic /= icsource)
        icnext = icsource
        if (ic /= iclast) icnext = this%fmi%get_cell_above(ic)
        m = con%getjaindex(ic, icnext)
        call this%update_flowja(m)
        ic = icnext
      end do

      ! find the face shared with the last cell
      call this%load_cell_defn(icsource, defn)
      do m = 1, defn%npolyverts + 3
        inbr = defn%facenbr(m)
        if (inbr == 0) cycle
        if (con%ja(con%ia(icsource) + inbr) == iclast) exit
      end do
    end associate

    if (m <= defn%npolyverts) then
      v = defn%polyvert(:, m)
      d = defn%polyvert(:, m + 1) - v
      f = dot_product([particle%x, particle%y] - v, d) / dot_product(d, d)
      f = min(max(f, DZERO), DONE)
      particle%x = v(1) + f * d(1)
      particle%y = v(2) + f * d(2)
      particle%z = defn%bot + DHALF * (defn%top - defn%bot)
    else
      particle%z = defn%bot
    end if
    particle%itrdomain(LEVEL_FEATURE) = icsource
    particle%itrdomain(LEVEL_SUBFEATURE:) = 0
    particle%iboundary(LEVEL_FEATURE:) = 0
    particle%icu = this%fmi%dis%get_nodeuser(icsource)
    particle%ilay = (particle%icu - 1) / this%fmi%dis%get_ncpl() + 1
    particle%izone = defn%izone
    call this%dropped(particle)

  end subroutine leave_water

  !> @brief Update cell-cell flows of particle mass.
  !! Every particle is currently assigned unit mass.
  subroutine update_flowja(this, ipos)
    ! dummy
    class(MethodModelType), intent(inout) :: this
    integer(I4B), intent(in) :: ipos !< connection crossed
    ! local
    integer(I4B) :: isym

    ! leaving old cell
    this%flowja(ipos) = this%flowja(ipos) - DONE

    ! entering new cell
    isym = this%fmi%dis%con%isym(ipos)
    this%flowja(isym) = this%flowja(isym) + DONE
  end subroutine update_flowja

  !> @brief Load the particle into a neighbor of the current cell.
  !!
  !! Assumes the particle is on the current cell's exit face. If
  !! that is a lateral face, the particle keeps its relative height
  !! in the saturated thickness.
  !<
  subroutine load_particle(this, particle, ic)
    ! dummy
    class(MethodModelType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    integer(I4B), intent(in) :: ic !< neighbor cell
    ! local
    real(DP) :: zrel
    real(DP) :: top
    real(DP) :: bot

    associate (defn => this%cell%defn, dis => this%fmi%dis)
      if (particle%iboundary(LEVEL_FEATURE) < defn%npolyverts + 2) then
        zrel = (particle%z - defn%bot) / (defn%top - defn%bot)
        top = dis%top(ic)
        bot = dis%bot(ic)
        particle%z = bot + zrel * this%fmi%gwfsat(ic) * (top - bot)
      end if

      particle%icu = dis%get_nodeuser(ic)
      particle%ilay = (particle%icu - 1) / dis%get_ncpl() + 1
      particle%itrdomain(LEVEL_FEATURE) = ic
      particle%itrdomain(LEVEL_SUBFEATURE:) = 0
      particle%iboundary(LEVEL_FEATURE:) = 0
    end associate
  end subroutine load_particle

  !> @brief Ignore spurious upward flow through the water table.
  !!
  !! With Newton, a boundary package can remove water from a dry cell,
  !! drawing it up through the water table in a cell below. Without a
  !! sink above, upward flow through the water table is solver error,
  !! which must not carry particles out of the cell, so set it to zero
  !! unless the top face is an assigned boundary.
  !!
  !! Assumes cell properties and flows are already loaded.
  !<
  subroutine cap_cell_wt_flow(this, defn)
    class(MethodModelType), intent(inout) :: this
    type(CellDefnType), pointer, intent(inout) :: defn
    ! local
    integer(I4B) :: itopface

    if (defn%isatstat /= SATURATION_WATERTABLE) return
    itopface = this%fmi%max_faces ! fmi's lateral face indices are not closed
    if (this%fmi%is_boundary_face(defn%icell, itopface)) return
    itopface = defn%npolyverts + 3 ! cell defn's lateral face indices are closed
    if (defn%faceflow(itopface) >= DZERO) return
    if (.not. this%has_sink_above(defn%icell)) defn%faceflow(itopface) = DZERO

  end subroutine cap_cell_wt_flow

  !> @brief Whether a boundary package removes water from
  !! any of the dry cells directly above the given cell.
  function has_sink_above(this, ic) result(has_sink)
    ! dummy
    class(MethodModelType), intent(in) :: this
    integer(I4B), intent(in) :: ic !< node number (reduced)
    logical(LGP) :: has_sink
    ! local
    integer(I4B) :: n, nabove, ipos

    has_sink = .false.
    n = ic
    do while (.not. has_sink)
      nabove = 0
      associate (con => this%fmi%dis%con)
        do ipos = con%ia(n) + 1, con%ia(n + 1) - 1
          if (con%ihc(con%jas(ipos)) == 0 .and. con%ja(ipos) < n) &
            nabove = con%ja(ipos)
        end do
      end associate
      if (nabove == 0) return
      if (this%fmi%ibdgwfsat0(nabove) /= 0) return
      has_sink = this%fmi%SinkFlows(nabove) < DZERO .or. &
                 any(this%fmi%BoundaryFlows(nabove, :) < DZERO)
      n = nabove
    end do

  end function has_sink_above

  !> @brief Set flag indicating if the cell has any faces with outflow.
  !! Assumes cell properties and flows are already loaded.
  subroutine load_cell_no_exit_face(this, defn)
    ! dummy
    class(MethodModelType), intent(inout) :: this
    type(CellDefnType), pointer, intent(inout) :: defn
    ! local
    integer(I4B) :: m, nfaces

    defn%inoexitface = 1
    nfaces = defn%npolyverts + 3
    do m = 1, nfaces
      if (defn%faceflow(m) < DZERO) defn%inoexitface = 0
    end do

  end subroutine load_cell_no_exit_face

  !> @brief Set the saturation status of a cell.
  !! See the status enumeration in CellDefnModule.
  subroutine load_cell_saturation_status(this, defn)
    ! dummy
    class(MethodModelType), intent(inout) :: this
    type(CellDefnType), pointer, intent(inout) :: defn
    ! local
    integer(I4B) :: ic, ictopnbr, itopface, idiag, ipos

    ic = defn%icell
    defn%isatstat = SATURATION_SATURATED

    ! dry?
    if (this%fmi%ibdgwfsat0(ic) == 0) then
      defn%isatstat = SATURATION_DRY
      return
    end if

    ! partially saturated?
    if (this%fmi%gwfsat(ic) < DONE) then
      defn%isatstat = SATURATION_WATERTABLE
      return
    end if

    ! no top neighbor?
    itopface = defn%npolyverts + 3 ! cell defn's lateral face indices are closed
    if (defn%facenbr(itopface) == 0) then
      defn%isatstat = SATURATION_SATURATED
      return
    end if

    ! dry top neighbor?
    idiag = this%fmi%dis%con%ia(ic)
    ipos = idiag + defn%facenbr(itopface)
    ictopnbr = this%fmi%dis%con%ja(ipos)
    if (this%fmi%ibdgwfsat0(ictopnbr) == 0) then
      defn%isatstat = SATURATION_WATERTABLE
      return
    end if

  end subroutine load_cell_saturation_status

  !> @brief Load 180-degree vertex indicator array and set flags
  !! indicating how cell can be represented. Assumes cell index
  !! and number of vertices are already loaded.
  !<
  subroutine load_cell_flags(this, defn)
    ! dummy
    class(MethodModelType), intent(inout) :: this
    type(CellDefnType), pointer, intent(inout) :: defn
    ! local
    integer(I4B) :: npolyverts
    integer(I4B) :: m
    integer(I4B) :: m0
    integer(I4B) :: m1
    integer(I4B) :: m2
    integer(I4B) :: ic
    integer(I4B) :: num90
    integer(I4B) :: num180
    real(DP) :: x0
    real(DP) :: y0
    real(DP) :: x1
    real(DP) :: y1
    real(DP) :: x2
    real(DP) :: y2
    real(DP) :: epsang
    real(DP) :: s0x
    real(DP) :: s0y
    real(DP) :: &
      s0mag, s2x, s2y, s2mag, sinang, cosang, dotprod
    logical(LGP) last180
    logical(LGP) offmid

    ic = defn%icell
    npolyverts = defn%npolyverts

    if (size(defn%ispv180) < npolyverts + 3) &
      call ExpandArray(defn%ispv180, npolyverts + 1)

    defn%ispv180(1:npolyverts + 1) = .false.
    defn%can_be_rect = .false.
    defn%can_be_quad = .false.
    epsang = 1d-5
    num90 = 0
    num180 = 0
    last180 = .false.
    offmid = .false.

    ! assumes non-self-intersecting polygon
    do m = 1, npolyverts
      m1 = m
      if (m1 .eq. 1) then
        m0 = npolyverts
        m2 = 2
      else if (m1 .eq. npolyverts) then
        m0 = npolyverts - 1
        m2 = 1
      else
        m0 = m1 - 1
        m2 = m1 + 1
      end if
      x0 = defn%polyvert(1, m0)
      y0 = defn%polyvert(2, m0)
      x1 = defn%polyvert(1, m1)
      y1 = defn%polyvert(2, m1)
      x2 = defn%polyvert(1, m2)
      y2 = defn%polyvert(2, m2)
      s0x = x0 - x1
      s0y = y0 - y1
      s0mag = dsqrt(s0x * s0x + s0y * s0y)
      s2x = x2 - x1
      s2y = y2 - y1
      s2mag = dsqrt(s2x * s2x + s2y * s2y)
      sinang = (s0x * s2y - s0y * s2x) / (s0mag * s2mag)
      cosang = dsqrt(dabs(DONE - (sinang * sinang)))
      if (dabs(sinang) .lt. epsang) then
        dotprod = s0x * s2x + s0y * s2y
        if (dotprod .lt. DZERO) then
          num180 = num180 + 1
          last180 = .true.
          defn%ispv180(m) = .true.
          if (dabs(s0mag - s2mag) > epsang * (s0mag + s2mag)) &
            offmid = .true.
        end if
      else
        if (dabs(cosang) .lt. epsang) num90 = num90 + 1
        last180 = .false.
      end if
    end do

    ! List of 180-degree indicators wraps around for convenience
    defn%ispv180(npolyverts + 1) = defn%ispv180(1)

    ! Set rect/quad flags. A quad cell's sides are each whole
    ! or divided once at the midpoint.
    if (num90 .eq. 4) then
      if (num180 .eq. 0) then
        defn%can_be_rect = .true.
      else if (.not. offmid .and. &
               .not. any(defn%ispv180(1:npolyverts) .and. &
                         defn%ispv180(2:npolyverts + 1))) then
        defn%can_be_quad = .true.
      end if
    end if
  end subroutine load_cell_flags

  !> @brief Load flows into the cell definition.
  !! These include face, boundary and net distributed flows.
  !!
  !! The flow model interface has the flow model's signs. The cell
  !! definition has signs for tracking, so in backward mode flows
  !! are reversed here, once the rule for flow through the water
  !! table is applied. Whether a face is an exit from the model and
  !! whether the cell is a weak sink depend on direction too.
  !!
  !! Assumes cell index and number of vertices are already loaded.
  subroutine load_cell_flows(this, defn)
    ! modules
    use TdisModule, only: backward
    ! dummy
    class(MethodModelType), intent(inout) :: this
    type(CellDefnType), pointer, intent(inout) :: defn
    ! local
    integer(I4B) :: nfaces, nslots

    ! expand faceflow array if needed
    nfaces = defn%npolyverts + 3
    nslots = size(defn%faceflow)
    if (nslots < nfaces) then
      call ExpandArray(defn%faceflow, nfaces - nslots)
      call ExpandArray(defn%isexitbnd, nfaces - nslots)
    end if

    ! Load face flows, including boundary flows. As with cell verts,
    ! the face flow array wraps around. Top and bottom flows make up
    ! the last two elements, respectively, for size npolyverts + 3.
    ! If there is no flow through any face, set a no-exit-face flag.
    defn%faceflow = DZERO
    call this%load_cell_boundary_flows(defn)
    if (backward) then
      defn%isexitbnd = defn%faceflow > DZERO
    else
      defn%isexitbnd = defn%faceflow < DZERO
    end if
    call this%load_cell_face_flows(defn)
    call this%cap_cell_wt_flow(defn)
    if (backward) defn%faceflow = -defn%faceflow
    call this%load_cell_no_exit_face(defn)

    ! Add up net distributed flow
    defn%distflow = this%fmi%SourceFlows(defn%icell) + &
                    this%fmi%SinkFlows(defn%icell) + &
                    this%fmi%StorageFlows(defn%icell)
    if (backward) defn%distflow = -defn%distflow

    ! Set weak sink flag, or weak source if backward
    defn%iweaksink = 0
    if (backward) then
      if (this%fmi%SourceFlows(defn%icell) .ne. DZERO) defn%iweaksink = 1
    else
      if (this%fmi%SinkFlows(defn%icell) .ne. DZERO) defn%iweaksink = 1
    end if
  end subroutine load_cell_flows

  !> @brief Load boundary flows from the grid into a polygonal cell.
  !! Assumes cell index and number of vertices are already loaded.
  subroutine load_cell_boundary_flows(this, defn)
    ! dummy
    class(MethodModelType), intent(inout) :: this
    type(CellDefnType), pointer, intent(inout) :: defn

    ! local
    integer(I4B) :: ic, iv, npolyverts

    ic = defn%icell
    npolyverts = defn%npolyverts
    do iv = 1, npolyverts
      defn%faceflow(iv) = &
        defn%faceflow(iv) + &
        this%fmi%BoundaryFlows(ic, iv)
    end do
    defn%faceflow(npolyverts + 1) = defn%faceflow(1)
    defn%faceflow(npolyverts + 2) = &
      defn%faceflow(npolyverts + 2) + &
      this%fmi%BoundaryFlows(ic, this%fmi%max_faces - 1)
    defn%faceflow(npolyverts + 3) = &
      defn%faceflow(npolyverts + 3) + &
      this%fmi%BoundaryFlows(ic, this%fmi%max_faces)

  end subroutine load_cell_boundary_flows

  !> @brief Add intercell flows to the cell definition's face flows.
  !! Assumes face neighbors are already loaded.
  subroutine load_cell_face_flows(this, defn)
    ! dummy
    class(MethodModelType), intent(inout) :: this
    type(CellDefnType), pointer, intent(inout) :: defn
    ! local
    integer(I4B) :: m, n, nfaces
    real(DP) :: q

    nfaces = defn%npolyverts + 3
    do m = 1, nfaces
      n = defn%facenbr(m)
      if (n > 0) then
        q = this%fmi%gwfflowja(this%fmi%dis%con%ia(defn%icell) + n)
        defn%faceflow(m) = defn%faceflow(m) + q
      end if
    end do
  end subroutine load_cell_face_flows

  !> @brief Choose and initialize the tracking method for a polygonal cell.
  !! Assumes the cell definition is already loaded.
  subroutine load_cell_method(this, cell, particle, submethod)
    ! dummy
    class(MethodModelType), intent(inout) :: this
    type(CellPolyType), pointer, intent(in) :: cell
    type(ParticleType), pointer, intent(in) :: particle
    class(MethodType), pointer, intent(inout) :: submethod
    ! local
    class(CellType), pointer :: base
    type(CellRectType), pointer :: rect
    type(CellRectQuadType), pointer :: quad

    base => cell
    if (this%fmi%ibdgwfsat0(cell%defn%icell) == 0) then
      ! Cell is active but dry, so select and initialize pass-to-bottom
      ! cell method and set cell method pointer
      call this%method_cell_ptb%init( &
        fmi=this%fmi, &
        cell=base, &
        events=this%events, &
        tracktimes=this%tracktimes)
      submethod => this%method_cell_ptb
    else if (particle%frctrn) then
      ! Force the ternary method
      call this%method_cell_tern%init( &
        fmi=this%fmi, &
        cell=base, &
        events=this%events, &
        tracktimes=this%tracktimes)
      submethod => this%method_cell_tern
    else if (cell%defn%can_be_rect) then
      ! Cell is a rectangle, convert it to a rectangular cell type and
      ! initialize Pollock's method
      call cell_poly_to_rect(cell, rect)
      base => rect
      call this%method_cell_plck%init( &
        fmi=this%fmi, &
        cell=base, &
        events=this%events, &
        tracktimes=this%tracktimes)
      submethod => this%method_cell_plck
    else if (cell%defn%can_be_quad) then
      ! Cell is quad-refined, convert to a quad rect cell type and
      ! initialize the corresponding method
      call cell_poly_to_quad(cell, quad)
      base => quad
      call this%method_cell_quad%init( &
        fmi=this%fmi, &
        cell=base, &
        events=this%events, &
        tracktimes=this%tracktimes)
      submethod => this%method_cell_quad
    else
      ! Default to the ternary method
      call this%method_cell_tern%init( &
        fmi=this%fmi, &
        cell=base, &
        events=this%events, &
        tracktimes=this%tracktimes)
      submethod => this%method_cell_tern
    end if
  end subroutine load_cell_method

end module MethodModelModule
