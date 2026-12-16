module MethodModelModule
  use KindModule, only: DP, I4B, LGP
  use ConstantsModule, only: DZERO, DHALF, DONE
  use MethodModule, only: MethodType, LEVEL_MODEL, LEVEL_FEATURE, &
                          LEVEL_SUBFEATURE
  use ParticleModule, only: ParticleType, TERM_BOUNDARY, TERM_INACTIVE
  use CellDefnModule, only: CellDefnType, SATURATION_DRY, &
                            SATURATION_WATERTABLE, &
                            SATURATION_SATURATED
  use ParticleEventModule, only: ParticleEventType
  use MathUtilModule, only: is_close
  use ErrorUtilModule, only: pstop

  private
  public :: MethodModelType

  type, abstract, extends(MethodType) :: MethodModelType
  contains
    procedure, public :: assess
    procedure, public :: get_level
    procedure(load_cell_defn), deferred :: load_cell_defn !< load cell definition from the grid
    procedure :: at_water_table
    procedure :: leave_water
    ! cell load utilities
    procedure :: cap_cell_wt_flow
    procedure :: load_cell_no_exit_face
    procedure :: load_cell_saturation_status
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

  !> @brief Check if a particle leaving a cell through the given
  !! face leaves the water through the water table. This is only
  !! possible in backward mode.
  function at_water_table(this, defn, iface)
    ! modules
    use TdisModule, only: backward
    ! dummy
    class(MethodModelType), intent(inout) :: this
    type(CellDefnType), pointer, intent(in) :: defn
    integer(I4B), intent(in) :: iface
    ! return
    logical(LGP) :: at_water_table

    at_water_table = backward .and. &
                     iface == defn%npolyverts + 3 .and. &
                     defn%isatstat == SATURATION_WATERTABLE
  end function at_water_table

  !> @brief Move a particle out of the water through the water table.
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
  !!
  !! The cell definition is replaced with the wet cell's.
  !<
  subroutine leave_water(this, particle, defn)
    ! dummy
    class(MethodModelType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    type(CellDefnType), pointer, intent(inout) :: defn
    ! local
    integer(I4B) :: ic, icnext, icsource, iclast, inbr, m
    real(DP) :: f, v(2), d(2)

    call this%fmi%find_source_above(defn%icell, icsource, iclast)
    if (icsource == 0) then
      call this%dropped(particle)
      call this%terminate(particle, status=TERM_BOUNDARY)
      return
    end if
    if (iclast /= defn%icell .and. particle%idrymeth == 1) then
      call this%terminate(particle, status=TERM_INACTIVE)
      return
    end if

    associate (con => this%fmi%dis%con)
      ! update cell-cell flows of particle mass
      ic = defn%icell
      do while (ic /= icsource)
        icnext = icsource
        if (ic /= iclast) icnext = this%fmi%get_cell_above(ic)
        m = con%getjaindex(ic, icnext)
        this%flowja(m) = this%flowja(m) - DONE
        this%flowja(con%isym(m)) = this%flowja(con%isym(m)) + DONE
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
    particle%iboundary(LEVEL_FEATURE) = m
    particle%itrdomain(LEVEL_SUBFEATURE:) = 0
    particle%iboundary(LEVEL_SUBFEATURE:) = 0
    particle%icu = this%fmi%dis%get_nodeuser(icsource)
    particle%ilay = defn%ilay
    particle%izone = defn%izone
    call this%dropped(particle)

  end subroutine leave_water

  !> @brief Prevent non-boundary upwards flow at the water table.
  !!
  !! Unless the top face is an assigned boundary with outflow,
  !! cells which contain a water table should not have upward
  !! flow through the top (i.e., the water table). Prevent it
  !! by capping the top face flow at zero in these conditions.
  !! In backward mode flows are negated, so cap downward flow.
  !!
  !! Assumes cell properties and flows are already loaded.
  !<
  subroutine cap_cell_wt_flow(this, defn)
    ! modules
    use TdisModule, only: backward
    class(MethodModelType), intent(inout) :: this
    type(CellDefnType), pointer, intent(inout) :: defn
    ! local
    integer(I4B) :: itopface

    ! If the cell contains a water table that is not an
    ! assigned boundary face with upflow, cap flow at 0.
    itopface = this%fmi%max_faces ! fmi's lateral face indices are not closed
    if (this%fmi%is_boundary_face(defn%icell, itopface)) return
    if (defn%isatstat == SATURATION_WATERTABLE) then
      itopface = defn%npolyverts + 3 ! cell defn's lateral face indices are closed
      if (backward) then
        defn%faceflow(itopface) = min(DZERO, defn%faceflow(itopface))
      else
        defn%faceflow(itopface) = max(DZERO, defn%faceflow(itopface))
      end if
    end if

  end subroutine cap_cell_wt_flow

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

end module MethodModelModule
