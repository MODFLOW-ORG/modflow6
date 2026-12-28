module MethodCellModule

  use KindModule, only: DP, I4B, LGP
  use ConstantsModule, only: DONE, DZERO
  use MathUtilModule, only: is_close
  use MethodModule, only: MethodType, LEVEL_FEATURE
  use ParticleModule, only: ParticleType, ParticleExitType, ACTIVE, &
                            TERM_NO_EXITS, TERM_BOUNDARY, TERM_NO_EXITS_SUB
  use ParticleEventModule, only: ParticleEventType
  use CellExitEventModule, only: CellExitEventType
  use CellDefnModule, only: CellDefnType, SATURATION_DRY, SATURATION_WATERTABLE
  implicit none

  private
  public :: MethodCellType

  !> A particle that exits a cell or subcell through a face it already
  !! exited in the time step is stopped if, at that lap time, it would
  !! go round more than this many times before the end of the step.
  integer(I4B), parameter :: MAX_LAPS = 1000

  type, abstract, extends(MethodType) :: MethodCellType
  contains
    procedure, public :: assess
    procedure, public :: cellexit
    procedure, public :: cycles
    procedure, public :: terminate_loop
    procedure, public :: get_level
    procedure, public :: try_pass
    procedure :: iboundary_to_icellface
  end type MethodCellType

contains
  !> @brief Try passing the particle to the next subdomain.
  !! or to a boundary of this method's tracking domain.
  !!
  !! If the particle is not advancing, or if it's not at
  !! a boundary, nothing happens. Otherwise, raise a cell
  !! exit event. Then, if at a net outflow boundary face,
  !! or carried up through the water table, terminate.
  !<
  subroutine try_pass(this, particle, nextlevel, advancing, tmax)
    ! modules
    use TdisModule, only: backward
    ! dummy
    class(MethodCellType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    logical(LGP) :: advancing
    integer(I4B) :: nextlevel
    real(DP), intent(in) :: tmax
    ! local
    integer(I4B) :: ic, iboundary, icellface

    if (.not. particle%advancing) then
      advancing = .false.
      particle%iboundary = 0
      return
    end if

    call this%pass(particle)

    iboundary = particle%iboundary(LEVEL_FEATURE)
    icellface = this%iboundary_to_icellface(iboundary)
    if (icellface <= 0) return

    ! on a cell face, done advancing. raise an exit event
    advancing = .false.
    call this%cellexit(particle, tmax)
    if (.not. particle%advancing) return

    ! assigned boundary face with flow out of the model (or into it in
    ! backward mode)? terminate
    ic = particle%itrdomain(LEVEL_FEATURE)
    if (this%fmi%is_boundary_face(ic, icellface)) then
      if ((.not. backward .and. &
           this%fmi%BoundaryFlows(ic, icellface) < DZERO) .or. &
          (backward .and. &
           this%fmi%BoundaryFlows(ic, icellface) > DZERO)) then
        call this%terminate(particle, status=TERM_BOUNDARY)
        return
      end if
    end if

    ! carried up through the water table? terminate. backward,
    ! continue to where the water came from (see leave_water).
    if (.not. backward .and. &
        icellface == this%fmi%max_faces .and. &
        this%cell%defn%isatstat == SATURATION_WATERTABLE) &
      call this%terminate(particle, status=TERM_BOUNDARY)

  end subroutine try_pass

  !> @brief Check reporting/terminating conditions before tracking
  !! the particle across the cell.
  !!
  !! Check a number of conditions determining whether to continue
  !! tracking the particle or terminate it, as well as whether to
  !! record any output data as per selected reporting conditions.
  !<
  subroutine assess(this, particle, cell_defn, tmax)
    ! modules
    use TdisModule, only: backward, endofsimulation, totimc
    use ParticleModule, only: TERM_WEAKSINK, TERM_WEAKSOURCE, &
                              TERM_NO_EXITS, TERM_STOPZONE, &
                              TERM_INACTIVE
    use ParticleEventModule, only: TERMINATE, TIMESTEP, WEAKSINK, USERTIME
    ! dummy
    class(MethodCellType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    type(CellDefnType), pointer, intent(inout) :: cell_defn
    real(DP), intent(in) :: tmax
    ! local
    logical(LGP) :: dry_cell, dry_particle, no_exit_face, stop_zone, weak_sink
    integer(I4B) :: i
    real(DP) :: t, t0

    dry_cell = cell_defn%isatstat == SATURATION_DRY
    ! A particle slightly above the saturated top due to
    ! numerical error is wet.
    dry_particle = particle%z > cell_defn%top .and. &
                   .not. is_close(particle%z, cell_defn%top)
    no_exit_face = cell_defn%inoexitface > 0
    stop_zone = cell_defn%izone > 0 .and. particle%istopzone == cell_defn%izone
    weak_sink = cell_defn%iweaksink > 0

    particle%izone = cell_defn%izone
    if (stop_zone) then
      call this%terminate(particle, status=TERM_STOPZONE)
      return
    end if

    ! In backward mode the water table can fall past a particle
    ! between time steps. No forward path leads to such a particle.
    ! If recharge reached the water table in the step just tracked,
    ! consider the particle to have entered with it.
    if (backward .and. (dry_cell .or. dry_particle)) then
      if (this%fmi%irecharged(cell_defn%icell) == 1 .and. &
          particle%trelease < totimc .and. &
          is_close(particle%ttrack, totimc)) then
        call this%terminate(particle, status=TERM_BOUNDARY)
        return
      end if
    end if

    ! A dry particle is subject to the dry tracking method,
    ! unless a sink captures all the water entering the cell.
    if (no_exit_face .and. .not. dry_cell .and. &
        (weak_sink .or. .not. dry_particle)) then
      call this%terminate(particle, status=TERM_NO_EXITS)
      return
    end if

    if (weak_sink) then
      if (particle%istopweaksink > 0) then
        ! In backward mode the flag marks a weak source
        if (backward) then
          call this%terminate(particle, status=TERM_WEAKSOURCE)
        else
          call this%terminate(particle, status=TERM_WEAKSINK)
        end if
        return
      else
        call this%weaksink(particle)
      end if
    end if

    if (dry_cell) then
      if (particle%idrymeth == 0) then
        ! drop to cell bottom. handled by pass
        ! to bottom method, nothing to do here
        no_exit_face = .false.
      else if (particle%idrymeth == 1) then
        ! stop
        call this%terminate(particle, status=TERM_INACTIVE)
        return
      else if (particle%idrymeth == 2) then
        ! stay
        particle%advancing = .false.
        no_exit_face = .false.

        ! report tracking times from the particle's time on
        t0 = particle%ttrack
        if (this%tracktimes%any()) then
          do i = this%tracktimes%selection(1), this%tracktimes%selection(2)
            t = this%tracktimes%times(i)
            if (t < t0) cycle
            if (t <= particle%tusertime) cycle ! already reported
            if (t > tmax) exit
            particle%ttrack = t
            call this%usertime(particle)
          end do
        end if

        ! then the time step event, when tracking ends
        particle%ttrack = tmax
        call this%timestep(particle)

        ! terminate if last period/step
        if (endofsimulation) then
          call this%terminate(particle, status=TERM_NO_EXITS)
          return
        end if
      end if
    else if (dry_particle .and. this%name /= "passtobottom") then
      if (particle%idrymeth == 0) then
        ! drop to water table
        particle%z = cell_defn%top
        call this%dropped(particle)
      else if (particle%idrymeth == 1) then
        ! stop
        call this%terminate(particle, status=TERM_INACTIVE)
        return
      else if (particle%idrymeth == 2) then
        ! stay
        particle%advancing = .false.
        no_exit_face = .false.

        ! report tracking times from the particle's time on
        t0 = particle%ttrack
        if (this%tracktimes%any()) then
          do i = this%tracktimes%selection(1), this%tracktimes%selection(2)
            t = this%tracktimes%times(i)
            if (t < t0) cycle
            if (t <= particle%tusertime) cycle ! already reported
            if (t > tmax) exit
            particle%ttrack = t
            call this%usertime(particle)
          end do
        end if

        ! then the time step event, when tracking ends
        particle%ttrack = tmax
        call this%timestep(particle)
      end if
    end if

    if (no_exit_face) then
      call this%terminate(particle, status=TERM_NO_EXITS)
      return
    end if

  end subroutine assess

  !> @brief Particle exits a cell.
  subroutine cellexit(this, particle, tmax)
    class(MethodCellType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    real(DP), intent(in) :: tmax
    class(ParticleEventType), pointer :: event
    real(DP) :: lap

    allocate (CellExitEventType :: event)
    select type (event)
    type is (CellExitEventType)
      event%exit_face = particle%iboundary(LEVEL_FEATURE)
    end select
    call this%events%broadcast(particle, event)
    deallocate (event)
    if (this%cycles(particle, 0, particle%iboundary(LEVEL_FEATURE), tmax, &
                    lap)) call this%terminate_loop(particle, lap)
  end subroutine cellexit

  !> @brief Terminate a particle going round a closed loop of cells or
  !! subcells too often to reach the end of the time step.
  subroutine terminate_loop(this, particle, lap)
    use SimModule, only: store_warning
    use SimVariablesModule, only: warnmsg
    use TdisModule, only: tdis_io_time
    class(MethodCellType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    real(DP), intent(in) :: lap !< time to go round the loop once

    call this%terminate(particle, status=TERM_NO_EXITS_SUB)
    write (warnmsg, '(a,i0,a,i0,a,i0,a,g0,a,i0,a,g0,a)') &
      'Particle from release point ', particle%irpt, &
      ' of release package ', particle%iprp, &
      ' repeats a closed loop through cell ', particle%icu, &
      ' every ', lap, ' time units, more than ', MAX_LAPS, &
      ' times before the end of the time step. Terminated with status 9 &
      &at time ', tdis_io_time(particle%ttrack), '.'
    call store_warning(warnmsg)
  end subroutine terminate_loop

  !> @brief Check whether the particle is cycling: it repeats a recent
  !! exit fast enough to do so more than MAX_LAPS times before tmax.
  !! If not, record the exit.
  !<
  function cycles(this, particle, isc, iface, tmax, lap) result(cycling)
    ! dummy
    class(MethodCellType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    integer(I4B), intent(in) :: isc !< subcell number, 0 for a cell exit
    integer(I4B), intent(in) :: iface !< exit face
    real(DP), intent(in) :: tmax !< end of the time step
    real(DP), intent(out) :: lap !< time since the repeated exit
    logical(LGP) :: cycling
    ! local
    integer(I4B) :: i, n
    real(DP) :: tlast

    cycling = .false.
    lap = DZERO
    n = size(particle%exits)
    if (n == 0 .or. iface == 0) return
    tlast = -huge(DONE)
    do i = 1, min(particle%nexits, n)
      associate (prev => particle%exits(i))
        if (prev%icu == particle%icu .and. &
            prev%ilay == particle%ilay .and. &
            prev%izone == particle%izone .and. &
            prev%isc == isc .and. &
            prev%iface == iface) tlast = max(tlast, prev%ttrack)
      end associate
    end do
    if (tlast > -huge(DONE)) then
      lap = particle%ttrack - tlast
      cycling = tmax - particle%ttrack >= MAX_LAPS * lap
      if (cycling) return
    end if
    particle%nexits = particle%nexits + 1
    i = mod(particle%nexits - 1, n) + 1
    particle%exits(i) = ParticleExitType(particle%icu, particle%ilay, &
                                         particle%izone, isc, iface, &
                                         particle%ttrack)
  end function cycles

  !> @brief Get the cell method's level.
  function get_level(this) result(level)
    class(MethodCellType), intent(in) :: this
    integer(I4B) :: level
    level = LEVEL_FEATURE
  end function get_level

  !> @brief Convert an iboundary number to an iface number
  function iboundary_to_icellface(this, iboundary) result(iface)
    class(MethodCellType), intent(inout) :: this
    integer(I4B), intent(in) :: iboundary
    integer(I4B) :: iface
    integer(I4B) :: nfaces

    iface = iboundary
    nfaces = this%cell%defn%npolyverts + 2
    if (iface >= nfaces) &
      ! uncompress and drop wraparound index
      iface = iface + (this%fmi%max_faces - nfaces) - 1
  end function iboundary_to_icellface

end module MethodCellModule
