module MethodCellModule

  use KindModule, only: DP, I4B, LGP
  use ConstantsModule, only: DONE, DZERO
  use MethodModule, only: MethodType, LEVEL_FEATURE
  use ParticleModule, only: ParticleType, ParticleExitType, ACTIVE, &
                            TERM_NO_EXITS, TERM_BOUNDARY, TERM_NO_EXITS_SUB
  use ParticleEventModule, only: ParticleEventType
  use CellExitEventModule, only: CellExitEventType
  use CellDefnModule, only: CellDefnType, SATURATION_DRY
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
    procedure, public :: terminate_stalled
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
  !! or top face of a partially saturated cell, terminate.
  !<
  subroutine try_pass(this, particle, nextlevel, advancing, tmax)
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

    ! assigned boundary face with net outflow? terminate
    ic = particle%itrdomain(LEVEL_FEATURE)
    if (this%fmi%is_net_out_boundary_face(ic, icellface)) then
      call this%terminate(particle, status=TERM_BOUNDARY)
      return
    end if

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
    use TdisModule, only: endofsimulation, totimc, totim
    use ParticleModule, only: TERM_WEAKSINK, TERM_NO_EXITS, &
                              TERM_STOPZONE, TERM_INACTIVE
    use ParticleEventModule, only: TERMINATE, TIMESTEP, WEAKSINK, USERTIME
    ! dummy
    class(MethodCellType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    type(CellDefnType), pointer, intent(inout) :: cell_defn
    real(DP), intent(in) :: tmax
    ! local
    logical(LGP) :: dry_cell, dry_particle, no_exit_face, stop_zone, weak_sink
    integer(I4B) :: i
    real(DP) :: t, ttrackmax

    dry_cell = cell_defn%isatstat == SATURATION_DRY
    dry_particle = particle%z > cell_defn%top
    no_exit_face = cell_defn%inoexitface > 0
    stop_zone = cell_defn%izone > 0 .and. particle%istopzone == cell_defn%izone
    weak_sink = cell_defn%iweaksink > 0

    particle%izone = cell_defn%izone
    if (stop_zone) then
      call this%terminate(particle, status=TERM_STOPZONE)
      return
    end if

    if (no_exit_face .and. .not. dry_cell) then
      call this%terminate(particle, status=TERM_NO_EXITS)
      return
    end if

    if (weak_sink) then
      if (particle%istopweaksink > 0) then
        call this%terminate(particle, status=TERM_WEAKSINK)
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

        ! we might report tracking times
        ! out of order here, but we want
        ! the particle termination event
        ! (if this is the last time step)
        ! to have the maximum tracking t,
        ! so we need to keep tabs on it.
        ttrackmax = totim

        ! update tracking time to time
        ! step end time and save record
        particle%ttrack = totim
        call this%timestep(particle)

        ! record user tracking times
        call this%tracktimes%advance()
        if (this%tracktimes%any()) then
          do i = this%tracktimes%selection(1), this%tracktimes%selection(2)
            t = this%tracktimes%times(i)
            if (t < totimc) cycle
            if (t <= particle%tusertime) cycle ! already reported
            if (t > tmax) exit
            particle%ttrack = t
            call this%usertime(particle)
            if (t > ttrackmax) ttrackmax = t
          end do
        end if

        ! terminate if last period/step
        if (endofsimulation) then
          particle%ttrack = ttrackmax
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

        ! we might report tracking times
        ! out of order here, but we want
        ! the particle termination event
        ! (if this is the last time step)
        ! to have the maximum tracking t,
        ! so we need to keep tabs on it.
        ttrackmax = totim

        ! update tracking time to time
        ! step end time and save record
        particle%ttrack = totim
        call this%timestep(particle)

        ! record user tracking times
        call this%tracktimes%advance()
        if (this%tracktimes%any()) then
          do i = this%tracktimes%selection(1), this%tracktimes%selection(2)
            t = this%tracktimes%times(i)
            if (t < totimc) cycle
            if (t <= particle%tusertime) cycle ! already reported
            if (t > tmax) exit
            particle%ttrack = t
            call this%usertime(particle)
            if (t > ttrackmax) ttrackmax = t
          end do
        end if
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

    allocate (CellExitEventType :: event)
    select type (event)
    type is (CellExitEventType)
      event%exit_face = particle%iboundary(LEVEL_FEATURE)
    end select
    call this%events%broadcast(particle, event)
    deallocate (event)
    if (this%cycles(particle, 0, particle%iboundary(LEVEL_FEATURE), tmax)) &
      call this%terminate_stalled(particle)
  end subroutine cellexit

  !> @brief Terminate a particle going round a loop of cells or
  !! subcells too fast to reach the end of the time step.
  subroutine terminate_stalled(this, particle)
    use SimModule, only: store_warning
    use SimVariablesModule, only: warnmsg
    class(MethodCellType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle

    call this%terminate(particle, status=TERM_NO_EXITS_SUB)
    write (warnmsg, '(a,i0,a,i0,a,i0,a,g0,a)') &
      'Particle from release point ', particle%irpt, &
      ' of release package ', particle%iprp, &
      ' terminated (status 9) in cell ', particle%icu, &
      ' at time ', particle%ttrack, ': it kept exiting a cell or &
      &subcell through the same face, too fast to reach the end of the &
      &time step.'
    call store_warning(warnmsg)
  end subroutine terminate_stalled

  !> @brief Check whether the particle is going round a loop too fast
  !! to reach the end of the time step: it exited the same cell or
  !! subcell through the same face among its most recent exits in the
  !! time step, and at the time since the last such exit it would go
  !! round more than MAX_LAPS times before tmax. If not, record the
  !! exit, replacing the oldest if the record is full.
  !<
  function cycles(this, particle, isc, iface, tmax) result(cycling)
    ! dummy
    class(MethodCellType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    integer(I4B), intent(in) :: isc !< subcell number, 0 for a cell exit
    integer(I4B), intent(in) :: iface !< exit face
    real(DP), intent(in) :: tmax !< end of the time step
    logical(LGP) :: cycling
    ! local
    integer(I4B) :: i, n
    real(DP) :: tlast

    cycling = .false.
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
      cycling = tmax - particle%ttrack >= MAX_LAPS * (particle%ttrack - tlast)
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
