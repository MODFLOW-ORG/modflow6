module MethodSubcellPollockModule
  use KindModule, only: DP, I4B, LGP
  use ErrorUtilModule, only: pstop
  use MethodModule, only: LEVEL_SUBFEATURE
  use MethodSubcellModule, only: MethodSubcellType
  use SubcellRectModule, only: SubcellRectType, create_subcell_rect
  use ParticleModule, only: ParticleType, FrameType
  use PrtFmiModule, only: PrtFmiType
  use BaseDisModule, only: DisBaseType
  use CellModule, only: CellType
  use ConstantsModule, only: DZERO, DONE
  use MathUtilModule, only: is_close
  use DomainModule, only: DomainType
  use SubcellModule, only: SubcellType
  use ListModule, only: ListType
  use ExitSolutionModule, only: ExitSolutionType, &
                                LinearExitSolutionType, &
                                OK_EXIT, OK_EXIT_CONSTANT, &
                                NO_EXIT_STATIONARY, NO_EXIT_NO_OUTFLOW
  implicit none
  private
  public :: MethodSubcellPollockType
  public :: create_method_subcell_pollock
  public :: calculate_dt

  !> @brief Rectangular subcell tracking method
  type, extends(MethodSubcellType) :: MethodSubcellPollockType
    private
    real(DP), allocatable, public :: qextl1(:), qextl2(:), qintl(:) !< external and internal subcell flows
  contains
    procedure, public :: apply => apply_msp
    procedure, public :: deallocate
    procedure, private :: track_subcell
  end type MethodSubcellPollockType

contains

  !> @brief Create a new Pollock's subcell method
  subroutine create_method_subcell_pollock(method)
    ! dummy
    type(MethodSubcellPollockType), pointer :: method
    ! local
    type(SubcellRectType), pointer :: subcell

    allocate (method)
    call create_subcell_rect(subcell)
    method%subcell => subcell
    method%name => method%subcell%type
    method%delegates = .false.
  end subroutine create_method_subcell_pollock

  !> @brief Deallocate the Pollock's subcell method
  subroutine deallocate (this)
    class(MethodSubcellPollockType), intent(inout) :: this
    deallocate (this%name)
  end subroutine deallocate

  !> @brief Apply Pollock's method to a rectangular subcell
  subroutine apply_msp(this, particle, tmax)
    ! dummy
    class(MethodSubcellPollockType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    real(DP), intent(in) :: tmax
    ! local
    real(DP) :: x_origin
    real(DP) :: y_origin
    real(DP) :: sinrot
    real(DP) :: cosrot
    type(FrameType) :: frame

    select type (subcell => this%subcell)
    type is (SubcellRectType)
      ! Transform particle position into local subcell coordinates,
      ! track particle across subcell, convert back to model coords
      ! (sinrot and cosrot should be 0 and 1, respectively, i.e. no
      ! rotation, also no z translation; only x and y translations,
      ! since subcell%zOrigin is always 0 -- z is translated once,
      ! at the cell level, not again here)
      x_origin = subcell%xOrigin
      y_origin = subcell%yOrigin
      sinrot = subcell%sinrot
      cosrot = subcell%cosrot
      frame = particle%frame
      call particle%transform(x_origin, y_origin)

      ! Clamp the particle into the subcell in case roundoff in the
      ! model-to-local coordinate transform (e.g. under grid rotation)
      ! left it just outside, analogous to the nudge applied to the
      ! ternary method's barycentric coordinates.
      particle%x = min(max(particle%x, DZERO), subcell%dx)
      particle%y = min(max(particle%y, DZERO), subcell%dy)
      particle%z = min(max(particle%z, DZERO), subcell%dz)

      call this%track_subcell(subcell, particle, tmax)
      call particle%transform(x_origin, y_origin, invert=.true.)
      particle%frame = frame
    end select
  end subroutine apply_msp

  !> @brief Track a particle across a rectangular subcell using Pollock's method
  !!
  !! This subroutine consists partly of code written by
  !! David W. Pollock of the USGS for MODPATH 7. PRT's
  !! authors take responsibility for its application in
  !! this context and for any modifications or errors.
  !<
  subroutine track_subcell(this, subcell, particle, tmax)
    use ParticleModule, only: TERM_NO_EXITS_SUB
    use ParticleEventModule, only: TIMESTEP, FEATEXIT
    ! dummy
    class(MethodSubcellPollockType), intent(inout) :: this
    class(SubcellRectType), intent(in) :: subcell
    type(ParticleType), pointer, intent(inout) :: particle
    real(DP), intent(in) :: tmax
    ! local
    real(DP) :: dt, dtexit, texit
    logical(LGP) :: snap
    real(DP) :: t, x, y, z
    real(DP) :: t0, x0, y0, z0
    integer(I4B) :: i, exit_face, exit_soln
    type(LinearExitSolutionType) :: exit_solutions(3)
    type(LinearExitSolutionType) :: exit_x, exit_y, exit_z

    t0 = particle%ttrack

    ! Find exit solution in each direction; also returns the
    ! local subcell coordinates used, so we don't recompute them
    call find_exits(particle, subcell, exit_solutions, x0, y0, z0)
    exit_x = exit_solutions(1)
    exit_y = exit_solutions(2)
    exit_z = exit_solutions(3)

    ! Set solution, face, & travel time
    exit_soln = pick_exit(exit_solutions)
    if (exit_soln == 0) then
      exit_face = 0
      dtexit = 1.0d+30
    else
      exit_face = exit_solutions(exit_soln)%iboundary
      dtexit = exit_solutions(exit_soln)%dt
    end if
    texit = particle%ttrack + dtexit

    ! Snap an exit within tolerance of the step end.
    if (t0 /= tmax .and. is_close(texit, tmax)) texit = tmax

    ! Terminate if no valid exit solution was found.
    ! MP7 is more nuanced in determining what to do
    ! here. It considers whether this stress period
    ! is steady state or transient, and whether the
    ! flow is stationary, in determining whether to
    ! terminate or allow the particle to survive to
    ! the next time step. It does not compute paths
    ! within the subcell even for particles it lets
    ! remain active under this circumstance, though.
    ! While we may consider that someday, we simply
    ! terminate and sidestep the complexity for now.
    if (all([exit_solutions%status] >= NO_EXIT_STATIONARY)) then
      call this%terminate(particle, status=TERM_NO_EXITS_SUB)
      return
    end if

    ! Select user tracking times to solve. If this is the first time step
    ! of the simulation, include all times before it begins; if it is the
    ! last time step include all times after it ends only if the 'extend'
    ! option is on, otherwise times in this period and time step only.
    call this%tracktimes%advance()
    if (this%tracktimes%any()) then
      snap = .not. is_close(texit, t0)
      do i = this%tracktimes%selection(1), this%tracktimes%selection(2)
        t = this%tracktimes%times(i)
        if (t <= particle%tusertime) cycle ! already reported
        if (t < particle%ttrack) cycle
        ! Snap the exit to the first tracking time after it, if within
        ! tolerance and the subcell isn't crossed within tolerance.
        if (t > texit) then
          if (snap .and. t <= tmax .and. is_close(t, texit)) texit = t
          snap = .false.
        end if
        if (t > texit .or. t > tmax) exit
        dt = min(t - t0, dtexit)
        x = new_x(exit_x%v, exit_x%dvdx, subcell%vx1, subcell%vx2, &
                  dt, x0, subcell%dx, exit_x%status == 1)
        y = new_x(exit_y%v, exit_y%dvdx, subcell%vy1, subcell%vy2, &
                  dt, y0, subcell%dy, exit_y%status == 1)
        z = new_x(exit_z%v, exit_z%dvdx, subcell%vz1, subcell%vz2, &
                  dt, z0, subcell%dz, exit_z%status == 1)
        particle%x = x * subcell%dx
        particle%y = y * subcell%dy
        particle%z = z * subcell%dz
        particle%ttrack = t
        call this%usertime(particle)
      end do
    end if

    ! Computed exit time greater than the maximum time? Set the
    ! tracking time to tmax and calculate the particle location.
    if (texit .gt. tmax) then
      t = tmax
      dt = t - t0
      x = new_x(exit_x%v, exit_x%dvdx, subcell%vx1, subcell%vx2, &
                dt, x0, subcell%dx, exit_x%status == 1)
      y = new_x(exit_y%v, exit_y%dvdx, subcell%vy1, subcell%vy2, &
                dt, y0, subcell%dy, exit_y%status == 1)
      z = new_x(exit_z%v, exit_z%dvdx, subcell%vz1, subcell%vz2, &
                dt, z0, subcell%dz, exit_z%status == 1)
      exit_face = 0
      particle%advancing = .false.
      particle%x = x * subcell%dx
      particle%y = y * subcell%dy
      particle%z = z * subcell%dz
      particle%ttrack = t
      particle%iboundary(LEVEL_SUBFEATURE) = exit_face
      call this%timestep(particle)
      return
    end if

    ! If we get to here, the particle is exiting the subcell.
    ! Its exit time is less than or equal to the maximum time.
    ! Set tracking time to the exit time and set exit location.
    t = texit
    dt = dtexit
    if ((exit_face .eq. 1) .or. (exit_face .eq. 2)) then
      x = DZERO
      y = new_x(exit_y%v, exit_y%dvdx, subcell%vy1, subcell%vy2, &
                dt, y0, subcell%dy, exit_y%status == 1)
      z = new_x(exit_z%v, exit_z%dvdx, subcell%vz1, subcell%vz2, &
                dt, z0, subcell%dz, exit_z%status == 1)
      if (exit_face .eq. 2) x = DONE
    else if ((exit_face .eq. 3) .or. (exit_face .eq. 4)) then
      x = new_x(exit_x%v, exit_x%dvdx, subcell%vx1, subcell%vx2, dt, &
                x0, subcell%dx, exit_x%status == 1)
      y = DZERO
      z = new_x(exit_z%v, exit_z%dvdx, subcell%vz1, subcell%vz2, dt, &
                z0, subcell%dz, exit_z%status == 1)
      if (exit_face .eq. 4) y = DONE
    else if ((exit_face .eq. 5) .or. (exit_face .eq. 6)) then
      x = new_x(exit_x%v, exit_x%dvdx, subcell%vx1, subcell%vx2, &
                dt, x0, subcell%dx, exit_x%status == 1)
      y = new_x(exit_y%v, exit_y%dvdx, subcell%vy1, subcell%vy2, &
                dt, y0, subcell%dy, exit_y%status == 1)
      z = DZERO
      if (exit_face .eq. 6) z = DONE
    else
      print *, "programmer error, invalid exit face", exit_face
      call pstop(1)
    end if
    particle%x = x * subcell%dx
    particle%y = y * subcell%dy
    particle%z = z * subcell%dz
    particle%ttrack = t
    particle%iboundary(LEVEL_SUBFEATURE) = exit_face
    call this%subcellexit(particle, tmax)

  end subroutine track_subcell

  !> @brief Pick the exit solution with the shortest travel time
  !!
  !! Travel times within roundoff of each other (is_close) are tied,
  !! and ties go to the first direction: x, then y, then z. A particle
  !! aimed exactly at a corner or edge reaches its faces at the same
  !! time, but the travel times are computed from different velocity
  !! components and can differ in the last few bits, which would let
  !! roundoff, and so the compiler, decide which neighbor it enters.
  !! Times that differ by more than roundoff are left to the math:
  !! a near-corner is genuine sensitivity to the input. Comparisons
  !! are against the running minimum, so a chain of near-ties isn't
  !! transitive, but the result is still deterministic.
  !<
  function pick_exit(exit_solutions) result(exit_soln)
    type(LinearExitSolutionType), intent(in) :: exit_solutions(3)
    integer(I4B) :: exit_soln
    ! local
    real(DP) :: dtmin

    exit_soln = 0
    dtmin = 1.0d+30

    if (exit_solutions(1)%status < 2) then
      exit_soln = 1 ! x
      dtmin = exit_solutions(1)%dt
    end if
    if (shorter(exit_solutions(2))) then
      exit_soln = 2 ! y
      dtmin = exit_solutions(2)%dt
    end if
    if (shorter(exit_solutions(3))) then
      exit_soln = 3 ! z
    end if

  contains

    !> @brief Whether an exit is shorter than the best so far,
    !! by more than roundoff.
    logical function shorter(exit_solution)
      type(LinearExitSolutionType), intent(in) :: exit_solution
      shorter = exit_solution%status < 2 .and. &
                exit_solution%dt < dtmin .and. &
                .not. is_close(exit_solution%dt, dtmin)
    end function shorter

  end function pick_exit

  !> @brief Compute candidate exit solutions
  !!
  !! Also returns the local subcell coordinates used (x0, y0, z0),
  !! so track_subcell doesn't need to recompute them from the
  !! particle's position.
  !<
  subroutine find_exits(particle, domain, exit_solutions, x0, y0, z0)
    type(ParticleType), pointer, intent(inout) :: particle
    class(DomainType), intent(in) :: domain
    type(LinearExitSolutionType), intent(out) :: exit_solutions(3)
    real(DP), intent(out) :: x0, y0, z0

    select type (domain)
    type is (SubcellRectType)
      ! Initial particle location in scaled subcell coordinates
      x0 = particle%x / domain%dx
      y0 = particle%y / domain%dy
      z0 = particle%z / domain%dz

      ! Calculate exit solutions for each coordinate direction
      exit_solutions = [ &
                       find_exit(domain%vx1, domain%vx2, domain%dx, x0), &
                       find_exit(domain%vy1, domain%vy2, domain%dy, y0), &
                       find_exit(domain%vz1, domain%vz2, domain%dz, z0) &
                       ]

      ! Set exit faces
      if (exit_solutions(1)%v < DZERO) then
        exit_solutions(1)%iboundary = 1
      else if (exit_solutions(1)%v > DZERO) then
        exit_solutions(1)%iboundary = 2
      end if
      if (exit_solutions(2)%v < DZERO) then
        exit_solutions(2)%iboundary = 3
      else if (exit_solutions(2)%v > DZERO) then
        exit_solutions(2)%iboundary = 4
      end if
      if (exit_solutions(3)%v < DZERO) then
        exit_solutions(3)%iboundary = 5
      else if (exit_solutions(3)%v > DZERO) then
        exit_solutions(3)%iboundary = 6
      end if
    end select
  end subroutine find_exits

  !> @brief Find an exit solution for one dimension
  function find_exit(v1, v2, dx, xL) result(solution)
    ! dummy
    real(DP), intent(in) :: v1
    real(DP), intent(in) :: v2
    real(DP), intent(in) :: dx
    real(DP), intent(in) :: xL
    type(LinearExitSolutionType) :: solution

    solution = LinearExitSolutionType()
    solution%status = calculate_dt(v1, v2, dx, xL, &
                                   solution%v, solution%dvdx, solution%dt)
  end function find_exit

  !> @brief Calculate particle travel time to exit and exit status.
  !!
  !! This subroutine consists partly of code written by and/or adapted from
  !! David W. Pollock of the USGS for MODPATH 7. The authors of the present
  !! code are responsible for its appropriate application in this context
  !! and for any modifications or errors.
  !<
  function calculate_dt(v1, v2, dx, xL, v, dvdx, dt) result(status)
    ! dummy
    real(DP) :: v1
    real(DP) :: v2
    real(DP) :: dx
    real(DP) :: xL
    real(DP) :: v
    real(DP) :: dvdx
    real(DP) :: dt
    ! result
    integer(I4B) :: status
    ! local
    real(DP) :: v2a
    real(DP) :: v1a
    real(DP) :: dv
    real(DP) :: dva
    real(DP) :: vv
    real(DP) :: vvv
    real(DP) :: zro
    real(DP) :: zrom
    real(DP) :: x
    real(DP) :: tol
    real(DP) :: vr1
    real(DP) :: vr2
    real(DP) :: vr
    real(DP) :: v1v2
    logical(LGP) :: noOutflow

    ! Initialize variables.
    status = -1
    dt = 1.0d+20
    v2a = v2
    if (v2a .lt. DZERO) v2a = -v2a
    v1a = v1
    if (v1a .lt. DZERO) v1a = -v1a
    dv = v2 - v1
    dva = dv
    if (dva .lt. DZERO) dva = -dva

    ! Check for a uniform zero velocity in this direction.
    ! If so, set status = 2 and return (dt = 1.0d+20).
    tol = 1.0d-15
    if ((v2a .lt. tol) .and. (v1a .lt. tol)) then
      v = DZERO
      dvdx = DZERO
      status = NO_EXIT_STATIONARY
      return
    end if

    ! Check for uniform non-zero velocity in this direction.
    ! If so, set compute dt using the constant velocity,
    ! set status = 1 and return.
    vv = v1a
    if (v2a .gt. vv) vv = v2a
    vvv = dva / vv
    if (vvv .lt. 1.0d-4) then
      zro = tol
      zrom = -zro
      v = v1
      x = xL * dx
      if (v1 .gt. zro) dt = (dx - x) / v1
      if (v1 .lt. zrom) dt = -x / v1
      if (dt < DZERO) dt = DZERO
      dvdx = DZERO
      status = OK_EXIT_CONSTANT
      return
    end if

    ! Velocity has a linear variation.
    ! Compute velocity corresponding to particle position.
    ! Take the face velocity exactly if the particle is on a face,
    ! rather than rely on the interpolation reproducing it.
    dvdx = dv / dx
    if (xL <= DZERO) then
      v = v1
    else if (xL >= DONE) then
      v = v2
    else
      v = (DONE - xL) * v1 + xL * v2
    end if

    ! If flow is into the cell from both sides there is no outflow.
    ! In that case, set status = 3 and return.
    noOutflow = .true.
    if (v1 .lt. DZERO) noOutflow = .false.
    if (v2 .gt. DZERO) noOutflow = .false.
    if (noOutflow) then
      status = NO_EXIT_NO_OUTFLOW
      return
    end if

    ! If there is a divide in the cell for this flow direction, check to
    ! see if the particle is located exactly on the divide. If it is, move
    ! it very slightly to get it off the divide. This avoids possible
    ! numerical problems related to stagnation points.
    if ((v1 .le. DZERO) .and. (v2 .ge. DZERO)) then
      if (abs(v) .le. DZERO) then
        v = 1.0d-20
        if (v2 .le. DZERO) v = -v
      end if
    end if

    ! If there is a flow divide, this check finds out what side of the
    ! divide the particle is on and sets the value of vr appropriately
    ! to reflect that location.
    vr1 = v1 / v
    vr2 = v2 / v
    vr = vr1
    if (vr .le. DZERO) then
      vr = vr2
    end if

    ! If the product v1*v2 > 0, the velocity is in the same direction
    ! throughout the cell (i.e. no flow divide). If so, set the value
    ! of vr to reflect the appropriate direction.
    v1v2 = v1 * v2
    if (v1v2 .gt. DZERO) then
      if (v .gt. DZERO) vr = vr2
      if (v .lt. DZERO) vr = vr1
    end if

    ! Check if vr is (very close to) zero.
    ! If so, set status = 2 and return (dt = 1.0d+20).
    if (dabs(vr) .lt. 1.0d-10) then
      v = DZERO
      dvdx = DZERO
      status = NO_EXIT_STATIONARY
      return
    end if

    ! Compute travel time to exit face. Return with status = 0.
    ! A particle on the face it's moving towards exits immediately.
    if ((xL <= DZERO .and. v < DZERO) .or. (xL >= DONE .and. v > DZERO)) then
      dt = DZERO
    else
      dt = max(log(vr) / dvdx, DZERO)
    end if
    status = OK_EXIT

  end function calculate_dt

  !> @brief Update a cell-local coordinate based on a time increment.
  !!
  !! This subroutine consists partly or entirely of code written by
  !! David W. Pollock of the USGS for MODPATH 7. The authors of the present
  !! code are responsible for its appropriate application in this context
  !! and for any modifications or errors.
  !<
  pure function new_x(v, dvdx, v1, v2, dt, x, dx, velocity_profile) result(newx)
    ! dummy
    real(DP), intent(in) :: v
    real(DP), intent(in) :: dvdx
    real(DP), intent(in) :: v1
    real(DP), intent(in) :: v2
    real(DP), intent(in) :: dt
    real(DP), intent(in) :: x
    real(DP), intent(in) :: dx
    logical(LGP), intent(in), optional :: velocity_profile
    ! result
    real(DP) :: newx
    logical(LGP) :: lprofile

    ! process optional arguments
    if (present(velocity_profile)) then
      lprofile = velocity_profile
    else
      lprofile = .false.
    end if

    ! recompute coordinate
    newx = x
    if (lprofile) then
      newx = newx + (v1 * dt / dx)
    else if (v .ne. DZERO) then
      newx = newx + (v * (exp(dvdx * dt) - DONE) / dvdx / dx)
    end if

    ! clamp to [0, 1]
    if (newx .lt. DZERO) newx = DZERO
    if (newx .gt. DONE) newx = DONE

  end function new_x

end module MethodSubcellPollockModule
