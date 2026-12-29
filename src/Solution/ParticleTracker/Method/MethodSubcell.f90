module MethodSubcellModule
  use KindModule, only: DP, I4B, LGP
  use MethodModule, only: LEVEL_SUBFEATURE
  use MethodCellModule, only: MethodCellType
  use ParticleModule, only: ParticleType
  use CellDefnModule, only: CellDefnType
  use ParticleEventModule, only: ParticleEventType
  use SubCellExitEventModule, only: SubCellExitEventType

  private
  public :: MethodSubcellType

  !> @brief Abstract base type for subcell tracking methods
  type, abstract, extends(MethodCellType) :: MethodSubcellType
    logical(LGP), public :: checks_exits = .true. !< check subcell exits for cycles
  contains
    procedure, public :: assess
    procedure, public :: subcellexit
    procedure, public :: get_level
  end type MethodSubcellType

contains

  !> @brief Assess conditions before tracking
  subroutine assess(this, particle, cell_defn, tmax)
    ! dummy
    class(MethodSubcellType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    type(CellDefnType), pointer, intent(inout) :: cell_defn
    real(DP), intent(in) :: tmax
    ! noop
  end subroutine assess

  !> @brief Particle exits a subcell.
  subroutine subcellexit(this, particle, tmax)
    class(MethodSubcellType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    real(DP), intent(in) :: tmax
    class(ParticleEventType), pointer :: event
    real(DP) :: lap

    allocate (SubCellExitEventType :: event)
    select type (event)
    type is (SubCellExitEventType)
      event%isc = particle%itrdomain(LEVEL_SUBFEATURE)
      event%exit_face = particle%iboundary(LEVEL_SUBFEATURE)
    end select
    call this%observers%broadcast(particle, event)
    deallocate (event)
    if (.not. this%checks_exits) return
    if (this%cycles(particle, particle%itrdomain(LEVEL_SUBFEATURE), &
                    particle%iboundary(LEVEL_SUBFEATURE), tmax, lap)) &
      call this%terminate_loop(particle, lap)
  end subroutine subcellexit

  !> @brief Get the subcell method's level.
  function get_level(this) result(level)
    class(MethodSubcellType), intent(in) :: this
    integer(I4B) :: level
    level = LEVEL_SUBFEATURE
  end function get_level

end module MethodSubcellModule
