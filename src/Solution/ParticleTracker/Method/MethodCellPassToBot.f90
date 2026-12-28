module MethodCellPassToBotModule

  use KindModule, only: DP, LGP
  use MethodModule, only: LEVEL_FEATURE
  use MethodCellModule, only: MethodCellType
  use CellDefnModule, only: CellDefnType, create_defn
  use PrtFmiModule, only: PrtFmiType
  use BaseDisModule, only: DisBaseType
  use DisModule, only: DisType
  use DisvModule, only: DisvType
  use DisuModule, only: DisuType
  use ParticleModule, only: ParticleType
  use CellModule, only: CellType
  use SubcellModule, only: SubcellType
  implicit none

  private
  public :: MethodCellPassToBotType
  public :: create_method_cell_ptb

  type, extends(MethodCellType) :: MethodCellPassToBotType
    private
  contains
    procedure, public :: apply => apply_ptb
    procedure, public :: deallocate
  end type MethodCellPassToBotType

contains

  !> @brief Create a new pass-to-bottom tracking method
  subroutine create_method_cell_ptb(method)
    type(MethodCellPassToBotType), pointer :: method
    allocate (method)
    allocate (method%name)
    method%name = "passtobottom"
    method%delegates = .false.
  end subroutine create_method_cell_ptb

  !> @brief Deallocate the pass-to-bottom tracking method
  subroutine deallocate (this)
    class(MethodCellPassToBotType), intent(inout) :: this
    deallocate (this%name)
  end subroutine deallocate

  !> @brief Pass particle vertically and instantaneously to the cell bottom
  subroutine apply_ptb(this, particle, tmax)
    use ParticleModule, only: TERM_NO_EXITS
    ! dummy
    class(MethodCellPassToBotType), intent(inout) :: this
    type(ParticleType), pointer, intent(inout) :: particle
    real(DP), intent(in) :: tmax
    ! local
    logical(LGP) :: bottom

    call this%assess(particle, this%cell%defn, tmax)
    if (.not. particle%advancing) return

    ! Pass to bottom face
    particle%z = this%cell%defn%bot
    particle%iboundary(LEVEL_FEATURE) = this%cell%defn%npolyverts + 2

    ! Terminate if in bottom layer, or if a
    ! grid without layers has no cell below
    select type (dis => this%fmi%dis)
    type is (DisType)
      bottom = particle%ilay == dis%nlay
    type is (DisvType)
      bottom = particle%ilay == dis%nlay
    type is (DisuType)
      bottom = this%cell%defn%facenbr(this%cell%defn%npolyverts + 2) == 0
    end select
    if (bottom) then
      call this%terminate(particle, status=TERM_NO_EXITS)
    else
      call this%cellexit(particle, tmax)
    end if
  end subroutine apply_ptb

end module MethodCellPassToBotModule
