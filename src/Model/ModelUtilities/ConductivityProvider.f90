!> @brief Abstract provider of the hydraulic conductivity of a cell
!!
!! Lets packages use the conductivity of a cell without depending on the
!! flow package that owns the data. An implementation supplies a few
!! primitives, answered by the flow formulation that handles the cell;
!! helpers such as half-cell conductances are built on them here, once,
!! so every package uses the same arithmetic.
!!
!! Primitives take the head as an argument, so they can be evaluated at
!! any head, and return the head derivative for Newton-Raphson terms.
!<
module ConductivityProviderModule
  use KindModule, only: DP, I4B
  use ConstantsModule, only: DZERO, DONE, C3D_VERTICAL, C3D_HORIZONTAL
  use BaseDisModule, only: DisBaseType
  implicit none
  private
  public :: ConductivityProviderType

  type, abstract :: ConductivityProviderType
    class(DisBaseType), pointer :: dis => null() !< discretization of the model
  contains
    ! -- primitives
    procedure(conductivity_if), deferred :: conductivity
    procedure(k_eff_if), deferred :: k_eff
    procedure(krel_if), deferred :: krel
    procedure(saturation_if), deferred :: saturation
    ! -- helpers
    procedure :: hcond_half
    procedure :: vcond_half
  end type ConductivityProviderType

  abstract interface
    !> @brief Saturated conductivity tensor of cell n in model coordinates
    !!
    !! Anisotropy and rotation resolved, changes by TVK and VSC included.
    !<
    function conductivity_if(this, n) result(k)
      import :: ConductivityProviderType, DP, I4B
      class(ConductivityProviderType), intent(in) :: this
      integer(I4B), intent(in) :: n !< reduced node number
      real(DP), dimension(3, 3) :: k !< conductivity tensor
    end function conductivity_if

    !> @brief Saturated effective conductivity of cell n in direction nrm
    !!
    !! The value the flow package itself uses for a connection of type ihc
    !! with unit normal nrm, so packages and the flow package agree.
    !<
    function k_eff_if(this, n, ihc, nrm) result(k)
      import :: ConductivityProviderType, DP, I4B
      class(ConductivityProviderType), intent(in) :: this
      integer(I4B), intent(in) :: n !< reduced node number
      integer(I4B), intent(in) :: ihc !< C3D_VERTICAL or C3D_HORIZONTAL
      real(DP), dimension(3), intent(in) :: nrm !< unit normal of the face
      real(DP) :: k !< effective conductivity
    end function k_eff_if

    !> @brief Relative permeability of cell n at head h, and its derivative
    !!
    !! One, with a zero derivative, unless an unsaturated flow formulation
    !! handles the cell.
    !<
    subroutine krel_if(this, n, h, kr, dkrdh)
      import :: ConductivityProviderType, DP, I4B
      class(ConductivityProviderType), intent(in) :: this
      integer(I4B), intent(in) :: n !< reduced node number
      real(DP), intent(in) :: h !< head
      real(DP), intent(out) :: kr !< relative permeability
      real(DP), intent(out) :: dkrdh !< derivative with respect to head
    end subroutine krel_if

    !> @brief Saturated fraction of the thickness of cell n at head h
    !!
    !! The fraction of the cell that conducts horizontal flow, between zero
    !! and one, and its derivative with respect to head.
    !<
    subroutine saturation_if(this, n, h, s, dsdh)
      import :: ConductivityProviderType, DP, I4B
      class(ConductivityProviderType), intent(in) :: this
      integer(I4B), intent(in) :: n !< reduced node number
      real(DP), intent(in) :: h !< head
      real(DP), intent(out) :: s !< saturated fraction
      real(DP), intent(out) :: dsdh !< derivative with respect to head
    end subroutine saturation_if
  end interface

contains

  !> @brief Conductance from the center of cell n to a lateral face
  !!
  !! C = K kr width b / dist, with K the effective conductivity in the
  !! direction of the face normal and b the saturated thickness at head h.
  !<
  subroutine hcond_half(this, n, h, nrm, width, dist, c, dcdh)
    class(ConductivityProviderType), intent(in) :: this
    integer(I4B), intent(in) :: n !< reduced node number
    real(DP), intent(in) :: h !< head in the cell
    real(DP), dimension(3), intent(in) :: nrm !< unit normal of the face
    real(DP), intent(in) :: width !< width of the face
    real(DP), intent(in) :: dist !< distance from the cell center to the face
    real(DP), intent(out) :: c !< conductance
    real(DP), intent(out) :: dcdh !< derivative with respect to head
    ! -- local
    real(DP) :: k, kr, dkrdh, s, dsdh, cfull

    k = this%k_eff(n, C3D_HORIZONTAL, nrm)
    call this%krel(n, h, kr, dkrdh)
    call this%saturation(n, h, s, dsdh)
    cfull = k * width * (this%dis%top(n) - this%dis%bot(n)) / dist
    c = cfull * kr * s
    dcdh = cfull * (dkrdh * s + kr * dsdh)
  end subroutine hcond_half

  !> @brief Conductance from the center of cell n to its top or bottom face
  !!
  !! C = K kr area / dist, with K the effective vertical conductivity.
  !! Without nrm the face is horizontal.
  !<
  subroutine vcond_half(this, n, h, area, dist, c, dcdh, nrm)
    class(ConductivityProviderType), intent(in) :: this
    integer(I4B), intent(in) :: n !< reduced node number
    real(DP), intent(in) :: h !< head in the cell
    real(DP), intent(in) :: area !< area of the face
    real(DP), intent(in) :: dist !< distance from the cell center to the face
    real(DP), intent(out) :: c !< conductance
    real(DP), intent(out) :: dcdh !< derivative with respect to head
    real(DP), dimension(3), intent(in), optional :: nrm !< unit normal of the face
    ! -- local
    real(DP), dimension(3) :: vn
    real(DP) :: k, kr, dkrdh, cfull

    vn = [DZERO, DZERO, DONE]
    if (present(nrm)) vn = nrm
    k = this%k_eff(n, C3D_VERTICAL, vn)
    call this%krel(n, h, kr, dkrdh)
    cfull = k * area / dist
    c = cfull * kr
    dcdh = cfull * dkrdh
  end subroutine vcond_half

end module ConductivityProviderModule
