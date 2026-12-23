!> @brief NPF-backed implementation of ConductivityProviderType
!!
!! NPF answers for each cell through the flow formulation that handles it.
!! An adapter is needed because GwfNpfType already extends
!! NumericalPackageType. It holds only the pointer to NPF and reads the
!! data when asked, so it can be created before NPF has read its input.
!<
module NpfConductivityProviderModule
  use KindModule, only: DP, I4B
  use ConductivityProviderModule, only: ConductivityProviderType
  use GwfNpfModule, only: GwfNpfType
  implicit none
  private
  public :: NpfConductivityProviderType
  public :: create_npf_conductivity_provider

  type, extends(ConductivityProviderType) :: NpfConductivityProviderType
    type(GwfNpfType), pointer :: npf => null() !< flow package supplying the conductivity
  contains
    procedure :: k_principal => npf_k_principal
    procedure :: k_eff => npf_k_eff
    procedure :: conductivity => npf_conductivity
    procedure :: thickness => npf_thickness
    procedure :: krel => npf_krel
    procedure :: saturated_fraction => npf_saturated_fraction
  end type NpfConductivityProviderType

contains

  !> @brief Allocate an NPF-backed provider and return it as the abstract type
  !<
  subroutine create_npf_conductivity_provider(provider, npf)
    class(ConductivityProviderType), pointer, intent(out) :: provider !< new provider
    type(GwfNpfType), pointer, intent(in) :: npf !< flow package
    ! -- local
    type(NpfConductivityProviderType), pointer :: npf_provider

    allocate (npf_provider)
    npf_provider%npf => npf
    provider => npf_provider
  end subroutine create_npf_conductivity_provider

  !> @brief Conductivities of cell n along its principal axes, from NPF
  !!
  !! NPF fills K22 and K33 with K where they are not specified.
  !<
  subroutine npf_k_principal(this, n, k11, k22, k33)
    class(NpfConductivityProviderType), intent(in) :: this
    integer(I4B), intent(in) :: n !< reduced node number
    real(DP), intent(out) :: k11 !< conductivity along the first axis
    real(DP), intent(out) :: k22 !< conductivity along the second axis
    real(DP), intent(out) :: k33 !< conductivity along the third axis

    k11 = this%npf%k11(n)
    k22 = this%npf%k22(n)
    k33 = this%npf%k33(n)
  end subroutine npf_k_principal

  !> @brief Thickness of cell n, from the discretization of NPF
  !<
  function npf_thickness(this, n) result(thk)
    class(NpfConductivityProviderType), intent(in) :: this
    integer(I4B), intent(in) :: n !< reduced node number
    real(DP) :: thk !< cell thickness

    thk = this%npf%dis%top(n) - this%npf%dis%bot(n)
  end function npf_thickness

  !> @brief Saturated conductivity tensor of cell n, from NPF
  !<
  function npf_conductivity(this, n) result(k)
    class(NpfConductivityProviderType), intent(in) :: this
    integer(I4B), intent(in) :: n !< reduced node number
    real(DP), dimension(3, 3) :: k !< conductivity tensor

    k = this%npf%calc_conductivity(n)
  end function npf_conductivity

  !> @brief Effective conductivity of cell n in direction nrm, as NPF uses it
  !<
  function npf_k_eff(this, n, ihc, nrm) result(k)
    class(NpfConductivityProviderType), intent(in) :: this
    integer(I4B), intent(in) :: n !< reduced node number
    integer(I4B), intent(in) :: ihc !< C3D_VERTICAL or C3D_HORIZONTAL
    real(DP), dimension(3), intent(in) :: nrm !< unit normal of the face
    real(DP) :: k !< effective conductivity

    ! -- m is not used by hy_eff when the normal is given
    k = this%npf%hy_eff(n, 0, ihc, vg=nrm)
  end function npf_k_eff

  !> @brief Relative permeability of cell n at head h, from NPF
  !<
  subroutine npf_krel(this, n, h, kr, dkrdh)
    class(NpfConductivityProviderType), intent(in) :: this
    integer(I4B), intent(in) :: n !< reduced node number
    real(DP), intent(in) :: h !< head
    real(DP), intent(out) :: kr !< relative permeability
    real(DP), intent(out) :: dkrdh !< derivative with respect to head

    call this%npf%cell_krel(n, h, kr, dkrdh)
  end subroutine npf_krel

  !> @brief Saturated fraction of cell n at head h, from NPF
  !<
  subroutine npf_saturated_fraction(this, n, h, fsat, dfsatdh)
    class(NpfConductivityProviderType), intent(in) :: this
    integer(I4B), intent(in) :: n !< reduced node number
    real(DP), intent(in) :: h !< head
    real(DP), intent(out) :: fsat !< saturated fraction
    real(DP), intent(out) :: dfsatdh !< derivative with respect to head

    call this%npf%cell_saturated_fraction(n, h, fsat, dfsatdh)
  end subroutine npf_saturated_fraction

end module NpfConductivityProviderModule
