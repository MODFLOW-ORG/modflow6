!> @brief Abstract provider of the hydraulic conductivity of a cell
!!
!! Lets packages use the conductivity of a cell without depending on the
!! flow package that owns the data. An implementation supplies a few
!! primitives, answered by the flow formulation that handles the cell;
!! the half-cell conductance helpers are built on them here, once, so
!! every package uses the same arithmetic.
!!
!! Three views of the saturated conductivity are offered, and they are not
!! interchangeable:
!!  - k_principal: the values along the axes of the conductivity ellipsoid,
!!    for a package that defines its own exchange geometry (LAK, MAW);
!!  - k_eff: the scalar the flow package uses for a connection with a given
!!    normal, for a conductance that has to agree with the cell-to-cell
!!    conductances of the model;
!!  - conductivity: the full tensor, for a flux from a full head gradient,
!!    q = -K grad(h).
!! Away from the principal axes k_eff differs from the projection of the
!! tensor, n.K.n, unless the flow package averages arithmetically.
!!
!! A conductance is split in a part that does not depend on head, which a
!! package can calculate once and keep, and a factor that does:
!!   C(h) = C_sat * factor(h).
!! The factor routines take the head as an argument and return the head
!! derivative for Newton-Raphson terms.
!<
module ConductivityProviderModule
  use KindModule, only: DP, I4B
  use ConstantsModule, only: DZERO, DONE, C3D_VERTICAL, C3D_HORIZONTAL
  implicit none
  private
  public :: ConductivityProviderType

  type, abstract :: ConductivityProviderType
  contains
    ! -- primitives
    procedure(k_principal_if), deferred :: k_principal
    procedure(k_eff_if), deferred :: k_eff
    procedure(conductivity_if), deferred :: conductivity
    procedure(thickness_if), deferred :: thickness
    procedure(krel_if), deferred :: krel
    procedure(flow_fraction_if), deferred :: flow_fraction
    ! -- helpers
    procedure :: hcond_half_sat
    procedure :: vcond_half_sat
    procedure :: hcond_factor
    procedure :: vcond_factor
  end type ConductivityProviderType

  abstract interface
    !> @brief Saturated conductivities of cell n along its principal axes
    !!
    !! In the frame of the conductivity ellipsoid, before rotation. k22 and
    !! k33 equal k11 where the model does not specify them.
    !<
    subroutine k_principal_if(this, n, k11, k22, k33)
      import :: ConductivityProviderType, DP, I4B
      class(ConductivityProviderType), intent(in) :: this
      integer(I4B), intent(in) :: n !< reduced node number
      real(DP), intent(out) :: k11 !< conductivity along the first axis
      real(DP), intent(out) :: k22 !< conductivity along the second axis
      real(DP), intent(out) :: k33 !< conductivity along the third axis
    end subroutine k_principal_if

    !> @brief Saturated effective conductivity of cell n in direction nrm
    !!
    !! The value the flow package itself uses for a connection of type ihc
    !! with unit normal nrm.
    !<
    function k_eff_if(this, n, ihc, nrm) result(k)
      import :: ConductivityProviderType, DP, I4B
      class(ConductivityProviderType), intent(in) :: this
      integer(I4B), intent(in) :: n !< reduced node number
      integer(I4B), intent(in) :: ihc !< C3D_VERTICAL or C3D_HORIZONTAL
      real(DP), dimension(3), intent(in) :: nrm !< unit normal of the face
      real(DP) :: k
    end function k_eff_if

    !> @brief Saturated conductivity tensor of cell n in model coordinates
    !<
    function conductivity_if(this, n) result(k)
      import :: ConductivityProviderType, DP, I4B
      class(ConductivityProviderType), intent(in) :: this
      integer(I4B), intent(in) :: n !< reduced node number
      real(DP), dimension(3, 3) :: k
    end function conductivity_if

    !> @brief Thickness of cell n, top minus bottom
    !<
    function thickness_if(this, n) result(thk)
      import :: ConductivityProviderType, DP, I4B
      class(ConductivityProviderType), intent(in) :: this
      integer(I4B), intent(in) :: n !< reduced node number
      real(DP) :: thk
    end function thickness_if

    !> @brief Relative permeability of cell n at head h, and its derivative
    !!
    !! The reduction of the conductivity of the part of the cell that
    !! conducts flow. One, with a zero derivative, unless an unsaturated
    !! flow formulation handles the cell.
    !<
    subroutine krel_if(this, n, h, kr, dkrdh)
      import :: ConductivityProviderType, DP, I4B
      class(ConductivityProviderType), intent(in) :: this
      integer(I4B), intent(in) :: n !< reduced node number
      real(DP), intent(in) :: h !< head
      real(DP), intent(out) :: kr !< relative permeability
      real(DP), intent(out) :: dkrdh !< derivative with respect to head
    end subroutine krel_if

    !> @brief Fraction of the thickness of cell n that conducts horizontal
    !! flow at head h, and its derivative
    !!
    !! Between zero and one. For a water-table cell it is the part of the
    !! thickness that is fully saturated; for a confined cell it is one, or
    !! the fraction fixed by the flow package. It is a geometric fraction and
    !! not the degree of saturation (the water content relative to the
    !! porosity), for which the word saturation is reserved. A formulation in
    !! which the whole thickness conducts, such as a Richards formulation,
    !! returns one and puts its reduction in krel, so that the product of the
    !! two never counts the same reduction twice.
    !<
    subroutine flow_fraction_if(this, n, h, frac, dfracdh)
      import :: ConductivityProviderType, DP, I4B
      class(ConductivityProviderType), intent(in) :: this
      integer(I4B), intent(in) :: n !< reduced node number
      real(DP), intent(in) :: h !< head
      real(DP), intent(out) :: frac !< flow fraction
      real(DP), intent(out) :: dfracdh !< derivative with respect to head
    end subroutine flow_fraction_if
  end interface

contains

  !> @brief Saturated conductance from the center of cell n to a lateral face
  !!
  !! C_sat = K width b / dist, with K the effective conductivity in the
  !! direction of the face normal and b the full cell thickness. It does not
  !! depend on head; multiply by hcond_factor for the conductance at a head.
  !<
  function hcond_half_sat(this, n, nrm, width, dist) result(c)
    class(ConductivityProviderType), intent(in) :: this
    integer(I4B), intent(in) :: n !< reduced node number
    real(DP), dimension(3), intent(in) :: nrm !< unit normal of the face
    real(DP), intent(in) :: width !< width of the face
    real(DP), intent(in) :: dist !< distance from the cell center to the face
    real(DP) :: c !< saturated conductance

    c = this%k_eff(n, C3D_HORIZONTAL, nrm) * width * this%thickness(n) / dist
  end function hcond_half_sat

  !> @brief Saturated conductance from the center of cell n to its top or
  !! bottom face
  !!
  !! C_sat = K area / dist, with K the effective vertical conductivity.
  !! Without nrm the face is horizontal. It does not depend on head; multiply
  !! by vcond_factor for the conductance at a head.
  !<
  function vcond_half_sat(this, n, area, dist, nrm) result(c)
    class(ConductivityProviderType), intent(in) :: this
    integer(I4B), intent(in) :: n !< reduced node number
    real(DP), intent(in) :: area !< area of the face
    real(DP), intent(in) :: dist !< distance from the cell center to the face
    real(DP), dimension(3), intent(in), optional :: nrm !< unit normal of the face
    real(DP) :: c !< saturated conductance
    ! -- local
    real(DP), dimension(3) :: vn

    vn = [DZERO, DZERO, DONE]
    if (present(nrm)) vn = nrm
    c = this%k_eff(n, C3D_VERTICAL, vn) * area / dist
  end function vcond_half_sat

  !> @brief Factor on a saturated lateral conductance of cell n at head h
  !!
  !! The relative permeability times the flow fraction of the cell, and its
  !! derivative with respect to head.
  !<
  subroutine hcond_factor(this, n, h, f, dfdh)
    class(ConductivityProviderType), intent(in) :: this
    integer(I4B), intent(in) :: n !< reduced node number
    real(DP), intent(in) :: h !< head in the cell
    real(DP), intent(out) :: f !< factor
    real(DP), intent(out) :: dfdh !< derivative with respect to head
    ! -- local
    real(DP) :: kr, dkrdh, frac, dfracdh

    call this%krel(n, h, kr, dkrdh)
    call this%flow_fraction(n, h, frac, dfracdh)
    f = kr * frac
    dfdh = dkrdh * frac + kr * dfracdh
  end subroutine hcond_factor

  !> @brief Factor on a saturated vertical conductance of cell n at head h
  !!
  !! The relative permeability, and its derivative with respect to head.
  !<
  subroutine vcond_factor(this, n, h, f, dfdh)
    class(ConductivityProviderType), intent(in) :: this
    integer(I4B), intent(in) :: n !< reduced node number
    real(DP), intent(in) :: h !< head in the cell
    real(DP), intent(out) :: f !< factor
    real(DP), intent(out) :: dfdh !< derivative with respect to head

    call this%krel(n, h, f, dfdh)
  end subroutine vcond_factor

end module ConductivityProviderModule
