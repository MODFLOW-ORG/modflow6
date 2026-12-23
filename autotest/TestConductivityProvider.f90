module TestConductivityProvider
  use KindModule, only: I4B, DP
  use ConstantsModule, only: DZERO, DHALF, DONE, DPI, C3D_HORIZONTAL, &
                             C3D_VERTICAL
  use testdrive, only: check, error_type, new_unittest, to_string, &
                       unittest_type
  use MathUtilModule, only: is_close
  use MatrixBaseModule, only: MatrixBaseType
  use BaseDisModule, only: DisBaseType
  use ConnectionsModule, only: ConnectionsType
  use SmoothingModule, only: sQuadraticSaturation, &
                             sQuadraticSaturationDerivative
  use GwfNpfFormulationModule, only: GwfNpfFormulationType, DEFAULT_FLOW, &
                                     SWI_FLOW
  use GwfNpfModule, only: GwfNpfType, DefaultFlowFormulationType
  use ConductivityProviderModule, only: ConductivityProviderType
  use NpfConductivityProviderModule, only: create_npf_conductivity_provider
  use ModelCellPropertiesModule, only: ModelCellPropertiesType
  use GwfCellPropertiesModule, only: GwfCellPropertiesType, gwf_cellprops
  implicit none
  private
  public :: collect_conductivityprovider

  real(DP), parameter :: TOP = 10.0_DP
  real(DP), parameter :: BOT = 2.0_DP

  !> @brief Provider with constant K, krel = h / 10 and a linear
  !! saturated fraction
  !<
  type, extends(ConductivityProviderType) :: MockProviderType
    real(DP) :: kh = 5.0_DP
    real(DP) :: kv = DHALF
  contains
    procedure :: k_principal => mock_k_principal
    procedure :: k_eff => mock_k_eff
    procedure :: conductivity => mock_conductivity
    procedure :: thickness => mock_thickness
    procedure :: krel => mock_krel
    procedure :: saturated_fraction => mock_saturated_fraction
  end type MockProviderType

  !> @brief NPF formulation that returns its scale as krel and as
  !! saturated fraction
  !<
  type, extends(GwfNpfFormulationType) :: MockFlowFormType
    real(DP) :: scale = DZERO
  contains
    procedure :: fc => mock_form_fc
    procedure :: cell_krel => mock_form_krel
    procedure :: cell_saturated_fraction => mock_form_saturated_fraction
  end type MockFlowFormType

contains

  subroutine collect_conductivityprovider(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)
    testsuite = [ &
                new_unittest("hcond_half", test_hcond_half), &
                new_unittest("vcond_half", test_vcond_half), &
                new_unittest("npf_dispatch", test_npf_dispatch), &
                new_unittest("npf_default_saturated_fraction", &
                             test_npf_default_saturated_fraction), &
                new_unittest("npf_conductivity", test_npf_conductivity), &
                new_unittest("gwf_cellprops", test_gwf_cellprops) &
                ]
  end subroutine collect_conductivityprovider

  ! -- mock provider

  function mock_conductivity(this, n) result(k)
    class(MockProviderType), intent(in) :: this
    integer(I4B), intent(in) :: n
    real(DP), dimension(3, 3) :: k
    k = DZERO
    k(1, 1) = this%kh
    k(2, 2) = this%kh
    k(3, 3) = this%kv
  end function mock_conductivity

  subroutine mock_k_principal(this, n, k11, k22, k33)
    class(MockProviderType), intent(in) :: this
    integer(I4B), intent(in) :: n
    real(DP), intent(out) :: k11, k22, k33
    k11 = this%kh
    k22 = this%kh
    k33 = this%kv
  end subroutine mock_k_principal

  function mock_thickness(this, n) result(thk)
    class(MockProviderType), intent(in) :: this
    integer(I4B), intent(in) :: n
    real(DP) :: thk
    thk = TOP - BOT
  end function mock_thickness

  function mock_k_eff(this, n, ihc, nrm) result(k)
    class(MockProviderType), intent(in) :: this
    integer(I4B), intent(in) :: n
    integer(I4B), intent(in) :: ihc
    real(DP), dimension(3), intent(in) :: nrm
    real(DP) :: k
    k = this%kh
    if (ihc == C3D_VERTICAL) k = this%kv
  end function mock_k_eff

  subroutine mock_krel(this, n, h, kr, dkrdh)
    class(MockProviderType), intent(in) :: this
    integer(I4B), intent(in) :: n
    real(DP), intent(in) :: h
    real(DP), intent(out) :: kr
    real(DP), intent(out) :: dkrdh
    kr = h / 10.0_DP
    dkrdh = DONE / 10.0_DP
  end subroutine mock_krel

  subroutine mock_saturated_fraction(this, n, h, fsat, dfsatdh)
    class(MockProviderType), intent(in) :: this
    integer(I4B), intent(in) :: n
    real(DP), intent(in) :: h
    real(DP), intent(out) :: fsat
    real(DP), intent(out) :: dfsatdh
    fsat = (h - BOT) / (TOP - BOT)
    dfsatdh = DONE / (TOP - BOT)
  end subroutine mock_saturated_fraction

  ! -- mock NPF formulation

  subroutine mock_form_fc(this, kiter, matrix_sln, idxglo, rhs, hnew)
    class(MockFlowFormType), intent(inout) :: this
    integer(I4B), intent(in) :: kiter
    class(MatrixBaseType), pointer, intent(inout) :: matrix_sln
    integer(I4B), dimension(:), intent(in) :: idxglo
    real(DP), dimension(:), intent(inout) :: rhs
    real(DP), dimension(:), intent(inout) :: hnew
  end subroutine mock_form_fc

  subroutine mock_form_krel(this, n, h, kr, dkrdh)
    class(MockFlowFormType), intent(in) :: this
    integer(I4B), intent(in) :: n
    real(DP), intent(in) :: h
    real(DP), intent(out) :: kr
    real(DP), intent(out) :: dkrdh
    kr = this%scale
    dkrdh = -this%scale
  end subroutine mock_form_krel

  subroutine mock_form_saturated_fraction(this, n, h, fsat, dfsatdh)
    class(MockFlowFormType), intent(in) :: this
    integer(I4B), intent(in) :: n
    real(DP), intent(in) :: h
    real(DP), intent(out) :: fsat
    real(DP), intent(out) :: dfsatdh
    fsat = this%scale
    dfsatdh = DONE + this%scale
  end subroutine mock_form_saturated_fraction

  ! -- setup

  !> @brief A discretization of ncell unconnected cells from BOT to TOP
  !<
  subroutine make_dis(dis, ncell)
    type(DisBaseType), pointer, intent(out) :: dis
    integer(I4B), intent(in) :: ncell
    integer(I4B) :: n

    allocate (dis)
    allocate (dis%top(ncell))
    allocate (dis%bot(ncell))
    dis%top = TOP
    dis%bot = BOT
    allocate (dis%con)
    allocate (dis%con%ia(ncell + 1))
    do n = 1, ncell + 1
      dis%con%ia(n) = n
    end do
  end subroutine make_dis

  !> @brief An NPF with the arrays the provider reads, all cells default
  !<
  subroutine make_npf(npf, dis, ncell)
    type(GwfNpfType), pointer, intent(out) :: npf
    type(DisBaseType), pointer, intent(in) :: dis
    integer(I4B), intent(in) :: ncell

    allocate (npf)
    npf%dis => dis
    allocate (npf%inewton, npf%satomega, npf%iavgkeff, npf%ik22)
    allocate (npf%iangle1, npf%iangle2, npf%iangle3)
    npf%inewton = 0
    npf%satomega = DZERO
    npf%iavgkeff = 0
    npf%ik22 = 0
    npf%iangle1 = 0
    npf%iangle2 = 0
    npf%iangle3 = 0
    allocate (npf%iformulation(ncell), npf%icelltype(ncell), npf%sat(ncell))
    allocate (npf%k11(ncell), npf%k22(ncell), npf%k33(ncell))
    allocate (npf%angle1(ncell), npf%angle2(ncell), npf%angle3(ncell))
    npf%iformulation = DEFAULT_FLOW
    npf%icelltype = 1
    npf%sat = DONE
    npf%k11 = DONE
    npf%k22 = DONE
    npf%k33 = DONE
    npf%angle1 = DZERO
    npf%angle2 = DZERO
    npf%angle3 = DZERO
  end subroutine make_npf

  ! -- tests

  !> @brief C_sat = K width b / dist, and the factor kr fsat with its
  !! derivative: with the mock C = h (h - 2) at K = 5, width = 4, dist = 2
  !<
  subroutine test_hcond_half(error)
    type(error_type), allocatable, intent(out) :: error
    type(MockProviderType), target :: mock
    class(ConductivityProviderType), pointer :: provider
    real(DP), parameter :: H = 6.0_DP
    real(DP), parameter :: EPS = 1.0e-6_DP
    real(DP), dimension(3), parameter :: NRM = [DONE, DZERO, DZERO]
    real(DP) :: csat, f, dfdh, fp, fm, dum

    provider => mock
    csat = provider%hcond_half_sat(1, NRM, 4.0_DP, 2.0_DP)
    call check(error, is_close(csat, 80.0_DP), 'csat: '//to_string(csat))
    if (allocated(error)) return
    call provider%hcond_factor(1, H, f, dfdh)
    call check(error, is_close(csat * f, 24.0_DP), &
               'c: '//to_string(csat * f))
    if (allocated(error)) return
    call check(error, is_close(csat * dfdh, 10.0_DP), &
               'dcdh: '//to_string(csat * dfdh))
    if (allocated(error)) return
    ! -- the derivative matches a central difference
    call provider%hcond_factor(1, H + EPS, fp, dum)
    call provider%hcond_factor(1, H - EPS, fm, dum)
    call check(error, is_close(dfdh, (fp - fm) / (2 * EPS), rtol=1.0e-6_DP), &
               'difference: '//to_string((fp - fm) / (2 * EPS)))
  end subroutine test_hcond_half

  !> @brief C_sat = K area / dist with the vertical K, and the factor kr
  !! without the saturated fraction
  !<
  subroutine test_vcond_half(error)
    type(error_type), allocatable, intent(out) :: error
    type(MockProviderType), target :: mock
    class(ConductivityProviderType), pointer :: provider
    real(DP) :: csat, f, dfdh

    provider => mock
    csat = provider%vcond_half_sat(1, 100.0_DP, 4.0_DP)
    call check(error, is_close(csat, 12.5_DP), 'csat: '//to_string(csat))
    if (allocated(error)) return
    call provider%vcond_factor(1, 6.0_DP, f, dfdh)
    call check(error, is_close(f, 0.6_DP) .and. is_close(dfdh, 0.1_DP), &
               'factor: '//to_string(f)//', '//to_string(dfdh))
  end subroutine test_vcond_half

  !> @brief krel and saturated fraction come from the formulation that handles the
  !! cell, through NPF and through the provider
  !<
  subroutine test_npf_dispatch(error)
    type(error_type), allocatable, intent(out) :: error
    type(DisBaseType), pointer :: dis
    type(GwfNpfType), pointer :: npf
    type(MockFlowFormType), pointer :: default_form, swi_form
    class(GwfNpfFormulationType), pointer :: form
    class(ConductivityProviderType), pointer :: provider
    real(DP), dimension(2), parameter :: SCALES = [0.25_DP, 0.75_DP]
    real(DP) :: kr, dkrdh, fsat, dfsatdh
    integer(I4B) :: n

    call make_dis(dis, 2)
    call make_npf(npf, dis, 2)
    npf%iformulation(2) = SWI_FLOW
    allocate (default_form)
    default_form%scale = SCALES(1)
    npf%default_form => default_form
    allocate (swi_form)
    swi_form%scale = SCALES(2)
    form => swi_form
    call npf%add_flow_formulation(form, SWI_FLOW)
    call create_npf_conductivity_provider(provider, npf)

    do n = 1, 2
      call provider%krel(n, 5.0_DP, kr, dkrdh)
      call check(error, is_close(kr, SCALES(n)) .and. &
                 is_close(dkrdh, -SCALES(n)), &
                 'krel, cell '//to_string(n)//': '//to_string(kr))
      if (allocated(error)) exit
      call provider%saturated_fraction(n, 5.0_DP, fsat, dfsatdh)
      call check(error, is_close(fsat, SCALES(n)) .and. &
                 is_close(dfsatdh, DONE + SCALES(n)), &
                 'saturated fraction, cell '//to_string(n)//': '//to_string(fsat))
      if (allocated(error)) exit
    end do

    deallocate (provider, swi_form, default_form)
  end subroutine test_npf_dispatch

  !> @brief The default formulation gives NPF's saturated fraction: fixed for a
  !! confined cell, from the head for a convertible one, zero below bottom
  !<
  subroutine test_npf_default_saturated_fraction(error)
    type(error_type), allocatable, intent(out) :: error
    type(DisBaseType), pointer :: dis
    type(GwfNpfType), pointer :: npf
    type(DefaultFlowFormulationType), pointer :: default_form
    class(ConductivityProviderType), pointer :: provider
    real(DP), parameter :: OMEGA = 1.0e-6_DP
    real(DP), dimension(3), parameter :: H = [6.0_DP, 1.0_DP, 12.0_DP]
    real(DP), dimension(3), parameter :: FSAT_STD = [DHALF, DZERO, DONE]
    real(DP), dimension(3), parameter :: DFSATDH_STD = [0.125_DP, DZERO, DZERO]
    real(DP) :: fsat, dfsatdh, fsat_exp, dfsatdh_exp
    integer(I4B) :: i

    call make_dis(dis, 2)
    call make_npf(npf, dis, 2)
    npf%icelltype(1) = 0
    npf%sat(1) = 0.7_DP
    allocate (default_form)
    default_form%npf => npf
    npf%default_form => default_form
    call create_npf_conductivity_provider(provider, npf)

    ! -- confined: the stored fraction, whatever the head
    call provider%saturated_fraction(1, 1.0_DP, fsat, dfsatdh)
    call check(error, is_close(fsat, 0.7_DP) .and. dfsatdh == DZERO, &
               'confined: '//to_string(fsat))
    if (allocated(error)) return

    ! -- convertible, standard formulation
    do i = 1, 3
      call provider%saturated_fraction(2, H(i), fsat, dfsatdh)
      call check(error, is_close(fsat, FSAT_STD(i)) .and. &
                 is_close(dfsatdh, DFSATDH_STD(i)), &
                 'standard, h = '//to_string(H(i))//': '//to_string(fsat)// &
                 ', '//to_string(dfsatdh))
      if (allocated(error)) return
    end do

    ! -- convertible, Newton-Raphson formulation
    npf%inewton = 1
    npf%satomega = OMEGA
    do i = 1, 3
      call provider%saturated_fraction(2, H(i), fsat, dfsatdh)
      fsat_exp = sQuadraticSaturation(TOP, BOT, H(i), OMEGA)
      dfsatdh_exp = sQuadraticSaturationDerivative(TOP, BOT, H(i), OMEGA)
      call check(error, is_close(fsat, fsat_exp) .and. &
                 is_close(dfsatdh, dfsatdh_exp), &
                 'newton, h = '//to_string(H(i))//': '//to_string(fsat))
      if (allocated(error)) return
    end do

    deallocate (provider, default_form)
  end subroutine test_npf_default_saturated_fraction

  !> @brief A 90 degree rotation in the xy plane swaps k11 and k22 in the
  !! tensor, and the effective K along x agrees with the tensor
  !<
  subroutine test_npf_conductivity(error)
    type(error_type), allocatable, intent(out) :: error
    type(DisBaseType), pointer :: dis
    type(GwfNpfType), pointer :: npf
    class(ConductivityProviderType), pointer :: provider
    real(DP), dimension(3, 3) :: k
    real(DP), dimension(3) :: nrm
    real(DP) :: keff, k11, k22, k33, c, proj

    call make_dis(dis, 1)
    call make_npf(npf, dis, 1)
    npf%k11 = 10.0_DP
    npf%k22 = 2.0_DP
    npf%k33 = DONE
    npf%ik22 = 1
    npf%iangle1 = 1
    npf%angle1 = DHALF * DPI
    call create_npf_conductivity_provider(provider, npf)

    k = provider%conductivity(1)
    call check(error, is_close(k(1, 1), 2.0_DP) .and. &
               is_close(k(2, 2), 10.0_DP) .and. is_close(k(3, 3), DONE), &
               'diagonal: '//to_string(k(1, 1))//', '//to_string(k(2, 2)))
    if (allocated(error)) return
    call check(error, abs(k(1, 2)) < 1.0e-12_DP .and. &
               abs(k(1, 2) - k(2, 1)) < 1.0e-12_DP, &
               'off-diagonal: '//to_string(k(1, 2)))
    if (allocated(error)) return
    keff = provider%k_eff(1, C3D_HORIZONTAL, [DONE, DZERO, DZERO])
    call check(error, is_close(keff, k(1, 1)), 'k_eff: '//to_string(keff))
    if (allocated(error)) return

    ! -- the principal values are those of NPF, before rotation
    call provider%k_principal(1, k11, k22, k33)
    call check(error, k11 == 10.0_DP .and. k22 == 2.0_DP .and. k33 == DONE, &
               'principal: '//to_string(k11)//', '//to_string(k22))
    if (allocated(error)) return
    call check(error, is_close(provider%thickness(1), TOP - BOT), 'thickness')
    if (allocated(error)) return

    ! -- off the principal axes k_eff follows NPF's averaging: harmonic by
    !    default, 1 / (n.K^-1.n) = 10/3 at 45 degrees, where the projection
    !    of the tensor, n.K.n, is 6; they agree with arithmetic averaging
    c = sqrt(DHALF)
    nrm = [c, c, DZERO]
    proj = dot_product(nrm, matmul(k, nrm))
    call check(error, is_close(proj, 6.0_DP), 'n.K.n: '//to_string(proj))
    if (allocated(error)) return
    keff = provider%k_eff(1, C3D_HORIZONTAL, nrm)
    call check(error, is_close(keff, 10.0_DP / 3.0_DP), &
               'harmonic k_eff: '//to_string(keff))
    if (allocated(error)) return
    npf%iavgkeff = 1
    keff = provider%k_eff(1, C3D_HORIZONTAL, nrm)
    call check(error, is_close(keff, proj), &
               'arithmetic k_eff: '//to_string(keff))

    deallocate (provider)
  end subroutine test_npf_conductivity

  !> @brief A package gets the GWF cell properties back from its pointer
  !<
  subroutine test_gwf_cellprops(error)
    type(error_type), allocatable, intent(out) :: error
    type(GwfCellPropertiesType), pointer :: cellprops, found
    class(ModelCellPropertiesType), pointer :: base

    allocate (cellprops)
    base => cellprops
    found => gwf_cellprops(base)
    call check(error, associated(found, cellprops))
    if (allocated(error)) return
    call check(error,.not. (associated(found%storage) .or. &
                            associated(found%conductivity)))
    call cellprops%destroy()
    deallocate (cellprops)
  end subroutine test_gwf_cellprops

end module TestConductivityProvider
