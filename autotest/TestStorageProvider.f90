module TestStorageProvider
  use KindModule, only: I4B, DP, LGP
  use ConstantsModule, only: DZERO, DHALF, DONE
  use testdrive, only: check, error_type, new_unittest, to_string, &
                       unittest_type
  use MathUtilModule, only: is_close
  use MatrixBaseModule, only: MatrixBaseType
  use BudgetModule, only: BudgetType
  use GwfStoExtModule, only: GwfStoFormulationType, DEFAULT_STORAGE, &
                             SWI_STORAGE
  use BaseDisModule, only: DisBaseType
  use GwfStoModule, only: GwfStoType, DefaultStorageFormulationType
  use SmoothingModule, only: sQuadraticSaturation
  use StorageProviderModule, only: StorageProviderType
  use StoStorageProviderModule, only: create_sto_storage_provider
  implicit none
  private
  public :: collect_storageprovider

  !> @brief Storage formulation that returns a volume of scale * h + n
  !<
  type, extends(GwfStoFormulationType) :: MockStorageType
    real(DP) :: scale = DZERO
  contains
    procedure :: is_active => mock_is_active
    procedure :: fc => mock_fc
    procedure :: fn => mock_fn
    procedure :: cq => mock_cq
    procedure :: bd => mock_bd
    procedure :: save_flows => mock_save_flows
    procedure :: stored_volume => mock_stored_volume
  end type MockStorageType

contains

  subroutine collect_storageprovider(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)
    testsuite = [ &
                new_unittest("dispatch", test_dispatch), &
                new_unittest("default", test_default), &
                new_unittest("default_options", test_default_options) &
                ]
  end subroutine collect_storageprovider

  !> @brief Each cell's volume comes from the formulation that handles it,
  !! through STO and through the STO-backed provider
  !<
  subroutine test_dispatch(error)
    type(error_type), allocatable, intent(out) :: error
    type(GwfStoType), pointer :: sto
    type(MockStorageType), pointer :: default_form, swi_form
    class(GwfStoFormulationType), pointer :: form
    class(StorageProviderType), pointer :: provider
    real(DP), parameter :: H = 3.0_DP
    real(DP), dimension(2) :: expected
    real(DP) :: vol
    integer(I4B) :: n

    ! -- cell 1 is handled by the default formulation, cell 2 by SWI
    allocate (sto)
    allocate (sto%iformulation(2))
    sto%iformulation(1) = DEFAULT_STORAGE
    sto%iformulation(2) = SWI_STORAGE
    allocate (default_form)
    default_form%scale = 10.0_DP
    sto%default_form => default_form
    allocate (swi_form)
    swi_form%scale = 100.0_DP
    form => swi_form
    call sto%add_sto_formulation(form, SWI_STORAGE)
    call create_sto_storage_provider(provider, sto)
    expected(1) = 10.0_DP * H + 1.0_DP
    expected(2) = 100.0_DP * H + 2.0_DP

    do n = 1, 2
      vol = sto%stored_volume(n, H)
      call check(error, is_close(vol, expected(n)), &
                 'sto, cell '//to_string(n)//': '//to_string(vol))
      if (allocated(error)) exit
      vol = provider%stored_volume(n, H)
      call check(error, is_close(vol, expected(n)), &
                 'provider, cell '//to_string(n)//': '//to_string(vol))
      if (allocated(error)) exit
    end do

    deallocate (provider)
    deallocate (swi_form)
    deallocate (default_form)
    deallocate (sto%iformulation)
    deallocate (sto)
  end subroutine test_dispatch

  !> @brief The default formulation uses the cell geometry, saturation, and
  !! storage properties held by STO
  !<
  subroutine test_default(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: TOP = 10.0_DP
    real(DP), parameter :: BOT = 2.0_DP
    real(DP), parameter :: AREA = 100.0_DP
    real(DP), parameter :: SS = 1.0e-5_DP
    real(DP), parameter :: SY = 0.2_DP
    real(DP), parameter :: OMEGA = 1.0e-6_DP
    integer(I4B), parameter :: NCELL = 3
    type(GwfStoType), pointer :: sto
    type(DisBaseType), pointer :: dis
    type(DefaultStorageFormulationType), pointer :: default_form
    class(StorageProviderType), pointer :: provider
    real(DP), dimension(NCELL) :: h, expected
    real(DP) :: thk, sc1, sc2, sn, vol
    integer(I4B) :: n

    ! -- a confined cell, and convertible cells that are partially saturated
    !    and fully saturated
    allocate (sto)
    allocate (dis)
    sto%dis => dis
    allocate (dis%top(NCELL), dis%bot(NCELL), dis%area(NCELL))
    allocate (sto%iconvert(NCELL), sto%ss(NCELL), sto%sy(NCELL))
    allocate (sto%iformulation(NCELL))
    allocate (sto%istor_coef, sto%iorig_ss, sto%iconf_ss, sto%satomega)
    sto%istor_coef = 0
    sto%iorig_ss = 0
    sto%iconf_ss = 0
    sto%satomega = OMEGA
    do n = 1, NCELL
      dis%top(n) = TOP
      dis%bot(n) = BOT
      dis%area(n) = AREA
      sto%ss(n) = SS
      sto%sy(n) = SY
      sto%iconvert(n) = 1
      sto%iformulation(n) = DEFAULT_STORAGE
    end do
    sto%iconvert(1) = 0
    h(1) = 14.0_DP
    h(2) = 6.0_DP
    h(3) = 14.0_DP
    allocate (default_form)
    default_form%sto => sto
    sto%default_form => default_form
    call create_sto_storage_provider(provider, sto)

    thk = TOP - BOT
    sc1 = SS * thk * AREA
    sc2 = SY * AREA
    expected(1) = sc1 * (h(1) - DHALF * (TOP + BOT))
    sn = sQuadraticSaturation(TOP, BOT, h(2), OMEGA)
    expected(2) = sc1 * sn * (h(2) - (BOT + DHALF * thk * sn)) + sc2 * thk * sn
    expected(3) = sc1 * (h(3) - DHALF * (TOP + BOT)) + sc2 * thk

    do n = 1, NCELL
      vol = sto%stored_volume(n, h(n))
      call check(error, is_close(vol, expected(n)), &
                 'sto, cell '//to_string(n)//': '//to_string(vol)//' /= '// &
                 to_string(expected(n)))
      if (allocated(error)) exit
      vol = provider%stored_volume(n, h(n))
      call check(error, is_close(vol, expected(n)), &
                 'provider, cell '//to_string(n)//': '//to_string(vol))
      if (allocated(error)) exit
    end do

    deallocate (provider)
    deallocate (default_form)
    deallocate (sto%istor_coef, sto%iorig_ss, sto%iconf_ss, sto%satomega)
    deallocate (sto%iformulation, sto%iconvert, sto%ss, sto%sy)
    deallocate (dis%top, dis%bot, dis%area)
    deallocate (dis)
    deallocate (sto)
  end subroutine test_default

  !> @brief The default formulation applies the storage coefficient,
  !! original specific storage, and confined-only specific storage options,
  !! and holds no water in a convertible cell at or below its bottom
  !<
  subroutine test_default_options(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: TOP = 10.0_DP
    real(DP), parameter :: BOT = 2.0_DP
    real(DP), parameter :: AREA = 100.0_DP
    real(DP), parameter :: SS = 1.0e-5_DP
    real(DP), parameter :: SY = 0.2_DP
    real(DP), parameter :: OMEGA = 1.0e-6_DP
    integer(I4B), parameter :: NCELL = 5
    type(GwfStoType), pointer :: sto
    type(DisBaseType), pointer :: dis
    type(DefaultStorageFormulationType), pointer :: default_form
    class(StorageProviderType), pointer :: provider
    real(DP), dimension(NCELL) :: h
    real(DP) :: thk, sc1, sc2, sn, vol, expected
    integer(I4B) :: n, iopt
    character(len=40) :: label

    ! -- a confined cell, and convertible cells that are partially
    !    saturated, fully saturated, at the bottom, and below the bottom
    allocate (sto)
    allocate (dis)
    sto%dis => dis
    allocate (dis%top(NCELL), dis%bot(NCELL), dis%area(NCELL))
    allocate (sto%iconvert(NCELL), sto%ss(NCELL), sto%sy(NCELL))
    allocate (sto%iformulation(NCELL))
    allocate (sto%istor_coef, sto%iorig_ss, sto%iconf_ss, sto%satomega)
    sto%satomega = OMEGA
    do n = 1, NCELL
      dis%top(n) = TOP
      dis%bot(n) = BOT
      dis%area(n) = AREA
      sto%ss(n) = SS
      sto%sy(n) = SY
      sto%iconvert(n) = 1
      sto%iformulation(n) = DEFAULT_STORAGE
    end do
    sto%iconvert(1) = 0
    h(1) = 14.0_DP
    h(2) = 6.0_DP
    h(3) = 14.0_DP
    h(4) = BOT
    h(5) = 1.0_DP
    allocate (default_form)
    default_form%sto => sto
    sto%default_form => default_form
    call create_sto_storage_provider(provider, sto)
    thk = TOP - BOT
    sc2 = SY * AREA

    ! -- every combination of the three options
    do iopt = 0, 7
      sto%istor_coef = mod(iopt, 2)
      sto%iorig_ss = mod(iopt / 2, 2)
      sto%iconf_ss = mod(iopt / 4, 2)
      write (label, '(a,3(1x,i0))') 'istor_coef iorig_ss iconf_ss', &
        sto%istor_coef, sto%iorig_ss, sto%iconf_ss
      if (sto%istor_coef == 0) then
        sc1 = SS * thk * AREA
      else
        sc1 = SS * AREA
      end if
      do n = 1, NCELL
        if (sto%iconvert(n) == 0) then
          ! -- confined storage is measured from the middle, or the top
          if (sto%iconf_ss == 0) then
            expected = sc1 * (h(n) - DHALF * (TOP + BOT))
          else
            expected = sc1 * (h(n) - TOP)
          end if
        else
          sn = sQuadraticSaturation(TOP, BOT, h(n), OMEGA)
          if (sto%iorig_ss /= 0) then
            expected = sc1 * sn * h(n)
          else if (sto%iconf_ss /= 0) then
            expected = DZERO
            if (sn == DONE) expected = sc1 * (h(n) - TOP)
          else
            expected = sc1 * sn * (h(n) - (BOT + DHALF * thk * sn))
          end if
          expected = expected + sc2 * thk * sn
        end if
        vol = provider%stored_volume(n, h(n))
        call check(error, is_close(vol, expected), &
                   trim(label)//', cell '//to_string(n)//': '// &
                   to_string(vol)//' /= '//to_string(expected))
        if (allocated(error)) exit
      end do
      if (allocated(error)) exit
    end do

    deallocate (provider)
    deallocate (default_form)
    deallocate (sto%istor_coef, sto%iorig_ss, sto%iconf_ss, sto%satomega)
    deallocate (sto%iformulation, sto%iconvert, sto%ss, sto%sy)
    deallocate (dis%top, dis%bot, dis%area)
    deallocate (dis)
    deallocate (sto)
  end subroutine test_default_options

  function mock_is_active(this, n) result(is_active)
    class(MockStorageType), intent(inout) :: this
    integer(I4B), intent(in) :: n
    logical(LGP) :: is_active
    is_active = .true.
  end function mock_is_active

  subroutine mock_fc(this, kiter, matrix_sln, rhs, idxglo, h_old, h_new)
    class(MockStorageType), intent(inout) :: this
    integer(I4B), intent(in) :: kiter
    class(MatrixBaseType), pointer, intent(inout) :: matrix_sln
    real(DP), dimension(:), intent(inout) :: rhs
    integer(I4B), dimension(:), intent(in) :: idxglo
    real(DP), dimension(:), intent(in) :: h_old
    real(DP), dimension(:), intent(in) :: h_new
  end subroutine mock_fc

  subroutine mock_fn(this, kiter, matrix_sln, rhs, idxglo, h_old, h_new)
    class(MockStorageType), intent(inout) :: this
    integer(I4B), intent(in) :: kiter
    class(MatrixBaseType), pointer, intent(inout) :: matrix_sln
    real(DP), dimension(:), intent(inout) :: rhs
    integer(I4B), dimension(:), intent(in) :: idxglo
    real(DP), dimension(:), intent(in) :: h_old
    real(DP), dimension(:), intent(in) :: h_new
  end subroutine mock_fn

  subroutine mock_cq(this, flowja, h_new, h_old)
    class(MockStorageType), intent(inout) :: this
    real(DP), dimension(:), intent(inout) :: flowja
    real(DP), dimension(:), intent(in) :: h_new
    real(DP), dimension(:), intent(in) :: h_old
  end subroutine mock_cq

  subroutine mock_bd(this, isuppress_output, model_budget)
    class(MockStorageType), intent(inout) :: this
    integer(I4B), intent(in) :: isuppress_output
    type(BudgetType), intent(inout) :: model_budget
  end subroutine mock_bd

  subroutine mock_save_flows(this, iprint, ibinun)
    class(MockStorageType), intent(inout) :: this
    integer(I4B), intent(in) :: iprint
    integer(I4B), intent(in) :: ibinun
  end subroutine mock_save_flows

  function mock_stored_volume(this, n, h) result(vol)
    class(MockStorageType), intent(in) :: this
    integer(I4B), intent(in) :: n
    real(DP), intent(in) :: h
    real(DP) :: vol
    vol = this%scale * h + real(n, DP)
  end function mock_stored_volume

end module TestStorageProvider
