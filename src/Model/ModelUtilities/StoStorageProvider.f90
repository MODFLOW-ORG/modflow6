!> @brief STO-backed implementation of StorageProviderType
!!
!! Volumes are calculated by the storage formulation that handles each cell.
!<
module StoStorageProviderModule
  use KindModule, only: DP, I4B
  use StorageProviderModule, only: StorageProviderType
  use GwfStoModule, only: GwfStoType
  implicit none
  private
  public :: StoStorageProviderType
  public :: create_sto_storage_provider

  type, extends(StorageProviderType) :: StoStorageProviderType
    type(GwfStoType), pointer :: sto => null() !< storage package supplying the volumes
  contains
    procedure :: stored_volume => sto_stored_volume
  end type StoStorageProviderType

contains

  !> @brief Allocate an STO-backed provider and return it as the abstract type
  !<
  subroutine create_sto_storage_provider(provider, sto)
    class(StorageProviderType), pointer, intent(out) :: provider !< new provider
    type(GwfStoType), pointer, intent(in) :: sto !< storage package
    ! local
    type(StoStorageProviderType), pointer :: sto_provider

    allocate (sto_provider)
    sto_provider%sto => sto
    provider => sto_provider
  end subroutine create_sto_storage_provider

  !> @brief Releasable stored volume (L3) in cell n at head h, from STO
  !<
  function sto_stored_volume(this, n, h) result(vol)
    class(StoStorageProviderType), intent(in) :: this
    integer(I4B), intent(in) :: n !< reduced node number
    real(DP), intent(in) :: h !< head
    real(DP) :: vol !< stored volume

    vol = this%sto%stored_volume(n, h)
  end function sto_stored_volume

end module StoStorageProviderModule
