!> @brief Abstract provider of the water stored in a cell
!!
!! Lets packages obtain storage volumes without depending on the storage
!! package that owns the data.
!<
module StorageProviderModule
  use KindModule, only: DP, I4B
  implicit none
  private
  public :: StorageProviderType

  type, abstract :: StorageProviderType
  contains
    procedure(stored_volume_if), deferred :: stored_volume
  end type StorageProviderType

  abstract interface
    !> @brief Water held in cell n at head h, relative to an empty cell
    !<
    function stored_volume_if(this, n, h) result(vol)
      import :: StorageProviderType, DP, I4B
      class(StorageProviderType), intent(in) :: this
      integer(I4B), intent(in) :: n !< reduced node number
      real(DP), intent(in) :: h !< head
      real(DP) :: vol !< stored volume
    end function stored_volume_if
  end interface

end module StorageProviderModule
