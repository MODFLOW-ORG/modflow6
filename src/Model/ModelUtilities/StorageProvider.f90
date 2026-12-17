!> @brief Abstract provider of the releasable stored volume of a cell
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
    !> @brief Releasable stored volume (L3) in cell n at head h
    !!
    !! Relative to a formulation-specific reference, so only the difference
    !! between two heads is meaningful; it equals the storage budget.
    !<
    function stored_volume_if(this, n, h) result(vol)
      import :: StorageProviderType, DP, I4B
      class(StorageProviderType), intent(in) :: this
      integer(I4B), intent(in) :: n !< reduced node number
      real(DP), intent(in) :: h !< head
      real(DP) :: vol
    end function stored_volume_if
  end interface

end module StorageProviderModule
