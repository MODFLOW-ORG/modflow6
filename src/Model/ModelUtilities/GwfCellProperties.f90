!> @brief Cell properties a GWF model makes available to its packages
!!
!! The model creates one GwfCellPropertiesType and fills its slots when it
!! is created, and hands packages a pointer to it. The providers in the
!! slots read the data of the packages that own it when they are asked, so
!! a package can hold the pointer from the start and use a property once
!! the owning package has read its input. A slot that is null means the
!! model does not offer that property: storage in a model without STO.
!!
!! This module depends only on the abstract providers, so any package can
!! use it; the model fills the slots with the concrete ones.
!<
module GwfCellPropertiesModule
  use SimModule, only: store_error
  use ModelCellPropertiesModule, only: ModelCellPropertiesType
  use StorageProviderModule, only: StorageProviderType
  use ConductivityProviderModule, only: ConductivityProviderType
  implicit none
  private
  public :: GwfCellPropertiesType
  public :: gwf_cellprops

  type, extends(ModelCellPropertiesType) :: GwfCellPropertiesType
    class(StorageProviderType), pointer :: storage => null() !< stored volume; null without STO
    class(ConductivityProviderType), pointer :: conductivity => null() !< conductivity and half-cell conductances
  contains
    procedure :: destroy
  end type GwfCellPropertiesType

contains

  !> @brief Free the providers in the slots
  !<
  subroutine destroy(this)
    class(GwfCellPropertiesType), intent(inout) :: this

    if (associated(this%storage)) deallocate (this%storage)
    if (associated(this%conductivity)) deallocate (this%conductivity)
  end subroutine destroy

  !> @brief The GWF cell properties behind a model-agnostic pointer
  !!
  !! For a GWF package to call once, for instance in its _ar routine.
  !<
  function gwf_cellprops(base) result(cellprops)
    class(ModelCellPropertiesType), pointer, intent(in) :: base !< pointer held by the package
    type(GwfCellPropertiesType), pointer :: cellprops !< GWF cell properties

    cellprops => null()
    if (.not. associated(base)) then
      call store_error('Programming error: the package has no cell &
                       &properties.', terminate=.true.)
    end if
    select type (base)
    type is (GwfCellPropertiesType)
      cellprops => base
    class default
      call store_error('Programming error: the cell properties are not &
                       &those of a GWF model.', terminate=.true.)
    end select
  end function gwf_cellprops

end module GwfCellPropertiesModule
