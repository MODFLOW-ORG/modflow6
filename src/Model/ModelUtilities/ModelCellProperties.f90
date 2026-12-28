!> @brief Cell properties a model makes available to its packages
!!
!! A model owns one object of a type that extends ModelCellPropertiesType
!! and gives packages a pointer to it, so that a package can use cell
!! properties such as stored volume or conductivity without depending on
!! the package that owns the data. This base type is model-agnostic, so a
!! package base type such as BndType can hold the pointer for any model;
!! each model extends it with the properties it offers.
!<
module ModelCellPropertiesModule
  implicit none
  private
  public :: ModelCellPropertiesType

  type, abstract :: ModelCellPropertiesType
  contains
    procedure(destroy_if), deferred :: destroy !< free what the model created
  end type ModelCellPropertiesType

  abstract interface
    subroutine destroy_if(this)
      import :: ModelCellPropertiesType
      class(ModelCellPropertiesType), intent(inout) :: this
    end subroutine destroy_if
  end interface

end module ModelCellPropertiesModule
