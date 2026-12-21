!> @brief Cell properties a GWF model makes available to its packages
!!
!! The model allocates one GwfCellPropertiesType when it is created, hands
!! packages a pointer to it, and fills its slots in gwf_ar once the packages
!! that own the data are ready. A package reads a slot when it uses it, not
!! when it receives the pointer, so the order of the _ar calls does not
!! matter. A slot that stays null means the model does not offer that
!! property, for instance storage in a model without STO.
!<
module GwfCellPropertiesModule
  use KindModule, only: I4B
  use SimModule, only: store_error
  use ModelCellPropertiesModule, only: ModelCellPropertiesType
  use StorageProviderModule, only: StorageProviderType
  use ConductivityProviderModule, only: ConductivityProviderType
  use FlowReductionInterfaceModule, only: FlowReductionType
  use GwfNpfModule, only: GwfNpfType
  use GwfStoModule, only: GwfStoType
  implicit none
  private
  public :: GwfCellPropertiesType
  public :: gwf_cellprops

  type, extends(ModelCellPropertiesType) :: GwfCellPropertiesType
    class(StorageProviderType), pointer :: storage => null() !< stored volume; null without STO
    class(ConductivityProviderType), pointer :: conductivity => null() !< conductivity and half-cell conductances
    class(FlowReductionType), pointer :: flow_reduction => null() !< flow-reduction factor; null unless a formulation supplies it
  contains
    procedure :: build
    procedure :: destroy
  end type GwfCellPropertiesType

contains

  !> @brief Fill the slots from the packages that own the data
  !<
  subroutine build(this, npf, sto, insto)
    use StoStorageProviderModule, only: create_sto_storage_provider
    use NpfConductivityProviderModule, only: create_npf_conductivity_provider
    class(GwfCellPropertiesType), intent(inout) :: this
    type(GwfNpfType), pointer, intent(in) :: npf !< flow package
    type(GwfStoType), pointer, intent(in) :: sto !< storage package
    integer(I4B), intent(in) :: insto !< STO is active if > 0

    call create_npf_conductivity_provider(this%conductivity, npf)
    if (insto > 0) call create_sto_storage_provider(this%storage, sto)
  end subroutine build

  !> @brief Free the adapters created by build
  !<
  subroutine destroy(this)
    class(GwfCellPropertiesType), intent(inout) :: this

    if (associated(this%storage)) deallocate (this%storage)
    if (associated(this%conductivity)) deallocate (this%conductivity)
    nullify (this%flow_reduction)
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
