!> @brief Exchange between models that are solved in different solutions
!!
!! A sequential exchange passes data from a model in one solution (the
!! provider) to a model in a solution that is solved later (the receiver),
!! for example the flows of a GWF model to a GWT model. It adds no terms to
!! a matrix, which is what sets it apart from a NumericalExchangeType.
!!
!! The solutions call exg_transfer at the start of their prepare step,
!! before anything else, so the data is in place before their models and
!! exchanges are advanced and before the data is synchronized.
!<
module SequentialExchangeModule

  use KindModule, only: I4B, LGP
  use ListModule, only: ListType
  use BaseModelModule, only: BaseModelType
  use BaseExchangeModule, only: BaseExchangeType

  implicit none

  private
  public :: SequentialExchangeType, &
            AddSequentialExchangeToList, &
            GetSequentialExchangeFromList

  type, abstract, extends(BaseExchangeType) :: SequentialExchangeType
    class(BaseModelType), pointer :: provider => null() !< the model that provides the data
    class(BaseModelType), pointer :: receiver => null() !< the model that receives the data
  contains
    procedure :: set_models
    procedure :: check_solution_order
    procedure :: connects_model => sqx_connects_model
    procedure :: exg_transfer
  end type SequentialExchangeType

contains

  !> @brief Set the provider and receiver from their model ids
  !!
  !! A sequential exchange is only created when both models are on this
  !! process (see exchanges_create in SimulationCreate).
  !<
  subroutine set_models(this, provider_id, receiver_id)
    use ListsModule, only: basemodellist
    use BaseModelModule, only: GetBaseModelFromList
    use SimVariablesModule, only: model_loc_idx
    use ErrorUtilModule, only: pstop
    class(SequentialExchangeType) :: this !< this exchange
    integer(I4B), intent(in) :: provider_id !< id of the providing model
    integer(I4B), intent(in) :: receiver_id !< id of the receiving model
    ! local
    integer(I4B) :: idx

    if (model_loc_idx(provider_id) < 1 .or. model_loc_idx(receiver_id) < 1) then
      call pstop(1, 'Program error: sequential exchange '//trim(this%name)// &
                 ' created for a model that is not on this process')
    end if

    idx = model_loc_idx(provider_id)
    this%provider => GetBaseModelFromList(basemodellist, idx)
    idx = model_loc_idx(receiver_id)
    this%receiver => GetBaseModelFromList(basemodellist, idx)
  end subroutine set_models

  !> @brief Stop when the provider is not solved before the receiver
  !!
  !! The provider's solution must be a different one, listed in mfsim.nam
  !! before the receiver's solution.
  !<
  subroutine check_solution_order(this)
    use SimModule, only: store_error
    use SimVariablesModule, only: errmsg
    class(SequentialExchangeType) :: this !< this exchange

    if (this%provider%idsoln >= this%receiver%idsoln) then
      write (errmsg, '(7a)') 'Problem with exchange ', trim(this%name), &
        '. Model ', trim(this%provider%name), &
        ' must be solved in a different solution than model ', &
        trim(this%receiver%name), &
        ', and that solution must be listed first in mfsim.nam.'
      call store_error(errmsg, terminate=.true.)
    end if
  end subroutine check_solution_order

  !> @brief Return true for the models in solutions this exchange passes
  !! data into
  !!
  !! This is the receiver. A subtype that also passes data back to the
  !! provider overrides this.
  !<
  function sqx_connects_model(this, model) result(is_connected)
    class(SequentialExchangeType) :: this !< this exchange
    class(BaseModelType), pointer, intent(in) :: model !< the model to check
    logical(LGP) :: is_connected !< true when data is passed into its solution

    is_connected = associated(model, this%receiver)
  end function sqx_connects_model

  !> @brief Pass the data needed by the models of solution isln
  !!
  !! Called at the start of each prepare step of that solution, so more
  !! than once per time step with Picard iterations or ATS retries. It must
  !! give the same result each time. The default passes nothing.
  !<
  subroutine exg_transfer(this, isln)
    class(SequentialExchangeType) :: this !< this exchange
    integer(I4B), intent(in) :: isln !< id of the solution that is prepared
  end subroutine exg_transfer

  !> @brief Add a sequential exchange to a list
  !<
  subroutine AddSequentialExchangeToList(list, exchange)
    type(ListType), intent(inout) :: list !< the list
    class(SequentialExchangeType), pointer, intent(in) :: exchange !< the exchange
    ! local
    class(*), pointer :: obj

    obj => exchange
    call list%Add(obj)
  end subroutine AddSequentialExchangeToList

  !> @brief Get a sequential exchange from a list
  !!
  !! Returns null when the item is not a sequential exchange.
  !<
  function GetSequentialExchangeFromList(list, idx) result(res)
    type(ListType), intent(inout) :: list !< the list
    integer(I4B), intent(in) :: idx !< the index in the list
    class(SequentialExchangeType), pointer :: res !< the exchange
    ! local
    class(*), pointer :: obj

    res => null()
    obj => list%GetItem(idx)
    if (.not. associated(obj)) return
    select type (obj)
    class is (SequentialExchangeType)
      res => obj
    end select
  end function GetSequentialExchangeFromList

end module SequentialExchangeModule
