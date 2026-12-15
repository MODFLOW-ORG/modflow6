!> @brief PRT-PRT exchange module
module PrtPrtExchangeModule

  use KindModule, only: DP, I4B, LGP
  use ConstantsModule, only: LENPACKAGENAME, LINELENGTH, LENMEMPATH, &
                             LENMODELNAME, LENBOUNDNAME, LENAUXNAME, &
                             LENBUDTXT, TABCENTER, TABLEFT, &
                             DZERO, DONE, DEM6, DPIO180
  use ErrorUtilModule, only: pstop
  use ListsModule, only: basemodellist, baseexchangelist
  use SimModule, only: store_error, store_error_filename, count_errors
  use SimVariablesModule, only: errmsg
  use BaseExchangeModule, only: BaseExchangeType, AddBaseExchangeToList
  use BaseModelModule, only: BaseModelType, GetBaseModelFromList
  use PrtModule, only: PrtModelType
  use ParticleModule, only: ParticleType, create_particle, &
                            create_particle_store
  use ParticleEventModule, only: ParticleEventType
  use MemoryHelperModule, only: create_mem_path
  use ExgPrtprtInputModule, only: ExgPrtprtParamFoundType
  use BndModule, only: BndType, GetBndFromList
  use CharacterStringModule
  use TableModule, only: TableType, table_cr
  use ExplicitModelModule, only: ExplicitModelType
  use MemoryManagerModule, only: mem_allocate, mem_reallocate, mem_deallocate
  use BaseDisModule, only: DisBaseType
  use GeomUtilModule, only: FrameType, to_frame, from_frame
  use PrtFmiModule, only: IFLOWFACE_TOP, IFLOWFACE_BOTTOM
  use MethodModule, only: LEVEL_MODEL, LEVEL_FEATURE

  implicit none
  private

  public :: PrtPrtExchangeType
  public :: prtprt_cr, try_transfer_particle
  public :: GetPrtPrtExchangeFromList

  !> @brief Exchange that transfers particles between two PRT models.
  type, extends(BaseExchangeType) :: PrtPrtExchangeType
    character(len=LINELENGTH), pointer :: filename => null() !< name of the input file
    integer(I4B), pointer :: m1id => null() !< local index of model 1 in basemodellist
    integer(I4B), pointer :: m2id => null() !< local index of model 2 in basemodellist
    type(PrtModelType), pointer :: prtmodel1 => null() !< pointer to model 1
    type(PrtModelType), pointer :: prtmodel2 => null() !< pointer to model 2
    integer(I4B), pointer :: nexg => null() !< number of connected cell pairs
    integer(I4B), pointer :: naux => null() !< number of auxiliary variables
    character(len=LENBOUNDNAME), dimension(:), &
      pointer, contiguous :: boundname => null() !< boundnames
    character(len=LENAUXNAME), dimension(:), &
      pointer, contiguous :: auxname => null() !< vector of auxname
    type(CharacterStringType), dimension(:), pointer, &
      contiguous :: auxname_cst => null() !< copy of vector auxname that can be stored in memory manager
    real(DP), dimension(:, :), pointer, contiguous :: auxvar => null() !< array of auxiliary variable values
    integer(I4B), pointer :: iprpak => null() !< print input flag
    integer(I4B), pointer :: iprflow => null() !< print flag for cell by cell flows
    integer(I4B), pointer :: ipakcb => null() !< save flag for cell by cell flows
    integer(I4B), pointer :: inamedbound => null() !< flag to read boundnames
    integer(I4B), dimension(:), pointer, contiguous :: nodem1 => null() !< reduced node numbers in model 1
    integer(I4B), dimension(:), pointer, contiguous :: nodem2 => null() !< reduced node numbers in model 2
    character(len=LENMODELNAME) :: gwfmodelname1 = '' !< name of gwf model for prt model 1
    character(len=LENMODELNAME) :: gwfmodelname2 = '' !< name of gwf model for prt model 2
    real(DP), dimension(:), pointer, contiguous :: gwfsimvals => null() !< gwf flows for exchange
    real(DP), dimension(:), pointer, contiguous :: simvals => null() !< net particle mass rate into model 1
    real(DP), dimension(:), pointer, contiguous :: massin => null() !< particle mass into model 1 over the time step
    real(DP), dimension(:), pointer, contiguous :: massout => null() !< particle mass out of model 1 over the time step
    integer(I4B) :: iflows = 0 !< index of the flows for this exchange in model 1's FMI, if read from files
    integer(I4B), pointer :: iflowface1 => null() !< index in auxvar for cell face number in model 1
    integer(I4B), pointer :: iflowface2 => null() !< index in auxvar for cell face number in model 2
    type(TableType), pointer :: outputtab1 => null() !< flow table for model 1
    type(TableType), pointer :: outputtab2 => null() !< flow table for model 2
    class(PrtPrtExchangeType), pointer :: self => null() !< pointer to self (for event subscriptions)
  contains
    procedure :: exg_df
    procedure :: exg_ar
    procedure :: exg_da
    procedure :: exg_ad
    procedure :: exg_cq => prt_prt_cq
    procedure :: exg_bd => prt_prt_bd
    procedure :: exg_ot => prt_prt_ot
    procedure, private :: prt_prt_ot_model
    procedure :: connects_model
    procedure, private :: set_model_pointers
    procedure, private :: allocate_scalars
    procedure, private :: allocate_arrays
    procedure, private :: source_options
    procedure, private :: source_dimensions
    procedure, private :: source_data
    procedure, private :: noder
    procedure, private :: get_exchange_faces
    procedure, private :: check_faces
    procedure, private :: use_fmi_flows
    procedure, private :: transfer_particle
  end type PrtPrtExchangeType

contains

  !> @brief Create a new PRT-PRT exchange and register it.
  subroutine prtprt_cr(filename, name, id, m1_id, m2_id, input_mempath)
    ! modules
    use SimVariablesModule, only: model_loc_idx
    ! dummy
    character(len=*), intent(in) :: filename !< exchange input file
    character(len=*), intent(in) :: name !< exchange name
    integer(I4B), intent(in) :: id !< exchange id
    integer(I4B), intent(in) :: m1_id !< global model 1 id
    integer(I4B), intent(in) :: m2_id !< global model 2 id
    character(len=*), intent(in) :: input_mempath !< IDM memory path for this exchange
    ! local
    class(BaseExchangeType), pointer :: baseexchange => null()
    type(PrtPrtExchangeType), pointer :: exchange => null()

    allocate (exchange)
    baseexchange => exchange
    call AddBaseExchangeToList(baseexchangelist, baseexchange)

    exchange%id = id
    exchange%name = name
    exchange%memoryPath = create_mem_path(exchange%name)
    exchange%input_mempath = input_mempath
    ! store a self-pointer for use in event subscriptions
    exchange%self => exchange

    ! allocate scalars and set defaults
    call exchange%allocate_scalars()
    exchange%filename = filename
    exchange%typename = 'PRT-PRT'

    ! NB: convert global model id to local index in basemodellist
    exchange%m1id = model_loc_idx(m1_id)
    exchange%m2id = model_loc_idx(m2_id)

    ! set model pointers
    call exchange%set_model_pointers()
  end subroutine prtprt_cr

  !> @brief Whether either of the models is connected by this exchange.
  logical function connects_model(this, model)
    class(PrtPrtExchangeType) :: this
    class(BaseModelType), pointer, intent(in) :: model

    select type (model)
    class is (PrtModelType)
      connects_model = (associated(this%prtmodel1, model) .or. &
                        associated(this%prtmodel2, model))
    end select
  end function connects_model

  !> @brief Define phase: store model pointers.
  subroutine exg_df(this)
    class(PrtPrtExchangeType) :: this
    ! local
    integer(I4B) :: iout
    class(*), pointer :: p

    if (associated(this%prtmodel1, this%prtmodel2)) then
      write (errmsg, '(5a)') 'PRT-PRT exchange ', trim(this%name), &
        ' connects PRT model ', trim(this%prtmodel1%name), &
        ' to itself, but periodic exchanges are not supported.'
      call store_error(errmsg)
      call store_error_filename(this%filename)
    end if

    ! a solution only repeats tracking for its own models, so a particle
    ! passed to a model in another solution might not be tracked
    if (this%prtmodel1%idsoln /= this%prtmodel2%idsoln) then
      write (errmsg, '(7a)') 'PRT-PRT exchange ', trim(this%name), &
        ' connects models in different solutions. PRT models ', &
        trim(this%prtmodel1%name), ' and ', trim(this%prtmodel2%name), &
        ' must be in the same solution.'
      call store_error(errmsg)
      call store_error_filename(this%filename)
    end if

    iout = this%prtmodel1%iout
    call this%source_options(iout)
    call this%source_dimensions(iout)
    call this%allocate_arrays()
    call this%source_data(iout)
    !
    ! -- Validate that IFLOWFACE1 and IFLOWFACE2 are present
    if (this%iflowface1 == 0) then
      write (errmsg, '(3a)') 'PRT-PRT exchange ', trim(this%name), &
        ' requires IFLOWFACE1 as an auxiliary variable.'
      call store_error(errmsg)
    end if
    if (this%iflowface2 == 0) then
      write (errmsg, '(3a)') 'PRT-PRT exchange ', trim(this%name), &
        ' requires IFLOWFACE2 as an auxiliary variable.'
      call store_error(errmsg)
    end if
    if (count_errors() > 0) then
      call store_error_filename(this%filename)
    end if
    !
    p => this%self ! self-pointer. can't point directly to `this`
    call this%prtmodel1%handlers%subscribe(try_transfer_particle, p)
    call this%prtmodel2%handlers%subscribe(try_transfer_particle, p)
  end subroutine exg_df

  !> @brief Allocate and read: load the connected-cell list from IDM.
  subroutine exg_ar(this)
    class(PrtPrtExchangeType) :: this

    call this%check_faces()
    if (this%prtmodel1%fmi%flows_from_file .or. &
        this%prtmodel2%fmi%flows_from_file) call this%use_fmi_flows()
  end subroutine exg_ar

  !> @brief Find the flows across this exchange in the models' FMI packages.
  !!
  !! Each model's budget file has the flows. Model 1's are used, as they
  !! are positive into model 1 like those of a GWF-GWF exchange.
  !<
  subroutine use_fmi_flows(this)
    class(PrtPrtExchangeType) :: this
    ! local
    integer(I4B), dimension(this%nexg) :: nodeu1, nodeu2
    integer(I4B) :: iexg
    ! formats
    character(len=*), parameter :: fmtmixed = &
      "('PRT-PRT exchange ', a, ' requires flows for both models from &
      &files, or for both from GWF models in the same simulation.')"

    if (.not. (this%prtmodel1%fmi%flows_from_file .and. &
               this%prtmodel2%fmi%flows_from_file)) then
      write (errmsg, fmtmixed) trim(this%name)
      call store_error(errmsg)
      call store_error_filename(this%filename)
    end if

    do iexg = 1, this%nexg
      nodeu1(iexg) = this%prtmodel1%dis%get_nodeuser(this%nodem1(iexg))
      nodeu2(iexg) = this%prtmodel2%dis%get_nodeuser(this%nodem2(iexg))
    end do

    this%iflows = this%prtmodel1%fmi%use_interface_flows( &
                  this%gwfmodelname2, nodeu1, nodeu2)
    if (this%iflows == 0) &
      call flows_not_found(this%prtmodel1%name, this%gwfmodelname2)
    if (this%prtmodel2%fmi%use_interface_flows( &
        this%gwfmodelname1, nodeu2, nodeu1) == 0) &
      call flows_not_found(this%prtmodel2%name, this%gwfmodelname1)
    if (count_errors() > 0) call store_error_filename(this%filename)

    call mem_allocate(this%gwfsimvals, this%nexg, 'GWFSIMVALS', this%memoryPath)

  contains

    subroutine flows_not_found(prtname, gwfname)
      character(len=*), intent(in) :: prtname !< name of the PRT model
      character(len=*), intent(in) :: gwfname !< name of the neighboring GWF model
      character(len=*), parameter :: fmtnotfound = &
        "('PRT-PRT exchange ', a, ': the GWF budget file read by PRT model ', &
        &a, ' has no flows to or from GWF model ', a, ' for the connections &
        &of this exchange. SAVE_FLOWS must be set in the GWF-GWF exchange, &
        &and the connections must be the same and in the same order.')"

      write (errmsg, fmtnotfound) trim(this%name), trim(prtname), trim(gwfname)
      call store_error(errmsg)
    end subroutine flows_not_found

  end subroutine use_fmi_flows

  !> @brief Deallocate memory.
  subroutine exg_da(this)
    class(PrtPrtExchangeType) :: this

    call mem_deallocate(this%m1id)
    call mem_deallocate(this%m2id)
    call mem_deallocate(this%nexg)
    call mem_deallocate(this%naux)
    call mem_deallocate(this%auxname, 'AUXNAME', this%memoryPath)
    call mem_deallocate(this%auxname_cst, 'AUXNAME_CST', this%memoryPath)
    call mem_deallocate(this%iprpak)
    call mem_deallocate(this%iprflow)
    call mem_deallocate(this%ipakcb)
    call mem_deallocate(this%inamedbound)
    call mem_deallocate(this%iflowface1)
    call mem_deallocate(this%iflowface2)
    if (associated(this%nodem1)) then
      call mem_deallocate(this%nodem1, 'NODEM1', this%memoryPath)
    end if
    if (associated(this%nodem2)) then
      call mem_deallocate(this%nodem2, 'NODEM2', this%memoryPath)
    end if
    if (associated(this%outputtab1)) then
      call this%outputtab1%table_da()
      deallocate (this%outputtab1)
    end if
    if (associated(this%outputtab2)) then
      call this%outputtab2%table_da()
      deallocate (this%outputtab2)
    end if
    if (associated(this%simvals)) then
      call mem_deallocate(this%simvals, 'SIMVALS', this%memoryPath)
    end if
    if (associated(this%massin)) then
      call mem_deallocate(this%massin, 'MASSIN', this%memoryPath)
    end if
    if (associated(this%massout)) then
      call mem_deallocate(this%massout, 'MASSOUT', this%memoryPath)
    end if
    if (associated(this%auxvar)) then
      call mem_deallocate(this%auxvar, 'AUXVAR', this%memoryPath)
    end if
    if (associated(this%boundname)) then
      deallocate (this%boundname)
    end if
    if (associated(this%gwfsimvals)) then
      call mem_deallocate(this%gwfsimvals, 'GWFSIMVALS', this%memoryPath)
    end if
  end subroutine exg_da

  !> @brief Inject exchange boundary flows into FMI. Flows are
  !! consolidated, so that a coarse cell connected to multiple
  !! refined cells in another model will have as boundary flow
  !! the sum of flows associated with the cells connected to it.
  !!
  !! The GWF-GWF simulated flow is positive into model 1, and FMI
  !! boundary flows are positive into the cell.
  !<
  subroutine exg_ad(this)
    class(PrtPrtExchangeType) :: this
    integer(I4B) :: iexg, ic1, ic2, if1, if2
    real(DP) :: q
    ! formats
    character(len=*), parameter :: fmtnoflows = &
      "('PRT-PRT exchange ', a, ' has no matching GWF-GWF exchange between &
      &GWF models ', a, ' and ', a, '. The GWF-GWF exchange must have the &
      &same connections in the same order, and both GWF models must be &
      &coupled to the PRT models by GWF-PRT exchanges.')"

    ! GWF-PRT exchanges link the flows
    if (.not. associated(this%gwfsimvals)) then
      write (errmsg, fmtnoflows) trim(this%name), &
        trim(this%gwfmodelname1), trim(this%gwfmodelname2)
      call store_error(errmsg)
      call store_error_filename(this%filename)
    end if

    if (this%iflows > 0) this%gwfsimvals(:) = &
      this%prtmodel1%fmi%interfaceflows(this%iflows)%flows

    do iexg = 1, this%nexg
      this%massin(iexg) = DZERO
      this%massout(iexg) = DZERO
      ic1 = this%nodem1(iexg)
      ic2 = this%nodem2(iexg)
      q = this%gwfsimvals(iexg)
      call this%get_exchange_faces(iexg, if1, if2)
      if1 = this%prtmodel1%fmi%iflowface_to_icellface(if1)
      if2 = this%prtmodel2%fmi%iflowface_to_icellface(if2)
      call this%prtmodel1%fmi%add_boundary_flow(ic1, if1, q)
      call this%prtmodel2%fmi%add_boundary_flow(ic2, if2, -q)
    end do
  end subroutine

  !> @brief Convert the particle mass that crossed each connection to a
  !! rate and add it to the models' flow residuals.
  subroutine prt_prt_cq(this, icnvg, isuppress_output, isolnid)
    use TdisModule, only: delt
    class(PrtPrtExchangeType) :: this
    integer(I4B), intent(inout) :: icnvg
    integer(I4B), intent(in) :: isuppress_output
    integer(I4B), intent(in) :: isolnid
    ! local
    integer(I4B) :: iexg, idiag

    do iexg = 1, this%nexg
      this%simvals(iexg) = (this%massin(iexg) - this%massout(iexg)) / delt
      idiag = this%prtmodel1%dis%con%ia(this%nodem1(iexg))
      this%prtmodel1%flowja(idiag) = &
        this%prtmodel1%flowja(idiag) + this%simvals(iexg)
      idiag = this%prtmodel2%dis%con%ia(this%nodem2(iexg))
      this%prtmodel2%flowja(idiag) = &
        this%prtmodel2%flowja(idiag) - this%simvals(iexg)
    end do
  end subroutine prt_prt_cq

  !> @brief Add the exchange's particle mass rates to the model budgets.
  !! Mass that crosses a connection in opposite directions does not cancel.
  subroutine prt_prt_bd(this, icnvg, isuppress_output, isolnid)
    use TdisModule, only: delt
    class(PrtPrtExchangeType) :: this
    integer(I4B), intent(inout) :: icnvg
    integer(I4B), intent(in) :: isuppress_output
    integer(I4B), intent(in) :: isolnid
    ! local
    character(len=LENBUDTXT), dimension(1) :: budtxt
    real(DP), dimension(2, 1) :: budterm
    real(DP) :: ratin, ratout

    budtxt(1) = '    FLOW-JA-FACE'
    ratin = sum(this%massin) / delt
    ratout = sum(this%massout) / delt
    budterm(:, 1) = [ratin, ratout]
    call this%prtmodel1%model_bdentry(budterm, budtxt, this%name)
    budterm(:, 1) = [ratout, ratin]
    call this%prtmodel2%model_bdentry(budterm, budtxt, this%name)
  end subroutine prt_prt_bd

  !> @brief Save and print flows.
  subroutine prt_prt_ot(this)
    class(PrtPrtExchangeType) :: this

    call this%prt_prt_ot_model(this%prtmodel1, this%prtmodel2, this%nodem1, &
                               this%nodem2, this%simvals, this%outputtab1)
    call this%prt_prt_ot_model(this%prtmodel2, this%prtmodel1, this%nodem2, &
                               this%nodem1, -this%simvals, this%outputtab2)
  end subroutine prt_prt_ot

  !> @brief Save and print one model's flows, if its output control
  !! saves the budget this time step.
  subroutine prt_prt_ot_model(this, model, nbrmodel, nodes, nbrnodes, rates, tab)
    use TdisModule, only: kstp, kper
    class(PrtPrtExchangeType) :: this
    type(PrtModelType), pointer, intent(in) :: model !< model to write flows for
    type(PrtModelType), pointer, intent(in) :: nbrmodel !< the other model
    integer(I4B), intent(in) :: nodes(:) !< the model's exchange cells
    integer(I4B), intent(in) :: nbrnodes(:) !< the other model's exchange cells
    real(DP), intent(in) :: rates(:) !< rates, positive into the model
    type(TableType), pointer, intent(in) :: tab !< flow table
    ! local
    integer(I4B) :: iexg, ibinun
    character(len=20) :: nodestr
    character(len=LENBOUNDNAME) :: bname

    if (.not. model%oc%oc_save('BUDGET')) return

    ibinun = 0
    if (this%ipakcb /= 0) ibinun = model%oc%oc_save_unit('BUDGET')
    if (ibinun /= 0) then
      call model%dis%record_srcdst_list_header('    FLOW-JA-FACE', &
                                               model%name, this%name, &
                                               nbrmodel%name, this%name, &
                                               this%naux, this%auxname, &
                                               ibinun, this%nexg, model%iout)
      do iexg = 1, this%nexg
        call model%dis%record_mf6_list_entry( &
          ibinun, &
          model%dis%get_nodeuser(nodes(iexg)), &
          nbrmodel%dis%get_nodeuser(nbrnodes(iexg)), &
          rates(iexg), this%naux, this%auxvar(:, iexg), &
          .false., .false.)
      end do
    end if

    if (this%iprflow /= 0) then
      call tab%set_title('EXG '//this%name)
      call tab%set_kstpkper(kstp, kper)
      bname = ''
      do iexg = 1, this%nexg
        call model%dis%noder_to_string(nodes(iexg), nodestr)
        if (this%inamedbound == 1) bname = this%boundname(iexg)
        call tab%print_list_entry(iexg, trim(adjustl(nodestr)), &
                                  rates(iexg), bname)
      end do
    end if
  end subroutine prt_prt_ot_model

  !> @brief Create a table of flows in a model's list file.
  subroutine create_outputtab(this, tab, iout)
    class(PrtPrtExchangeType) :: this
    type(TableType), pointer, intent(inout) :: tab
    integer(I4B), intent(in) :: iout !< list file unit
    ! local
    character(len=LINELENGTH) :: text
    integer(I4B) :: ntabcol

    ntabcol = 3
    if (this%inamedbound == 1) ntabcol = 4
    call table_cr(tab, this%name, '    ')
    call tab%table_df(this%nexg, ntabcol, iout, transient=.true.)
    text = 'NUMBER'
    call tab%initialize_column(text, 10, alignment=TABCENTER)
    text = 'CELLID'
    call tab%initialize_column(text, 20, alignment=TABLEFT)
    text = 'RATE'
    call tab%initialize_column(text, 15, alignment=TABCENTER)
    if (this%inamedbound == 1) then
      text = 'NAME'
      call tab%initialize_column(text, 20, alignment=TABLEFT)
    end if
  end subroutine create_outputtab

  subroutine get_exchange_faces(this, iexg, if1, if2)
    class(PrtPrtExchangeType) :: this
    integer(I4B), intent(in) :: iexg !< exchange connection index
    integer(I4B), intent(out) :: if1, if2 !< face numbers
    !
    ! -- Get face numbers from auxiliary variables
    if1 = nint(this%auxvar(this%iflowface1, iexg))
    if2 = nint(this%auxvar(this%iflowface2, iexg))
  end subroutine

  subroutine set_model_pointers(this)
    class(PrtPrtExchangeType) :: this
    class(BaseModelType), pointer :: mb => null()

    mb => GetBaseModelFromList(basemodellist, this%m1id)
    select type (mb)
    type is (PrtModelType)
      this%prtmodel1 => mb
    end select

    mb => GetBaseModelFromList(basemodellist, this%m2id)
    select type (mb)
    type is (PrtModelType)
      this%prtmodel2 => mb
    end select

    if (.not. associated(this%prtmodel1)) then
      write (errmsg, '(3a)') 'Problem with PRT-PRT exchange ', &
        trim(this%name), ': model 1 is not a PRT model.'
      call store_error(errmsg, terminate=.true.)
    end if
    if (.not. associated(this%prtmodel2)) then
      write (errmsg, '(3a)') 'Problem with PRT-PRT exchange ', &
        trim(this%name), ': model 2 is not a PRT model.'
      call store_error(errmsg, terminate=.true.)
    end if
  end subroutine set_model_pointers

  subroutine allocate_scalars(this)
    use MemoryManagerModule, only: mem_allocate
    class(PrtPrtExchangeType) :: this

    allocate (this%filename)
    this%filename = ''

    call mem_allocate(this%m1id, 'M1ID', this%memoryPath)
    call mem_allocate(this%m2id, 'M2ID', this%memoryPath)
    call mem_allocate(this%nexg, 'NEXG', this%memoryPath)
    call mem_allocate(this%naux, 'NAUX', this%memoryPath)
    call mem_allocate(this%iprpak, 'IPRPAK', this%memoryPath)
    call mem_allocate(this%iprflow, 'IPRFLOW', this%memoryPath)
    call mem_allocate(this%ipakcb, 'IPAKCB', this%memoryPath)
    call mem_allocate(this%inamedbound, 'INAMEDBOUND', this%memoryPath)
    call mem_allocate(this%auxname, LENAUXNAME, 0, &
                      'AUXNAME', this%memoryPath)
    call mem_allocate(this%auxname_cst, LENAUXNAME, 0, &
                      'AUXNAME_CST', this%memoryPath)
    call mem_allocate(this%iflowface1, 'IFLOWFACE1', this%memoryPath)
    call mem_allocate(this%iflowface2, 'IFLOWFACE2', this%memoryPath)

    this%m1id = 0
    this%m2id = 0
    this%nexg = 0
    this%naux = 0
    this%iprpak = 0
    this%iprflow = 0
    this%ipakcb = 0
    this%inamedbound = 0
    this%iflowface1 = 0
    this%iflowface2 = 0
  end subroutine allocate_scalars

  subroutine allocate_arrays(this)
    use MemoryManagerModule, only: mem_allocate
    class(PrtPrtExchangeType) :: this

    call mem_allocate(this%nodem1, this%nexg, 'NODEM1', this%memoryPath)
    call mem_allocate(this%nodem2, this%nexg, 'NODEM2', this%memoryPath)
    call mem_allocate(this%simvals, this%nexg, 'SIMVALS', this%memoryPath)
    call mem_allocate(this%massin, this%nexg, 'MASSIN', this%memoryPath)
    call mem_allocate(this%massout, this%nexg, 'MASSOUT', this%memoryPath)
    ! auxname array is allocated while parsing
    call mem_allocate(this%auxvar, this%naux, this%nexg, &
                      'AUXVAR', this%memoryPath)
    ! allocate boundname
    if (this%inamedbound == 1) then
      allocate (this%boundname(this%nexg))
    else
      allocate (this%boundname(1))
    end if
    this%boundname(:) = ''
    this%simvals(:) = DZERO
    this%massin(:) = DZERO
    this%massout(:) = DZERO

    if (this%iprflow /= 0) then
      call create_outputtab(this, this%outputtab1, this%prtmodel1%iout)
      call create_outputtab(this, this%outputtab2, this%prtmodel2%iout)
    end if
  end subroutine allocate_arrays

  !> @brief Read options from IDM.
  subroutine source_options(this, iout)
    use MemoryManagerExtModule, only: mem_set_value
    use ArrayHandlersModule, only: ifind
    class(PrtPrtExchangeType) :: this
    integer(I4B), intent(in) :: iout
    ! local
    type(ExgPrtprtParamFoundType) :: found
    logical(LGP) :: found_naux
    integer(I4B) :: n, ival

    call mem_set_value(this%gwfmodelname1, 'GWFMODELNAME1', this%input_mempath, &
                       found%gwfmodelname1)
    call mem_set_value(this%gwfmodelname2, 'GWFMODELNAME2', this%input_mempath, &
                       found%gwfmodelname2)
    call mem_set_value(this%naux, 'NAUX', this%input_mempath, found_naux)
    call mem_set_value(this%ipakcb, 'IPAKCB', this%input_mempath, found%ipakcb)
    call mem_set_value(this%iprpak, 'IPRPAK', this%input_mempath, found%iprpak)
    call mem_set_value(this%iprflow, 'IPRFLOW', this%input_mempath, found%iprflow)
    call mem_set_value(this%inamedbound, 'BOUNDNAMES', this%input_mempath, &
                       found%boundnames)

    ! reallocate aux arrays if aux variables provided
    if (found_naux .and. this%naux > 0) then
      call mem_reallocate(this%auxname, LENAUXNAME, this%naux, &
                          'AUXNAME', this%memoryPath)
      call mem_reallocate(this%auxname_cst, LENAUXNAME, this%naux, &
                          'AUXNAME_CST', this%memoryPath)
      call mem_set_value(this%auxname_cst, 'AUXILIARY', this%input_mempath, &
                         found%auxiliary)
      !
      do n = 1, this%naux
        this%auxname(n) = this%auxname_cst(n)
      end do
      !
      ! -- Look for IFLOWFACE1 and IFLOWFACE2 auxiliary variables
      ival = ifind(this%auxname, 'IFLOWFACE1')
      if (ival > 0) then
        this%iflowface1 = ival
      end if
      ival = ifind(this%auxname, 'IFLOWFACE2')
      if (ival > 0) then
        this%iflowface2 = ival
      end if
    end if

    if (.not. found%gwfmodelname1) then
      write (errmsg, '(3a)') 'PRT-PRT exchange ', trim(this%name), &
        ' requires that GWFMODELNAME1 be entered in the OPTIONS block.'
      call store_error(errmsg)
    end if
    if (.not. found%gwfmodelname2) then
      write (errmsg, '(3a)') 'PRT-PRT exchange ', trim(this%name), &
        ' requires that GWFMODELNAME2 be entered in the OPTIONS block.'
      call store_error(errmsg)
    end if

    if (found%ipakcb) then
      this%ipakcb = -1
      write (iout, '(4x,a)') &
        'EXCHANGE FLOWS WILL BE SAVED TO BINARY BUDGET FILES.'
    end if

    if (found%iprpak) then
      write (iout, '(4x,a)') &
        'THE LIST OF EXCHANGES WILL BE PRINTED.'
    end if

    if (found%iprflow) then
      write (iout, '(4x,a)') &
        'EXCHANGE FLOWS WILL BE PRINTED TO LIST FILES.'
    end if

    if (found%boundnames) then
      write (iout, '(4x,a)') 'EXCHANGE BOUNDARIES HAVE NAMES IN LAST COLUMN'
    end if
  end subroutine source_options

  !> @brief Read nexg from IDM.
  subroutine source_dimensions(this, iout)
    use MemoryManagerExtModule, only: mem_set_value
    class(PrtPrtExchangeType) :: this
    integer(I4B), intent(in) :: iout
    type(ExgPrtprtParamFoundType) :: found

    call mem_set_value(this%nexg, 'NEXG', this%input_mempath, found%nexg)

    if (.not. found%nexg) then
      write (errmsg, '(3a)') 'Required NEXG not found in exchange ', &
        trim(this%name), '.'
      call store_error(errmsg, terminate=.true.)
    end if
  end subroutine source_dimensions

  !> @brief Read cellidm1/cellidm2 from IDM and map to node numbers.
  subroutine source_data(this, iout)
    use MemoryManagerModule, only: mem_allocate, mem_setptr
    use GeomUtilModule, only: get_node
    class(PrtPrtExchangeType) :: this
    integer(I4B), intent(in) :: iout
    ! -- local
    integer(I4B), dimension(:, :), contiguous, pointer :: cellidm1 => null()
    integer(I4B), dimension(:, :), contiguous, pointer :: cellidm2 => null()
    integer(I4B) :: iexg, iaux
    real(DP), dimension(:, :), contiguous, pointer :: auxvar
    type(CharacterStringType), dimension(:), contiguous, pointer :: boundname
    character(len=20) :: cellstr1, cellstr2
    character(len=LENBOUNDNAME) :: bname
    character(len=LINELENGTH) :: fmtdata
    ! formats
    character(len=*), parameter :: fmtlabel = "(5x, 2a20, *(a16))"
    character(len=*), parameter :: fmtcell = "('(', *(i0, :, ','))"

    call mem_setptr(cellidm1, 'CELLIDM1', this%input_mempath)
    call mem_setptr(cellidm2, 'CELLIDM2', this%input_mempath)
    call mem_setptr(auxvar, 'AUXVAR', this%input_mempath)
    call mem_setptr(boundname, 'BOUNDNAME', this%input_mempath)

    write (iout, '(1x,a)') 'PROCESSING EXCHANGEDATA'
    if (this%iprpak /= 0) then
      write (fmtdata, '(a,i0,a)') '(5x, 2a20, ', max(this%naux, 1), &
        '(1pg16.6), 1x, a)'
      write (iout, fmtlabel) 'CELLIDM1', 'CELLIDM2', &
        (adjustr(this%auxname(iaux)), iaux=1, this%naux)
    end if

    do iexg = 1, this%nexg
      this%nodem1(iexg) = this%noder(this%prtmodel1, cellidm1(:, iexg), iout)
      this%nodem2(iexg) = this%noder(this%prtmodel2, cellidm2(:, iexg), iout)
      do iaux = 1, this%naux
        this%auxvar(iaux, iexg) = auxvar(iaux, iexg)
      end do
      bname = ''
      if (this%inamedbound == 1) then
        this%boundname(iexg) = boundname(iexg)
        bname = this%boundname(iexg)
      end if
      if (this%iprpak /= 0) then
        write (cellstr1, fmtcell) cellidm1(:, iexg)
        write (cellstr2, fmtcell) cellidm2(:, iexg)
        cellstr1 = trim(cellstr1)//')'
        cellstr2 = trim(cellstr2)//')'
        write (iout, fmtdata) cellstr1, cellstr2, &
          this%auxvar(:, iexg), trim(bname)
      end if
      call check_active(this%prtmodel1, this%nodem1(iexg), cellidm1(:, iexg))
      call check_active(this%prtmodel2, this%nodem2(iexg), cellidm2(:, iexg))
    end do
    write (iout, '(1x,a)') 'END OF EXCHANGEDATA'

  contains

    subroutine check_active(model, node, cellid)
      type(PrtModelType), intent(in) :: model
      integer(I4B), intent(in) :: node !< reduced node number
      integer(I4B), dimension(:), intent(in) :: cellid
      character(len=*), parameter :: fmtinactive = &
                 "(a, ' Cell is outside active grid domain (', i0, *(:, ',', i0))"

      if (node > 0) return
      write (errmsg, fmtinactive) trim(model%name), cellid
      call store_error(trim(errmsg)//').')
    end subroutine check_active

  end subroutine source_data

  !> @brief Returns reduced node number from user specified cell id.
  function noder(this, model, cellid, iout)
    ! modules
    use GeomUtilModule, only: get_node
    ! dummy
    class(PrtPrtExchangeType) :: this !< instance of exchange object
    type(PrtModelType), pointer, intent(in) :: model
    integer(I4B), dimension(:), intent(in) :: cellid
    integer(I4B), intent(in) :: iout !< the output file unit
    integer(I4B) :: noder, node
    !
    if (model%dis%ndim == 1) then
      node = cellid(1)
    elseif (model%dis%ndim == 2) then
      node = get_node(cellid(1), 1, cellid(2), &
                      model%dis%mshape(1), 1, &
                      model%dis%mshape(2))
    else
      node = get_node(cellid(1), cellid(2), cellid(3), &
                      model%dis%mshape(1), &
                      model%dis%mshape(2), &
                      model%dis%mshape(3))
    end if
    noder = model%dis%get_nodenumber(node, 0)
  end function noder

  !> @brief Event handler for particle transfers. Checks whether the particle
  !! should be transferred in either direction through any exchange connection
  !! and, if so, conducts the transfer and return signals that it has occurred.
  function try_transfer_particle(context, particle, event) result(transferred)
    use ModelExitEventModule, only: ModelExitEventType
    use PrtPrpModule, only: PrtPrpType, ExgPrtPrpType
    ! dummy
    class(*), pointer :: context
    type(ParticleType), pointer, intent(inout) :: particle
    class(ParticleEventType), pointer, intent(in) :: event
    logical(LGP) :: transferred
    ! local
    type(PrtPrtExchangeType), pointer :: exg
    integer(I4B) :: iexg, iflowface

    transferred = .false.

    select type (context)
    type is (PrtPrtExchangeType)
      exg => context
    class default
      return
    end select

    select type (event)
    type is (ModelExitEventType)
      ! model1->model2
      if (particle%itrdomain(LEVEL_MODEL) == exg%prtmodel1%id) then
        iflowface = exit_iflowface(exg%prtmodel1%dis, particle)
        do iexg = 1, exg%nexg
          if (particle%itrdomain(LEVEL_FEATURE) == exg%nodem1(iexg) .and. &
              nint(exg%auxvar(exg%iflowface1, iexg)) == iflowface) then
            call exg%transfer_particle(particle, iexg=iexg, from_m1=.true.)
            transferred = .true.
            return
          end if
        end do
      end if

      ! model2->model1
      if (particle%itrdomain(LEVEL_MODEL) == exg%prtmodel2%id) then
        iflowface = exit_iflowface(exg%prtmodel2%dis, particle)
        do iexg = 1, exg%nexg
          if (particle%itrdomain(LEVEL_FEATURE) == exg%nodem2(iexg) .and. &
              nint(exg%auxvar(exg%iflowface2, iexg)) == iflowface) then
            call exg%transfer_particle(particle, iexg=iexg, from_m1=.false.)
            transferred = .true.
            return
          end if
        end do
      end if
    end select
  end function try_transfer_particle

  !> @brief Get the IFLOWFACE number of the face through which the
  !! particle left its cell. The exit face is numbered as in the cell
  !! definition: lateral faces, the first lateral face again, bottom, top.
  function exit_iflowface(dis, particle) result(iflowface)
    class(DisBaseType), pointer, intent(in) :: dis
    type(ParticleType), pointer, intent(in) :: particle
    integer(I4B) :: iflowface
    ! local
    integer(I4B) :: iface, npolyverts

    iface = particle%iboundary(LEVEL_FEATURE)
    npolyverts = dis%get_npolyverts(particle%itrdomain(LEVEL_FEATURE))
    if (iface <= npolyverts) then
      iflowface = iface
    else if (iface == npolyverts + 1) then
      iflowface = 1
    else if (iface == npolyverts + 2) then
      iflowface = IFLOWFACE_BOTTOM
    else
      iflowface = IFLOWFACE_TOP
    end if
  end function exit_iflowface

  !> @brief Transfer the particle from one model to the other through
  !! the given exchange connection.
  subroutine transfer_particle(this, particle, iexg, from_m1)
    use PrtPrpModule, only: PrtPrpType, ExgPrtPrpType
    class(PrtPrtExchangeType), intent(inout) :: this
    type(ParticleType), intent(inout), pointer :: particle
    integer(I4B), intent(in) :: iexg
    logical(LGP), intent(in) :: from_m1
    ! local
    type(PrtModelType), pointer :: prt_src, prt_dst
    type(ExgPrtPrpType), pointer :: exgprp
    class(BndType), pointer :: exgprp_obj
    type(ParticleType) :: moved
    integer(I4B) :: n_src, n_dst, if1, if2, iflowface_dst
    real(DP) :: zrel

    call this%get_exchange_faces(iexg, if1, if2)
    if (from_m1) then
      prt_src => this%prtmodel1
      prt_dst => this%prtmodel2
      n_src = this%nodem1(iexg)
      n_dst = this%nodem2(iexg)
      iflowface_dst = if2
    else
      prt_src => this%prtmodel2
      prt_dst => this%prtmodel1
      n_src = this%nodem2(iexg)
      n_dst = this%nodem1(iexg)
      iflowface_dst = if1
    end if

    exgprp_obj => GetBndFromList( &
                  prt_dst%bndlist, &
                  prt_dst%bndlist%Count())

    ! The source model keeps its own copy of the particle, in the exit
    ! cell. The particle may be in a local coordinate frame when it exits.
    moved = particle
    call particle%get_model_coords(moved%x, moved%y, moved%z)
    call model_to_world(prt_src%dis, moved%x, moved%y)
    call world_to_model(prt_dst%dis, moved%x, moved%y)
    ! Through a lateral face, keep the particle's relative height in the
    ! saturated part of the cell, as between cells of one model.
    if (iflowface_dst > 0) then
      associate (src => prt_src%dis, dst => prt_dst%dis)
        zrel = (moved%z - src%bot(n_src)) / &
               (prt_src%fmi%gwfsat(n_src) * (src%top(n_src) - src%bot(n_src)))
        moved%z = dst%bot(n_dst) + zrel * prt_dst%fmi%gwfsat(n_dst) * &
                  (dst%top(n_dst) - dst%bot(n_dst))
      end associate
    end if
    call snap_to_face(prt_dst%dis, n_dst, iflowface_dst, &
                      moved%x, moved%y, moved%z)
    moved%icu = prt_dst%dis%get_nodeuser(n_dst)
    moved%itrdomain(LEVEL_MODEL) = prt_dst%id
    moved%itrdomain(LEVEL_FEATURE) = n_dst

    select type (exgprp_obj)
    type is (ExgPrtPrpType)
      exgprp => exgprp_obj
      exgprp%has_pending = .true.
      exgprp%nparticles = exgprp%nparticles + 1
      call exgprp%particles_staging%resize( &
        exgprp%nparticles, &
        trim(exgprp%memoryPath)//'-STAGING')
      call exgprp%particles_staging%put(moved, exgprp%nparticles)
    end select

    ! unit mass per particle
    if (from_m1) then
      this%massout(iexg) = this%massout(iexg) + DONE
    else
      this%massin(iexg) = this%massin(iexg) + DONE
    end if
  end subroutine transfer_particle

  !> @brief Get the model's coordinate frame, relative to world coordinates.
  function model_frame(dis) result(frame)
    class(DisBaseType), pointer, intent(in) :: dis
    type(FrameType) :: frame
    ! local
    real(DP) :: ang

    ang = dis%angrot * DPIO180
    frame = FrameType(dis%xorigin, dis%yorigin, DZERO, sin(ang), cos(ang))
  end function model_frame

  !> @brief Convert a point from model to world coordinates.
  subroutine model_to_world(dis, x, y)
    class(DisBaseType), pointer, intent(in) :: dis
    real(DP), intent(inout) :: x, y
    ! local
    real(DP) :: z

    z = DZERO
    call from_frame(model_frame(dis), x, y, z)
  end subroutine model_to_world

  !> @brief Convert a point from world to model coordinates.
  subroutine world_to_model(dis, x, y)
    class(DisBaseType), pointer, intent(in) :: dis
    real(DP), intent(inout) :: x, y
    ! local
    real(DP) :: z

    z = DZERO
    call to_frame(model_frame(dis), x, y, z)
  end subroutine world_to_model

  !> @brief Get the vertices of a cell face in model coordinates.
  !!
  !! A top or bottom face has the cell polygon's vertices. A lateral
  !! face, along the polygon edge from vertex iflowface to the next,
  !! has 4 vertices: the edge's ends at the cell bottom, then at the
  !! cell top in reverse order.
  !<
  subroutine get_face_verts(dis, ic, iflowface, verts)
    class(DisBaseType), pointer, intent(in) :: dis
    integer(I4B), intent(in) :: ic !< cell number (reduced)
    integer(I4B), intent(in) :: iflowface !< face number (IFLOWFACE numbering)
    real(DP), allocatable, intent(out) :: verts(:, :) !< (x, y, z) by vertex
    ! local
    real(DP), allocatable :: polyverts(:, :)
    integer(I4B) :: npolyverts, iv1, iv2

    call dis%get_polyverts(ic, polyverts)
    npolyverts = size(polyverts, 2)
    if (iflowface == IFLOWFACE_TOP .or. iflowface == IFLOWFACE_BOTTOM) then
      allocate (verts(3, npolyverts))
      verts(1:2, :) = polyverts
      if (iflowface == IFLOWFACE_TOP) then
        verts(3, :) = dis%top(ic)
      else
        verts(3, :) = dis%bot(ic)
      end if
    else
      iv1 = iflowface
      iv2 = mod(iflowface, npolyverts) + 1
      allocate (verts(3, 4))
      verts(:, 1) = [polyverts(:, iv1), dis%bot(ic)]
      verts(:, 2) = [polyverts(:, iv2), dis%bot(ic)]
      verts(:, 3) = [polyverts(:, iv2), dis%top(ic)]
      verts(:, 4) = [polyverts(:, iv1), dis%top(ic)]
    end if
  end subroutine get_face_verts

  !> @brief Move a point onto a cell face: to the nearest point of a
  !! lateral face, or to the elevation of a top or bottom face.
  subroutine snap_to_face(dis, ic, iflowface, x, y, z)
    class(DisBaseType), pointer, intent(in) :: dis
    integer(I4B), intent(in) :: ic !< cell number (reduced)
    integer(I4B), intent(in) :: iflowface !< face number (IFLOWFACE numbering)
    real(DP), intent(inout) :: x, y, z
    ! local
    real(DP), allocatable :: verts(:, :)
    real(DP) :: dx, dy, t

    call get_face_verts(dis, ic, iflowface, verts)
    if (iflowface == IFLOWFACE_TOP .or. iflowface == IFLOWFACE_BOTTOM) then
      z = verts(3, 1)
    else
      dx = verts(1, 2) - verts(1, 1)
      dy = verts(2, 2) - verts(2, 1)
      t = ((x - verts(1, 1)) * dx + (y - verts(2, 1)) * dy) / (dx * dx + dy * dy)
      t = min(max(t, DZERO), DONE)
      x = verts(1, 1) + t * dx
      y = verts(2, 1) + t * dy
      z = min(max(z, verts(3, 1)), verts(3, 3))
    end if
  end subroutine snap_to_face

  !> @brief Check that each connection's two faces coincide in world
  !! coordinates, within a tolerance relative to the face's size.
  subroutine check_faces(this)
    class(PrtPrtExchangeType) :: this
    ! local
    real(DP), allocatable :: verts1(:, :), verts2(:, :)
    integer(I4B) :: iexg, if1, if2, iv, jv
    real(DP) :: tol
    logical(LGP) :: coincide

    do iexg = 1, this%nexg
      call this%get_exchange_faces(iexg, if1, if2)
      call get_face_verts(this%prtmodel1%dis, this%nodem1(iexg), if1, verts1)
      call get_face_verts(this%prtmodel2%dis, this%nodem2(iexg), if2, verts2)
      do iv = 1, size(verts1, 2)
        call model_to_world(this%prtmodel1%dis, verts1(1, iv), verts1(2, iv))
      end do
      do iv = 1, size(verts2, 2)
        call model_to_world(this%prtmodel2%dis, verts2(1, iv), verts2(2, iv))
      end do
      tol = DEM6 * maxval(maxval(verts1, 2) - minval(verts1, 2))
      coincide = size(verts1, 2) == size(verts2, 2)
      do iv = 1, size(verts1, 2)
        if (.not. coincide) exit
        coincide = .false.
        do jv = 1, size(verts2, 2)
          if (maxval(abs(verts1(:, iv) - verts2(:, jv))) <= tol) then
            coincide = .true.
            exit
          end if
        end do
      end do
      if (.not. coincide) then
        write (errmsg, '(3a,i0,a)') 'PRT-PRT exchange ', trim(this%name), &
          ' connection ', iexg, ': faces do not coincide. '// &
          'Periodic exchanges are not supported.'
        call store_error(errmsg)
      end if
    end do
    if (count_errors() > 0) then
      call store_error_filename(this%filename)
    end if
  end subroutine check_faces

  !> @brief Get PRT-PRT exchange from list
  function GetPrtPrtExchangeFromList(list, idx) result(res)
    use ListModule, only: ListType
    implicit none
    type(ListType), intent(inout) :: list
    integer(I4B), intent(in) :: idx
    class(PrtPrtExchangeType), pointer :: res
    class(*), pointer :: obj

    obj => list%GetItem(idx)
    res => CastAsPrtPrtExchange(obj)
  end function GetPrtPrtExchangeFromList

  !> @brief Cast object as PRT-PRT exchange
  function CastAsPrtPrtExchange(obj) result(res)
    implicit none
    class(*), pointer, intent(inout) :: obj
    class(PrtPrtExchangeType), pointer :: res

    res => null()
    if (.not. associated(obj)) return

    select type (obj)
    class is (PrtPrtExchangeType)
      res => obj
    end select
  end function CastAsPrtPrtExchange

end module PrtPrtExchangeModule
