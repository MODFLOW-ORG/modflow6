module PrtModule
  use KindModule, only: DP, I4B, LGP
  use ErrorUtilModule, only: pstop
  use InputOutputModule, only: ParseLine, upcase, lowcase
  use ConstantsModule, only: LENFTYPE, LENMEMPATH, DZERO, DONE, &
                             LENPAKLOC, LENPACKAGETYPE, LENBUDTXT, MNORMAL, &
                             LINELENGTH, LENAUXNAME, LENPACKAGENAME
  use VersionModule, only: write_listfile_header
  use ExplicitModelModule, only: ExplicitModelType
  use BaseModelModule, only: BaseModelType
  use BndModule, only: BndType, AddBndToList, GetBndFromList
  use DisModule, only: DisType, dis_cr
  use DisvModule, only: DisvType, disv_cr
  use PrtPrpModule, only: PrtPrpType, ExgPrtPrpType, prp_create
  use PrtFmiModule, only: PrtFmiType
  use PrtMipModule, only: PrtMipType
  use PrtOcModule, only: PrtOcType
  use BudgetModule, only: BudgetType
  use ListModule, only: ListType
  use ParticleModule, only: ParticleType, create_particle, ACTIVE, TERM_UNRELEASED
  use ParticleEventsModule, only: ParticleEventDispatcherType, handle_event
  use ParticleTracksModule, only: ParticleTracksType, &
                                  ParticleTrackFileType, &
                                  add_particle_event
  use SimModule, only: count_errors, store_error, store_error_filename, &
                       store_warning
  use MemoryManagerModule, only: mem_allocate
  use MethodModule, only: MethodType, LEVEL_MODEL, LEVEL_FEATURE
  use MethodDisModule, only: MethodDisType, create_method_dis
  use MethodDisvModule, only: MethodDisvType, create_method_disv
  use HashTableModule, only: HashTableType, hash_table_cr, hash_table_da
  use ArrayHandlersModule, only: ExpandArray

  implicit none

  private
  public :: prt_cr
  public :: PrtModelType
  public :: PRT_NBASEPKG, PRT_NMULTIPKG
  public :: PRT_BASEPKG, PRT_MULTIPKG

  integer(I4B), parameter :: NBDITEMS = 2
  character(len=LENBUDTXT), dimension(NBDITEMS) :: budtxt
  data budtxt/'         STORAGE', '     TERMINATION'/

  !> @brief Particle tracking (PRT) model
  type, extends(ExplicitModelType) :: PrtModelType
    type(PrtFmiType), pointer :: fmi => null() ! flow model interface
    type(PrtMipType), pointer :: mip => null() ! model input package
    type(PrtOcType), pointer :: oc => null() ! output control package
    type(BudgetType), pointer :: budget => null() ! budget object
    class(MethodType), pointer :: method => null() ! tracking method
    type(MethodDisType), pointer :: method_dis => null() ! DIS tracking method
    type(MethodDisvType), pointer :: method_disv => null() ! DISV tracking method
    type(ParticleEventDispatcherType), pointer :: observers => null() ! observer event dispatcher
    type(ParticleEventDispatcherType), pointer :: handlers => null() ! handler event dispatcher
    type(ParticleTracksType), pointer :: tracks ! track output manager
    integer(I4B), pointer :: infmi => null() ! unit number FMI
    integer(I4B), pointer :: inmip => null() ! unit number MIP
    integer(I4B), pointer :: inmvt => null() ! unit number MVT
    integer(I4B), pointer :: inmst => null() ! unit number MST
    integer(I4B), pointer :: inadv => null() ! unit number ADV
    integer(I4B), pointer :: indsp => null() ! unit number DSP
    integer(I4B), pointer :: inssm => null() ! unit number SSM
    integer(I4B), pointer :: inoc => null() ! unit number OC
    integer(I4B), pointer :: nprp => null() ! number of PRP packages in the model
    real(DP), dimension(:), pointer, contiguous :: masssto => null() !< particle mass storage in cells, new value
    real(DP), dimension(:), pointer, contiguous :: massstoold => null() !< particle mass storage in cells, old value
    real(DP), dimension(:), pointer, contiguous :: ratesto => null() !< particle mass storage rate in cells
    real(DP), dimension(:), pointer, contiguous :: masstrm => null() !< particle mass terminating in cells, new value
    real(DP), dimension(:), pointer, contiguous :: ratetrm => null() !< particle mass termination rate in cells
    type(HashTableType), pointer :: trm_ids => null() !< terminated particle ids
  contains
    procedure :: allocate_scalars
    procedure :: allocate_arrays
    procedure :: model_df => prt_df
    procedure :: model_ar => prt_ar
    procedure :: model_rp => prt_rp
    procedure :: model_ad => prt_ad
    procedure :: model_cq => prt_cq
    procedure :: model_bd => prt_bd
    procedure :: model_bdentry => prt_bdentry
    procedure :: model_ot => prt_ot
    procedure :: model_da => prt_da
    procedure :: model_solve => prt_solve
    procedure :: has_pending => prt_has_pending
    procedure, private :: package_create
    procedure, private :: ftype_check
    procedure, private :: prt_ot_flow
    procedure, private :: prt_ot_saveflow
    procedure, private :: prt_ot_printflow
    procedure, private :: prt_ot_dv
    procedure, private :: prt_ot_bdsummary
    procedure, private :: prt_cq_budterms
    procedure, private :: create_packages
    procedure, private :: create_bndpkgs
    procedure, private :: create_exg_prp
    procedure, private :: log_namfile_options
    procedure, private :: step_end
    procedure, private :: warn_late_tracktimes

  end type PrtModelType

  !> @brief PRT base package array descriptors
  !!
  !! PRT6 model base package types.  Only listed packages are candidates
  !! for input and these will be loaded in the order specified.
  !<
  integer(I4B), parameter :: PRT_NBASEPKG = 50
  character(len=LENPACKAGETYPE), dimension(PRT_NBASEPKG) :: PRT_BASEPKG
  data PRT_BASEPKG/'DIS6 ', 'DISV6', '     ', 'IC6  ', 'MST6 ', & !  5
                  &'ADV6 ', 'DSP6 ', 'SSM6 ', 'MIP6 ', 'CNC6 ', & ! 10
                  &'OC6  ', '     ', 'FMI6 ', '     ', 'IST6 ', & ! 15
                  &'LKT6 ', 'SFT6 ', 'MWT6 ', 'UZT6 ', 'MVT6 ', & ! 20
                  &'     ', '     ', '     ', '     ', '     ', & ! 25
                  25*'     '/ ! 50

  !> @brief PRT multi package array descriptors
  !!
  !! PRT6 model multi-instance package types.  Only listed packages are
  !! candidates for input and these will be loaded in the order specified.
  !<
  integer(I4B), parameter :: PRT_NMULTIPKG = 50
  character(len=LENPACKAGETYPE), dimension(PRT_NMULTIPKG) :: PRT_MULTIPKG
  data PRT_MULTIPKG/'PRP6 ', '     ', '     ', '     ', '     ', & !  5
                   &45*'     '/ ! 50

  ! size of supported model package arrays
  integer(I4B), parameter :: NIUNIT_PRT = PRT_NBASEPKG + PRT_NMULTIPKG

contains

  !> @brief Create a new particle tracking model object
  subroutine prt_cr(filename, id, modelname)
    ! modules
    use ListsModule, only: basemodellist
    use BaseModelModule, only: AddBaseModelToList
    use ConstantsModule, only: LINELENGTH, LENPACKAGENAME
    use CompilerVersion
    use MemoryHelperModule, only: create_mem_path
    use MemoryManagerExtModule, only: mem_set_value
    use SimVariablesModule, only: idm_context
    use PrtNamInputModule, only: PrtNamParamFoundType
    ! dummy
    character(len=*), intent(in) :: filename
    integer(I4B), intent(in) :: id
    character(len=*), intent(in) :: modelname
    ! local
    type(PrtModelType), pointer :: this
    class(BaseModelType), pointer :: model
    character(len=LENMEMPATH) :: input_mempath
    character(len=LINELENGTH) :: lst_fname
    type(PrtNamParamFoundType) :: found

    ! Allocate a new PRT Model (this)
    allocate (this)

    ! Set this before any allocs in the memory manager can be done
    this%memoryPath = create_mem_path(modelname)

    ! Allocate event system and track output manager
    allocate (this%observers)
    allocate (this%handlers)
    allocate (this%tracks)

    ! Allocate scalars and add model to basemodellist
    call this%allocate_scalars(modelname)
    model => this
    call AddBaseModelToList(basemodellist, model)

    ! Assign variables
    this%filename = filename
    this%name = modelname
    this%macronym = 'PRT'
    this%id = id

    ! Set input model namfile memory path
    input_mempath = create_mem_path(modelname, 'NAM', idm_context)

    ! Copy options from input context
    call mem_set_value(this%iprpak, 'PRINT_INPUT', input_mempath, &
                       found%print_input)
    call mem_set_value(this%iprflow, 'PRINT_FLOWS', input_mempath, &
                       found%print_flows)
    call mem_set_value(this%ipakcb, 'SAVE_FLOWS', input_mempath, &
                       found%save_flows)

    ! Create the list file
    call this%create_lstfile(lst_fname, filename, found%list, &
                             'PARTICLE TRACKING MODEL (PRT)')

    ! Activate save_flows if found
    if (found%save_flows) then
      this%ipakcb = -1
    end if

    ! Create model packages
    call this%create_packages()

    ! Create hash table for terminated particle ids
    call hash_table_cr(this%trm_ids)

    ! Log options
    if (this%iout > 0) then
      call this%log_namfile_options(found)
    end if

  end subroutine prt_cr

  !> @brief Define packages
  !!
  !! (1) call df routines for each package
  !! (2) set variables and pointers
  !<
  subroutine prt_df(this)
    ! modules
    use PrtPrpModule, only: PrtPrpType
    ! dummy
    class(PrtModelType) :: this
    ! local
    integer(I4B) :: ip
    class(BndType), pointer :: packobj

    ! Define packages and utility objects
    call this%dis%dis_df()
    call this%fmi%fmi_df(this%dis, 1)
    call this%oc%oc_df()
    call this%budget%budget_df(NIUNIT_PRT, 'MASS', 'M')

    ! Define packages and assign iout for time series managers
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      call packobj%bnd_df(this%dis%nodes, this%dis)
      packobj%TsManager%iout = this%iout
      packobj%TasManager%iout = this%iout
    end do

    ! Allocate model arrays
    call this%allocate_arrays()

  end subroutine prt_df

  !> @brief Allocate and read
  !!
  !! (1) allocates and reads packages part of this model,
  !! (2) allocates memory for arrays part of this model object
  !<
  subroutine prt_ar(this)
    ! modules
    use ConstantsModule, only: DHNOFLO
    use PrtPrpModule, only: PrtPrpType
    use PrtMipModule, only: PrtMipType
    use SimVariablesModule, only: warnmsg
    ! dummy
    class(PrtModelType) :: this
    ! locals
    integer(I4B) :: ip, nprp
    class(BndType), pointer :: packobj
    class(*), pointer :: p

    ! Set up basic packages
    call this%fmi%fmi_ar(this%ibound)
    if (this%inmip > 0) call this%mip%mip_ar()

    ! Set up output control and budget
    call this%oc%oc_ar(this%dis, DHNOFLO)
    call this%budget%set_ibudcsv(this%oc%ibudcsv)

    ! Initialize the event buffer (memory or scratch file per OC option)
    call this%tracks%init_buffer(this%oc%scratch_buffer)

    ! Select tracking events
    call this%tracks%select_events( &
      this%oc%trackrelease, &
      this%oc%trackfeatexit, &
      this%oc%tracktimestep, &
      this%oc%trackterminate, &
      this%oc%trackweaksink, &
      this%oc%trackusertime, &
      this%oc%tracksubfexit, &
      this%oc%trackdropped)

    ! Set up boundary pkgs and pkg-scoped track files
    nprp = 0
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      select type (packobj)
      type is (PrtPrpType)
        nprp = nprp + 1
        call packobj%prp_set_pointers(this%ibound, this%mip%izone)
        call packobj%bnd_ar()
        if (packobj%itrkout > 0) then
          call this%tracks%init_file( &
            packobj%itrkout, &
            iprp=nprp)
        end if
        if (packobj%itrkcsv > 0) then
          call this%tracks%init_file( &
            packobj%itrkcsv, &
            csv=.true., &
            iprp=nprp)
        end if
      class default
        call packobj%bnd_ar()
      end select
    end do

    ! Set up model-scoped track files
    if (this%oc%itrkout > 0) &
      call this%tracks%init_file(this%oc%itrkout)
    if (this%oc%itrkcsv > 0) &
      call this%tracks%init_file(this%oc%itrkcsv, csv=.true.)

    ! Warn if no track files are configured
    if (this%tracks%ntrackfiles == 0) then
      write (warnmsg, '(a)') &
        'No particle track output configured (TRACK or TRACKCSV FILEOUT &
        &in OC or any PRP). Particle events will not be saved.'
      call store_warning(warnmsg)
    end if

    ! Initialize and select the tracking method based on discretization
    select type (dis => this%dis)
    type is (DisType)
      call this%method_dis%init( &
        fmi=this%fmi, &
        observers=this%observers, &
        handlers=this%handlers, &
        izone=this%mip%izone, &
        flowja=this%flowja, &
        porosity=this%mip%porosity, &
        retfactor=this%mip%retfactor, &
        tracktimes=this%oc%tracktimes)
      this%method => this%method_dis
    type is (DisvType)
      call this%method_disv%init( &
        fmi=this%fmi, &
        observers=this%observers, &
        handlers=this%handlers, &
        izone=this%mip%izone, &
        flowja=this%flowja, &
        porosity=this%mip%porosity, &
        retfactor=this%mip%retfactor, &
        tracktimes=this%oc%tracktimes)
      this%method => this%method_disv
    end select

    ! Subscribe particle track output manager to observers
    p => this%tracks
    call this%observers%subscribe(add_particle_event, p)

    ! Set verbose tracing if requested
    if (this%oc%dump_event_trace) this%tracks%iout = 0
  end subroutine prt_ar

  !> @brief Read and prepare (calls package read and prepare routines)
  subroutine prt_rp(this)
    use TdisModule, only: readnewdata
    ! dummy
    class(PrtModelType) :: this
    ! local
    class(BndType), pointer :: packobj
    integer(I4B) :: ip

    ! Check with TDIS on whether or not it is time to RP
    if (.not. readnewdata) return

    ! Read and prepare
    if (this%inoc > 0) call this%oc%oc_rp()
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      call packobj%bnd_rp()
    end do
  end subroutine prt_rp

  !> @brief Time step advance (calls package advance subroutines)
  subroutine prt_ad(this)
    ! modules
    use SimVariablesModule, only: isimcheck
    ! dummy
    class(PrtModelType) :: this
    class(BndType), pointer :: packobj
    ! local
    integer(I4B) :: ip, i

    ! Discard buffered events from previous time step solve attempts.
    ! prt_advance() is called on every sln_ca(): once per ATS retry,
    ! once per Picard iteration, and once for the post-Picard output
    ! rerun if mxiter > 1. Tracking is skipped during Picard iterations
    ! (isuppress_output=1) in prt_solve, so the buffer is empty here on
    ! Picard calls and the discard is a no-op. On the output rerun
    ! (isuppress_output=0), tracking runs once and the buffer is cleared
    ! before it is filled, so only events from that run reach disk.
    call this%tracks%discard_buffer()

    ! Advance fmi
    call this%fmi%fmi_ad()

    ! Advance release packages
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      call packobj%bnd_ad()
      if (isimcheck > 0) &
        call packobj%bnd_ck()
    end do

    ! Initialize the flowja array.  Flowja is calculated each time,
    ! even if output is suppressed.  (Flowja represents flow of particle
    ! mass and is positive into a cell.  Currently, each particle is assigned
    ! unit mass.)  Flowja is updated continually as particles are tracked
    ! over the time step and at the end of the time step.  The diagonal
    ! position of the flowja array will contain the flow residual.
    do i = 1, this%dis%nja
      this%flowja(i) = DZERO
    end do
  end subroutine prt_ad

  !> @brief Calculate intercell flow (flowja)
  subroutine prt_cq(this, icnvg, isuppress_output)
    ! modules
    use SparseModule, only: csr_diagsum
    use TdisModule, only: delt
    use PrtPrpModule, only: PrtPrpType
    ! dummy
    class(PrtModelType) :: this
    integer(I4B), intent(in) :: icnvg
    integer(I4B), intent(in) :: isuppress_output
    ! local
    integer(I4B) :: i
    integer(I4B) :: ip
    class(BndType), pointer :: packobj
    real(DP) :: tled

    ! Flowja is calculated each time, even if output is suppressed.
    ! Flowja represents flow of particle mass and is positive into a cell.
    ! Currently, each particle is assigned unit mass.
    !
    ! Reciprocal of time step size.
    tled = DONE / delt
    !
    ! Flowja was updated continually as particles were tracked over the
    ! time step.  At this point, flowja contains the net particle mass
    ! exchanged between cells during the time step.  To convert these to
    ! flow rates (particle mass per time), divide by the time step size.
    do i = 1, this%dis%nja
      this%flowja(i) = this%flowja(i) * tled
    end do

    ! Particle mass budget terms
    call this%prt_cq_budterms()

    ! Go through packages and call cq routines. Just a formality.
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      call packobj%bnd_cq(this%masssto, this%flowja)
    end do

    ! Finalize calculation of flowja by adding face flows to the diagonal.
    ! This results in the flow residual being stored in the diagonal
    ! position for each cell.
    call csr_diagsum(this%dis%con%ia, this%flowja)
  end subroutine prt_cq

  !> @brief Calculate particle mass budget terms
  subroutine prt_cq_budterms(this)
    ! modules
    use TdisModule, only: delt
    use PrtPrpModule, only: PrtPrpType
    ! dummy
    class(PrtModelType) :: this
    ! local
    integer(I4B) :: ip
    class(BndType), pointer :: packobj
    integer(I4B) :: n
    integer(I4B) :: np
    integer(I4B) :: idiag
    integer(I4B) :: iprp
    integer(I4B) :: istatus
    real(DP) :: tled
    real(DP) :: ratesto, ratetrm
    character(len=:), allocatable :: particle_id
    type(ParticleType), pointer :: particle

    call create_particle(particle)

    ! Reciprocal of time step size.
    tled = DONE / delt

    ! Reset mass and rate arrays
    do n = 1, this%dis%nodes
      this%masssto(n) = DZERO
      this%masstrm(n) = DZERO
      this%ratesto(n) = DZERO
      this%ratetrm(n) = DZERO
    end do

    ! Loop over PRP packages and assign particle mass to the
    ! appropriate budget term based on the particle status.
    iprp = 0
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      select type (packobj)
      class is (PrtPrpType)
        iprp = iprp + 1
        do np = 1, packobj%nparticles
          call packobj%particles_staging%get(particle, np)
          ! the model that received the particle accounts for it
          if (particle%transferred) cycle
          istatus = packobj%particles_staging%istatus(np)
          particle_id = particle%get_id()
          if (istatus == ACTIVE) then
            ! calculate storage mass
            n = packobj%particles_staging%itrdomain(np, LEVEL_FEATURE)
            this%masssto(n) = this%masssto(n) + DONE ! unit mass
          else if (istatus > ACTIVE) then
            if (this%trm_ids%get(particle_id) /= 0) cycle
            ! calculate terminating mass
            n = packobj%particles_staging%itrdomain(np, LEVEL_FEATURE)
            this%masstrm(n) = this%masstrm(n) + DONE ! unit mass
          end if
        end do
      end select
    end do

    ! Calculate rates and update flowja
    do n = 1, this%dis%nodes
      ratesto = -(this%masssto(n) - this%massstoold(n)) * tled
      ratetrm = -this%masstrm(n) * tled
      this%ratesto(n) = ratesto
      this%ratetrm(n) = ratetrm
      idiag = this%dis%con%ia(n)
      this%flowja(idiag) = this%flowja(idiag) + ratesto
    end do

    call particle%destroy()
    deallocate (particle)

  end subroutine prt_cq_budterms

  !> @brief Calculate flows and budget
  !!
  !! (1) Calculate intercell flows (flowja)
  !! (2) Calculate package contributions to model budget
  !!
  !<
  subroutine prt_bd(this, icnvg, isuppress_output)
    ! modules
    use TdisModule, only: delt
    use BudgetModule, only: rate_accumulator
    ! dummy
    class(PrtModelType) :: this
    integer(I4B), intent(in) :: icnvg
    integer(I4B), intent(in) :: isuppress_output
    ! local
    integer(I4B) :: ip
    class(BndType), pointer :: packobj
    real(DP) :: rin
    real(DP) :: rout

    ! Budget routines (start by resetting). Sole purpose of this section
    ! is to add in and outs to model budget. All ins and out for a model
    ! should be added here to this%budget. In a subsequent exchange call,
    ! exchange flows might also be added.
    call this%budget%reset()
    ! storage term
    call rate_accumulator(this%ratesto, rin, rout)
    call this%budget%addentry(rin, rout, delt, budtxt(1), &
                              isuppress_output, '             PRT')
    ! termination term
    call rate_accumulator(this%ratetrm, rin, rout)
    call this%budget%addentry(rin, rout, delt, budtxt(2), &
                              isuppress_output, '             PRT')
    ! boundary packages
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      call packobj%bnd_bd(this%budget)
    end do
  end subroutine prt_bd

  !> @brief Add budget terms to the model budget
  subroutine prt_bdentry(this, budterm, budtxt, rowlabel)
    ! modules
    use TdisModule, only: delt
    ! dummy
    class(PrtModelType) :: this
    real(DP), dimension(:, :), intent(in) :: budterm
    character(len=LENBUDTXT), dimension(:), intent(in) :: budtxt
    character(len=*), intent(in) :: rowlabel

    call this%budget%addentry(budterm, delt, budtxt, rowlabel=rowlabel)
  end subroutine prt_bdentry

  !> @brief Print and/or save model output
  subroutine prt_ot(this)
    use TdisModule, only: tdis_ot, endofperiod
    use PrtPrpModule, only: PrtPrpType
    ! dummy
    class(PrtModelType) :: this
    ! local
    integer(I4B) :: idvsave
    integer(I4B) :: idvprint
    integer(I4B) :: icbcfl
    integer(I4B) :: icbcun
    integer(I4B) :: ibudfl
    integer(I4B) :: ipflag
    integer(I4B) :: ip, np, n
    class(BndType), pointer :: packobj
    type(ParticleType), pointer :: particle

    ! Flush buffered events to disk
    call this%tracks%flush_buffer()

    ! Commit each PRP's staged state and mark terminated particles,
    ! so later steps don't count their termination again
    call create_particle(particle)
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      select type (packobj)
      class is (PrtPrpType)
        call packobj%prp_commit()
        do np = 1, packobj%nparticles
          if (packobj%particles%istatus(np) <= ACTIVE) cycle
          call packobj%particles%get(particle, np)
          call this%trm_ids%add(particle%get_id(), 1)
        end do
      end select
    end do
    call particle%destroy()
    deallocate (particle)

    ! Update look-behind mass
    do n = 1, this%dis%nodes
      this%massstoold(n) = this%masssto(n)
    end do

    ! Set write and print flags
    idvsave = 0
    idvprint = 0
    icbcfl = 0
    ibudfl = 0
    if (this%oc%oc_save('CONCENTRATION')) idvsave = 1
    if (this%oc%oc_print('CONCENTRATION')) idvprint = 1
    if (this%oc%oc_save('BUDGET')) icbcfl = 1
    if (this%oc%oc_print('BUDGET')) ibudfl = 1
    icbcun = this%oc%oc_save_unit('BUDGET')

    ! Override ibudfl and idvprint flags for nonconvergence
    ! and end of period
    ibudfl = this%oc%set_print_flag('BUDGET', 1, endofperiod)
    idvprint = this%oc%set_print_flag('CONCENTRATION', 1, endofperiod)

    ! Save and print flows
    call this%prt_ot_flow(icbcfl, ibudfl, icbcun)

    ! Save and print dependent variables
    call this%prt_ot_dv(idvsave, idvprint, ipflag)

    ! Print budget summaries
    call this%prt_ot_bdsummary(ibudfl, ipflag)

    ! Timing Output; if any dependent variables or budgets
    ! are printed, then ipflag is set to 1.
    if (ipflag == 1) call tdis_ot(this%iout)
  end subroutine prt_ot

  !> @brief Save flows
  subroutine prt_ot_flow(this, icbcfl, ibudfl, icbcun)
    use PrtPrpModule, only: PrtPrpType
    class(PrtModelType) :: this
    integer(I4B), intent(in) :: icbcfl
    integer(I4B), intent(in) :: ibudfl
    integer(I4B), intent(in) :: icbcun
    class(BndType), pointer :: packobj
    integer(I4B) :: ip

    ! Save PRT flows
    call this%prt_ot_saveflow(this%dis%nja, this%flowja, icbcfl, icbcun)
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      call packobj%bnd_ot_model_flows(icbcfl=icbcfl, ibudfl=0, icbcun=icbcun)
    end do

    ! Save advanced package flows
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      call packobj%bnd_ot_package_flows(icbcfl=icbcfl, ibudfl=0)
    end do

    ! Print PRT flows
    call this%prt_ot_printflow(ibudfl, this%flowja)
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      call packobj%bnd_ot_model_flows(icbcfl=icbcfl, ibudfl=ibudfl, icbcun=0)
    end do

    ! Print advanced package flows
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      call packobj%bnd_ot_package_flows(icbcfl=0, ibudfl=ibudfl)
    end do
  end subroutine prt_ot_flow

  !> @brief Save intercell flows
  subroutine prt_ot_saveflow(this, nja, flowja, icbcfl, icbcun)
    ! dummy
    class(PrtModelType) :: this
    integer(I4B), intent(in) :: nja
    real(DP), dimension(nja), intent(in) :: flowja
    integer(I4B), intent(in) :: icbcfl
    integer(I4B), intent(in) :: icbcun
    ! local
    integer(I4B) :: ibinun
    integer(I4B) :: naux
    real(DP), dimension(0) :: auxrow
    character(len=LENAUXNAME), dimension(0) :: auxname
    logical(LGP) :: header_written
    integer(I4B) :: i, nn
    real(DP) :: m
    integer(I4B) :: nsto, ntrm
    logical(LGP), allocatable :: msto_mask(:), mtrm_mask(:)
    integer(I4B), allocatable :: msto_nns(:), mtrm_nns(:)
    real(DP), allocatable :: msto_vals(:), mtrm_vals(:)

    ! Set unit number for binary output
    if (this%ipakcb < 0) then
      ibinun = icbcun
    elseif (this%ipakcb == 0) then
      ibinun = 0
    else
      ibinun = this%ipakcb
    end if
    if (icbcfl == 0) ibinun = 0

    ! Return if nothing to do
    if (ibinun == 0) return

    ! Write mass face flows
    call this%dis%record_connection_array(flowja, ibinun, this%iout)

    ! Write mass storage term
    naux = 0
    header_written = .false.
    msto_mask = this%masssto > DZERO
    msto_vals = pack(this%masssto, msto_mask)
    msto_nns = [(i, i=1, size(this%masssto))]
    msto_nns = pack(msto_nns, msto_mask)
    nsto = size(msto_nns)
    do i = 1, nsto
      nn = msto_nns(i)
      m = msto_vals(i)
      if (.not. header_written) then
        call this%dis%record_srcdst_list_header(budtxt(1), &
                                                'PRT             ', &
                                                'PRT             ', &
                                                'PRT             ', &
                                                'STORAGE         ', &
                                                naux, auxname, ibinun, &
                                                nsto, this%iout)
        header_written = .true.
      end if
      call this%dis%record_mf6_list_entry(ibinun, nn, nn, m, &
                                          0, auxrow, &
                                          olconv2=.false.)
    end do

    ! Write mass termination term
    header_written = .false.
    mtrm_mask = this%masstrm > DZERO
    mtrm_vals = pack(this%masstrm, mtrm_mask)
    mtrm_nns = [(i, i=1, size(this%masstrm))]
    mtrm_nns = pack(mtrm_nns, mtrm_mask)
    ntrm = size(mtrm_nns)
    do i = 1, ntrm
      nn = mtrm_nns(i)
      m = mtrm_vals(i)
      if (.not. header_written) then
        call this%dis%record_srcdst_list_header(budtxt(2), &
                                                'PRT             ', &
                                                'PRT             ', &
                                                'PRT             ', &
                                                'TERMINATION     ', &
                                                naux, auxname, ibinun, &
                                                ntrm, this%iout)
        header_written = .true.
      end if
      call this%dis%record_mf6_list_entry(ibinun, nn, nn, m, &
                                          0, auxrow, &
                                          olconv2=.false.)
    end do

  end subroutine prt_ot_saveflow

  !> @brief Print intercell flows
  subroutine prt_ot_printflow(this, ibudfl, flowja)
    ! modules
    use TdisModule, only: kper, kstp
    use ConstantsModule, only: LENBIGLINE
    ! dummy
    class(PrtModelType) :: this
    integer(I4B), intent(in) :: ibudfl
    real(DP), intent(inout), dimension(:) :: flowja
    ! local
    character(len=LENBIGLINE) :: line
    character(len=30) :: tempstr
    integer(I4B) :: n, ipos, m
    real(DP) :: qnm
    ! formats
    character(len=*), parameter :: fmtiprflow = &
                "(/,4x,'CALCULATED INTERCELL FLOW &
                &FOR PERIOD ', i0, ' STEP ', i0)"

    ! Write flowja to list file if requested
    if (ibudfl /= 0 .and. this%iprflow > 0) then
      write (this%iout, fmtiprflow) kper, kstp
      do n = 1, this%dis%nodes
        line = ''
        call this%dis%noder_to_string(n, tempstr)
        line = trim(tempstr)//':'
        do ipos = this%dis%con%ia(n) + 1, this%dis%con%ia(n + 1) - 1
          m = this%dis%con%ja(ipos)
          call this%dis%noder_to_string(m, tempstr)
          line = trim(line)//' '//trim(tempstr)
          qnm = flowja(ipos)
          write (tempstr, '(1pg15.6)') qnm
          line = trim(line)//' '//trim(adjustl(tempstr))
        end do
        write (this%iout, '(a)') trim(line)
      end do
    end if
  end subroutine prt_ot_printflow

  !> @brief Print dependent variables
  subroutine prt_ot_dv(this, idvsave, idvprint, ipflag)
    ! dummy
    class(PrtModelType) :: this
    integer(I4B), intent(in) :: idvsave
    integer(I4B), intent(in) :: idvprint
    integer(I4B), intent(inout) :: ipflag
    ! local
    class(BndType), pointer :: packobj
    integer(I4B) :: ip

    ! Print advanced package dependent variables
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      call packobj%bnd_ot_dv(idvsave, idvprint)
    end do

    ! save head and print head
    call this%oc%oc_ot(ipflag, 1)
  end subroutine prt_ot_dv

  !> @brief Print budget summary
  subroutine prt_ot_bdsummary(this, ibudfl, ipflag)
    ! modules
    use TdisModule, only: kstp, kper, totim, delt
    ! dummy
    class(PrtModelType) :: this
    integer(I4B), intent(in) :: ibudfl
    integer(I4B), intent(inout) :: ipflag
    ! local
    class(BndType), pointer :: packobj
    integer(I4B) :: ip

    ! Package budget summary
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      call packobj%bnd_ot_bdsummary(kstp, kper, this%iout, ibudfl)
    end do

    ! model budget summary
    call this%budget%finalize_step(delt)
    if (ibudfl /= 0) then
      ipflag = 1
      ! model budget summary
      call this%budget%budget_ot(kstp, kper, this%iout)
    end if

    ! Write to budget csv
    call this%budget%writecsv(totim)
  end subroutine prt_ot_bdsummary

  !> @brief Deallocate
  subroutine prt_da(this)
    ! modules
    use MemoryManagerModule, only: mem_deallocate
    use MemoryManagerExtModule, only: memorystore_remove
    use SimVariablesModule, only: idm_context
    ! dummy
    class(PrtModelType) :: this
    ! local
    integer(I4B) :: ip
    class(BndType), pointer :: packobj

    ! Deallocate idm memory
    call memorystore_remove(this%name, 'NAM', idm_context)
    call memorystore_remove(component=this%name, context=idm_context)

    ! Internal packages
    call this%dis%dis_da()
    call this%fmi%fmi_da()
    call this%mip%mip_da()
    call this%budget%budget_da()
    call this%oc%oc_da()
    deallocate (this%dis)
    deallocate (this%fmi)
    deallocate (this%mip)
    deallocate (this%budget)
    deallocate (this%oc)

    ! Method objects
    call this%method_dis%deallocate()
    deallocate (this%method_dis)
    call this%method_disv%deallocate()
    deallocate (this%method_disv)

    ! Boundary packages
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      call packobj%bnd_da()
      deallocate (packobj)
    end do

    ! Scalars
    call mem_deallocate(this%infmi)
    call mem_deallocate(this%inmip)
    call mem_deallocate(this%inadv)
    call mem_deallocate(this%indsp)
    call mem_deallocate(this%inssm)
    call mem_deallocate(this%inmst)
    call mem_deallocate(this%inmvt)
    call mem_deallocate(this%inoc)

    ! Arrays
    call mem_deallocate(this%masssto)
    call mem_deallocate(this%massstoold)
    call mem_deallocate(this%ratesto)
    call mem_deallocate(this%masstrm)
    call mem_deallocate(this%ratetrm)

    call this%tracks%destroy()
    deallocate (this%observers)
    deallocate (this%handlers)
    deallocate (this%tracks)

    call this%ExplicitModelType%model_da()
  end subroutine prt_da

  !> @brief Allocate memory for scalars
  subroutine allocate_scalars(this, modelname)
    ! dummy
    class(PrtModelType) :: this
    character(len=*), intent(in) :: modelname

    ! allocate members from parent class
    call this%ExplicitModelType%allocate_scalars(modelname)

    ! allocate members that are part of model class
    call mem_allocate(this%infmi, 'INFMI', this%memoryPath)
    call mem_allocate(this%inmip, 'INMIP', this%memoryPath)
    call mem_allocate(this%inmvt, 'INMVT', this%memoryPath)
    call mem_allocate(this%inmst, 'INMST', this%memoryPath)
    call mem_allocate(this%inadv, 'INADV', this%memoryPath)
    call mem_allocate(this%indsp, 'INDSP', this%memoryPath)
    call mem_allocate(this%inssm, 'INSSM', this%memoryPath)
    call mem_allocate(this%inoc, 'INOC ', this%memoryPath)

    this%infmi = 0
    this%inmip = 0
    this%inmvt = 0
    this%inmst = 0
    this%inadv = 0
    this%indsp = 0
    this%inssm = 0
    this%inoc = 0
  end subroutine allocate_scalars

  !> @brief Allocate arrays
  subroutine allocate_arrays(this)
    use MemoryManagerModule, only: mem_allocate
    class(PrtModelType) :: this
    integer(I4B) :: n

    ! Allocate arrays in parent type (ibound, flowja, nja)
    call this%ExplicitModelType%allocate_arrays()

    ! Allocate and initialize PRT-specific arrays
    call mem_allocate(this%masssto, this%dis%nodes, &
                      'MASSSTO', this%memoryPath)
    call mem_allocate(this%massstoold, this%dis%nodes, &
                      'MASSSTOOLD', this%memoryPath)
    call mem_allocate(this%ratesto, this%dis%nodes, &
                      'RATESTO', this%memoryPath)
    call mem_allocate(this%masstrm, this%dis%nodes, &
                      'MASSTRM', this%memoryPath)
    call mem_allocate(this%ratetrm, this%dis%nodes, &
                      'RATETRM', this%memoryPath)
    do n = 1, this%dis%nodes
      this%masssto(n) = DZERO
      this%massstoold(n) = DZERO
      this%ratesto(n) = DZERO
      this%masstrm(n) = DZERO
      this%ratetrm(n) = DZERO
    end do
  end subroutine allocate_arrays

  !> @brief Create boundary condition packages for this model
  subroutine package_create(this, filtyp, ipakid, ipaknum, pakname, mempath, &
                            inunit, iout)
    ! modules
    use ConstantsModule, only: LINELENGTH
    ! dummy
    class(PrtModelType) :: this
    character(len=*), intent(in) :: filtyp
    character(len=LINELENGTH) :: errmsg
    integer(I4B), intent(in) :: ipakid
    integer(I4B), intent(in) :: ipaknum
    character(len=*), intent(in) :: pakname
    character(len=*), intent(in) :: mempath
    integer(I4B), intent(in) :: inunit
    integer(I4B), intent(in) :: iout
    ! local
    class(BndType), pointer :: packobj
    class(BndType), pointer :: packobj2
    integer(I4B) :: ip

    ! This part creates the package object
    select case (filtyp)
    case ('PRP6')
      call prp_create(packobj, ipakid, ipaknum, inunit, iout, &
                      this%name, pakname, this%fmi, mempath)
    case default
      write (errmsg, *) 'Invalid package type: ', filtyp
      call store_error(errmsg, terminate=.TRUE.)
    end select

    ! Packages is the bndlist that is associated with the parent model
    ! The following statement puts a pointer to this package in the ipakid
    ! position of packages.
    do ip = 1, this%bndlist%Count()
      packobj2 => GetBndFromList(this%bndlist, ip)
      if (packobj2%packName == pakname) then
        write (errmsg, '(a,a)') 'Cannot create package.  Package name  '// &
          'already exists: ', trim(pakname)
        call store_error(errmsg, terminate=.TRUE.)
      end if
    end do
    call AddBndToList(this%bndlist, packobj)
  end subroutine package_create

  !> @brief Check to make sure required input files have been specified
  subroutine ftype_check(this, indis)
    ! dummy
    class(PrtModelType) :: this
    integer(I4B), intent(in) :: indis
    ! local
    character(len=LINELENGTH) :: errmsg

    ! Check for DIS(V) and MIP. Stop if not present.
    if (indis == 0) then
      write (errmsg, '(1x,a)') &
        'Discretization (DIS6 or DISV6) package not specified.'
      call store_error(errmsg)
    end if
    if (this%inmip == 0) then
      write (errmsg, '(1x,a)') &
        'Model input (MIP6) package not specified.'
      call store_error(errmsg)
    end if

    if (count_errors() > 0) then
      write (errmsg, '(1x,a)') 'One or more required package(s) not specified.'
      call store_error(errmsg)
      call store_error_filename(this%filename)
    end if
  end subroutine ftype_check

  !> @brief Solve the model
  subroutine prt_solve(this, isuppress_output)
    use TdisModule, only: totimc, delt, endofsimulation
    use PrtPrpModule, only: PrtPrpType
    use ParticleModule, only: ACTIVE, TERM_UNRELEASED, TERM_TIMEOUT
    use ParticleEventModule, only: RELEASE, TERMINATE
    use SimVariablesModule, only: warnmsg
    ! dummy
    class(PrtModelType) :: this
    integer(I4B), intent(in) :: isuppress_output
    ! local
    integer(I4B) :: np, ip
    class(BndType), pointer :: packobj
    type(ParticleType), pointer :: particle
    real(DP) :: tmax
    real(DP) :: tstart
    real(DP) :: tend
    real(DP) :: t
    integer(I4B) :: i
    integer(I4B) :: iprp

    ! Skip tracking during Picard iterations: PRT doesn't affect the flow
    ! solution, so tracking is only needed once on the final output rerun
    ! (or on the single call when mxiter=1, which also has isuppress_output=0).
    if (isuppress_output /= 0) return

    ! A single particle is reused in the tracking loops
    ! to avoid allocating and deallocating it each time.
    ! get() and put() retrieve and store particle state.
    call create_particle(particle)
    ! Select the tracking times in this time step.
    call this%oc%tracktimes%advance()
    tstart = this%oc%tracktimes%snap(totimc)
    ! End of the time step, or, in the final time step, of the simulation.
    tend = this%step_end(totimc + delt)
    ! Loop over PRP packages and particles within them.
    iprp = 0
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      select type (packobj)
      class is (PrtPrpType)
        iprp = iprp + 1
        if (endofsimulation .and. .not. packobj%extend .and. &
            packobj%nreleasepoints > 0) &
          call this%warn_late_tracktimes(packobj, tend)
        do np = 1, packobj%nparticles
          ! Get the particle from the staging store. Make sure
          ! to preserve the original model ID and PRP ID.
          call packobj%particles_staging%get(particle, np)
          ! If the particle was transferred to another model, skip
          if (particle%transferred) cycle
          select type (packobj)
          type is (ExgPrtPrpType)
            call packobj%restore_exits(particle, np)
          end select
          ! If particle is permanently unreleased, cycle.
          ! Raise a termination event if we haven't yet.
          ! TODO: when we have generic dynamic vectors,
          ! consider terminating permanently unreleased
          ! in PRP instead of here. For now, status -8
          ! indicates the permanently unreleased event
          ! is not yet recorded, status 8 it has been.
          if (particle%istatus == (-1 * TERM_UNRELEASED)) then
            particle%itrdomain(LEVEL_MODEL) = this%id
            particle%imdl = this%id
            particle%iprp = iprp
            call this%method%terminate(particle, status=TERM_UNRELEASED)
            call packobj%particles_staging%put(particle, np)
          end if
          if (particle%istatus > ACTIVE) cycle ! Skip terminated particles
          if (particle%istatus == 0) then
            if (particle%trelease >= totimc) then
              particle%itrdomain(LEVEL_MODEL) = this%id
              particle%imdl = this%id
              particle%iprp = iprp
              if (particle%trelease > particle%tstop) then
                ! The package's stop time is earlier than the release time.
                ! Terminate it permanently unreleased and show a warning.
                write (warnmsg, '(a,g0,a,g0,a,g0,a)') &
                  'Particle release point ', particle%irpt, ' has &
                  &release time ', particle%trelease, ' after package &
                  &stop time ', particle%tstop, '; particle will not &
                  &be released.'
                call store_warning(warnmsg)
                call this%method%terminate(particle, status=TERM_UNRELEASED)
              else
                ! The particle was released this time step; emit a
                ! release event.
                call this%method%release(particle)
                ! Report a tracking time at the release time now, before
                ! the particle moves or terminates.
                do i = 1, size(this%oc%tracktimes%times)
                  t = this%oc%tracktimes%times(i)
                  if (t < particle%trelease) cycle
                  ! Times up to tstart belong to the previous step
                  if (t > max(tstart, particle%trelease)) exit
                  if (t > particle%tstop) exit
                  particle%ttrack = t
                  call this%method%usertime(particle)
                end do
                ! A stop time from STOPTRAVELTIME is a computed sum;
                ! substitute a tracking time just after it, but not past
                ! STOPTIME. Once, at release, so it can't creep further.
                if (packobj%stoptraveltime /= huge(1d0) .and. &
                    particle%tstop /= packobj%stoptime) &
                  particle%tstop = min(packobj%stoptime, &
                                       this%oc%tracktimes%snap( &
                                       particle%tstop))
              end if
            end if
          end if
          if (particle%istatus <= ACTIVE) then
            ! Maximum time is the end of the time step or the particle
            ! stop time, whichever comes first, unless it's the final
            ! time step and the extend option is on, in which case
            ! it's just the particle stop time.
            if (endofsimulation .and. particle%extend) then
              tmax = particle%tstop
            else
              tmax = min(tend, particle%tstop)
            end if
            ! tmax should never be less than the particle's current
            ! tracked time: ttrack can't get ahead of the end of the
            ! previous time step, or of the stop time, and a release
            ! whose time is after the stop time was already caught
            ! above and never reaches this point. If it
            ! happens anyway, that's a programmer error: tracking
            ! methods assume a nonnegative time interval.
            if (tmax < particle%ttrack) &
              call pstop(1, 'Programmer error: PRT tracking tmax &
                &precedes particle%ttrack.')
            ! Apply the tracking method until the maximum time.
            call this%method%apply(particle, tmax)
            ! If the particle timed out, terminate it.
            ! "Timed out" means it's still active in this model but
            !   - it reached its stop time, or
            !   - the simulation is over.
            ! We can't detect timeout within the tracking
            ! method because the method just receives the
            ! maximum time with no context on what it is.
            ! TODO maybe think about changing that?
            if (particle%istatus <= ACTIVE .and. &
                .not. particle%transferred .and. &
                (particle%ttrack == particle%tstop .or. endofsimulation)) &
              call this%method%terminate(particle, status=TERM_TIMEOUT)
          end if
          ! Return the particle to the staging store
          call packobj%particles_staging%put(particle, np)
        end do
      end select

      ! reset exchange PRP's pending flag after tracking
      select type (packobj)
      type is (ExgPrtPrpType)
        packobj%has_pending = .false.
      end select
    end do
    call particle%destroy()
    deallocate (particle)
  end subroutine prt_solve

  !> @brief Get the time at which tracking ends for this time step.
  !!
  !! Snaps the computed end forward to tracking and release times, so
  !! events at those times occur in this time step.
  !<
  function step_end(this, tstep) result(t)
    ! dummy
    class(PrtModelType) :: this
    real(DP), intent(in) :: tstep !< computed end of the time step
    real(DP) :: t
    ! local
    integer(I4B) :: ip
    class(BndType), pointer :: packobj

    t = this%oc%tracktimes%snap(tstep)
    do ip = 1, this%bndlist%Count()
      packobj => GetBndFromList(this%bndlist, ip)
      select type (packobj)
      type is (PrtPrpType)
        t = max(t, packobj%schedule%time_select%snap(tstep))
      end select
    end do
  end function step_end

  !> @brief Warn about tracking times after the end of the simulation.
  !!
  !! Without EXTEND_TRACKING, tracking stops at the end of the simulation,
  !! so the package's particles never reach tracking times after it.
  !<
  subroutine warn_late_tracktimes(this, prp, tend)
    use PrtPrpModule, only: PrtPrpType
    use SimVariablesModule, only: warnmsg
    ! dummy
    class(PrtModelType) :: this
    class(PrtPrpType), intent(in) :: prp
    real(DP), intent(in) :: tend !< end of the simulation
    ! local
    integer(I4B) :: i, n

    if (.not. allocated(this%oc%tracktimes%times)) return
    n = 0
    do i = 1, size(this%oc%tracktimes%times)
      if (this%oc%tracktimes%times(i) > tend) n = n + 1
    end do
    if (n == 0) return
    write (warnmsg, '(a,i0,a,g0,a)') &
      'PRT model '//trim(this%name)//' package '//trim(prp%packName)// &
      ': ', n, ' tracking time(s) &
      &after the end of the simulation (t=', tend, ') will not be &
      &reported. Enable EXTEND_TRACKING to track particles past the &
      &simulation end time.'
    call store_warning(warnmsg, substring=trim(warnmsg))
  end subroutine warn_late_tracktimes

  !> @brief Whether the model has any particles awaiting tracking.
  logical function prt_has_pending(this)
    class(PrtModelType), intent(in) :: this
    ! local
    class(BndType), pointer :: packobj

    prt_has_pending = .false.
    ! exchange PRP is the last boundary package in the list
    packobj => GetBndFromList(this%bndlist, this%bndlist%Count())
    select type (packobj)
    type is (ExgPrtPrpType)
      prt_has_pending = packobj%has_pending
    end select

  end function prt_has_pending

  !> @brief Source package info and begin to process
  subroutine create_bndpkgs(this, bndpkgs, pkgtypes, pkgnames, &
                            mempaths, inunits)
    ! modules
    use ConstantsModule, only: LINELENGTH, LENPACKAGENAME
    use CharacterStringModule, only: CharacterStringType
    ! dummy
    class(PrtModelType) :: this
    integer(I4B), dimension(:), allocatable, intent(inout) :: bndpkgs
    type(CharacterStringType), dimension(:), contiguous, &
      pointer, intent(inout) :: pkgtypes
    type(CharacterStringType), dimension(:), contiguous, &
      pointer, intent(inout) :: pkgnames
    type(CharacterStringType), dimension(:), contiguous, &
      pointer, intent(inout) :: mempaths
    integer(I4B), dimension(:), contiguous, &
      pointer, intent(inout) :: inunits
    ! local
    integer(I4B) :: ipakid, ipaknum
    character(len=LENFTYPE) :: pkgtype, bndptype
    character(len=LENPACKAGENAME) :: pkgname
    character(len=LENMEMPATH) :: mempath
    integer(I4B), pointer :: inunit
    integer(I4B) :: n

    if (allocated(bndpkgs)) then
      ! create stress packages
      ipakid = 1
      bndptype = ''
      do n = 1, size(bndpkgs)
        pkgtype = pkgtypes(bndpkgs(n))
        pkgname = pkgnames(bndpkgs(n))
        mempath = mempaths(bndpkgs(n))
        inunit => inunits(bndpkgs(n))

        if (bndptype /= pkgtype) then
          ipaknum = 1
          bndptype = pkgtype
        end if

        call this%package_create(pkgtype, ipakid, ipaknum, pkgname, mempath, &
                                 inunit, this%iout)
        ipakid = ipakid + 1
        ipaknum = ipaknum + 1
      end do

      ! cleanup
      deallocate (bndpkgs)
    end if

  end subroutine create_bndpkgs

  !> @brief Source package info and begin to process
  subroutine create_packages(this)
    ! modules
    use ConstantsModule, only: LINELENGTH, LENPACKAGENAME
    use CharacterStringModule, only: CharacterStringType
    use ArrayHandlersModule, only: expandarray
    use MemoryManagerModule, only: mem_setptr
    use MemoryHelperModule, only: create_mem_path
    use SimVariablesModule, only: idm_context
    use BudgetModule, only: budget_cr
    use PrtMipModule, only: mip_cr
    use PrtFmiModule, only: fmi_cr
    use PrtOcModule, only: oc_cr
    ! dummy
    class(PrtModelType) :: this
    ! local
    type(CharacterStringType), dimension(:), contiguous, &
      pointer :: pkgtypes => null()
    type(CharacterStringType), dimension(:), contiguous, &
      pointer :: pkgnames => null()
    type(CharacterStringType), dimension(:), contiguous, &
      pointer :: mempaths => null()
    integer(I4B), dimension(:), contiguous, &
      pointer :: inunits => null()
    character(len=LENMEMPATH) :: model_mempath
    character(len=LENFTYPE) :: pkgtype
    character(len=LENPACKAGENAME) :: pkgname
    character(len=LENMEMPATH) :: mempath
    integer(I4B), pointer :: inunit
    integer(I4B), dimension(:), allocatable :: bndpkgs
    integer(I4B) :: n
    integer(I4B) :: indis = 0 ! DIS enabled flag
    character(len=LENMEMPATH) :: mempathmip = ''
    character(len=LENMEMPATH) :: mempathfmi = ''
    character(len=LENMEMPATH) :: mempathoc = ''

    ! set input memory paths, input/model and input/model/namfile
    model_mempath = create_mem_path(component=this%name, context=idm_context)

    ! set pointers to model path package info
    call mem_setptr(pkgtypes, 'PKGTYPES', model_mempath)
    call mem_setptr(pkgnames, 'PKGNAMES', model_mempath)
    call mem_setptr(mempaths, 'MEMPATHS', model_mempath)
    call mem_setptr(inunits, 'INUNITS', model_mempath)

    ! determine which packages we have. create
    ! dis up front as the others depend on it.
    do n = 1, size(pkgtypes)
      pkgtype = pkgtypes(n)
      pkgname = pkgnames(n)
      mempath = mempaths(n)
      inunit => inunits(n)

      select case (pkgtype)
      case ('DIS6')
        indis = 1
        call dis_cr(this%dis, this%name, mempath, indis, this%iout)
      case ('DISV6')
        indis = 1
        call disv_cr(this%dis, this%name, mempath, indis, this%iout)
      case ('MIP6')
        this%inmip = 1
        mempathmip = mempath
      case ('FMI6')
        this%infmi = 1
        mempathfmi = mempath
      case ('OC6')
        this%inoc = 1
        mempathoc = mempath
      case ('PRP6')
        call expandarray(bndpkgs)
        bndpkgs(size(bndpkgs)) = n
      case default
        call pstop(1, "Unrecognized package type: "//pkgtype)
      end select
    end do

    ! Create budget manager
    call budget_cr(this%budget, this%name)

    ! Create tracking methods
    call create_method_dis(this%method_dis)
    call create_method_disv(this%method_disv)

    ! Create non-boundary packages
    call mip_cr(this%mip, this%name, mempathmip, this%inmip, this%iout, this%dis)
    call fmi_cr(this%fmi, this%name, mempathfmi, this%infmi, this%iout)
    call oc_cr(this%oc, this%name, mempathoc, this%inoc, this%iout)

    ! Check required input files
    call this%ftype_check(indis)

    ! Create boundary packages
    call this%create_bndpkgs(bndpkgs, pkgtypes, pkgnames, mempaths, inunits)
    call this%create_exg_prp()
  end subroutine create_packages

  !> @brief Create an exchange PRP package for particles
  !! entering this model from other model.
  subroutine create_exg_prp(this)
    class(PrtModelType) :: this
    ! local
    class(BndType), pointer :: packobj
    character(len=LENPACKAGENAME) :: exgprp_name

    exgprp_name = 'EXGPRP'

    call prp_create(packobj, &
                    id=0, &
                    ibcnum=0, &
                    inunit=-1, &
                    iout=this%iout, &
                    namemodel=this%name, &
                    pakname=exgprp_name, &
                    fmi=this%fmi)
    call AddBndToList(this%bndlist, packobj)
  end subroutine create_exg_prp

  !> @brief Write model namfile options to list file
  subroutine log_namfile_options(this, found)
    use PrtNamInputModule, only: PrtNamParamFoundType
    class(PrtModelType) :: this
    type(PrtNamParamFoundType), intent(in) :: found

    write (this%iout, '(1x,a)') 'NAMEFILE OPTIONS:'

    if (found%print_input) then
      write (this%iout, '(4x,a)') 'STRESS PACKAGE INPUT WILL BE PRINTED '// &
        'FOR ALL MODEL STRESS PACKAGES'
    end if

    if (found%print_flows) then
      write (this%iout, '(4x,a)') 'PACKAGE FLOWS WILL BE PRINTED '// &
        'FOR ALL MODEL PACKAGES'
    end if

    if (found%save_flows) then
      write (this%iout, '(4x,a)') &
        'FLOWS WILL BE SAVED TO BUDGET FILE SPECIFIED IN OUTPUT CONTROL'
    end if

    write (this%iout, '(1x,a)') 'END NAMEFILE OPTIONS:'
  end subroutine log_namfile_options

end module PrtModule
