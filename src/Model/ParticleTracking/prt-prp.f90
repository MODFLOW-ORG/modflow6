module PrtPrpModule
  use KindModule, only: DP, I4B, LGP
  use ConstantsModule, only: DZERO, DEM1, DEM5, DONE, LENFTYPE, LINELENGTH, &
                             LENBOUNDNAME, LENPAKLOC, TABLEFT, TABCENTER, &
                             MNORMAL, DSAME, DEP3, DEP9, DEM2, DEM7, DHALF, DTHREE
  use BndModule, only: BndType
  use BndExtModule, only: BndExtType
  use ObsModule, only: DefaultObsIdProcessor
  use PrtFmiModule, only: PrtFmiType
  use ParticleModule, only: ParticleType, ParticleStoreType, &
                            ParticleExitsType, &
                            create_particle, create_particle_store
  use SimModule, only: count_errors, store_error, store_warning, &
                       store_error_filename
  use SimVariablesModule, only: errmsg, warnmsg
  use ParticleTracksModule, only: ParticleTracksType, &
                                  TRACKHEADER, TRACKDTYPES
  use GeomUtilModule, only: point_in_polygon, get_ijk, get_jk
  use MemoryManagerModule, only: mem_allocate, mem_deallocate, &
                                 mem_reallocate
  use ParticleReleaseScheduleModule, only: ParticleReleaseScheduleType, &
                                           create_release_schedule
  use DisModule, only: DisType
  use DisvModule, only: DisvType
  use ErrorUtilModule, only: pstop
  use MathUtilModule, only: arange, is_close
  use MethodModule, only: LEVEL_MODEL, LEVEL_FEATURE, LEVEL_SUBFEATURE

  implicit none

  private
  public :: PrtPrpType, ExgPrtPrpType
  public :: prp_create

  character(len=LENFTYPE) :: ftype = 'PRP'
  character(len=16) :: text = '             PRP'
  real(DP), parameter :: DEFAULT_EXIT_SOLVE_TOLERANCE = DEM5
  !> Release point check tolerance, fraction of the cell's extent
  real(DP), parameter :: RELTOL = DEM7
  !> Default release time tolerance, per unit of simulation length
  real(DP), parameter :: DEFAULT_RELEASE_TIME_TOLERANCE = DSAME * 1.0e5_DP
  !> Fallback release time tolerance, if the simulation has zero length
  real(DP), parameter :: FALLBACK_RELEASE_TIME_TOLERANCE = DSAME * DEP9
  !> Default cycle detection window, in exit events. Enough for a
  !! particle circling a vertex shared by several cells.
  integer(I4B), parameter :: DEFAULT_CYCLE_DETECTION_WINDOW = 50

  !> @brief Particle release point (PRP) package
  type, extends(BndExtType) :: PrtPrpType
    ! options
    logical(LGP), pointer :: extend => null() !< extend tracking beyond simulation's end
    logical(LGP), pointer :: frctrn => null() !< force ternary solution for quad grids
    logical(LGP), pointer :: drape => null() !< whether to drape particle to topmost active cell
    logical(LGP), pointer :: localz => null() !< compute z coordinates local to the release cell
    logical(LGP), pointer :: localxy => null() !< compute x and y coordinates local to the release cell
    logical(LGP), pointer :: localxyoff => null() !< x and y coordinates are offsets from the release cell center
    integer(I4B), pointer :: istopweaksink => null() !< weak sink option: 0 = no stop, 1 = stop
    integer(I4B), pointer :: istopzone => null() !< optional stop zone number: 0 = no stop zone
    integer(I4B), pointer :: idrymeth => null() !< dry tracking method: 0 = drop, 1 = stop, 2 = stay
    integer(I4B), pointer :: itrkout => null() !< binary track file
    integer(I4B), pointer :: itrkhdr => null() !< track header file
    integer(I4B), pointer :: itrkcsv => null() !< CSV track file
    integer(I4B), pointer :: irlstls => null() !< release time file
    integer(I4B), pointer :: iexmeth => null() !< method for iterative solution of particle exit location and time in generalized Pollock's method
    integer(I4B), pointer :: ichkmeth => null() !< method for checking particle release coordinates are in the specified cells, 0 = none, 1 = eager, 2 = lazy
    integer(I4B), pointer :: icycwin => null() !< cycle detection window size
    real(DP), pointer :: extol => null() !< tolerance for iterative solution of particle exit location and time in generalized Pollock's method
    real(DP), pointer :: rttol => null() !< tolerance for coincident particle release times
    real(DP), pointer :: rtfreq => null() !< frequency for regularly spaced release times
    real(DP), pointer :: offset => null() !< release time offset
    real(DP), pointer :: stoptime => null() !< stop time for all release points
    real(DP), pointer :: stoptraveltime => null() !< stop travel time for all points
    ! members
    type(PrtFmiType), pointer :: fmi => null() !< flow model interface
    type(ParticleStoreType), pointer :: particles => null() !< committed particle state (end of last successful time step)
    type(ParticleStoreType), pointer :: particles_staging => null() !< staging particle state for the current solve attempt
    type(ParticleReleaseScheduleType), pointer :: schedule => null() !< particle release schedule
    integer(I4B), pointer :: nreleasepoints => null() !< number of release points
    integer(I4B), pointer :: nreleasetimes => null() !< number of user-specified particle release times
    integer(I4B), pointer :: nparticles => null() !< number of particles released
    integer(I4B), pointer, contiguous :: rptnode(:) => null() !< release point reduced nns
    integer(I4B), pointer, contiguous :: rptzone(:) => null() !< release point zone numbers
    real(DP), pointer, contiguous :: rptx(:) => null() !< release point x coordinates
    real(DP), pointer, contiguous :: rpty(:) => null() !< release point y coordinates
    real(DP), pointer, contiguous :: rptz(:) => null() !< release point z coordinates
    real(DP), pointer, contiguous :: rptm(:) => null() !< total mass released from point
    character(len=LENBOUNDNAME), pointer, contiguous :: rptname(:) => null() !< release point names
    character(len=LINELENGTH), allocatable :: period_block_lines(:) !< last period block configuration for fill-forward
    integer(I4B) :: applied_kper !< period for which configuration was last applied
  contains
    procedure :: prp_allocate_arrays
    procedure :: prp_allocate_scalars
    procedure :: bnd_ar => prp_ar
    procedure :: bnd_ad => prp_ad
    procedure :: bnd_rp => prp_rp
    procedure :: bnd_cq_simrate => prp_cq_simrate
    procedure :: bnd_da => prp_da
    procedure :: prp_commit
    procedure :: define_listlabel
    procedure :: prp_set_pointers
    procedure :: source_options => prp_options
    procedure :: source_dimensions => prp_dimensions
    procedure :: prp_log_options
    procedure :: prp_packagedata
    procedure :: prp_releasetimes
    procedure :: prp_load_releasetimefrequency
    procedure :: prp_load_default_release
    procedure :: prp_check_releases
    procedure :: release
    procedure :: log_release
    procedure :: get_release_xy
    procedure :: validate_release_point_xy
    procedure :: validate_release_point_z
    procedure :: initialize_particle
    procedure, public :: bnd_obs_supported => prp_obs_supported
    procedure, public :: bnd_df_obs => prp_df_obs
  end type PrtPrpType

  !> @brief Exchange PRP package. A variant of the normal PRP package
  !! that doesn't read from input files but instead receives particle
  !! transfers from coupled models while preserving the pattern where
  !! PRP packages own particles. Call it "Particle Registry Package"?
  type, extends(PrtPrpType) :: ExgPrtPrpType
    logical(LGP), pointer :: has_pending => null() !< whether new particles have been received
    type(ParticleExitsType), allocatable :: exits(:) !< recent exits of received particles, until they are tracked
  contains
    procedure :: receive
    procedure :: restore_exits
    procedure :: prp_allocate_scalars => exg_prp_allocate_scalars
    procedure :: prp_allocate_arrays => exg_prp_allocate_arrays
    procedure :: source_dimensions => exg_prp_dimensions
    procedure :: source_options => exg_prp_options
    procedure :: bnd_ar => exg_prp_ar
    procedure :: bnd_rp => exg_prp_rp
    procedure :: bnd_ad => exg_prp_ad
    procedure :: bnd_cq_simrate => exg_prp_cq_simrate
    procedure :: bnd_bd => exg_prp_bd
    procedure :: bnd_ot_model_flows => exg_prp_ot_model_flows
  end type ExgPrtPrpType
contains

  !> @brief Create a new particle release point package.
  !!
  !! Creates either a standard PRP (reads from input file) or an exchange
  !! PRP (programmatically populated). The type is determined by whether
  !! input_mempath is provided: if present, standard; if absent, exchange.
  subroutine prp_create(packobj, id, ibcnum, inunit, iout, namemodel, &
                        pakname, fmi, input_mempath)
    ! dummy
    class(BndType), pointer :: packobj
    integer(I4B), intent(in) :: id
    integer(I4B), intent(in) :: ibcnum
    integer(I4B), intent(in) :: inunit
    integer(I4B), intent(in) :: iout
    character(len=*), intent(in) :: namemodel
    character(len=*), intent(in) :: pakname
    character(len=*), intent(in), optional :: input_mempath
    type(PrtFmiType), pointer :: fmi
    ! local
    type(PrtPrpType), pointer :: prpobj
    type(ExgPrtPrpType), pointer :: exgprpobj
    ! formats
    character(len=*), parameter :: fmtheader = &
      "(1x, /1x, 'PRP PARTICLE RELEASE POINT PACKAGE', &
       &' INPUT READ FROM MEMPATH: ', a, /)"
    character(len=*), parameter :: fmtexgheader = &
      "(1x, /1x, 'PRP-EXG EXCHANGE PARTICLE RELEASE POINT PACKAGE', &
       &' (PROGRAMMATIC INPUT)', /)"

    if (present(input_mempath)) then
      ! standard PRP
      allocate (prpobj)
      packobj => prpobj

      call packobj%set_names(ibcnum, namemodel, pakname, ftype, input_mempath)
      prpobj%text = text

      call prpobj%prp_allocate_scalars()
      call packobj%pack_initialize()

      packobj%inunit = inunit
      packobj%iout = iout
      packobj%id = id
      packobj%ibcnum = ibcnum
      packobj%ncolbnd = 4
      packobj%iscloc = 1
      prpobj%fmi => fmi

      if (inunit > 0) write (iout, fmtheader) input_mempath
    else
      ! exchange PRP
      allocate (exgprpobj)
      packobj => exgprpobj

      call packobj%set_names(ibcnum, namemodel, pakname, ftype)
      exgprpobj%text = text

      call exgprpobj%prp_allocate_scalars()
      call packobj%pack_initialize()

      packobj%inunit = inunit
      packobj%iout = iout
      packobj%id = id
      packobj%ibcnum = ibcnum
      packobj%ncolbnd = 4
      packobj%iscloc = 1
      exgprpobj%fmi => fmi
      exgprpobj%has_pending = .false.

      if (iout > 0) write (iout, fmtexgheader)
    end if
  end subroutine prp_create

  !> @brief Deallocate memory
  subroutine prp_da(this)
    class(PrtPrpType) :: this

    ! Deallocate parent
    call this%BndExtType%bnd_da()

    ! Deallocate scalars
    call mem_deallocate(this%localz)
    call mem_deallocate(this%localxy)
    call mem_deallocate(this%localxyoff)
    call mem_deallocate(this%extend)
    call mem_deallocate(this%offset)
    call mem_deallocate(this%stoptime)
    call mem_deallocate(this%stoptraveltime)
    call mem_deallocate(this%istopweaksink)
    call mem_deallocate(this%istopzone)
    call mem_deallocate(this%drape)
    call mem_deallocate(this%idrymeth)
    call mem_deallocate(this%nreleasepoints)
    call mem_deallocate(this%nreleasetimes)
    call mem_deallocate(this%nparticles)
    call mem_deallocate(this%itrkout)
    call mem_deallocate(this%itrkhdr)
    call mem_deallocate(this%itrkcsv)
    call mem_deallocate(this%irlstls)
    call mem_deallocate(this%frctrn)
    call mem_deallocate(this%iexmeth)
    call mem_deallocate(this%ichkmeth)
    call mem_deallocate(this%icycwin)
    call mem_deallocate(this%extol)
    call mem_deallocate(this%rttol)
    call mem_deallocate(this%rtfreq)

    ! Deallocate arrays
    call mem_deallocate(this%rptx)
    call mem_deallocate(this%rpty)
    call mem_deallocate(this%rptz)
    call mem_deallocate(this%rptnode)
    call mem_deallocate(this%rptm)
    call mem_deallocate(this%rptname, 'RPTNAME', this%memoryPath)

    ! Deallocate period block storage
    if (allocated(this%period_block_lines)) deallocate (this%period_block_lines)

    ! Deallocate objects
    call this%particles%destroy(this%memoryPath)
    call this%particles_staging%destroy(trim(this%memoryPath)//'-STAGING')
    call this%schedule%destroy()
    deallocate (this%particles)
    deallocate (this%particles_staging)
    deallocate (this%schedule)
  end subroutine prp_da

  !> @brief Set pointers to model variables
  subroutine prp_set_pointers(this, ibound, izone)
    class(PrtPrpType) :: this
    integer(I4B), dimension(:), pointer, contiguous :: ibound
    integer(I4B), dimension(:), pointer, contiguous :: izone

    this%ibound => ibound
    this%rptzone => izone
  end subroutine prp_set_pointers

  !> @brief Allocate arrays
  subroutine prp_allocate_arrays(this, nodelist, auxvar)
    ! dummy
    class(PrtPrpType) :: this
    integer(I4B), dimension(:), pointer, contiguous, optional :: nodelist
    real(DP), dimension(:, :), pointer, contiguous, optional :: auxvar
    ! local
    integer(I4B) :: nps

    call this%BndExtType%allocate_arrays()

    ! Allocate particle stores
    call create_particle_store( &
      this%particles, 0, &
      this%memoryPath)
    call create_particle_store( &
      this%particles_staging, 0, &
      trim(this%memoryPath)//'-STAGING')

    ! Allocate arrays
    call mem_allocate(this%rptx, this%nreleasepoints, 'RPTX', this%memoryPath)
    call mem_allocate(this%rpty, this%nreleasepoints, 'RPTY', this%memoryPath)
    call mem_allocate(this%rptz, this%nreleasepoints, 'RPTZ', this%memoryPath)
    call mem_allocate(this%rptm, this%nreleasepoints, 'RPTMASS', &
                      this%memoryPath)
    call mem_allocate(this%rptnode, this%nreleasepoints, 'RPTNODER', &
                      this%memoryPath)
    call mem_allocate(this%rptname, LENBOUNDNAME, this%nreleasepoints, &
                      'RPTNAME', this%memoryPath)

    ! Initialize arrays
    do nps = 1, this%nreleasepoints
      this%rptm(nps) = DZERO
    end do
  end subroutine prp_allocate_arrays

  !> @brief Allocate scalars
  subroutine prp_allocate_scalars(this)
    class(PrtPrpType) :: this

    ! Allocate parent's scalars
    call this%BndExtType%allocate_scalars()

    ! Allocate scalars for this type
    call mem_allocate(this%localz, 'LOCALZ', this%memoryPath)
    call mem_allocate(this%localxy, 'LOCALXY', this%memoryPath)
    call mem_allocate(this%localxyoff, 'LOCALXYOFF', this%memoryPath)
    call mem_allocate(this%extend, 'EXTEND', this%memoryPath)
    call mem_allocate(this%offset, 'OFFSET', this%memoryPath)
    call mem_allocate(this%stoptime, 'STOPTIME', this%memoryPath)
    call mem_allocate(this%stoptraveltime, 'STOPTRAVELTIME', this%memoryPath)
    call mem_allocate(this%istopweaksink, 'ISTOPWEAKSINK', this%memoryPath)
    call mem_allocate(this%istopzone, 'ISTOPZONE', this%memoryPath)
    call mem_allocate(this%drape, 'DRAPE', this%memoryPath)
    call mem_allocate(this%idrymeth, 'IDRYMETH', this%memoryPath)
    call mem_allocate(this%nreleasepoints, 'NRELEASEPOINTS', this%memoryPath)
    call mem_allocate(this%nreleasetimes, 'NRELEASETIMES', this%memoryPath)
    call mem_allocate(this%nparticles, 'NPARTICLES', this%memoryPath)
    call mem_allocate(this%itrkout, 'ITRKOUT', this%memoryPath)
    call mem_allocate(this%itrkhdr, 'ITRKHDR', this%memoryPath)
    call mem_allocate(this%itrkcsv, 'ITRKCSV', this%memoryPath)
    call mem_allocate(this%irlstls, 'IRLSTLS', this%memoryPath)
    call mem_allocate(this%frctrn, 'FRCTRN', this%memoryPath)
    call mem_allocate(this%iexmeth, 'IEXMETH', this%memoryPath)
    call mem_allocate(this%ichkmeth, 'ICHKMETH', this%memoryPath)
    call mem_allocate(this%icycwin, 'ICYCWIN', this%memoryPath)
    call mem_allocate(this%extol, 'EXTOL', this%memoryPath)
    call mem_allocate(this%rttol, 'RTTOL', this%memoryPath)
    call mem_allocate(this%rtfreq, 'RTFREQ', this%memoryPath)

    ! Set values
    this%localz = .false.
    this%localxy = .false.
    this%localxyoff = .false.
    this%extend = .false.
    this%offset = DZERO
    this%stoptime = huge(1d0)
    this%stoptraveltime = huge(1d0)
    this%istopweaksink = 0
    this%istopzone = 0
    this%drape = .false.
    this%idrymeth = 0
    this%nreleasepoints = 0
    this%nreleasetimes = 0
    this%nparticles = 0
    this%itrkout = 0
    this%itrkhdr = 0
    this%itrkcsv = 0
    this%irlstls = 0
    this%frctrn = .false.
    this%iexmeth = 0
    this%ichkmeth = 1
    this%icycwin = DEFAULT_CYCLE_DETECTION_WINDOW
    this%extol = DEFAULT_EXIT_SOLVE_TOLERANCE
    this%rttol = FALLBACK_RELEASE_TIME_TOLERANCE ! set in options
    this%rtfreq = DZERO
    this%applied_kper = 0

  end subroutine prp_allocate_scalars

  !> @brief Allocate and read period data
  subroutine prp_ar(this)
    class(PrtPrpType), intent(inout) :: this
    integer(I4B) :: n

    call this%obs%obs_ar()

    if (this%inamedbound /= 0) then
      do n = 1, this%nreleasepoints
        this%boundname(n) = this%rptname(n)
      end do
    end if
    do n = 1, this%nreleasepoints
      this%nodelist(n) = this%rptnode(n)
    end do
  end subroutine prp_ar

  !> @brief Allocate scalars for exchange PRP.
  !!
  !! The exchange PRP is a headless package (no input file) but BndExtType
  !! expects certain variables to exist in the input context (IPER, IONPER,
  !! HASPERIODBLOCKS) so we need to manually create them before calling the
  !! parent procedure.
  subroutine exg_prp_allocate_scalars(this)
    use MemoryManagerModule, only: mem_allocate
    class(ExgPrtPrpType) :: this
    logical(LGP), pointer :: hasperiodblocks

    this%input_mempath = trim(this%memoryPath)//'-INPUT'

    call mem_allocate(this%iper, 'IPER', this%input_mempath)
    call mem_allocate(this%ionper, 'IONPER', this%input_mempath)
    call mem_allocate(this%has_pending, 'HAS_PENDING', this%input_mempath)
    call mem_allocate(hasperiodblocks, 'HASPERIODBLOCKS', this%input_mempath)

    ! set iper = 0. this forces BndExtType%bnd_rp to
    ! return early, since iper will never match kper.
    this%iper = 0
    this%ionper = 0
    this%has_pending = .false.
    hasperiodblocks = .false.

    call this%PrtPrpType%prp_allocate_scalars()
  end subroutine exg_prp_allocate_scalars

  !> @brief Allocate arrays for exchange PRP.
  !!
  !! BndExtType expects certain array variables to exist in the input context
  !! (CELLID, NODEULIST, BOUNDNAME, AUXVAR). This method manually creates
  !! zero-sized arrays before calling the parent's allocate_arrays.
  subroutine exg_prp_allocate_arrays(this, nodelist, auxvar)
    use MemoryManagerModule, only: mem_allocate
    use CharacterStringModule, only: CharacterStringType
    class(ExgPrtPrpType) :: this
    integer(I4B), dimension(:), pointer, contiguous, optional :: nodelist
    real(DP), dimension(:, :), pointer, contiguous, optional :: auxvar
    ! local
    integer(I4B), dimension(:, :), pointer, contiguous :: cellid
    integer(I4B), dimension(:), pointer, contiguous :: nodeulist
    type(CharacterStringType), dimension(:), pointer, contiguous :: boundname
    real(DP), dimension(:, :), pointer, contiguous :: auxvar_input

    call mem_allocate(cellid, this%dis%ndim, 0, 'CELLID', this%input_mempath)
    call mem_allocate(nodeulist, 0, 'NODEULIST', this%input_mempath)
    call mem_allocate(boundname, LENBOUNDNAME, 0, 'BOUNDNAME', &
                      this%input_mempath)
    call mem_allocate(auxvar_input, 0, 0, 'AUXVAR', this%input_mempath)

    call this%PrtPrpType%prp_allocate_arrays(nodelist, auxvar)
  end subroutine exg_prp_allocate_arrays

  !> @brief No-op AR method override for exchange PRP.
  subroutine exg_prp_ar(this)
    class(ExgPrtPrpType), intent(inout) :: this
  end subroutine exg_prp_ar

  !> @brief Advance a time step and release particles if scheduled.
  subroutine prp_ad(this)
    use TdisModule, only: kstp, kper
    class(PrtPrpType) :: this
    integer(I4B) :: ip, it, np

    ! Notes
    ! -----
    ! Each release point can be thought of as
    ! a gumball machine with infinite supply:
    ! a point can release an arbitrary number
    ! of particles, but only one at any time.
    ! Coincident release times are merged to
    ! a single time by the release scheduler.

    ! Reset mass accumulators for this time step.
    do ip = 1, this%nreleasepoints
      this%rptm(ip) = DZERO
    end do

    ! Advance the release schedule. At the start of each period (kstp==1),
    ! apply period block configuration if available and not yet applied.
    ! This handles both new configuration and fill-forward periods.
    ! For subsequent time steps, just advance without arguments to
    ! advance the time selection object to the current time step.
    if (kstp == 1 .and. &
        kper /= this%applied_kper .and. &
        allocated(this%period_block_lines)) then
      call this%schedule%advance(lines=this%period_block_lines)
      this%applied_kper = kper
    else
      call this%schedule%advance()
    end if

    ! Reset staging from the committed state for this solve attempt,
    ! sized for the particles to be released, which we know from the
    ! schedule. Resize once to the final size, so an ATS retry, which
    ! gets here again with the same size, doesn't reallocate and
    ! invalidate pointers to the store. Always reset, regardless of
    ! flow source, so changes to the committed store through the API
    ! take effect.
    np = this%particles%num_stored()
    if (this%schedule%any()) &
      np = np + this%nreleasepoints * this%schedule%count()
    call this%particles_staging%resize(np, &
                                       trim(this%memoryPath)//'-STAGING')
    call this%particles_staging%copy_from(this%particles)
    this%nparticles = this%particles%num_stored()

    ! Check if any releases will be made this time step.
    if (.not. this%schedule%any()) return

    ! Log the schedule to the list file.
    call this%log_release()

    ! Release a particle from each point for each release time in
    ! the current step. Release times that won't be used (negative,
    ! or after the end of the simulation without EXTEND_TRACKING)
    ! were dropped at load time, so every scheduled time is used.
    do ip = 1, this%nreleasepoints
      do it = 1, this%schedule%count()
        call this%release(ip, this%schedule%times(it))
      end do
    end do
  end subroutine prp_ad

  !> @brief Commit staged particle state to the "final" store.
  subroutine prp_commit(this)
    class(PrtPrpType) :: this
    call this%particles%resize( &
      this%particles_staging%num_stored(), &
      this%memoryPath)
    call this%particles%copy_from(this%particles_staging)
  end subroutine prp_commit

  !> @brief Reset staging from the committed state for this solve attempt,
  !! discarding particles received in a previous attempt.
  subroutine exg_prp_ad(this)
    class(ExgPrtPrpType) :: this

    this%nparticles = this%particles%num_stored()
    call this%particles_staging%resize(this%nparticles, &
                                       trim(this%memoryPath)//'-STAGING')
    call this%particles_staging%copy_from(this%particles)
    this%has_pending = .false.
  end subroutine exg_prp_ad

  !> @brief Take a particle from another model.
  subroutine receive(this, particle)
    class(ExgPrtPrpType), intent(inout) :: this
    type(ParticleType), intent(in) :: particle !< the particle, in this model's coordinates
    ! local
    type(ParticleExitsType), allocatable :: exits(:)
    integer(I4B) :: np, i

    np = this%nparticles + 1
    this%nparticles = np
    this%has_pending = .true.
    call this%particles_staging%resize(np, trim(this%memoryPath)//'-STAGING')
    call this%particles_staging%put(particle, np)

    ! the store doesn't hold exits
    if (.not. allocated(this%exits)) allocate (this%exits(np))
    if (size(this%exits) < np) then
      allocate (exits(2 * np))
      do i = 1, size(this%exits)
        if (allocated(this%exits(i)%exits)) exits(i) = this%exits(i)
      end do
      call move_alloc(exits, this%exits)
    end if
    this%exits(np) = ParticleExitsType(particle%exits, particle%nexits)
  end subroutine receive

  !> @brief Give a newly received particle its exits in other models
  !! in this time step, so that a loop through several models is found.
  subroutine restore_exits(this, particle, np)
    class(ExgPrtPrpType), intent(inout) :: this
    type(ParticleType), intent(inout) :: particle
    integer(I4B), intent(in) :: np !< index of the particle

    if (.not. allocated(this%exits)) return
    if (np > size(this%exits)) return
    if (.not. allocated(this%exits(np)%exits)) return
    call move_alloc(this%exits(np)%exits, particle%exits)
    particle%nexits = this%exits(np)%nexits
  end subroutine restore_exits

  !> @brief No-op flow calculation for exchange PRP.
  !!
  !! Exchange PRP particles are transferred from other models, and the
  !! exchange adds their mass to the budget.
  subroutine exg_prp_cq_simrate(this, hnew, flowja, imover)
    class(ExgPrtPrpType) :: this
    real(DP), dimension(:), intent(in) :: hnew
    real(DP), dimension(:), intent(inout) :: flowja
    integer(I4B), intent(in) :: imover
  end subroutine exg_prp_cq_simrate

  !> @brief No-op budget method for exchange PRP.
  !! Likewise about the STORAGE term accounting.
  subroutine exg_prp_bd(this, model_budget)
    use BudgetModule, only: BudgetType
    class(ExgPrtPrpType) :: this
    type(BudgetType), intent(inout) :: model_budget
  end subroutine exg_prp_bd

  !> @brief No-op flow output method for exchange PRP.
  !! No contribution to budget, no need to write output.
  subroutine exg_prp_ot_model_flows(this, icbcfl, ibudfl, icbcun, imap)
    class(ExgPrtPrpType) :: this
    integer(I4B), intent(in) :: icbcfl
    integer(I4B), intent(in) :: ibudfl
    integer(I4B), intent(in) :: icbcun
    integer(I4B), dimension(:), optional, intent(in) :: imap
  end subroutine exg_prp_ot_model_flows

  !> @brief Log the release scheduled for this time step.
  subroutine log_release(this)
    class(PrtPrpType), intent(inout) :: this !< prp
    if (this%iprpak > 0) then
      write (this%iout, "(1x,/1x,a,1x,i0)") &
        'PARTICLE RELEASE FOR PRP', this%ibcnum
      call this%schedule%log(this%iout)
    end if
  end subroutine log_release

  !> @brief Get a release point's x and y in model coordinates.
  !!
  !! Release points are stored as given in the input. Local x and
  !! y are relative to the cell specified for the release point.
  !<
  subroutine get_release_xy(this, ip, x, y)
    class(PrtPrpType), intent(inout) :: this !< this instance
    integer(I4B), intent(in) :: ip !< release point index
    real(DP), intent(out) :: x, y !< model coordinates
    ! local
    integer(I4B) :: icu, irow, icol, ilay, icpl
    real(DP), allocatable :: polyverts(:, :)

    x = this%rptx(ip)
    y = this%rpty(ip)
    if (.not. (this%localxy .or. this%localxyoff)) return

    icu = this%dis%get_nodeuser(this%rptnode(ip))
    select type (dis => this%dis)
    type is (DisType)
      call get_ijk(icu, dis%nrow, dis%ncol, dis%nlay, irow, icol, ilay)
      if (this%localxy) then
        x = (x - DHALF) * dis%delr(icol)
        y = (y - DHALF) * dis%delc(irow)
      end if
      x = dis%cellx(icol) + x
      y = dis%celly(irow) + y
    type is (DisvType)
      if (this%localxy) then
        call dis%get_polyverts(this%rptnode(ip), polyverts)
        call local_to_polygon(polyverts, x, y)
      else
        call get_jk(icu, dis%ncpl, dis%nlay, icpl, ilay)
        x = dis%cellxy(1, icpl) + x
        y = dis%cellxy(2, icpl) + y
      end if
    end select
  end subroutine get_release_xy

  !> @brief Verify that the release point is in its cell horizontally.
  !!
  !! Store an error if the release point's x and y lie outside the
  !! cell's polygon.
  !!
  !! Exact comparisons are unreliable when coordinates are rotated,
  !! computed, or large relative to the cell's size: points on or
  !! very close to a cell face could be rejected as outside the cell.
  !! A point may lie outside each face by a small fraction of the
  !! cell's horizontal extent.
  !<
  subroutine validate_release_point_xy(this, ip)
    class(PrtPrpType), intent(inout) :: this !< this instance
    integer(I4B), intent(in) :: ip !< release point index
    ! local
    integer(I4B) :: ic
    real(DP) :: x, y
    real(DP), allocatable :: polyverts(:, :)
    real(DP) :: cellsize, tol

    ic = this%rptnode(ip)
    call this%get_release_xy(ip, x, y)
    call this%fmi%dis%get_polyverts(ic, polyverts)
    ! The point-in-polygon tolerance applies to a cross product, the
    ! edge length times the distance from the edge, so it is squared.
    cellsize = max(maxval(polyverts(1, :)) - minval(polyverts(1, :)), &
                   maxval(polyverts(2, :)) - minval(polyverts(2, :)))
    tol = cellsize * cellsize * RELTOL
    if (.not. point_in_polygon(x, y, polyverts, tol)) then
      write (errmsg, '(a,g0,a,g0,a,i0)') &
        'Error: release point (x=', x, ', y=', y, ') is not in cell ', &
        this%dis%get_nodeuser(ic)
      call store_error(errmsg, terminate=.false.)
    end if
    deallocate (polyverts)
  end subroutine validate_release_point_xy

  !> @brief Verify that the release point is in its cell vertically.
  !!
  !! Terminate with an error if the release point lies above or below
  !! the cell's top or bottom by more than a small fraction of the
  !! cell's thickness. The cell and z can depend on heads at release
  !! time, so this check runs at each release.
  !<
  subroutine validate_release_point_z(this, ic, z)
    class(PrtPrpType), intent(inout) :: this !< this instance
    integer(I4B), intent(in) :: ic !< cell index
    real(DP), intent(in) :: z !< release point z
    ! local
    real(DP) :: ztol

    ztol = (this%dis%top(ic) - this%dis%bot(ic)) * RELTOL
    if (z > this%dis%top(ic) + ztol) then
      write (errmsg, '(a,g0,a,i0,a,g0,a)') &
        'Error: release point (z=', z, ') is above the top of cell ', &
        this%dis%get_nodeuser(ic), ' (z=', this%dis%top(ic), ')'
      call store_error(errmsg, terminate=.false.)
      call store_error_filename(this%input_fname)
    else if (z < this%dis%bot(ic) - ztol) then
      write (errmsg, '(a,g0,a,i0,a,g0,a)') &
        'Error: release point (z=', z, ') is below the bottom of cell ', &
        this%dis%get_nodeuser(ic), ' (z=', this%dis%bot(ic), ')'
      call store_error(errmsg, terminate=.false.)
      call store_error_filename(this%input_fname)
    end if
  end subroutine validate_release_point_z

  !> Release a particle at the specified time.
  !!
  !! Releasing a particle entails validating the particle's
  !! coordinates and settings, transforming its coordinates
  !! if needed, initializing the particle's initial tracking
  !! time to the given release time, storing the particle in
  !! the particle store (from which the PRT model will later
  !! retrieve it, apply the tracking method, and check it in
  !! again), and accumulating the particle's mass (the total
  !! mass released from each release point is calculated for
  !! budget reporting).
  !<
  subroutine release(this, ip, trelease)
    ! dummy
    class(PrtPrpType), intent(inout) :: this !< this instance
    integer(I4B), intent(in) :: ip !< particle index
    real(DP), intent(in) :: trelease !< release time
    ! local
    integer(I4B) :: np
    type(ParticleType), pointer :: particle

    call this%initialize_particle(particle, ip, trelease)
    np = this%nparticles + 1
    this%nparticles = np
    call this%particles_staging%put(particle, np)
    deallocate (particle)
    this%rptm(ip) = this%rptm(ip) + DONE ! TODO configurable mass

  end subroutine release

  subroutine initialize_particle(this, particle, ip, trelease)
    use ParticleModule, only: TERM_UNRELEASED
    class(PrtPrpType), intent(inout) :: this !< this instance
    type(ParticleType), pointer, intent(inout) :: particle !< the particle
    integer(I4B), intent(in) :: ip !< particle index
    real(DP), intent(in) :: trelease !< release time
    ! local
    logical(LGP) :: draped
    integer(I4B) :: irow, icol, ilay, icpl
    integer(I4B) :: ic, icu, ic_old
    real(DP) :: x, y, z
    ! formats
    character(len=*), parameter :: fmticterr = &
      "('Error in ',a,': Flow model interface does not contain ICELLTYPE. &
      &ICELLTYPE is required for PRT to distinguish convertible cells &
      &from confined cells if LOCAL_Z release coordinates are provided. &
      &Make sure a GWFGRID entry is configured in the PRT FMI package.')"

    ic = this%rptnode(ip)

    call create_particle(particle)

    if (size(this%boundname) /= 0) then
      particle%name = this%boundname(ip)
    else
      particle%name = ''
    end if

    particle%irpt = ip
    particle%istopweaksink = this%istopweaksink
    particle%istopzone = this%istopzone
    particle%idrymeth = this%idrymeth
    particle%istatus = 0 ! status 0 until tracking starts

    ! If the cell is inactive, either drape the particle
    ! to the top-most active cell beneath it if drape is
    ! enabled, or else terminate permanently unreleased.
    draped = .false.
    if (this%ibound(ic) == 0) then
      ic_old = ic
      if (this%drape) then
        call this%dis%highest_active(ic, this%ibound)
        draped = ic /= ic_old
        if (.not. draped .and. this%ibound(ic) == 0) then
          ! negative unreleased status signals to the
          ! tracking method that we haven't yet saved
          ! a termination record, it needs to do so.
          particle%istatus = -1 * TERM_UNRELEASED
        end if
      else
        particle%istatus = -1 * TERM_UNRELEASED
      end if
    end if

    icu = this%dis%get_nodeuser(ic)
    particle%icu = icu
    select type (dis => this%dis)
    type is (DisType)
      call get_ijk(icu, dis%nrow, dis%ncol, dis%nlay, irow, icol, ilay)
    type is (DisvType)
      call get_jk(icu, dis%ncpl, dis%nlay, icpl, ilay)
    end select
    particle%ilay = ilay
    particle%izone = this%rptzone(ic)

    ! if the particle was draped to this cell, set the z coord to
    ! the effective top of the cell. if it was not draped, and is
    ! a local z coord, calculate the corresponding model z coord.
    if (draped) then
      z = this%fmi%dis%bot(ic) + &
          this%fmi%gwfsat(ic) * &
          (this%fmi%dis%top(ic) - this%fmi%dis%bot(ic))
    else if (this%localz) then
      z = this%fmi%dis%bot(ic) + &
          this%rptz(ip) * &
          this%fmi%gwfsat(ic) * &
          (this%fmi%dis%top(ic) - this%fmi%dis%bot(ic))
    else
      z = this%rptz(ip)
    end if

    call this%get_release_xy(ip, x, y)

    if (this%ichkmeth == 2) then
      call this%validate_release_point_xy(ip)
      if (count_errors() > 0) call store_error_filename(this%input_fname)
    end if
    if (this%ichkmeth > 0) &
      call this%validate_release_point_z(ic, z)

    particle%x = x
    particle%y = y
    particle%z = z
    particle%trelease = trelease

    ! Set stop time to earlier of STOPTIME and STOPTRAVELTIME
    if (this%stoptraveltime == huge(1d0)) then
      particle%tstop = this%stoptime
    else
      particle%tstop = particle%trelease + this%stoptraveltime
      if (this%stoptime < particle%tstop) particle%tstop = this%stoptime
    end if

    particle%ttrack = particle%trelease
    particle%tusertime = -huge(DONE)
    particle%itrdomain(LEVEL_MODEL) = 0
    particle%iboundary(LEVEL_MODEL) = 0
    particle%itrdomain(LEVEL_FEATURE) = ic
    particle%iboundary(LEVEL_FEATURE) = 0
    particle%itrdomain(LEVEL_SUBFEATURE) = 0
    particle%iboundary(LEVEL_SUBFEATURE) = 0
    particle%frctrn = this%frctrn
    particle%iexmeth = this%iexmeth
    particle%extend = this%extend
    particle%icycwin = this%icycwin
    particle%extol = this%extol
    particle%transferred = .false.

  end subroutine initialize_particle

  !> @brief Convert local x and y in the unit square to a point in a polygon.
  !!
  !! The unit square is scaled to the polygon's bounding box, then the
  !! box is shrunk onto the polygon. Each point moves along the line from
  !! the polygon's centroid, such that the edge of the box moves to the
  !! edge of the polygon. If the polygon is convex, all points are in it
  !! and distinct points stay distinct. If it is a rectangle aligned with
  !! the x and y axes, the points don't move.
  !<
  subroutine local_to_polygon(polyverts, x, y)
    real(DP), intent(in) :: polyverts(:, :) !< polygon vertices
    real(DP), intent(inout) :: x, y !< local in, model out
    ! local
    integer(I4B) :: i, inext, nvert
    real(DP) :: origin(2), extent(2), centroid(2), d(2), a(2), b(2)
    real(DP) :: cross, area2, fbox, fpoly

    nvert = size(polyverts, 2)
    origin = minval(polyverts, dim=2)
    extent = maxval(polyverts, dim=2) - origin

    ! centroid relative to the box's lower left corner
    centroid = DZERO
    area2 = DZERO
    do i = 1, nvert
      inext = mod(i, nvert) + 1
      a = polyverts(:, i) - origin
      b = polyverts(:, inext) - origin
      cross = a(1) * b(2) - b(1) * a(2)
      centroid = centroid + (a + b) * cross
      area2 = area2 + cross
    end do
    centroid = centroid / (DTHREE * area2)

    ! distance from the centroid as a fraction of the
    ! distance to the edge of the box and the polygon
    d = (/x, y/) * extent - centroid
    fbox = max(maxval(d / (extent - centroid)), maxval(-d / centroid))
    fpoly = DZERO
    do i = 1, nvert
      inext = mod(i, nvert) + 1
      a = polyverts(:, i) - origin
      b = polyverts(:, inext) - polyverts(:, i)
      cross = b(1) * (a(2) - centroid(2)) - b(2) * (a(1) - centroid(1))
      if (cross /= DZERO) &
        fpoly = max(fpoly, (b(1) * d(2) - b(2) * d(1)) / cross)
    end do
    if (fpoly > DZERO) d = d * fbox / fpoly

    x = origin(1) + centroid(1) + d(1)
    y = origin(2) + centroid(2) + d(2)
  end subroutine local_to_polygon

  !> @brief Read and prepare period data for particle input
  subroutine prp_rp(this)
    ! modules
    use TdisModule, only: kper
    use MemoryManagerModule, only: mem_setptr
    use CharacterStringModule, only: CharacterStringType
    ! dummy variables
    class(PrtPrpType), intent(inout) :: this
    ! local variables
    type(CharacterStringType), dimension(:), contiguous, &
      pointer :: settings
    integer(I4B), pointer :: iper, nlist
    integer(I4B) :: n

    ! return if no period block was loaded for this period
    call mem_setptr(iper, 'IPER', this%input_mempath)
    if (iper /= kper) return

    ! set input context pointers
    call mem_setptr(nlist, 'NBOUND', this%input_mempath)
    call mem_setptr(settings, 'SETTING', this%input_mempath)

    ! Store period block configuration for fill-forward.
    if (allocated(this%period_block_lines)) deallocate (this%period_block_lines)
    allocate (this%period_block_lines(nlist))
    do n = 1, nlist
      this%period_block_lines(n) = settings(n)
    end do
  end subroutine prp_rp

  !> @brief No-op RP method override for exchange PRP.
  subroutine exg_prp_rp(this)
    class(ExgPrtPrpType), intent(inout) :: this
  end subroutine exg_prp_rp

  !> @brief Calculate flow between package and model.
  subroutine prp_cq_simrate(this, hnew, flowja, imover)
    ! modules
    use TdisModule, only: delt
    ! dummy variables
    class(PrtPrpType) :: this
    real(DP), dimension(:), intent(in) :: hnew
    real(DP), dimension(:), intent(inout) :: flowja !< flow between package and model
    integer(I4B), intent(in) :: imover !< flag indicating if the mover package is active
    ! local variables
    integer(I4B) :: i
    integer(I4B) :: node
    integer(I4B) :: idiag
    real(DP) :: rrate

    ! If no boundaries, skip flow calculations.
    if (this%nbound <= 0) return

    ! Loop through each boundary calculating flow.
    do i = 1, this%nbound
      node = this%nodelist(i)
      rrate = DZERO
      ! If cell is no-flow or constant-head, then ignore it.
      if (node > 0) then
        ! Calculate the flow rate into the cell.
        idiag = this%dis%con%ia(node)
        rrate = this%rptm(i) * (DONE / delt) ! reciprocal of tstp length
        flowja(idiag) = flowja(idiag) + rrate
      end if

      ! Save simulated value to simvals array.
      this%simvals(i) = rrate
    end do
  end subroutine prp_cq_simrate

  subroutine define_listlabel(this)
    class(PrtPrpType), intent(inout) :: this
    ! not implemented, not used
  end subroutine define_listlabel

  !> @brief Indicates whether observations are supported.
  logical function prp_obs_supported(this)
    class(PrtPrpType) :: this
    prp_obs_supported = .true.
  end function prp_obs_supported

  !> @brief Store supported observations
  subroutine prp_df_obs(this)
    ! dummy
    class(PrtPrpType) :: this
    ! local
    integer(I4B) :: indx
    call this%obs%StoreObsType('prp', .true., indx)
    this%obs%obsData(indx)%ProcessIdPtr => DefaultObsIdProcessor

    ! Store obs type and assign procedure pointer
    ! for to-mvr observation type.
    call this%obs%StoreObsType('to-mvr', .true., indx)
    this%obs%obsData(indx)%ProcessIdPtr => DefaultObsIdProcessor
  end subroutine prp_df_obs

  !> @brief Set options specific to PrtPrpType
  subroutine prp_options(this)
    ! -- modules
    use ConstantsModule, only: LENVARNAME, DZERO, MNORMAL
    use MemoryManagerExtModule, only: mem_set_value
    use OpenSpecModule, only: access, form
    use InputOutputModule, only: getunit, openfile
    use PrtPrpInputModule, only: PrtPrpParamFoundType
    ! -- dummy variables
    class(PrtPrpType), intent(inout) :: this
    ! -- local variables
    character(len=LENVARNAME), dimension(3) :: drytrack_method = &
      &[character(len=LENVARNAME) :: 'DROP', 'STOP', 'STAY']
    character(len=LENVARNAME), dimension(3) :: coorcheck_method = &
      &[character(len=LENVARNAME) :: 'NONE', 'EAGER', 'LAZY']
    character(len=LINELENGTH) :: trackfile, trackcsvfile, fname
    type(PrtPrpParamFoundType) :: found
    character(len=*), parameter :: fmtextolwrn = &
      "('WARNING: EXIT_SOLVE_TOLERANCE is set to ',g10.3,' &
      &which is much greater than the default value of ',g10.3,'. &
      &The tolerance that strikes the best balance between accuracy &
      &and runtime is problem-dependent. Since the variable being &
      &solved varies from 0 to 1, tolerance values much less than 1 &
      &typically give the best results.')"

    ! source base class options
    call this%BndExtType%source_options()

    ! update defaults from input context
    call mem_set_value(this%stoptime, 'STOPTIME', this%input_mempath, &
                       found%stoptime)
    call mem_set_value(this%stoptraveltime, 'STOPTRAVELTIME', &
                       this%input_mempath, found%stoptraveltime)
    call mem_set_value(this%istopweaksink, 'ISTOPWEAKSINK', this%input_mempath, &
                       found%istopweaksink)
    call mem_set_value(this%istopzone, 'ISTOPZONE', this%input_mempath, &
                       found%istopzone)
    call mem_set_value(this%drape, 'DRAPE', this%input_mempath, &
                       found%drape)
    call mem_set_value(this%idrymeth, 'IDRYMETH', this%input_mempath, &
                       drytrack_method, found%idrymeth)
    call mem_set_value(trackfile, 'TRACKFILE', this%input_mempath, &
                       found%trackfile)
    call mem_set_value(trackcsvfile, 'TRACKCSVFILE', this%input_mempath, &
                       found%trackcsvfile)
    call mem_set_value(this%localz, 'LOCALZ', this%input_mempath, &
                       found%localz)
    call mem_set_value(this%localxy, 'LOCALXY', this%input_mempath, &
                       found%localxy)
    call mem_set_value(this%localxyoff, 'LOCALXYOFF', this%input_mempath, &
                       found%localxyoff)
    call mem_set_value(this%extend, 'EXTEND', this%input_mempath, &
                       found%extend)
    call mem_set_value(this%extol, 'EXTOL', this%input_mempath, &
                       found%extol)
    call mem_set_value(this%rttol, 'RTTOL', this%input_mempath, &
                       found%rttol)
    call mem_set_value(this%rtfreq, 'RTFREQ', this%input_mempath, &
                       found%rtfreq)
    call mem_set_value(this%frctrn, 'FRCTRN', this%input_mempath, &
                       found%frctrn)
    call mem_set_value(this%iexmeth, 'IEXMETH', this%input_mempath, &
                       found%iexmeth)
    call mem_set_value(this%ichkmeth, 'ICHKMETH', this%input_mempath, &
                       coorcheck_method, found%ichkmeth)
    call mem_set_value(this%icycwin, 'ICYCWIN', this%input_mempath, found%icycwin)

    ! update internal state and validate input
    if (found%idrymeth) then
      if (this%idrymeth == 0) then
        write (errmsg, '(a)') 'Unsupported dry tracking method. &
          &DRY_TRACKING_METHOD must be "DROP", "STOP", or "STAY"'
        call store_error(errmsg)
      else
        ! adjust for method zero indexing
        this%idrymeth = this%idrymeth - 1
      end if
    end if

    if (found%extol) then
      if (this%extol <= DZERO) &
        call store_error('EXIT_SOLVE_TOLERANCE MUST BE POSITIVE')
      if (this%extol > DEM2) then
        write (warnmsg, fmt=fmtextolwrn) &
          this%extol, DEFAULT_EXIT_SOLVE_TOLERANCE
        call store_warning(warnmsg)
      end if
    end if

    if (found%rttol) then
      if (this%rttol <= DZERO) &
        call store_error('RELEASE_TIME_TOLERANCE MUST BE POSITIVE')
    else
      this%rttol = get_default_rttol()
    end if

    if (found%rtfreq) then
      if (this%rtfreq <= DZERO) &
        call store_error('RELEASE_TIME_FREQUENCY MUST BE POSITIVE')
    end if

    if (found%iexmeth) then
      if (.not. (this%iexmeth /= 1 .or. this%iexmeth /= 2)) &
        call store_error('DEV_EXIT_SOLVE_METHOD MUST BE &
          &1 (BRENT) OR 2 (CHANDRUPATLA)')
    end if

    if (found%ichkmeth) then
      if (this%ichkmeth == 0) then
        write (errmsg, '(a)') 'Unsupported coordinate check method. &
          &COORDINATE_CHECK_METHOD must be "NONE", "EAGER", or "LAZY"'
        call store_error(errmsg)
      else
        ! adjust for method zero based indexing
        this%ichkmeth = this%ichkmeth - 1
      end if
    end if

    if (this%localxy .and. this%localxyoff) &
      call store_error('LOCAL_XY and LOCAL_XY_OFFSET may not both be specified')

    if (this%localxy .or. this%localxyoff) then
      select type (dis => this%dis)
      type is (DisType)
      type is (DisvType)
      class default
        call store_error('LOCAL_XY and LOCAL_XY_OFFSET require a DIS or &
          &DISV grid')
      end select
    end if

    if (found%icycwin) then
      if (this%icycwin < 0) &
        call store_error('CYCLE_DETECTION_WINDOW MUST BE NON-NEGATIVE')
    end if

    ! fileout options
    if (found%trackfile) then
      this%itrkout = getunit()
      call openfile(this%itrkout, this%iout, trackfile, 'DATA(BINARY)', &
                    form, access, filstat_opt='REPLACE', &
                    mode_opt=MNORMAL)
      ! open and write ascii header spec file
      this%itrkhdr = getunit()
      fname = trim(trackfile)//'.hdr'
      call openfile(this%itrkhdr, this%iout, fname, 'CSV', &
                    filstat_opt='REPLACE', mode_opt=MNORMAL)
      write (this%itrkhdr, '(a,/,a)') TRACKHEADER, TRACKDTYPES
    end if

    if (found%trackcsvfile) then
      this%itrkcsv = getunit()
      call openfile(this%itrkcsv, this%iout, trackcsvfile, 'CSV', &
                    filstat_opt='REPLACE')
      write (this%itrkcsv, '(a)') TRACKHEADER
    end if

    ! terminate if any errors were detected
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if

    ! log found options
    call this%prp_log_options(found, trackfile, trackcsvfile)

    ! Create release schedule now that we know
    ! the coincident release time tolerance
    this%schedule => create_release_schedule(tolerance=this%rttol)
  end subroutine prp_options

  !> @brief No-op options method override for exchange PRP.
  !! Just creates an empty release schedule.
  subroutine exg_prp_options(this)
    class(ExgPrtPrpType), intent(inout) :: this
    this%rttol = get_default_rttol()
    this%schedule => create_release_schedule(tolerance=this%rttol)
  end subroutine exg_prp_options

  !> @brief Log options specific to PrtPrpType
  subroutine prp_log_options(this, found, trackfile, trackcsvfile)
    ! -- modules
    use PrtPrpInputModule, only: PrtPrpParamFoundType
    ! -- dummy variables
    class(PrtPrpType), intent(inout) :: this
    type(PrtPrpParamFoundType), intent(in) :: found
    character(len=*), intent(in) :: trackfile
    character(len=*), intent(in) :: trackcsvfile
    ! -- local variables
    ! formats
    character(len=*), parameter :: fmttrkbin = &
      "(4x, 'PARTICLE TRACKS WILL BE SAVED TO BINARY FILE: ', a, /4x, &
    &'OPENED ON UNIT: ', I0)"
    character(len=*), parameter :: fmttrkcsv = &
      "(4x, 'PARTICLE TRACKS WILL BE SAVED TO CSV FILE: ', a, /4x, &
    &'OPENED ON UNIT: ', I0)"
    character(len=*), parameter :: fmtrttol = &
      "(4x, 'RELEASE TIME TOLERANCE = ', G0, &
    &' (', a, ')')"

    write (this%iout, '(1x,a)') 'PROCESSING PARTICLE INPUT OPTIONS'

    if (found%frctrn) then
      write (this%iout, '(4x,a)') &
        'IF DISV, TRACKING WILL USE THE TERNARY METHOD REGARDLESS OF CELL TYPE'
    end if

    if (found%trackfile) then
      write (this%iout, fmttrkbin) trim(adjustl(trackfile)), this%itrkout
    end if

    if (found%trackcsvfile) then
      write (this%iout, fmttrkcsv) trim(adjustl(trackcsvfile)), this%itrkcsv
    end if

    if (found%rttol) then
      write (this%iout, fmtrttol) this%rttol, 'SPECIFIED'
    else
      write (this%iout, fmtrttol) this%rttol, 'DEFAULT'
    end if

    write (this%iout, '(1x,a)') 'END OF PARTICLE INPUT OPTIONS'
  end subroutine prp_log_options

  !> @brief Default release time coincidence tolerance.
  !!
  !! Scales with the simulation length, so it is independent of time
  !! units and constant for the run (including with ATS). Releases in
  !! extended tracking can occur after the simulation's end, but the
  !! release schedule also applies a relative floor (~100 ulps of the
  !! release time), which only exceeds this default for times beyond
  !! ~1e5 times the simulation length, so no special handling needed.
  !! If the simulation has zero length, fall back to a fixed value.
  !<
  function get_default_rttol() result(tol)
    use TdisModule, only: totalsimtime
    real(DP) :: tol
    if (totalsimtime > DZERO) then
      tol = DEFAULT_RELEASE_TIME_TOLERANCE * totalsimtime
    else
      tol = FALLBACK_RELEASE_TIME_TOLERANCE
    end if
  end function get_default_rttol

  !> @brief Set dimensions specific to PrtPrpType
  subroutine prp_dimensions(this)
    ! modules
    use MemoryManagerExtModule, only: mem_set_value
    use PrtPrpInputModule, only: PrtPrpParamFoundType
    ! dummy variables
    class(PrtPrpType), intent(inout) :: this
    ! local variables
    type(PrtPrpParamFoundType) :: found

    call mem_set_value(this%nreleasepoints, 'NRELEASEPTS', this%input_mempath, &
                       found%nreleasepts)
    call mem_set_value(this%nreleasetimes, 'NRELEASETIMES', this%input_mempath, &
                       found%nreleasetimes)

    write (this%iout, '(1x,a)') 'PROCESSING PARTICLE INPUT DIMENSIONS'
    write (this%iout, '(4x,a,i0)') 'NRELEASEPTS = ', this%nreleasepoints
    write (this%iout, '(4x,a,i0)') 'NRELEASETIMES = ', this%nreleasetimes
    write (this%iout, '(1x,a)') 'END OF PARTICLE INPUT DIMENSIONS'

    ! set maxbound and nbound to nreleasepts
    this%maxbound = this%nreleasepoints
    this%nbound = this%nreleasepoints

    call this%prp_allocate_arrays()
    call this%prp_packagedata()
    call this%prp_releasetimes()
    call this%prp_load_releasetimefrequency()
    call this%prp_load_default_release()
    call this%prp_check_releases()
  end subroutine prp_dimensions

  !> @brief Dimensions method override for exchange PRP.
  !! Just set all dimensions to zero and allocate arrays.
  subroutine exg_prp_dimensions(this)
    class(ExgPrtPrpType), intent(inout) :: this

    this%nreleasepoints = 0
    this%nreleasetimes = 0
    this%maxbound = 0
    this%nbound = 0

    call this%prp_allocate_arrays()
  end subroutine exg_prp_dimensions

  !> @brief Load package data (release points).
  subroutine prp_packagedata(this)
    use MemoryManagerModule, only: mem_setptr
    use MemoryManagerExtModule, only: memorystore_release
    use GeomUtilModule, only: get_node
    use CharacterStringModule, only: CharacterStringType
    ! dummy
    class(PrtPrpType), intent(inout) :: this
    ! local
    integer(I4B), dimension(:), pointer, contiguous :: irptno
    integer(I4B), dimension(:, :), pointer, contiguous :: cellids
    real(DP), dimension(:), pointer, contiguous :: xrpts, yrpts, zrpts
    type(CharacterStringType), dimension(:), pointer, &
      contiguous :: boundnames
    character(len=LENBOUNDNAME) :: bndName, bndNameTemp
    character(len=9) :: cno
    character(len=20) :: cellidstr
    integer(I4B), dimension(:), allocatable :: nboundchk
    integer(I4B), dimension(:), pointer :: cellid
    integer(I4B) :: n, noder, nodeu, rptno

    ! set input context pointers
    call mem_setptr(irptno, 'IRPTNO', this%input_mempath)
    call mem_setptr(cellids, 'CELLID', this%input_mempath)
    call mem_setptr(xrpts, 'XRPT', this%input_mempath)
    call mem_setptr(yrpts, 'YRPT', this%input_mempath)
    call mem_setptr(zrpts, 'ZRPT', this%input_mempath)
    call mem_setptr(boundnames, 'BOUNDNAME', this%input_mempath)

    ! allocate and initialize temporary variables
    allocate (nboundchk(this%nreleasepoints))
    do n = 1, this%nreleasepoints
      nboundchk(n) = 0
    end do

    write (this%iout, '(/1x,a)') 'PROCESSING '//trim(adjustl(this%packName)) &
      //' PACKAGEDATA'

    do n = 1, size(irptno)

      rptno = irptno(n)

      if (rptno < 1 .or. rptno > this%nreleasepoints) then
        write (errmsg, '(a,i0,a,i0,a)') &
          'Expected ', this%nreleasepoints, ' release points. &
          &Points must be numbered from 1 to ', this%nreleasepoints, '.'
        call store_error(errmsg)
        cycle
      end if

      ! increment nboundchk
      nboundchk(rptno) = nboundchk(rptno) + 1

      ! set cellid
      cellid => cellids(:, n)

      ! set node user
      if (this%dis%ndim == 1) then
        nodeu = cellid(1)
      elseif (this%dis%ndim == 2) then
        nodeu = get_node(cellid(1), 1, cellid(2), &
                         this%dis%mshape(1), 1, &
                         this%dis%mshape(2))
      else
        nodeu = get_node(cellid(1), cellid(2), cellid(3), &
                         this%dis%mshape(1), &
                         this%dis%mshape(2), &
                         this%dis%mshape(3))
      end if

      ! set noder
      noder = this%dis%get_nodenumber(nodeu, 1)
      if (noder <= 0) then
        call this%dis%nodeu_to_string(nodeu, cellidstr)
        write (errmsg, '(a)') &
          'Particle release point configured for nonexistent cell: '// &
          trim(adjustl(cellidstr))//'. This cell has IDOMAIN <= 0 and '&
          &'therefore does not exist in the model grid.'
        call store_error(errmsg)
        cycle
      else
        this%rptnode(rptno) = noder
      end if

      if (this%localz .and. (zrpts(n) < 0 .or. zrpts(n) > 1)) then
        call store_error('Local z coordinate must fall in the interval [0, 1]')
        cycle
      end if

      if (this%localxy) then
        if (xrpts(n) < DZERO .or. xrpts(n) > DONE) then
          call store_error('Local x coordinate must fall in the interval [0, 1]')
          cycle
        end if
        if (yrpts(n) < DZERO .or. yrpts(n) > DONE) then
          call store_error('Local y coordinate must fall in the interval [0, 1]')
          cycle
        end if
      end if

      ! set coordinates
      this%rptx(rptno) = xrpts(n)
      this%rpty(rptno) = yrpts(n)
      this%rptz(rptno) = zrpts(n)

      ! With the eager method, check x and y once, here. Draping moves
      ! a point only vertically, so the result can't change after this
      ! unless the release point is changed through the API. The lazy
      ! method checks x and y at each release instead.
      if (this%ichkmeth == 1) call this%validate_release_point_xy(rptno)

      ! set default boundname
      write (cno, '(i9.9)') rptno
      bndName = 'PRP'//cno

      ! read boundnames from file, if provided
      if (this%inamedbound /= 0) then
        bndNameTemp = boundnames(n)
        if (bndNameTemp /= '') bndName = bndNameTemp
      else
        bndName = ''
      end if

      ! set boundname
      this%rptname(rptno) = bndName
    end do

    write (this%iout, '(1x,a)') &
      'END OF '//trim(adjustl(this%packName))//' PACKAGEDATA'

    ! check for duplicate or missing particle release points
    do n = 1, this%nreleasepoints
      if (nboundchk(n) == 0) then
        write (errmsg, '(a,a,1x,i0,a)') 'No data specified for particle ', &
          'release point', n, '.'
        call store_error(errmsg)
      else if (nboundchk(n) > 1) then
        write (errmsg, '(a,1x,i0,1x,a,1x,i0,1x,a)') &
          'Data for particle release point', n, 'specified', nboundchk(n), &
          'times.'
        call store_error(errmsg)
      end if
    end do

    ! terminate if any errors were detected
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if

    ! cleanup
    deallocate (nboundchk)

    call memorystore_release('IRPTNO', this%input_mempath)
    call memorystore_release('CELLID', this%input_mempath)
    call memorystore_release('XRPT', this%input_mempath)
    call memorystore_release('YRPT', this%input_mempath)
    call memorystore_release('ZRPT', this%input_mempath)
    call memorystore_release('BOUNDNAME', this%input_mempath)
  end subroutine prp_packagedata

  !> @brief Load explicitly specified release times.
  subroutine prp_releasetimes(this)
    use TdisModule, only: totalsimtime
    use MemoryManagerModule, only: mem_setptr, get_isize
    ! dummy
    class(PrtPrpType), intent(inout) :: this
    ! local
    real(DP), dimension(:), pointer, contiguous :: time
    integer(I4B) :: n, isize
    real(DP) :: t
    real(DP), allocatable :: times(:)

    if (this%nreleasetimes <= 0) return

    ! check if input array was read
    call get_isize('TIME', this%input_mempath, isize)

    if (isize <= 0) then
      errmsg = "RELEASTIMES block expected when &
        &NRELEASETIMES dimension is non-zero."
      call store_error(errmsg)
      call store_error_filename(this%input_fname)
    end if

    ! set input context pointer
    call mem_setptr(time, 'TIME', this%input_mempath)

    ! make sure times strictly increase, as given
    do n = 2, size(time)
      if (time(n) <= time(n - 1)) then
        errmsg = "RELEASTIMES block entries must strictly increase."
        call store_error(errmsg)
        call store_error_filename(this%input_fname)
        exit
      end if
    end do

    ! Keep only release times that will be used. Drop negative times,
    ! and, unless EXTEND_TRACKING is on, times after the end of the
    ! simulation. Deciding here rather than at each time step keeps
    ! the schedule to the releases that actually happen. Options are
    ! read before dimensions, so EXTEND_TRACKING is known here. A time
    ! just after the end is kept, since the end is a computed sum that
    ! can fall just short of it. The model tracks to such a release.
    allocate (times(0))
    do n = 1, size(time)
      t = time(n)
      if (t < DZERO) then
        write (warnmsg, '(a,g0,a)') &
          'Skipping negative release time (t=', t, ').'
        call store_warning(warnmsg)
        cycle
      else if (t > totalsimtime .and. .not. this%extend .and. &
               .not. is_close(t, totalsimtime)) then
        write (warnmsg, '(a,g0,a)') &
          'Skipping release time falling after the end of the &
          &simulation (t=', t, '). Enable EXTEND_TRACKING to &
          &release particles after the simulation end time.'
        call store_warning(warnmsg)
        cycle
      end if
      times = [times, t]
    end do

    ! register times with the release schedule
    call this%schedule%time_select%extend(times)

    ! deallocate
    deallocate (times)
  end subroutine prp_releasetimes

  !> @brief Release once at t=0 if the input configures no releases.
  !!
  !! The default depends on the input only: no explicit release times,
  !! no release time frequency, and no period blocks. It doesn't depend
  !! on the schedule, which only holds the times that will be used, so
  !! explicit times that are all dropped don't trigger the default.
  !!
  !! The exchange PRP doesn't get this default, on purpose: it carries
  !! particles between models and never calls prp_dimensions.
  !<
  subroutine prp_load_default_release(this)
    ! modules
    use MemoryManagerModule, only: mem_setptr
    ! dummy
    class(PrtPrpType), intent(inout) :: this
    ! local
    logical(LGP), pointer :: hasperiodblocks

    ! a period block counts whatever its number, so blocks numbered
    ! above nper (never loaded) also suppress the default.
    call mem_setptr(hasperiodblocks, 'HASPERIODBLOCKS', this%input_mempath)
    if (this%nreleasetimes > 0) return
    if (this%rtfreq > DZERO) return
    if (hasperiodblocks) return

    ! Add t=0 to the time selection rather than the time step
    ! selection, because the latter would fill forward, releasing
    ! at the start of every period.
    call this%schedule%time_select%extend([DZERO])
  end subroutine prp_load_default_release

  !> @brief Warn if the input configures releases but none will happen.
  !!
  !! Call after release times, the release time frequency and the
  !! default are loaded. Then an empty time selection means no time-based
  !! releases, and IONPER still holds the first period block's number,
  !! or nper + 1 if there is no block to load.
  !<
  subroutine prp_check_releases(this)
    ! modules
    use TdisModule, only: nper
    use MemoryManagerModule, only: mem_setptr
    ! dummy
    class(PrtPrpType), intent(inout) :: this
    ! local
    integer(I4B), pointer :: ionper
    logical(LGP), pointer :: hasperiodblocks
    character(len=:), allocatable :: causes

    call mem_setptr(ionper, 'IONPER', this%input_mempath)
    call mem_setptr(hasperiodblocks, 'HASPERIODBLOCKS', this%input_mempath)

    ! releases at times: kept explicit times, frequency, or default
    if (allocated(this%schedule%time_select%times)) then
      if (size(this%schedule%time_select%times) > 0) return
    end if

    ! releases from a period block within the run
    if (hasperiodblocks .and. ionper <= nper) return

    ! name the causes. one applies, or the default would have released.
    causes = ''
    if (hasperiodblocks) &
      causes = 'all PERIOD blocks are numbered above NPER'
    if (this%nreleasetimes > 0) then
      if (len(causes) > 0) causes = causes//' and '
      causes = causes//'all release times are negative or fall after &
               &the end of the simulation'
    end if
    write (warnmsg, '(a)') 'No particles will be released from package '// &
      trim(this%packName)//': '//causes//'.'
    call store_warning(warnmsg)
  end subroutine prp_check_releases

  !> @brief Load regularly spaced release times if configured.
  subroutine prp_load_releasetimefrequency(this)
    ! modules
    use TdisModule, only: totalsimtime
    ! dummy
    class(PrtPrpType), intent(inout) :: this
    ! local
    real(DP), allocatable :: times(:)

    ! check if a release time frequency is configured
    if (this%rtfreq <= DZERO) return

    ! create array of regularly-spaced release times
    times = arange( &
            start=DZERO, &
            stop=totalsimtime, &
            step=this%rtfreq)

    ! register times with release schedule
    call this%schedule%time_select%extend(times)

    ! make sure times strictly increase
    if (.not. this%schedule%time_select%increasing()) then
      errmsg = "Release times must strictly increase"
      call store_error(errmsg)
      call store_error_filename(this%input_fname)
    end if

    ! deallocate
    deallocate (times)

  end subroutine prp_load_releasetimefrequency

end module PrtPrpModule
