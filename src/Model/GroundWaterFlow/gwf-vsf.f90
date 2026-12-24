module GwfVsfModule
  use KindModule, only: I4B, DP
  use ConstantsModule, only: LENVARNAME, DZERO, DONE, DHALF, DHNOFLO, &
                             LINELENGTH
  use MemoryManagerModule, only: mem_allocate, mem_deallocate
  use MemoryManagerExtModule, only: mem_set_value
  use SimModule, only: store_error, count_errors, store_error_filename
  use NumericalPackageModule, only: NumericalPackageType
  use BaseDisModule, only: DisBaseType
  use GwfNpfModule, only: GwfNpfType
  use GwfNpfFormulationModule, only: GwfNpfFormulationType, VSF_FLOW
  use GwfStoModule, only: GwfStoType
  use GwfStoExtModule, only: GwfStoFormulationType, VSF_STORAGE
  use VsfFlowModule, only: VsfFlowType
  use VsfStorageModule, only: VsfStorageType
  use GwfVsfInputModule, only: GwfVsfParamFoundType
  use VsfSoilModelModule, only: SoilModelType
  use VsfSoilModelFactoryModule, only: init_soil_models, &
                                       get_soil_model, &
                                       destroy_soil_models, &
                                       soil_model_name, &
                                       BROOKS_COREY, HAVERKAMP, VANGENUCHTEN
  implicit none
  private

  public :: GwfVsfType, vsf_cr

  real(DP), parameter :: DSAT_MAX_DEFAULT = 0.2_DP !< default for NEWTON_DSAT_MAX

  type, extends(NumericalPackageType) :: GwfVsfType
    integer(I4B), pointer :: ioutsat => null() !< output unit for writing saturation to binary file (0 when inactive)
    integer(I4B), pointer :: ioutphead => null() !< output unit for writing pressure head to binary file (0 when inactive)
    integer(I4B), pointer :: storage_scheme => null() !< 0 = default, 1 = chord slope, 2 = mod. Picard
    integer(I4B), pointer :: soil_model_id => null() !< 0 = default, 1 = Brooks-Corey, 2 = Haverkamp, 3 = Van Genuchten
    class(SoilModelType), pointer :: soil_model => null() !< the soil model
    integer(I4B), pointer :: soil_model_kr_id => null() !< separate soil model id for relative permeability (development)
    class(SoilModelType), pointer :: soil_model_kr => null() !< alternative soil model for relative permeability (development)
    integer(I4B), pointer :: kr_averaging => null() !< 0 = default, 1 = geometric, 2 = arithm. mean, 3 = upstream
    integer(I4B), dimension(:), pointer, contiguous :: ivarsat => null() !< 0 = standard node, 1 = unsaturated (Richards) node
    real(DP), dimension(:), pointer, contiguous :: porosity => null() !< the volumetric fraction of the pore space
    real(DP), dimension(:), pointer, contiguous :: sat_res => null() !< residual (also irreducible) saturation
    real(DP), dimension(:), pointer, contiguous :: pressure_head => null() !< pressure head
    real(DP), dimension(:), pointer, contiguous :: saturation => null() !< water saturation
    type(GwfNpfType), pointer :: npf => null() !< NPF package, to publish saturation to NPF 'SAT'
    class(VsfFlowType), pointer :: vsf_flow => null() !< the NPF flow extension
    class(VsfStorageType), pointer :: vsf_sto => null() !< the STO storage extension
    real(DP), pointer :: newton_dsat_max => null() !< max change of effective saturation per Newton iteration (0: off)
  contains
    procedure :: vsf_df
    procedure :: vsf_ar
    procedure :: vsf_cq
    procedure :: vsf_ot_dv
    procedure :: vsf_da
    procedure :: vsf_nur
    procedure :: allocate_scalars
    ! private
    procedure, private :: source_options
    procedure, private :: source_griddata
    procedure, private :: check_griddata
  end type GwfVsfType

contains

  !> @brief Create the VSF package object
  !<
  subroutine vsf_cr(vsf_obj, name_model, input_mempath, inunit, iout)
    type(GwfVsfType), pointer, intent(inout) :: vsf_obj !< the newly created VSF package
    character(len=*), intent(in) :: name_model !< the model name
    character(len=*), intent(in) :: input_mempath !< the memory path of IDM
    integer(I4B), intent(in) :: inunit !< the input file unit for VSF
    integer(I4B), intent(in) :: iout !< the output file unit for the model
    ! local
    character(len=*), parameter :: fmtheader = &
      "(1x, /1x, 'VSF -- RICHARDS FLOW PACKAGE, VERSION 1, 3/30/2015', &
       &' INPUT READ FROM MEMPATH: ', A, /)"

    allocate (vsf_obj)

    call vsf_obj%set_names(1, name_model, 'VSF', 'VSF', input_mempath)
    call vsf_obj%allocate_scalars()

    vsf_obj%inunit = inunit
    vsf_obj%iout = iout
    vsf_obj%ioutsat = 0
    vsf_obj%ioutphead = 0
    vsf_obj%storage_scheme = -1
    vsf_obj%soil_model_id = -1
    vsf_obj%soil_model_kr_id = -1
    vsf_obj%kr_averaging = -1

    ! print a message when enabled
    if (inunit > 0) then
      write (iout, fmtheader) input_mempath
    end if

  end subroutine vsf_cr

  !> @brief Allocates, sources from input, and initializes vsf
  !<
  subroutine vsf_df(this, dis, npf, sto)
    class(GwfVsfType), intent(inout) :: this !< this instance
    class(DisBaseType), pointer, intent(inout) :: dis !< the model discretization
    type(GwfNpfType), pointer, intent(inout) :: npf !< the NPF package to interact with
    type(GwfStoType), pointer, intent(inout) :: sto !< the STO package to interact with
    ! local
    class(GwfNpfFormulationType), pointer :: npf_formulation
    class(GwfStoFormulationType), pointer :: sto_ext
    integer(I4B) :: n
    character(len=LINELENGTH) :: errmsg

    this%dis => dis
    this%npf => npf

    ! the XT3D option in the NPF package is not supported with Richards (VSF)
    ! flow
    if (npf%ixt3d /= 0) then
      write (errmsg, '(a,a)') &
        'The XT3D option in the NPF package is not supported with the Variably &
        &Saturated Flow (VSF) package in model ', trim(this%name_model)
      call store_error(errmsg, .true.)
    end if

    ! allocate arrays
    call mem_allocate(this%ivarsat, dis%nodes, "IVARSAT", this%memoryPath)
    call mem_allocate(this%porosity, dis%nodes, 'POROSITY', this%memoryPath)
    call mem_allocate(this%sat_res, dis%nodes, 'SATRES', this%memoryPath)
    call mem_allocate(this%pressure_head, dis%nodes, 'PHEAD', this%memoryPath)
    call mem_allocate(this%saturation, dis%nodes, 'SATURATION', this%memoryPath)

    ! init
    do n = 1, dis%nodes
      this%pressure_head(n) = DHNOFLO
      this%saturation(n) = DHNOFLO
    end do

    ! load from idm
    call this%source_options()
    call this%source_griddata()
    call this%check_griddata(npf)

    ! validate
    do n = 1, dis%nodes
      if (this%ivarsat(n) == 0) then
        write (errmsg, '(a,a)') &
          'Activating Richards flow in part of the model domain is not yet&
          & supported. Modify IVARSAT in VSF package for model ', &
          trim(this%name_model)
        call store_error(errmsg, .true.)
      end if
    end do

    ! set up the soil model(s)
    call init_soil_models(this%porosity, this%sat_res, this%dis, &
                          this%memoryPath, this%input_mempath)
    this%soil_model => get_soil_model(this%soil_model_id)
    this%soil_model_kr => this%soil_model
    if (this%soil_model_kr_id /= this%soil_model_id) then
      ! dev option: separate model for kr
      this%soil_model_kr => get_soil_model(this%soil_model_kr_id)
    end if

    ! inject Richards into NPF:
    allocate (this%vsf_flow)
    call this%vsf_flow%initialize(this%ivarsat, this%kr_averaging, &
                                  this%soil_model_kr, dis, npf)

    npf_formulation => this%vsf_flow
    call npf%add_flow_formulation(npf_formulation, VSF_FLOW)

    ! inject storage calculation
    allocate (this%vsf_sto)
    call this%vsf_sto%initialize(this%ivarsat, this%storage_scheme, &
                                 this%soil_model, dis, sto)

    sto_ext => this%vsf_sto
    call sto%add_sto_formulation(sto_ext, VSF_STORAGE)

  end subroutine vsf_df

  subroutine allocate_scalars(this)
    class(GwfVsfType) :: this

    call this%NumericalPackageType%allocate_scalars()

    call mem_allocate(this%ioutsat, 'IOUTSAT', this%memoryPath)
    call mem_allocate(this%ioutphead, 'IOUTPHEAD', this%memoryPath)
    call mem_allocate(this%soil_model_id, "SOIL_MODEL", this%memoryPath)
    call mem_allocate(this%soil_model_kr_id, "SOIL_MODEL_KR", this%memoryPath)
    call mem_allocate(this%storage_scheme, "STORAGE_SCHEME", this%memoryPath)
    call mem_allocate(this%kr_averaging, "KR_AVERAGING", this%memoryPath)
    call mem_allocate(this%newton_dsat_max, "NEWTON_DSAT_MAX", this%memoryPath)

  end subroutine allocate_scalars

  subroutine source_options(this)
    use VsfFlowModule, only: kr_averaging_name
    use FeatureFlagsModule, only: developmode
    use InputOutputModule, only: getunit, openfile
    use OpenSpecModule, only: access, form
    class(GwfVsfType), intent(inout) :: this
    ! local
    type(GwfVsfParamFoundType) :: found
    character(len=LENVARNAME), dimension(2) :: scheme_name = &
      &[character(len=LENVARNAME) :: 'CHORD-SLOPE', 'MODIFIED-PICARD']
    character(len=LINELENGTH) :: sat_fname, phead_fname
    real(DP), pointer :: kr_smoothing
    real(DP), pointer :: mualem_l

    write (this%iout, '(1x,a)') 'Setting VSF options'

    this%soil_model_id = 0
    call mem_set_value(this%soil_model_id, 'SOIL_MODEL', this%input_mempath, &
                       soil_model_name, found%soil_model)
    if (this%soil_model_id > 0) then
      write (this%iout, '(4x,2a)') 'Soil model set to ', &
        trim(soil_model_name(this%soil_model_id))
    else
      this%soil_model_id = BROOKS_COREY ! default
    end if
    this%soil_model_kr_id = 0
    call mem_set_value(this%soil_model_kr_id, 'MODEL_KR', this%input_mempath, &
                       soil_model_name, found%model_kr)
    if (this%soil_model_kr_id > 0) then
      call developmode('MODEL_KR is a development feature, install the &
        &nightly build or compile from source with IDEVELOPMODE = 1.')
      write (this%iout, '(4x,2a)') &
        'Soil model for relative permeability set to ', &
        trim(soil_model_name(this%soil_model_kr_id))
    else
      this%soil_model_kr_id = this%soil_model_id
    end if

    this%storage_scheme = 0
    if (this%inewton == 0) then
      ! chord-slope and mod. picard only make sense when not newton
      call mem_set_value(this%storage_scheme, 'STORAGE_SCHEME', &
                         this%input_mempath, scheme_name, found%storage_scheme)
    end if
    if (this%storage_scheme > 0) then
      write (this%iout, '(4x,2a)') 'Storage scheme set to ', &
        trim(scheme_name(this%storage_scheme))
    end if

    this%kr_averaging = 0
    call mem_set_value(this%kr_averaging, 'KR_AVERAGING', this%input_mempath, &
                       kr_averaging_name, found%kr_averaging)
    if (this%kr_averaging > 0) then
      write (this%iout, '(4x,2a)') 'Kr weighting set to ', &
        trim(kr_averaging_name(this%kr_averaging))
    end if

    this%newton_dsat_max = DSAT_MAX_DEFAULT
    call mem_set_value(this%newton_dsat_max, 'NEWTON_DSAT_MAX', &
                       this%input_mempath, found%newton_dsat_max)
    if (this%inewton /= 0) then
      if (this%newton_dsat_max < DZERO) then
        call store_error('NEWTON_DSAT_MAX must not be negative.')
      else if (this%newton_dsat_max > DZERO) then
        write (this%iout, '(4x,a,1pg12.5)') &
          'Newton saturation change per outer iteration limited to ', &
          this%newton_dsat_max
      else
        write (this%iout, '(4x,a)') &
          'Newton saturation change limit switched off'
      end if
    end if

    ! KR_SMOOTHING is applied by the Van Genuchten soil model, which reads
    ! it again, so the input copy is kept
    allocate (kr_smoothing)
    kr_smoothing = DZERO
    call mem_set_value(kr_smoothing, 'KR_SMOOTHING', this%input_mempath, &
                       found%kr_smoothing, release=.false.)
    if (found%kr_smoothing) then
      if (this%soil_model_id /= VANGENUCHTEN .and. &
          this%soil_model_kr_id /= VANGENUCHTEN) then
        call store_error('KR_SMOOTHING only applies to the Van Genuchten &
          &soil model.')
      else
        write (this%iout, '(4x,a,1pg12.5)') &
          'Van Genuchten kr smoothed below saturation over a width of ', &
          kr_smoothing
      end if
    end if
    deallocate (kr_smoothing)

    ! DEV_MUALEM_L is applied by the Van Genuchten soil model, which reads
    ! it again, so the input copy is kept
    allocate (mualem_l)
    mualem_l = DHALF
    call mem_set_value(mualem_l, 'MUALEM_L', this%input_mempath, &
                       found%mualem_l, release=.false.)
    if (found%mualem_l) then
      if (this%soil_model_id /= VANGENUCHTEN .and. &
          this%soil_model_kr_id /= VANGENUCHTEN) then
        call store_error('DEV_MUALEM_L only applies to the Van Genuchten &
          &soil model.')
      else
        write (this%iout, '(4x,a,1pg12.5)') &
          'Van Genuchten-Mualem pore-connectivity exponent L set to ', &
          mualem_l
      end if
    end if
    deallocate (mualem_l)

    ! set fileout for saturation
    call mem_set_value(sat_fname, 'SATURATIONFILE', this%input_mempath, &
                       found%saturationfile)
    if (found%saturationfile) then
      write (this%iout, '(4x,3a)') 'Saturation will be written to ', &
        trim(sat_fname), ' based on HEAD save record in Output Control'
      this%ioutsat = getunit()
      call openfile(this%ioutsat, this%iout, trim(sat_fname), &
                    'DATA(BINARY)', form, access, 'REPLACE')
    end if

    ! set fileout for pressure head
    call mem_set_value(phead_fname, 'PHEADFILE', this%input_mempath, &
                       found%pheadfile)

    if (found%pheadfile) then
      write (this%iout, '(4x,3a)') 'Pressure head will be written to ', &
        trim(phead_fname), ' based on HEAD save record in Output Control'
      this%ioutphead = getunit()
      call openfile(this%ioutphead, this%iout, trim(phead_fname), &
                    'DATA(BINARY)', form, access, 'REPLACE')
    end if

    write (this%iout, '(1x,a)') 'End setting VSF options'

  end subroutine source_options

  subroutine source_griddata(this)
    use MemoryManagerExtModule, only: mem_set_value
    class(GwfVsfType), intent(inout) :: this
    ! local
    type(GwfVsfParamFoundType) :: found
    integer(I4B), dimension(:), pointer, contiguous :: map

    map => null()
    if (this%dis%nodes < this%dis%nodesuser) map => this%dis%nodeuser

    call mem_set_value(this%ivarsat, 'IVARSAT', this%input_mempath, &
                       map, found%ivarsat)
    call mem_set_value(this%porosity, 'POROSITY', this%input_mempath, &
                       map, found%porosity)
    call mem_set_value(this%sat_res, 'SATRES', this%input_mempath, &
                       map, found%satres)

  end subroutine source_griddata

  subroutine check_griddata(this, npf)
    class(GwfVsfType), intent(inout) :: this
    type(GwfNpfType) :: npf
    ! local
    integer(I4B) :: n
    integer(I4B) :: nbad
    character(len=LINELENGTH) :: errmsg
    integer(I4B), parameter :: max_reported = 20

    ! TODO_VSF: the iconvert in STO has the same interpretation and
    ! should also be checked. Maybe setting them both back silently is
    ! a satisfactory option?

    ! unsaturated (Richards) nodes require non-convertible NPF cells
    nbad = 0
    do n = 1, this%dis%nodes
      if (this%ivarsat(n) > 0) then
        if (npf%icelltype(n) /= 0) then
          nbad = nbad + 1
          ! only report the first max_reported nodes individually
          if (nbad <= max_reported) then
            write (errmsg, '(a,1x,i0,1x,a)') &
              'VSF node', n, 'is flagged as unsaturated (IVARSAT > 0) but &
              &is configured as convertible (ICELLTYPE /= 0) in NPF. &
              &Unsaturated nodes must have a non-convertible cell type.'
            call store_error(errmsg)
          end if
        end if
      end if
    end do

    ! add a summary if more nodes failed than were reported individually
    if (nbad > max_reported) then
      write (errmsg, '(i0,1x,a,1x,i0,1x,a)') &
        nbad, 'VSF nodes are convertible in NPF; only the first', &
        max_reported, 'are listed above.'
      call store_error(errmsg)
    end if

    ! terminate if errors were encountered
    if (count_errors() > 0) then
      call store_error_filename(this%input_fname)
    end if

  end subroutine check_griddata

  subroutine vsf_ar(this, dis, npf, sto)
    class(GwfVsfType), intent(inout) :: this
    class(DisBaseType), pointer, intent(inout) :: dis !< the model discretization
    type(GwfNpfType), pointer, intent(inout) :: npf !< the NPF package to interact with
    type(GwfStoType), pointer, intent(inout) :: sto !< the STO package to interact with
    ! local
    integer(I4B) :: ipos, n

    do ipos = 1, dis%nja
      npf%iformulation(ipos) = VSF_FLOW
    end do

    do n = 1, dis%nodes
      sto%iformulation(n) = VSF_STORAGE
    end do

  end subroutine vsf_ar

  !> @brief Limit the Newton step per variably saturated cell
  !!
  !! Applied after the solver under-relaxation: when the head change of
  !! this outer iteration changes the effective saturation of a cell by
  !! more than newton_dsat_max, the change is shortened to the pressure head
  !! at which the effective saturation has changed by exactly
  !! newton_dsat_max (inverse of the retention curve). Cells that stay
  !! saturated are not limited.
  !!
  !! The limited cells are deliberately not reported to the solution
  !! (inewtonur, dxmax, locmax are left unchanged): the Newton
  !! under-relaxation convergence shortcut in the solution would otherwise
  !! accept an outer iteration in which a package has not converged. The
  !! limit only shortens steps, so the regular convergence check applies.
  !<
  subroutine vsf_nur(this, neqmod, x, xtemp, dx, inewtonur, dxmax, locmax)
    class(GwfVsfType), intent(inout) :: this
    integer(I4B), intent(in) :: neqmod
    real(DP), dimension(neqmod), intent(inout) :: x
    real(DP), dimension(neqmod), intent(in) :: xtemp
    real(DP), dimension(neqmod), intent(inout) :: dx
    integer(I4B), intent(inout) :: inewtonur !< not set, see above
    real(DP), intent(inout) :: dxmax !< not set, see above
    integer(I4B), intent(inout) :: locmax !< not set, see above
    ! local
    integer(I4B) :: n
    real(DP) :: z, psi0, psi1, se0, se1, dse, step, steplim, sr, setarget

    if (this%newton_dsat_max <= DZERO) return

    do n = 1, this%dis%nodes
      if (this%ivarsat(n) == 0) cycle
      if (this%npf%ibound(n) < 1) cycle
      step = x(n) - xtemp(n)
      if (step == DZERO) cycle
      z = DHALF * (this%dis%bot(n) + this%dis%top(n))
      psi0 = xtemp(n) - z
      psi1 = x(n) - z
      ! fully saturated before and after: no limit
      if (psi0 >= DZERO .and. psi1 >= DZERO) cycle
      sr = this%sat_res(n)
      if (sr >= DONE) cycle
      se0 = (this%soil_model%saturation(psi0, n) - sr) / (DONE - sr)
      se1 = (this%soil_model%saturation(psi1, n) - sr) / (DONE - sr)
      dse = abs(se1 - se0)
      if (dse > this%newton_dsat_max) then
        ! stop where the effective saturation has changed by the limit
        setarget = se0 + sign(this%newton_dsat_max, se1 - se0)
        steplim = this%soil_model%pressure_head(setarget, n) - psi0
        ! guard against round-off: never reverse or lengthen the step
        if (steplim * step <= DZERO .or. abs(steplim) >= abs(step)) cycle
        x(n) = xtemp(n) + steplim
        dx(n) = steplim
      end if
    end do

  end subroutine vsf_nur

  !< @brief Calculate derived variables
  !>
  subroutine vsf_cq(this, hnew)
    class(GwfVsfType), intent(inout) :: this ! this instance
    real(DP), intent(inout), dimension(:) :: hnew !< the updated head
    ! local
    integer(I4B) :: n
    real(DP) :: z, psi

    do n = 1, this%dis%nodes
      if (this%ivarsat(n) == 0) cycle

      ! calculate psi
      z = DHALF * (this%dis%bot(n) + this%dis%top(n))
      psi = hnew(n) - z
      ! calculate saturation
      this%pressure_head(n) = psi
      this%saturation(n) = this%soil_model%saturation(psi, n)
      ! publish to NPF so FMI consumers see the variably saturated value
      this%npf%sat(n) = this%saturation(n)
    end do

  end subroutine vsf_cq

  !> @brief Save data to binary file
  !<
  subroutine vsf_ot_dv(this, idvfl)
    class(GwfVsfType) :: this !, this instance
    integer(I4B), intent(in) :: idvfl !< when > 0, dep. var. is written
    ! local
    character(len=1) :: cdatafmp = ' ', editdesc = ' '
    integer(I4B) :: ibinun
    integer(I4B) :: nvaluesp
    integer(I4B) :: nwidthp

    if (idvfl > 0) then
      if (this%ioutsat /= 0) then
        ibinun = this%ioutsat
        call this%dis%record_array(this%saturation, this%iout, 0, ibinun, &
                                   '      SATURATION', cdatafmp, nvaluesp, &
                                   nwidthp, editdesc, DHNOFLO)
      end if
      if (this%ioutphead /= 0) then
        ibinun = this%ioutphead
        call this%dis%record_array(this%pressure_head, this%iout, 0, ibinun, &
                                   '       PRESSHEAD', cdatafmp, nvaluesp, &
                                   nwidthp, editdesc, DHNOFLO)
      end if
    end if

  end subroutine vsf_ot_dv

  !< @brief Clean up
  !<
  subroutine vsf_da(this)
    use MemoryManagerExtModule, only: memorystore_remove
    use SimVariablesModule, only: idm_context
    class(GwfVsfType), intent(inout) :: this !< this instance

    call mem_deallocate(this%ioutsat)
    call mem_deallocate(this%ioutphead)
    call mem_deallocate(this%soil_model_id)
    call mem_deallocate(this%soil_model_kr_id)
    call mem_deallocate(this%storage_scheme)
    call mem_deallocate(this%kr_averaging)
    call mem_deallocate(this%newton_dsat_max)

    if (this%inunit > 0) then
      call destroy_soil_models()

      call this%vsf_flow%destroy()
      deallocate (this%vsf_flow)

      call this%vsf_sto%destroy()
      deallocate (this%vsf_sto)

      call mem_deallocate(this%ivarsat)
      call mem_deallocate(this%porosity)
      call mem_deallocate(this%sat_res)
      call mem_deallocate(this%pressure_head)
      call mem_deallocate(this%saturation)
    end if

    this%npf => null()

    call memorystore_remove(this%name_model, 'VSF', idm_context)

    call this%NumericalPackageType%da()

  end subroutine vsf_da

end module GwfVsfModule
