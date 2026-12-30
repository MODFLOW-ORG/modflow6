!> @brief Period block keystring-based input loader
!!
!! Each keystring item maps to a typed column in a StructArrayType.
!! A dispatch keyword on each input row selects the target column.
!!
!!   Simple dispatch: keyword matches a DOUBLE/STRING/INTEGER column;
!!   one value token is read into that column.
!!
!!   Compound dispatch: keyword matches a KEYWORD-type column (e.g.
!!   FLOWING_WELL).  The keyword token is stored directly; subsequent
!!   non-KEYWORD body columns are read in order.
!!
!<
module Mf6FileKeystringModule

  use KindModule, only: DP, I4B, LGP
  use ConstantsModule, only: LINELENGTH, LENVARNAME, LENTIMESERIESNAME, &
                             DZERO, DNODATA
  use InputDefinitionModule, only: InputParamDefinitionType
  use ModflowInputModule, only: ModflowInputType
  use CharacterStringModule, only: CharacterStringType
  use MemoryManagerModule, only: mem_setptr, get_isize
  use TimeSeriesManagerModule, only: TimeSeriesManagerType, tsmanager_cr, &
                                     read_value_or_time_series_adv, &
                                     remove_existing_link
  use StructArrayModule, only: StructArrayType, constructStructArray, &
                               idm_input_varname, is_auxval, &
                               find_auxname_index, destructStructArray
  use AsciiInputLoadTypeModule, only: AsciiDynamicPkgLoadBaseType
  use LoadContextModule, only: LoadContextType, is_advanced, &
                               KeystringItemType, ADDR_FEATURE, ADDR_NODE, &
                               ADDR_SUBINDEX, check_developmode_param
  use LoadMf6FileModule, only: LoadMf6FileType
  use BlockParserModule, only: BlockParserType
  use IdmParamMetaModule, only: ParamStampsType, RS_VALUES, RS_SERIES, &
                                tslink_id

  implicit none
  private
  public :: KeystringLoadType

  !> @brief Wraps an allocatable int array for a per-column cache table.
  !<
  type :: IntArrayType
    integer(I4B), dimension(:), allocatable :: vals
  end type IntArrayType

  !> @brief Keystring period block loader
  !!
  !! Leading fixed columns (e.g. CELLID) followed by a dispatch
  !! keyword that routes each input row to a typed item column.
  !!
  !<
  type, extends(AsciiDynamicPkgLoadBaseType) :: KeystringLoadType
    type(TimeSeriesManagerType), pointer :: tsmanager => null()
    type(StructArrayType), pointer :: structarray => null()
    type(LoadContextType) :: ctx !< input load context
    type(LoadMf6FileType) :: static_loader !< persistent static loader
    logical(LGP) :: ts_active !< .true. if TS files are loaded
    integer(I4B) :: nleading !< number of leading (pre-keystring) columns
    ! cached once in allocate_subindex (df()-time), since
    ! ctx%subindex_dependency's named dimension may be released by rp()-time
    integer(I4B), dimension(:), allocatable :: subindex_nfeatures !< per-column feature count (0 = n/a)
    type(IntArrayType), dimension(:), allocatable :: subindex_offsets !< per-column offset table
    integer(I4B), dimension(:), allocatable :: subindex_icol !< per-column subindex SA column
    integer(I4B), dimension(:), allocatable :: subindex_head_icol !< per-column subindex head SA column
    character(len=LENVARNAME) :: subindex_id_varname = '' !< leading column's mf6varname
    integer(I4B), dimension(:), allocatable :: written_col !< stamp column of each item (0 = none)
    integer(I4B), dimension(:), allocatable :: written_item !< keystring item of each stamp column
    type(ParamStampsType) :: written !< write stamps of node-addressed items
  contains
    procedure :: ainit
    procedure :: df
    procedure :: ts_advance
    procedure :: rp
    procedure :: set_tslinkname
    procedure :: allocate_subindex
    procedure :: allocate_permanent_array
    procedure :: allocate_items
    procedure :: allocate_written
    procedure :: stamp_written
    procedure :: stamp_links
    procedure, private :: valid_address
    procedure :: apply_auxiliary
    procedure :: apply_subindex
    procedure :: apply_items
    procedure :: check_developmode
    procedure :: resolve_row_addr
    procedure :: resolve_subindex_offsets
    procedure :: resolve_subindex_address
    procedure :: reset
    procedure :: destroy
    procedure :: create_structarray
  end type KeystringLoadType

contains

  subroutine ainit(this, mf6_input, component_name, component_input_name, &
                   input_name, iperblock, parser, iout)
    use InputOutputModule, only: getunit
    use MemoryManagerModule, only: get_isize, mem_setptr, mem_allocate
    use CharacterStringModule, only: CharacterStringType
    use LoadMf6FileModule, only: LoadMf6FileType
    class(KeystringLoadType), intent(inout) :: this
    type(ModflowInputType), intent(in) :: mf6_input
    character(len=*), intent(in) :: component_name
    character(len=*), intent(in) :: component_input_name
    character(len=*), intent(in) :: input_name
    integer(I4B), intent(in) :: iperblock
    type(BlockParserType), pointer, intent(inout) :: parser
    integer(I4B), intent(in) :: iout
    type(CharacterStringType), dimension(:), pointer, contiguous :: ts_fnames
    type(CharacterStringType), dimension(:), pointer, contiguous :: tsnames
    character(len=LINELENGTH) :: fname
    character(len=LENVARNAME) :: named_bound
    logical(LGP) :: has_named_bound
    integer(I4B) :: n, isize

    call this%DynamicPkgLoadType%init(mf6_input, component_name, &
                                      component_input_name, input_name, &
                                      iperblock, iout)
    this%ts_active = .false.
    this%nleading = 0

    allocate (this%tsmanager)
    call tsmanager_cr(this%tsmanager, iout)

    ! load static input (TS6_FILENAME tag sets static_loader%ts_active)
    call this%static_loader%load(parser, mf6_input, this%nc_vars, &
                                 this%input_name, iout)

    ! add declared TS files to tsmanager
    if (this%static_loader%ts_active) then
      this%ts_active = .true.
      call get_isize('TS6_FILENAME', mf6_input%mempath, isize)
      if (isize > 0) then
        call mem_setptr(ts_fnames, 'TS6_FILENAME', mf6_input%mempath)
        do n = 1, size(ts_fnames)
          fname = ts_fnames(n)
          call this%tsmanager%add_tsfile(fname, getunit())
        end do
      end if
    end if

    ! find a DIMENSIONS parameter to alias as maxbound (skipped for
    ! advanced packages, which get their count from PACKAGEDATA)
    has_named_bound = .false.
    if (.not. is_advanced(mf6_input)) then
      do n = 1, size(mf6_input%param_dfns)
        if (mf6_input%param_dfns(n)%blockname == 'DIMENSIONS') then
          named_bound = trim(mf6_input%param_dfns(n)%mf6varname)
          has_named_bound = .true.
          exit
        end if
      end do
    end if

    ! init load context
    if (has_named_bound) then
      call this%ctx%init(mf6_input, named_bound=named_bound)
    else
      call this%ctx%init(mf6_input)
    end if

    ! params is fully elaborated: leading cols + item names
    this%param_names = this%ctx%params
    this%nparam = size(this%ctx%params)
    this%nleading = this%ctx%nleading
    ! settings are checked as they are read
    call this%ctx%check_developmode(this%input_name, this%nleading)

    ! finalize context setup (allocates NBOUND, NODEULIST, etc.)
    call this%ctx%allocate_arrays()

    ! pre-allocate structarray; reused across all periods
    call this%create_structarray()

    ! time series name of each row, sized to nbound in rp
    call mem_allocate(tsnames, LENTIMESERIESNAME, 0, &
                      'TSLINKNAME_'//tslink_id(this%ctx%blockname), &
                      mf6_input%mempath)

  end subroutine ainit

  subroutine df(this)
    use StructArrayModule, only: StructArrayType
    use MemoryManagerModule, only: mem_setptr, get_isize
    use CharacterStringModule, only: CharacterStringType
    class(KeystringLoadType), intent(inout) :: this
    type(StructArrayType), pointer :: sa
    type(CharacterStringType), dimension(:), pointer, contiguous :: &
      auxnames => null()
    integer(I4B), dimension(:), pointer, contiguous :: row_key => null()
    integer(I4B) :: n, naux
    ! init tsmanager (TDIS now available)
    call this%tsmanager%tsmanager_df()
    ! resolve aux names for PACKAGEDATA AUX TS registration
    call get_isize('AUXILIARY', this%mf6_input%mempath, naux)
    if (naux > 0) call mem_setptr(auxnames, 'AUXILIARY', this%mf6_input%mempath)
    ! link static TS strlocs; preserve for re-registration after reset().
    ! advanced packages address each link by its own block's key column,
    ! not row position, so a later PERIOD override finds an AUX link and
    ! listings report the key
    do n = 1, this%static_loader%ts_sa_count()
      sa => this%static_loader%get_ts_sa(n)
      if (.not. associated(sa)) cycle
      nullify (row_key)
      if (this%ctx%is_advanced) then
        ! key columns are hardcoded for now: PACKAGEDATA IFNO and LAK
        ! OUTLETS OUTLETNO. TODO: look these up from DFN pk/fk metadata
        select case (sa%struct_vectors(1)%idt%blockname)
        case ('PACKAGEDATA')
          call mem_setptr(row_key, 'PACKAGEDATA_IFNO', this%mf6_input%mempath)
        case ('OUTLETS')
          call mem_setptr(row_key, 'OUTLETS_OUTLETNO', this%mf6_input%mempath)
        end select
      end if
      if (associated(row_key)) then
        call sa%ts_update(this%tsmanager, &
                          this%mf6_input%subcomponent_name, &
                          this%ctx%iprpak, this%input_name, &
                          clear_strlocs=.false., auxname_cst=auxnames, &
                          ifno_map=row_key)
      else
        call sa%ts_update(this%tsmanager, &
                          this%mf6_input%subcomponent_name, &
                          this%ctx%iprpak, this%input_name, &
                          clear_strlocs=.false., auxname_cst=auxnames)
      end if
    end do
    ! allocate feature-addressed (DZERO) and node-addressed (DNODATA) items
    call this%allocate_items()
    ! write stamps of node-addressed items
    call this%allocate_written()
    ! subindex df-time dimension fields + permanent arrays
    if (this%ctx%is_advanced) call this%allocate_subindex()
  end subroutine df

  subroutine ts_advance(this)
    class(KeystringLoadType), intent(inout) :: this
    call this%tsmanager%ad()
    call this%stamp_links()
  end subroutine ts_advance

  subroutine rp(this, parser)
    use IdmLoggerModule, only: idm_log_header, idm_log_close
    class(KeystringLoadType), intent(inout) :: this
    type(BlockParserType), pointer, intent(inout) :: parser

    call this%reset()

    call idm_log_header(this%mf6_input%component_name, &
                        this%mf6_input%subcomponent_name, this%iout)

    this%ctx%nbound = &
      this%structarray%read_from_parser_keystring(parser, this%ts_active, &
                                                  this%nleading, this%iout, &
                                                  this%input_name)

    call this%check_developmode()

    ! before the apply routines clear the time series string locations
    call this%set_tslinkname()

    if (this%ctx%is_advanced) call this%apply_auxiliary()
    if (this%ctx%is_advanced) call this%apply_subindex()
    ! apply feature- and node-addressed items
    call this%apply_items()

    if (this%ts_active) then
      call this%structarray%ts_update(this%tsmanager, &
                                      this%mf6_input%subcomponent_name, &
                                      this%ctx%iprpak, this%input_name)
    end if

    call idm_log_close(this%mf6_input%component_name, &
                       this%mf6_input%subcomponent_name, this%iout)
  end subroutine rp

  !> @brief Set the time series name of each row read this period
  !!
  !! TSLINKNAME_<id> holds the time series name of a row whose value is
  !! linked to a time series, and is blank otherwise.
  !<
  subroutine set_tslinkname(this)
    use MemoryManagerModule, only: mem_reallocate
    use StructVectorModule, only: StructVectorType, TSStringLocType
    class(KeystringLoadType), intent(inout) :: this
    type(CharacterStringType), dimension(:), pointer, contiguous :: tsnames
    type(StructVectorType), pointer :: svect
    type(TSStringLocType), pointer :: ts_strloc
    character(len=LENVARNAME) :: varname
    character(len=LENTIMESERIESNAME) :: tsname
    integer(I4B) :: m, n, i, isize, nbound

    varname = 'TSLINKNAME_'//tslink_id(this%ctx%blockname)
    nbound = this%ctx%nbound
    call get_isize(varname, this%mf6_input%mempath, isize)
    call mem_setptr(tsnames, varname, this%mf6_input%mempath)
    if (isize < nbound) then
      call mem_reallocate(tsnames, LENTIMESERIESNAME, nbound, varname, &
                          this%mf6_input%mempath)
      isize = nbound
    end if

    ! reset
    tsname = ''
    do i = 1, isize
      tsnames(i) = tsname
    end do

    ! set linked rows
    do m = 1, this%structarray%count()
      svect => this%structarray%get(m)
      if (.not. svect%idt%timeseries) cycle
      do n = 1, svect%ts_strlocs%count()
        ts_strloc => svect%get_ts_strloc(n)
        i = ts_strloc%row
        if (i < 1 .or. i > nbound) cycle
        tsname = ts_strloc%token(1:LENTIMESERIESNAME)
        tsnames(i) = tsname
      end do
    end do
  end subroutine set_tslinkname

  !> @brief Allocate ctx%subindex_dependency targets (subindex
  !! params excluded from allocate_items), and cache
  !! everything apply_subindex needs every period.
  !<
  subroutine allocate_subindex(this)
    use DefinitionSelectModule, only: get_param_definition_type
    class(KeystringLoadType), intent(inout) :: this
    type(InputParamDefinitionType), pointer :: idt, id_idt
    character(len=LENVARNAME) :: dimname, subindex_tagname
    integer(I4B) :: icol, sa_icol, padj, nfeatures, n
    logical(LGP) :: found

    if (.not. allocated(this%subindex_nfeatures)) then
      allocate (this%subindex_nfeatures(this%structarray%count()))
      allocate (this%subindex_offsets(this%structarray%count()))
      allocate (this%subindex_icol(this%structarray%count()))
      allocate (this%subindex_head_icol(this%structarray%count()))
      this%subindex_nfeatures = 0
      this%subindex_icol = 0
      this%subindex_head_icol = 0
    end if

    padj = 0
    if (this%ctx%has_setting_dispatch) padj = 1

    id_idt => get_param_definition_type(this%mf6_input%param_dfns, &
                                        this%mf6_input%component_type, &
                                        this%mf6_input%subcomponent_type, &
                                        this%ctx%blockname, &
                                        this%param_names(1), &
                                        this%input_name)
    this%subindex_id_varname = trim(id_idt%mf6varname)

    do icol = this%nleading + 1, this%nparam
      if (.not. this%ctx%keystring_items(icol - this%nleading)%is_body) cycle
      idt => get_param_definition_type(this%mf6_input%param_dfns, &
                                       this%mf6_input%component_type, &
                                       this%mf6_input%subcomponent_type, &
                                       this%ctx%blockname, &
                                       this%param_names(icol), &
                                       this%input_name)
      found = this%ctx%subindex_dependency(idt%tagname, dimname, &
                                           subindex_tagname)
      if (.not. found) cycle

      sa_icol = icol + padj
      nfeatures = this%ctx%resolve_item_nfeatures(idt%tagname, dimname, 0)
      if (nfeatures < 1) cycle
      this%subindex_nfeatures(sa_icol) = nfeatures
      this%subindex_offsets(sa_icol)%vals = &
        this%resolve_subindex_offsets(dimname)
      call this%allocate_permanent_array( &
        trim(idt%mf6varname), nfeatures, DZERO)

      ! resolve the subindex column (by ctx-given tag) and this
      ! target's subindex head, both structurally (body_start/head_nbody)
      do n = 1, this%structarray%count()
        if (trim(this%structarray%struct_vectors(n)%idt%tagname) == &
            trim(subindex_tagname)) this%subindex_icol(sa_icol) = n
        if (this%structarray%struct_vectors(n)%head_nbody > 0) then
          if (sa_icol >= this%structarray%struct_vectors(n)%body_start .and. &
              sa_icol < this%structarray%struct_vectors(n)%body_start + &
              this%structarray%struct_vectors(n)%head_nbody) &
            this%subindex_head_icol(sa_icol) = n
        end if
      end do
      ! neither subindex nor head found (misconfigured ctx entry): not a target
      if (this%subindex_icol(sa_icol) == 0 .or. &
          this%subindex_head_icol(sa_icol) == 0) &
        this%subindex_nfeatures(sa_icol) = 0
    end do
  end subroutine allocate_subindex

  !> @brief Allocate a permanent per-feature array named `name` with
  !! init_value, unless already allocated.
  !<
  subroutine allocate_permanent_array(this, name, nfeatures, init_value)
    use MemoryManagerModule, only: mem_allocate
    class(KeystringLoadType), intent(inout) :: this
    character(len=*), intent(in) :: name
    integer(I4B), intent(in) :: nfeatures
    real(DP), intent(in) :: init_value
    real(DP), dimension(:), pointer, contiguous :: featarr => null()
    integer(I4B) :: isize

    call get_isize(name, this%mf6_input%mempath, isize)
    if (isize > 0) return ! already allocated (shouldn't happen; df() runs once)
    call mem_allocate(featarr, nfeatures, name, this%mf6_input%mempath)
    featarr = init_value
  end subroutine allocate_permanent_array

  !> @brief Allocate a permanent array for every IDM-managed item, using
  !! the descriptor's per-item feature count and init value.
  !<
  subroutine allocate_items(this)
    use SimModule, only: count_errors, store_error_filename
    class(KeystringLoadType), intent(inout) :: this
    integer(I4B) :: k

    if (.not. allocated(this%ctx%keystring_items)) return

    do k = 1, size(this%ctx%keystring_items)
      if (.not. this%ctx%keystring_items(k)%idm_managed) cycle
      ! subindex arrays are allocated in allocate_subindex (df-time
      ! dimension); skip here
      if (this%ctx%keystring_items(k)%addr_mode == ADDR_SUBINDEX) cycle
      if (this%ctx%keystring_items(k)%nfeatures < 1) cycle
      call this%allocate_permanent_array( &
        this%ctx%keystring_items(k)%idt%mf6varname, &
        this%ctx%keystring_items(k)%nfeatures, &
        this%ctx%keystring_items(k)%init_value)
    end do
    if (count_errors() > 0) then
      call store_error_filename(this%input_name)
    end if
  end subroutine allocate_items

  !> @brief Allocate write stamps for node-addressed items
  !!
  !! Values given in a block are stamped when read (stamp_written), linked
  !! values each time step their series writes them (stamp_links).
  !<
  subroutine allocate_written(this)
    class(KeystringLoadType), intent(inout) :: this
    character(len=LENVARNAME), dimension(:), allocatable :: varnames
    integer(I4B) :: k, ncol, nfeatures

    if (.not. allocated(this%ctx%keystring_items)) then
      allocate (this%written_col(0))
      allocate (this%written_item(0))
      return
    end if
    allocate (this%written_col(size(this%ctx%keystring_items)))
    this%written_col = 0

    ncol = 0
    nfeatures = 0
    do k = 1, size(this%ctx%keystring_items)
      if (.not. this%ctx%keystring_items(k)%idm_managed) cycle
      if (this%ctx%keystring_items(k)%addr_mode /= ADDR_NODE) cycle
      if (this%ctx%keystring_items(k)%nfeatures < 1) cycle
      ncol = ncol + 1
      this%written_col(k) = ncol
      nfeatures = this%ctx%keystring_items(k)%nfeatures
    end do
    allocate (this%written_item(ncol))
    if (ncol == 0) return

    allocate (varnames(ncol))
    do k = 1, size(this%ctx%keystring_items)
      if (this%written_col(k) < 1) cycle
      varnames(this%written_col(k)) = this%ctx%keystring_items(k)%idt%mf6varname
      this%written_item(this%written_col(k)) = k
    end do
    call this%written%allocate(varnames, nfeatures, this%mf6_input%mempath)
  end subroutine allocate_written

  !> @brief Stamp item k's values given as numbers in this block
  !<
  subroutine stamp_written(this, k, nrows, row_addr)
    class(KeystringLoadType), intent(inout) :: this
    integer(I4B), intent(in) :: k !< keystring item
    integer(I4B), intent(in) :: nrows !< rows read this period
    integer(I4B), dimension(:), intent(in) :: row_addr !< row -> node
    integer(I4B) :: icol, n, i

    icol = this%ctx%keystring_items(k)%sa_icol
    do n = 1, nrows
      i = row_addr(n)
      if (i < 1 .or. i > size(this%written%istep, 2)) cycle
      if (this%structarray%struct_vectors(icol)%dbl1d(n) == DNODATA) cycle
      call this%written%set(this%written_col(k), i, RS_VALUES)
    end do
  end subroutine stamp_written

  !> @brief Stamp the values written by time series links this time step
  !<
  subroutine stamp_links(this)
    use TimeSeriesLinkModule, only: TimeSeriesLinkType
    use InputOutputModule, only: same_word
    class(KeystringLoadType), intent(inout) :: this
    type(TimeSeriesLinkType), pointer :: tslink
    integer(I4B) :: n, col, i, k

    if (.not. allocated(this%written_item)) return
    if (size(this%written_item) == 0) return
    do n = 1, this%tsmanager%CountLinks('BND')
      tslink => this%tsmanager%GetLink('BND', n)
      if (.not. associated(tslink)) cycle
      i = tslink%IRow
      if (i < 1 .or. i > size(this%written%istep, 2)) cycle
      do col = 1, size(this%written_item)
        k = this%written_item(col)
        if (.not. same_word(tslink%Text, &
                            this%ctx%keystring_items(k)%idt%tagname)) cycle
        call this%written%set(col, i, RS_SERIES)
      end do
    end do
  end subroutine stamp_links

  !> @brief Validate ifno against nfeatures, storing an error keyed by
  !! ifno_tagname (the leading column's public tag) if out of range.
  !<
  function valid_address(this, ifno, nfeatures, ifno_tagname, row) result(valid)
    use SimModule, only: store_error
    use SimVariablesModule, only: errmsg
    class(KeystringLoadType), intent(inout) :: this
    integer(I4B), intent(in) :: ifno
    integer(I4B), intent(in) :: nfeatures
    character(len=*), intent(in) :: ifno_tagname
    integer(I4B), intent(in) :: row
    logical(LGP) :: valid

    valid = (ifno >= 1 .and. ifno <= nfeatures)
    if (.not. valid) then
      write (errmsg, '(a,1x,i0,1x,a,1x,i0,1x,a,1x,i0,a)') &
        trim(ifno_tagname), ifno, 'on row', row, &
        'must be greater than 0 and less than or equal to', nfeatures, '.'
      call store_error(errmsg)
    end if
  end function valid_address

  !> @brief Apply PERIOD AUXILIARY settings to the permanent AUX array.
  !! TS-linked rows resolve via the struct array's own ts_strlocs;
  !! literal rows resolve AUXNAME here and clear any stale TS link.
  !<
  subroutine apply_auxiliary(this)
    use DefinitionSelectModule, only: get_param_definition_type
    use StructVectorModule, only: TSStringLocType
    use SimModule, only: count_errors, store_error_filename
    class(KeystringLoadType), intent(inout) :: this
    integer(I4B), pointer :: nbound => null()
    integer(I4B), dimension(:), pointer, contiguous :: period_ifno => null()
    type(CharacterStringType), dimension(:), pointer, contiguous :: &
      period_setting => null()
    type(CharacterStringType), dimension(:), pointer, contiguous :: &
      period_auxname => null()
    type(CharacterStringType), dimension(:), pointer, contiguous :: &
      auxnames => null()
    real(DP), dimension(:, :), pointer, contiguous :: aux => null()
    real(DP), pointer :: bndElem
    type(InputParamDefinitionType), pointer :: idt
    type(TSStringLocType), pointer :: ts_strloc
    integer(I4B) :: i, n, ifno, jj, isize, naux, nfeatures, sa_icol, k, nts
    logical(LGP) :: found
    logical(LGP), dimension(:), allocatable :: handled
    character(len=LINELENGTH) :: setting, auxname, thisauxname
    character(len=LENVARNAME) :: ifno_tagname

    call get_isize('AUXILIARY', this%mf6_input%mempath, naux)
    if (naux <= 0) return

    call get_isize('NBOUND', this%mf6_input%mempath, isize)
    if (isize < 1) return
    call mem_setptr(nbound, 'NBOUND', this%mf6_input%mempath)
    if (nbound <= 0) return

    call get_isize('AUXNAME', this%mf6_input%mempath, isize)
    if (isize < 1) return

    ! leading column's public tag (e.g. MAWNO for MWE), for the error
    ! message below -- its memory-manager key is always IFNO (MF6INTERNAL)
    idt => get_param_definition_type(this%mf6_input%param_dfns, &
                                     this%mf6_input%component_type, &
                                     this%mf6_input%subcomponent_type, &
                                     this%ctx%blockname, &
                                     this%param_names(1), &
                                     this%input_name)
    ifno_tagname = trim(idt%tagname)

    ! AUXILIARY dispatch keyword's own mf6varname (e.g. LAK's
    ! PERIOD_AUXILIARY), since SETTING stores mf6varname, not tagname
    idt => get_param_definition_type(this%mf6_input%param_dfns, &
                                     this%mf6_input%component_type, &
                                     this%mf6_input%subcomponent_type, &
                                     this%ctx%blockname, 'AUXILIARY', &
                                     this%input_name)

    call mem_setptr(period_ifno, 'IFNO', this%mf6_input%mempath)
    call mem_setptr(period_setting, 'SETTING', this%mf6_input%mempath)
    call mem_setptr(period_auxname, 'AUXNAME', this%mf6_input%mempath)
    call mem_setptr(auxnames, 'AUXILIARY', this%mf6_input%mempath)
    call mem_setptr(aux, 'AUX', this%mf6_input%mempath)
    nfeatures = size(aux, 2)

    sa_icol = 0
    do n = 1, this%structarray%count()
      if (is_auxval(this%structarray%struct_vectors(n)%idt)) then
        sa_icol = n
        exit
      end if
    end do
    if (sa_icol == 0) return

    allocate (handled(nbound))
    handled = .false.

    ! TS-linked rows: resolve AUXNAME here too, same as literal rows
    nts = this%structarray%struct_vectors(sa_icol)%ts_strlocs%count()
    do k = 1, nts
      ts_strloc => this%structarray%struct_vectors(sa_icol)%get_ts_strloc(k)
      i = ts_strloc%row
      ifno = period_ifno(i)
      if (.not. this%valid_address(ifno, nfeatures, ifno_tagname, i)) cycle
      auxname = period_auxname(i)
      jj = find_auxname_index(auxname, auxnames, naux)
      if (jj < 1) cycle
      thisauxname = auxnames(jj)
      bndElem => aux(jj, ifno)
      call read_value_or_time_series_adv(ts_strloc%token, ifno, jj, bndElem, &
                                         this%mf6_input%subcomponent_name, &
                                         'AUX', this%tsmanager, &
                                         this%ctx%iprpak, trim(thisauxname))
      handled(i) = .true.
    end do

    ! literal rows: resolve AUXNAME here, clear any stale link, assign
    do i = 1, nbound
      if (handled(i)) cycle
      setting = period_setting(i)
      if (trim(setting) /= trim(idt%mf6varname)) cycle
      ifno = period_ifno(i)
      if (.not. this%valid_address(ifno, nfeatures, ifno_tagname, i)) cycle
      auxname = period_auxname(i)
      jj = find_auxname_index(auxname, auxnames, naux)
      if (jj < 1) cycle
      thisauxname = auxnames(jj)
      found = remove_existing_link(this%tsmanager, ifno, jj, &
                                   this%mf6_input%subcomponent_name, &
                                   'AUX', trim(thisauxname))
      aux(jj, ifno) = this%structarray%struct_vectors(sa_icol)%dbl1d(i)
    end do
    if (count_errors() > 0) then
      call store_error_filename(this%input_name)
    end if
    deallocate (handled)
    call this%structarray%struct_vectors(sa_icol)%clear()
  end subroutine apply_auxiliary

  !> @brief Apply PERIOD settings for ctx%subindex_dependency's targets,
  !! via ts_update_indexed -- same mechanism as BEDK/MANNING, but each
  !! row's target index comes from a named subindex field through the
  !! cached offset table rather than the leading id column alone.
  !<
  subroutine apply_subindex(this)
    class(KeystringLoadType), intent(inout) :: this
    type(InputParamDefinitionType), pointer :: idt, head_idt
    real(DP), dimension(:), pointer, contiguous :: featarr => null()
    integer(I4B), pointer :: nbound => null()
    integer(I4B), dimension(:), allocatable :: row_addr
    integer(I4B) :: icol, sa_icol, padj, isize

    if (.not. allocated(this%subindex_nfeatures)) return

    call get_isize('NBOUND', this%mf6_input%mempath, isize)
    if (isize < 1) return
    call mem_setptr(nbound, 'NBOUND', this%mf6_input%mempath)
    if (nbound <= 0) return

    padj = 0
    if (this%ctx%has_setting_dispatch) padj = 1

    do icol = this%nleading + 1, this%nparam
      sa_icol = icol + padj
      if (sa_icol > size(this%subindex_nfeatures)) cycle
      if (this%subindex_nfeatures(sa_icol) < 1) cycle

      idt => this%structarray%struct_vectors(sa_icol)%idt
      head_idt => &
        this%structarray%struct_vectors(this%subindex_head_icol(sa_icol))%idt
      call mem_setptr(featarr, trim(idt%mf6varname), this%mf6_input%mempath)
      row_addr = &
        this%resolve_subindex_address( &
        this%subindex_id_varname, trim(head_idt%mf6varname), &
        this%subindex_icol(sa_icol), &
        this%subindex_offsets(sa_icol)%vals, &
        this%subindex_nfeatures(sa_icol), nbound)
      call this%structarray%ts_update_indexed( &
        sa_icol, this%tsmanager, this%mf6_input%subcomponent_name, &
        this%ctx%iprpak, nbound, row_addr, trim(idt%tagname), featarr)
    end do
  end subroutine apply_subindex

  !> @brief Terminate in release mode if a setting read this period is a
  !! development-mode feature.
  !<
  subroutine check_developmode(this)
    class(KeystringLoadType), intent(inout) :: this
    type(CharacterStringType), dimension(:), pointer, contiguous :: &
      period_setting => null()
    character(len=LINELENGTH) :: setting
    character(len=LENVARNAME) :: dispatch_key
    integer(I4B) :: i, k

    if (.not. allocated(this%ctx%keystring_items)) return
    if (.not. this%ctx%has_setting_dispatch) return
    if (this%ctx%nbound <= 0) return

    call mem_setptr(period_setting, 'SETTING', this%mf6_input%mempath)

    do k = 1, size(this%ctx%keystring_items)
      if (.not. this%ctx%keystring_items(k)%idt%developmode) cycle
      if (this%ctx%keystring_items(k)%is_body) then
        dispatch_key = this%ctx%keystring_items(k)%head_setting_varname
      else
        dispatch_key = this%ctx%keystring_items(k)%idt%mf6varname
      end if
      do i = 1, this%ctx%nbound
        setting = period_setting(i)
        if (trim(setting) /= trim(dispatch_key)) cycle
        call check_developmode_param(this%ctx%keystring_items(k)%idt, &
                                     this%input_name)
        exit
      end do
    end do
  end subroutine check_developmode

  !> @brief Apply IDM-managed feature- and node-addressed settings to their
  !! permanent arrays; each row's address comes from resolve_row_addr.
  !! Indexed-body and AUX are handled in their own routines.
  !<
  subroutine apply_items(this)
    use SimModule, only: count_errors, store_error_filename
    use DefinitionSelectModule, only: get_param_definition_type
    class(KeystringLoadType), intent(inout) :: this
    integer(I4B), pointer :: nbound => null()
    integer(I4B), dimension(:, :), pointer, contiguous :: cellid => null()
    integer(I4B), dimension(:), pointer, contiguous :: period_ifno => null()
    type(CharacterStringType), dimension(:), pointer, contiguous :: &
      period_setting => null()
    real(DP), dimension(:), pointer, contiguous :: featarr => null()
    integer(I4B), dimension(:), allocatable :: row_addr
    integer(I4B) :: i, k, isize, ndim
    character(len=LINELENGTH) :: setting
    character(len=LENVARNAME) :: dispatch_key
    character(len=LENVARNAME) :: leading_tag
    type(InputParamDefinitionType), pointer :: lead_idt

    if (.not. allocated(this%ctx%keystring_items)) return

    call get_isize('NBOUND', this%mf6_input%mempath, isize)
    if (isize < 1) return
    call mem_setptr(nbound, 'NBOUND', this%mf6_input%mempath)
    if (nbound <= 0) return

    call mem_setptr(period_setting, 'SETTING', this%mf6_input%mempath)

    ! addressing sources, resolved once
    ndim = 0
    leading_tag = ''
    if (this%ctx%keystring_by_node) then
      if (.not. associated(this%ctx%mshape)) return
      ndim = size(this%ctx%mshape)
      call mem_setptr(cellid, 'CELLID', this%mf6_input%mempath)
    else
      call mem_setptr(period_ifno, this%ctx%feature_id_varname, &
                      this%mf6_input%mempath)
      ! leading id column's public tag (e.g. MAWNO), for the out-of-range
      ! message -- the invalid value is the row's leading id, not the
      ! setting. Feature-addressed only; node loads validate via CELLID.
      lead_idt => get_param_definition_type(this%mf6_input%param_dfns, &
                                            this%mf6_input%component_type, &
                                            this%mf6_input%subcomponent_type, &
                                            this%ctx%blockname, &
                                            this%param_names(1), &
                                            this%input_name)
      leading_tag = trim(lead_idt%tagname)
    end if

    do k = 1, size(this%ctx%keystring_items)
      if (.not. this%ctx%keystring_items(k)%idm_managed) cycle
      if (this%ctx%keystring_items(k)%addr_mode == ADDR_SUBINDEX) cycle ! separate path
      if (this%ctx%keystring_items(k)%nfeatures < 1) cycle
      call mem_setptr(featarr, this%ctx%keystring_items(k)%idt%mf6varname, &
                      this%mf6_input%mempath)

      ! dispatch key: a RECORD body matches its owning head's SETTING
      ! keyword (the token on the row); a standalone item matches its own
      ! mf6varname. resolve_row_addr maps the matched row to a feature.
      if (this%ctx%keystring_items(k)%is_body) then
        dispatch_key = this%ctx%keystring_items(k)%head_setting_varname
      else
        dispatch_key = this%ctx%keystring_items(k)%idt%mf6varname
      end if

      allocate (row_addr(nbound))
      do i = 1, nbound
        row_addr(i) = 0
        setting = period_setting(i)
        if (trim(setting) /= trim(dispatch_key)) cycle
        row_addr(i) = &
          this%resolve_row_addr(this%ctx%keystring_items(k), i, period_ifno, &
                                cellid, ndim, leading_tag)
      end do
      if (this%written_col(k) > 0) call this%stamp_written(k, nbound, row_addr)
      call this%structarray%ts_update_indexed( &
        this%ctx%keystring_items(k)%sa_icol, this%tsmanager, &
        this%mf6_input%subcomponent_name, this%ctx%iprpak, nbound, row_addr, &
        this%ctx%keystring_items(k)%idt%tagname, featarr)
      deallocate (row_addr)
    end do
    if (count_errors() > 0) then
      call store_error_filename(this%input_name)
    end if
  end subroutine apply_items

  !> @brief Resolve one row's target index for an item, dispatching on
  !! addr_mode. Returns 0 (skip) if out of range.
  !<
  function resolve_row_addr(this, item, irow, period_ifno, cellid, ndim, &
                            leading_tag) &
    result(addr)
    use GeomUtilModule, only: get_node
    class(KeystringLoadType), intent(inout) :: this
    type(KeystringItemType), intent(in) :: item
    integer(I4B), intent(in) :: irow
    integer(I4B), dimension(:), pointer, contiguous, intent(in) :: period_ifno
    integer(I4B), dimension(:, :), pointer, contiguous, intent(in) :: cellid
    integer(I4B), intent(in) :: ndim
    character(len=*), intent(in) :: leading_tag !< leading id column's public tag (for the out-of-range message)
    integer(I4B) :: addr
    integer(I4B) :: ifno, nodeu

    addr = 0
    select case (item%addr_mode)
    case (ADDR_FEATURE)
      ifno = period_ifno(irow)
      if (.not. this%valid_address(ifno, item%nfeatures, leading_tag, irow)) &
        return
      addr = ifno
    case (ADDR_NODE)
      if (ndim == 1) then
        nodeu = cellid(1, irow)
      else if (ndim == 2) then
        nodeu = get_node(cellid(1, irow), 1, cellid(2, irow), &
                         this%ctx%mshape(1), 1, this%ctx%mshape(2))
      else
        nodeu = get_node(cellid(1, irow), cellid(2, irow), cellid(3, irow), &
                         this%ctx%mshape(1), this%ctx%mshape(2), &
                         this%ctx%mshape(3))
      end if
      if (nodeu < 1 .or. nodeu > item%nfeatures) return
      addr = nodeu
    end select
  end function resolve_row_addr

  !> @brief Per-feature cumulative offset table from an array-valued
  !! dimension, permuted into feature-index order first. Indexed by
  !! feature (not the dimension's own summed total).
  !<
  function resolve_subindex_offsets(this, dimname) result(offsets)
    class(KeystringLoadType), intent(inout) :: this
    character(len=*), intent(in) :: dimname
    integer(I4B), dimension(:), allocatable :: offsets
    integer(I4B), dimension(:), pointer, contiguous :: counts_raw => null()
    integer(I4B), dimension(:), pointer, contiguous :: pkg_ifno => null()
    integer(I4B), dimension(:), allocatable :: counts
    integer(I4B) :: i, n, running, ndomain

    call mem_setptr(counts_raw, trim(dimname), this%mf6_input%mempath)
    call mem_setptr(pkg_ifno, 'PACKAGEDATA_IFNO', this%mf6_input%mempath)
    ndomain = size(counts_raw)
    allocate (counts(ndomain))
    counts = 0
    do i = 1, size(counts_raw)
      n = pkg_ifno(i)
      if (n < 1 .or. n > ndomain) cycle
      counts(n) = counts_raw(i)
    end do

    allocate (offsets(ndomain))
    running = 1
    do n = 1, ndomain
      offsets(n) = running
      running = running + counts(n)
    end do
  end function resolve_subindex_offsets

  !> @brief Row -> resolved feature index for an item whose local
  !! position comes from a subindex field, via the offset table.
  !<
  function resolve_subindex_address(this, id_mf6varname, head_mf6varname, &
                                    subindex_icol, offsets, nfeatures, nbound) &
    result(row_addr)
    use SimModule, only: store_error
    use SimVariablesModule, only: errmsg
    class(KeystringLoadType), intent(inout) :: this
    character(len=*), intent(in) :: id_mf6varname
    character(len=*), intent(in) :: head_mf6varname
    integer(I4B), intent(in) :: subindex_icol !< SA column holding the subindex (e.g. IDV)
    integer(I4B), dimension(:), intent(in) :: offsets
    integer(I4B), intent(in) :: nfeatures
    integer(I4B), intent(in) :: nbound
    integer(I4B), dimension(:), allocatable :: row_addr
    integer(I4B), dimension(:), pointer, contiguous :: period_ifno => null()
    type(CharacterStringType), dimension(:), pointer, contiguous :: &
      period_setting => null()
    integer(I4B) :: i, ifno, idx_local, nlocal
    character(len=LINELENGTH) :: setting
    character(len=LENVARNAME) :: id_tag, idx_tag

    call mem_setptr(period_ifno, id_mf6varname, this%mf6_input%mempath)
    call mem_setptr(period_setting, 'SETTING', this%mf6_input%mempath)
    id_tag = trim(this%structarray%struct_vectors(1)%idt%tagname)
    idx_tag = trim(this%structarray%struct_vectors(subindex_icol)%idt%tagname)
    allocate (row_addr(nbound))
    do i = 1, nbound
      row_addr(i) = 0
      setting = period_setting(i)
      if (trim(setting) /= trim(head_mf6varname)) cycle
      ifno = period_ifno(i)
      if (ifno < 1 .or. ifno > size(offsets)) cycle
      ! per-id local count from the cumulative offset table
      if (ifno < size(offsets)) then
        nlocal = offsets(ifno + 1) - offsets(ifno)
      else
        nlocal = nfeatures - offsets(ifno) + 1
      end if
      idx_local = this%structarray%struct_vectors(subindex_icol)%int1d(i)
      if (idx_local < 1 .or. idx_local > nlocal) then
        write (errmsg, '(a,1x,a,1x,i0,1x,a,1x,i0,1x,a,1x,a,1x,i0,a)') &
          'index', trim(idx_tag), idx_local, 'must be between 1 and', nlocal, &
          'for', trim(id_tag), ifno, '.'
        call store_error(errmsg)
        cycle
      end if
      row_addr(i) = offsets(ifno) + idx_local - 1
    end do
  end function resolve_subindex_address

  subroutine reset(this)
    use StructArrayModule, only: StructArrayType
    use MemoryManagerModule, only: mem_setptr, get_isize
    use CharacterStringModule, only: CharacterStringType
    class(KeystringLoadType), intent(inout) :: this
    type(StructArrayType), pointer :: sa
    type(CharacterStringType), dimension(:), pointer, contiguous :: &
      auxnames => null()
    integer(I4B) :: n, naux
    ! every KEYSTRING subtype with SETTING dispatch: PERIOD settings
    ! persist across periods unless reissued, so TS links never reset
    if (this%ctx%has_setting_dispatch) return
    ! clear TS links
    call this%tsmanager%reset(this%mf6_input%subcomponent_name)
    ! re-register static TS links (strlocs preserved in df)
    if (this%ts_active) then
      call get_isize('AUXILIARY', this%mf6_input%mempath, naux)
      if (naux > 0) call mem_setptr(auxnames, 'AUXILIARY', this%mf6_input%mempath)
      do n = 1, this%static_loader%ts_sa_count()
        sa => this%static_loader%get_ts_sa(n)
        if (associated(sa)) then
          call sa%ts_update(this%tsmanager, &
                            this%mf6_input%subcomponent_name, &
                            this%ctx%iprpak, this%input_name, &
                            clear_strlocs=.false., auxname_cst=auxnames)
        end if
      end do
    end if
  end subroutine reset

  subroutine destroy(this)
    class(KeystringLoadType), intent(inout) :: this

    call this%static_loader%cleanup()

    if (allocated(this%written_col)) deallocate (this%written_col)
    if (allocated(this%written_item)) deallocate (this%written_item)
    call this%written%destroy()

    call this%tsmanager%da()
    deallocate (this%tsmanager)
    nullify (this%tsmanager)

    if (associated(this%structarray)) then
      call destructStructArray(this%structarray)
    end if

    call this%ctx%destroy()
    call this%DynamicPkgLoadType%destroy()
  end subroutine destroy

  subroutine create_structarray(this)
    use DefinitionSelectModule, only: get_param_definition_type
    class(KeystringLoadType), intent(inout) :: this
    type(InputParamDefinitionType), pointer :: idt
    integer(I4B) :: icol, sa_icol, nrow_prealloc, nsub, padj
    logical(LGP) :: has_setting

    has_setting = this%ctx%has_setting_dispatch

    ! use pre-allocated managed memory (maxbound = features * nkeystring_items);
    ! fall back to deferred shape (-1) if maxbound is unavailable
    if (associated(this%ctx%maxbound) .and. this%ctx%maxbound > 0) then
      nrow_prealloc = this%ctx%maxbound
    else
      nrow_prealloc = -1
    end if

    ! SETTING column inserted at nleading+1 when has_setting
    padj = 0
    if (has_setting) padj = 1

    if (has_setting .and. nrow_prealloc < 0) then
      ! fallback for a genuinely unresolvable count (e.g. empty
      ! PACKAGEDATA), when PACKAGEDATA/DIMENSIONS can't supply one
      this%structarray => &
        constructStructArray(this%mf6_input, this%nparam + padj, &
                             nrow_prealloc, 0, this%mf6_input%mempath, &
                             this%mf6_input%component_mempath, size_init=64)
    else
      this%structarray => &
        constructStructArray(this%mf6_input, this%nparam + padj, &
                             nrow_prealloc, 0, this%mf6_input%mempath, &
                             this%mf6_input%component_mempath)
    end if

    ! create leading (pre-keystring) columns unchanged
    do icol = 1, this%nleading
      idt => get_param_definition_type(this%mf6_input%param_dfns, &
                                       this%mf6_input%component_type, &
                                       this%mf6_input%subcomponent_type, &
                                       this%ctx%blockname, &
                                       this%param_names(icol), this%input_name)
      call this%structarray%mem_create_vector(icol, idt)
    end do

    ! create SETTING column (ctx owns setting_idt)
    if (has_setting) then
      sa_icol = this%nleading + 1
      call this%structarray%mem_create_vector(sa_icol, this%ctx%setting_idt, &
                                              charlen=LENVARNAME)
    end if

    ! create item columns
    do icol = this%nleading + 1, this%nparam
      sa_icol = icol + padj
      idt => get_param_definition_type(this%mf6_input%param_dfns, &
                                       this%mf6_input%component_type, &
                                       this%mf6_input%subcomponent_type, &
                                       this%ctx%blockname, &
                                       this%param_names(icol), this%input_name)
      ! nsub from descriptor: 0 = direct dispatch, N = KEYWORD compound with N body members
      nsub = this%ctx%keystring_items(icol - this%nleading)%head_nbody
      if (nsub > 0) then
        ! metadata vector: no data allocated; body_start points to next SA col
        call this%structarray%mem_create_metadata_vector(sa_icol, idt, &
                                                         sa_icol + 1, nsub)
      else if (trim(idt%datatype) == 'STRING') then
        ! string value columns (e.g. STATUS) stored at LENVARNAME
        call this%structarray%mem_create_vector(sa_icol, idt, &
                                                charlen=LENVARNAME)
      else if (idt%datatype == 'DOUBLE' .and. &
               (this%ctx%keystring_items(icol - this%nleading)%idm_managed .or. &
                this%ctx%keystring_items(icol - this%nleading)%addr_mode == &
                ADDR_SUBINDEX)) then
        ! managed/subindex double: raw read array uses the suffixed input
        ! name, leaving mf6varname for the permanent array the loader populates
        call this%structarray%mem_create_vector(sa_icol, idt, &
                                                varname=idm_input_varname(idt))
      else
        call this%structarray%mem_create_vector(sa_icol, idt)
      end if
    end do
  end subroutine create_structarray

end module Mf6FileKeystringModule
