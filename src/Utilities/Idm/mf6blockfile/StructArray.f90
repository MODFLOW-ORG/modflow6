!> @brief This module contains the StructArrayModule
!!
!! This module contains the routines for reading a
!! structured list, which consists of a separate vector
!! for each column in the list.
!!
!<
module StructArrayModule

  use KindModule, only: I4B, DP, LGP
  use ConstantsModule, only: DZERO, IZERO, DNODATA, &
                             LINELENGTH, LENMEMPATH, LENVARNAME, LENBOUNDNAME, &
                             IDM_INPUT_SUFFIX
  use SimVariablesModule, only: errmsg
  use SimModule, only: store_error, count_errors, store_error_filename
  use StructVectorModule, only: StructVectorType, TSStringLocType, &
                                MTYPE_UNDEF, MTYPE_INT, MTYPE_DBL, MTYPE_STR, &
                                MTYPE_INTVEC, MTYPE_INT2D, MTYPE_DBL2D
  use TimeSeriesManagerModule, only: TimeSeriesManagerType, &
                                     read_value_or_time_series, &
                                     read_value_or_time_series_adv, &
                                     remove_existing_link
  use TimeSeriesLinkModule, only: TimeSeriesLinkType
  use InputDefinitionModule, only: InputParamDefinitionType
  use MemoryManagerModule, only: mem_allocate, mem_reallocate, mem_setptr
  use CharacterStringModule, only: CharacterStringType
  use STLVecIntModule, only: STLVecInt
  use IdmLoggerModule, only: idm_log_var
  use BlockParserModule, only: BlockParserType
  use ModflowInputModule, only: ModflowInputType

  implicit none
  private
  public :: StructArrayType
  public :: constructStructArray, destructStructArray
  public :: idm_input_varname
  public :: is_auxval
  public :: find_auxname_index

  !> @brief type for structured array
  !!
  !! This type is used to read and store a list
  !! that consists of multiple one-dimensional
  !! vectors.
  !!
  !<
  type StructArrayType
    integer(I4B) :: ncol
    integer(I4B) :: nrow
    integer(I4B) :: blocknum
    logical(LGP) :: deferred_shape = .false.
    integer(I4B) :: deferred_size_init = 5
    character(len=LENMEMPATH) :: mempath
    character(len=LENMEMPATH) :: component_mempath
    type(StructVectorType), dimension(:), allocatable :: struct_vectors
    integer(I4B), dimension(:), allocatable :: startidx
    integer(I4B), dimension(:), allocatable :: numcols
    type(ModflowInputType) :: mf6_input
  contains
    procedure :: mem_create_vector
    procedure :: mem_create_metadata_vector
    procedure :: count
    procedure :: get
    procedure :: allocate_int_type
    procedure :: allocate_dbl_type
    procedure :: allocate_charstr_type
    procedure :: allocate_int1d_type
    procedure :: allocate_dbl1d_type
    procedure :: read_param
    procedure :: read_from_parser
    procedure :: read_from_parser_keystring
    procedure :: read_from_binary
    procedure :: memload_vectors
    procedure :: load_deferred_vector
    procedure :: log_structarray_vars
    procedure :: check_reallocate
    procedure :: ts_update
    procedure :: ts_update_adv
    procedure :: ts_update_indexed
    procedure, private :: ts_update_dedup

  end type StructArrayType

contains

  !> @brief constructor for a struct_array
  !<
  function constructStructArray(mf6_input, ncol, nrow, blocknum, mempath, &
                                component_mempath, size_init) result(struct_array)
    type(ModflowInputType), intent(in) :: mf6_input
    integer(I4B), intent(in) :: ncol !< number of columns in the StructArrayType
    integer(I4B), intent(in) :: nrow !< number of rows in the StructArrayType
    integer(I4B), intent(in) :: blocknum !< valid block number or 0
    character(len=*), intent(in) :: mempath !< memory path for storing the vector
    character(len=*), intent(in) :: component_mempath
    integer(I4B), optional, intent(in) :: size_init !< initial deferred allocation size (default 5)
    type(StructArrayType), pointer :: struct_array !< new StructArrayType

    ! allocate StructArrayType
    allocate (struct_array)

    ! set description of input
    struct_array%mf6_input = mf6_input

    ! set number of arrays
    struct_array%ncol = ncol

    ! set rows if known or set deferred
    struct_array%nrow = nrow
    if (struct_array%nrow == -1) then
      struct_array%nrow = 0
      struct_array%deferred_shape = .true.
      if (present(size_init)) then
        ! ignore a non-sensible value and keep the default deferred_size_init
        if (size_init >= 1) struct_array%deferred_size_init = size_init
      end if
    end if

    ! set blocknum
    if (blocknum > 0) then
      struct_array%blocknum = blocknum
    else
      struct_array%blocknum = 0
    end if

    ! set mempath
    struct_array%mempath = mempath
    struct_array%component_mempath = component_mempath

    ! allocate StructVectorType objects
    allocate (struct_array%struct_vectors(ncol))
    allocate (struct_array%startidx(ncol))
    allocate (struct_array%numcols(ncol))
  end function constructStructArray

  !> @brief destructor for a struct_array
  !<
  subroutine destructStructArray(struct_array)
    type(StructArrayType), pointer, intent(inout) :: struct_array !< StructArrayType to destroy
    deallocate (struct_array%struct_vectors)
    deallocate (struct_array%startidx)
    deallocate (struct_array%numcols)
    deallocate (struct_array)
    nullify (struct_array)
  end subroutine destructStructArray

  !> @brief create new vector in StructArrayType
  !<
  subroutine mem_create_vector(this, icol, idt, charlen, varname)
    class(StructArrayType) :: this !< StructArrayType
    integer(I4B), intent(in) :: icol !< column to create
    type(InputParamDefinitionType), pointer :: idt
    integer(I4B), optional, intent(in) :: charlen !< override character length for charstr1d
    character(len=*), optional, intent(in) :: varname !< override the memory-manager name (default idt%mf6varname)
    type(StructVectorType) :: sv
    integer(I4B) :: numcol

    ! initialize
    numcol = 1
    sv%idt => idt
    sv%icol = icol
    if (present(charlen)) sv%charlen = charlen
    if (present(varname)) sv%varname_override = varname

    ! set size
    if (this%deferred_shape) then
      sv%size = this%deferred_size_init
    else
      sv%size = this%nrow
    end if

    ! allocate array memory for StructVectorType
    select case (idt%datatype)
    case ('INTEGER')
      call this%allocate_int_type(sv)
    case ('DOUBLE')
      call this%allocate_dbl_type(sv)
    case ('STRING', 'KEYWORD')
      call this%allocate_charstr_type(sv)
    case ('INTEGER1D')
      call this%allocate_int1d_type(sv)
      if (sv%memtype == MTYPE_INT2D) then
        numcol = sv%intshape
      end if
    case ('DOUBLE1D')
      call this%allocate_dbl1d_type(sv)
      numcol = sv%intshape
    case default
      errmsg = 'IDM unimplemented. StructArray::mem_create_vector &
               &type='//trim(idt%datatype)
      call store_error(errmsg, .true.)
    end select

    ! set the object in the Struct Array
    this%struct_vectors(icol) = sv
    this%numcols(icol) = numcol
    if (icol == 1) then
      this%startidx(icol) = 1
    else
      this%startidx(icol) = this%startidx(icol - 1) + this%numcols(icol - 1)
    end if
  end subroutine mem_create_vector

  !> @brief Create a metadata-only StructVector for a KEYWORD indicator column
  !!
  !! Sets idt, body_start, and head_nbody but allocates no data arrays.
  !! Used for KEYWORD indicator columns that have been consolidated into the
  !! SETTING column; these vectors serve only as dispatch-map entries.
  !<
  subroutine mem_create_metadata_vector(this, icol, idt, body_start, head_nbody)
    class(StructArrayType) :: this !< StructArrayType
    integer(I4B), intent(in) :: icol !< column index
    type(InputParamDefinitionType), pointer :: idt !< input definition (for tagname lookup)
    integer(I4B), intent(in) :: body_start !< SA column index of the head's first body (0 if none)
    integer(I4B), intent(in) :: head_nbody !< number of body columns following the head
    type(StructVectorType) :: sv

    sv%idt => idt
    sv%icol = icol
    sv%body_start = body_start
    sv%head_nbody = head_nbody
    sv%memtype = MTYPE_UNDEF
    sv%size = 0

    this%struct_vectors(icol) = sv
    this%numcols(icol) = 0
    if (icol == 1) then
      this%startidx(icol) = 1
    else
      this%startidx(icol) = this%startidx(icol - 1) + this%numcols(icol - 1)
    end if
  end subroutine mem_create_metadata_vector

  !> @brief Derive a TS-capable setting's raw input array name, distinct
  !! from its persistent array (allocated under mf6varname itself).
  !<
  function idm_input_varname(idt) result(varname)
    type(InputParamDefinitionType), intent(in) :: idt
    character(len=LENVARNAME) :: varname

    if (len_trim(idt%mf6varname) + len(IDM_INPUT_SUFFIX) > LENVARNAME) then
      write (errmsg, '(*(G0))') &
        'IDM mf6internal "', trim(idt%mf6varname), '" exceeds ', &
        LENVARNAME - len(IDM_INPUT_SUFFIX), ' characters (IDM reserves ', &
        len(IDM_INPUT_SUFFIX), ' for the internal input-array suffix "', &
        IDM_INPUT_SUFFIX, '").'
      call store_error(errmsg, terminate=.TRUE.)
    end if
    varname = trim(idt%mf6varname)//IDM_INPUT_SUFFIX
  end function idm_input_varname

  function count(this)
    class(StructArrayType) :: this !< StructArrayType
    integer(I4B) :: count
    count = size(this%struct_vectors)
  end function count

  subroutine set_pointer(sv, sv_target)
    type(StructVectorType), pointer :: sv
    type(StructVectorType), target :: sv_target
    sv => sv_target
  end subroutine set_pointer

  function get(this, idx) result(sv)
    class(StructArrayType) :: this !< StructArrayType
    integer(I4B), intent(in) :: idx
    type(StructVectorType), pointer :: sv
    call set_pointer(sv, this%struct_vectors(idx))
  end function get

  !> @brief allocate integer input type
  !<
  subroutine allocate_int_type(this, sv)
    class(StructArrayType) :: this !< StructArrayType
    type(StructVectorType), intent(inout) :: sv
    integer(I4B), dimension(:), pointer, contiguous :: int1d
    integer(I4B) :: j, nrow

    if (this%deferred_shape) then
      ! shape not known, allocate locally
      nrow = this%deferred_size_init
      allocate (int1d(this%deferred_size_init))
    else
      ! shape known, allocate in managed memory
      nrow = this%nrow
      call mem_allocate(int1d, this%nrow, sv%idt%mf6varname, this%mempath)
    end if

    ! initialize vector values
    do j = 1, nrow
      int1d(j) = IZERO
    end do

    sv%memtype = MTYPE_INT
    sv%int1d => int1d
  end subroutine allocate_int_type

  !> @brief allocate double input type
  !<
  subroutine allocate_dbl_type(this, sv)
    class(StructArrayType) :: this !< StructArrayType
    type(StructVectorType), intent(inout) :: sv
    real(DP), dimension(:), pointer, contiguous :: dbl1d
    character(len=LENVARNAME) :: varname
    integer(I4B) :: j, nrow

    varname = sv%idt%mf6varname
    if (len_trim(sv%varname_override) > 0) varname = sv%varname_override

    if (this%deferred_shape) then
      ! shape not known, allocate locally
      nrow = this%deferred_size_init
      allocate (dbl1d(this%deferred_size_init))
    else
      ! shape known, allocate in managed memory
      nrow = this%nrow
      call mem_allocate(dbl1d, this%nrow, varname, this%mempath)
    end if

    ! initialize
    do j = 1, nrow
      dbl1d(j) = DZERO
    end do

    sv%memtype = MTYPE_DBL
    sv%dbl1d => dbl1d
  end subroutine allocate_dbl_type

  !> @brief allocate charstr input type
  !<
  subroutine allocate_charstr_type(this, sv)
    class(StructArrayType) :: this !< StructArrayType
    type(StructVectorType), intent(inout) :: sv
    type(CharacterStringType), dimension(:), pointer, contiguous :: charstr1d
    integer(I4B) :: j, nrow

    if (this%deferred_shape) then
      ! shape not known, allocate locally
      nrow = this%deferred_size_init
      allocate (charstr1d(this%deferred_size_init))
    else
      ! shape known, allocate in managed memory
      nrow = this%nrow
      call mem_allocate(charstr1d, sv%charlen, this%nrow, &
                        sv%idt%mf6varname, this%mempath)
    end if

    do j = 1, nrow
      charstr1d(j) = ''
    end do

    sv%memtype = MTYPE_STR
    sv%charstr1d => charstr1d
  end subroutine allocate_charstr_type

  !> @brief allocate int1d input type
  !<
  subroutine allocate_int1d_type(this, sv)
    use ConstantsModule, only: LENMODELNAME
    use MemoryHelperModule, only: create_mem_path
    use SimVariablesModule, only: idm_context
    class(StructArrayType) :: this !< StructArrayType
    type(StructVectorType), intent(inout) :: sv
    integer(I4B), dimension(:, :), pointer, contiguous :: int2d
    type(STLVecInt), pointer :: intvector
    type(STLVecInt), pointer :: intvector_ia
    integer(I4B), pointer :: ncelldim, exgid, numalphaj, intptr
    character(len=LENMEMPATH) :: input_mempath
    character(len=LENMODELNAME) :: mname
    type(CharacterStringType), dimension(:), contiguous, &
      pointer :: charstr1d
    integer(I4B) :: nrow, n, m

    if (sv%idt%shape == 'NCELLDIM') then
      ! if EXCHANGE set to NCELLDIM of appropriate model
      if (this%mf6_input%component_type == 'EXG' .or. &
          this%mf6_input%load_scope == 'EXCHANGE') then
        ! set pointer to EXGID
        if (this%mf6_input%component_type == 'EXG') then
          call mem_setptr(exgid, 'EXGID', this%mf6_input%mempath)
        else
          input_mempath = parent_exg_mempath(this%mf6_input%subcomponent_name)
          call mem_setptr(exgid, 'EXGID', input_mempath)
        end if

        ! set pointer to appropriate exchange model array
        input_mempath = create_mem_path('SIM', 'NAM', idm_context)
        ! cellidn/cellidm1 belong to model 1; cellidm/cellidm2 to model 2
        if (sv%idt%tagname == 'CELLIDM1' .or. &
            sv%idt%tagname == 'CELLIDN') then
          call mem_setptr(charstr1d, 'EXGMNAMEA', input_mempath)
        else if (sv%idt%tagname == 'CELLIDM2' .or. &
                 sv%idt%tagname == 'CELLIDM') then
          call mem_setptr(charstr1d, 'EXGMNAMEB', input_mempath)
        end if

        ! set the model name
        mname = charstr1d(exgid)

        ! set ncelldim pointer
        input_mempath = create_mem_path(component=mname, context=idm_context)
        call mem_setptr(ncelldim, sv%idt%shape, input_mempath)
      else
        call mem_setptr(ncelldim, sv%idt%shape, this%component_mempath)
      end if

      if (this%deferred_shape) then
        ! shape not known, allocate locally
        nrow = this%deferred_size_init
        allocate (int2d(ncelldim, this%deferred_size_init))
      else
        ! shape known, allocate in managed memory
        nrow = this%nrow
        call mem_allocate(int2d, ncelldim, this%nrow, &
                          sv%idt%mf6varname, this%mempath)
      end if

      ! initialize
      do m = 1, nrow
        do n = 1, ncelldim
          int2d(n, m) = IZERO
        end do
      end do

      sv%memtype = MTYPE_INT2D
      sv%int2d => int2d
      sv%intshape => ncelldim
    else if (sv%idt%shape == 'NUMALPHAJ') then
      ! array of cellids (e.g. gnc cellidsj); each entry is a cellid of
      ! width NCELLDIM, in model 1
      if (this%mf6_input%load_scope == 'EXCHANGE') then
        input_mempath = parent_exg_mempath(this%mf6_input%subcomponent_name)
        call mem_setptr(exgid, 'EXGID', input_mempath)

        input_mempath = create_mem_path('SIM', 'NAM', idm_context)
        call mem_setptr(charstr1d, 'EXGMNAMEA', input_mempath)
        mname = charstr1d(exgid)

        input_mempath = create_mem_path(component=mname, context=idm_context)
        call mem_setptr(ncelldim, 'NCELLDIM', input_mempath)
      else
        call mem_setptr(ncelldim, 'NCELLDIM', this%component_mempath)
      end if

      ! set pointer to numalphaj
      call mem_setptr(numalphaj, 'NUMALPHAJ', this%mempath)

      ! create new dim as product of ncelldim and numalphaj
      call mem_allocate(intptr, 'NUMICELLIDJ', this%mempath)
      intptr = numalphaj * ncelldim

      ! allocate
      call mem_allocate(int2d, intptr, this%nrow, sv%idt%mf6varname, this%mempath)

      ! initialize
      do m = 1, this%nrow
        do n = 1, intptr
          int2d(n, m) = IZERO
        end do
      end do

      sv%memtype = MTYPE_INT2D
      sv%int2d => int2d
      sv%intshape => intptr
    else
      ! allocate intvector object
      allocate (intvector)
      ! initialize STLVecInt
      call intvector%init()
      sv%memtype = MTYPE_INTVEC
      sv%intvector => intvector
      sv%size = -1
      ! seed the CSR row-offset vector (ia(1) = 1)
      allocate (intvector_ia)
      call intvector_ia%init()
      call intvector_ia%push_back(1)
      sv%intvector_ia => intvector_ia
      if (trim(sv%idt%shape) == ':') then
        ! ragged column: width unknown until read_param reads to end of
        ! record; intvector_shape stays unassociated
        sv%intvector_ragged = .true.
      else
        ! set pointer to dynamic shape
        call mem_setptr(sv%intvector_shape, sv%idt%shape, this%mempath)
      end if
    end if
  end subroutine allocate_int1d_type

  !> @brief allocate dbl1d input type
  !<
  subroutine allocate_dbl1d_type(this, sv)
    use MemoryManagerModule, only: get_isize
    class(StructArrayType) :: this !< StructArrayType
    type(StructVectorType), intent(inout) :: sv
    real(DP), dimension(:, :), pointer, contiguous :: dbl2d
    integer(I4B), pointer :: naux, nseg, nseg_1, numalphaj
    integer(I4B) :: nseg1_isize, n, m

    if (sv%idt%shape == 'NAUX') then
      call mem_setptr(naux, sv%idt%shape, this%mempath)

      if (this%deferred_shape) then
        ! deferred: plain allocate so check_reallocate can grow it safely
        allocate (dbl2d(naux, sv%size))
      else
        call mem_allocate(dbl2d, naux, this%nrow, sv%idt%mf6varname, this%mempath)
      end if

      ! initialize
      do m = 1, sv%size
        do n = 1, naux
          dbl2d(n, m) = DZERO
        end do
      end do

      sv%memtype = MTYPE_DBL2D
      sv%dbl2d => dbl2d
      sv%intshape => naux
    else if (sv%idt%shape == 'NSEG-1') then
      call mem_setptr(nseg, 'NSEG', this%mempath)
      call get_isize('NSEG_1', this%mempath, nseg1_isize)

      if (nseg1_isize < 0) then
        call mem_allocate(nseg_1, 'NSEG_1', this%mempath)
        nseg_1 = nseg - 1
      else
        call mem_setptr(nseg_1, 'NSEG_1', this%mempath)
      end if

      if (this%deferred_shape) then
        ! deferred: plain allocate so check_reallocate can grow it safely
        allocate (dbl2d(nseg_1, sv%size))
      else
        call mem_allocate(dbl2d, nseg_1, sv%size, sv%idt%mf6varname, this%mempath)
      end if

      ! initialize
      do m = 1, sv%size
        do n = 1, nseg_1
          dbl2d(n, m) = DZERO
        end do
      end do

      sv%memtype = MTYPE_DBL2D
      sv%dbl2d => dbl2d
      sv%intshape => nseg_1
    else if (sv%idt%shape == 'NUMALPHAJ') then
      ! e.g. gnc alphasj: one contributing factor per cellidsj entry
      call mem_setptr(numalphaj, 'NUMALPHAJ', this%mempath)

      call mem_allocate(dbl2d, numalphaj, this%nrow, sv%idt%mf6varname, &
                        this%mempath)

      ! initialize
      do m = 1, this%nrow
        do n = 1, numalphaj
          dbl2d(n, m) = DZERO
        end do
      end do

      sv%memtype = MTYPE_DBL2D
      sv%dbl2d => dbl2d
      sv%intshape => numalphaj
    else
      errmsg = 'IDM unimplemented. StructArray::allocate_dbl1d_type &
               & unsupported shape "'//trim(sv%idt%shape)//'".'
      call store_error(errmsg, terminate=.TRUE.)
    end if
  end subroutine allocate_dbl1d_type

  subroutine load_deferred_vector(this, icol)
    use MemoryManagerModule, only: get_isize
    class(StructArrayType) :: this !< StructArrayType
    integer(I4B), intent(in) :: icol
    integer(I4B) :: i, j, isize
    integer(I4B), dimension(:), pointer, contiguous :: p_int1d
    integer(I4B), dimension(:, :), pointer, contiguous :: p_int2d
    real(DP), dimension(:), pointer, contiguous :: p_dbl1d
    real(DP), dimension(:, :), pointer, contiguous :: p_dbl2d
    type(CharacterStringType), dimension(:), pointer, contiguous :: p_charstr1d
    character(len=LENVARNAME) :: varname
    logical(LGP) :: overwrite

    overwrite = .true.
    if (this%struct_vectors(icol)%idt%blockname == 'SOLUTIONGROUP') &
      overwrite = .false.

    ! set varname
    varname = this%struct_vectors(icol)%idt%mf6varname
    ! check if already mem managed variable
    call get_isize(varname, this%mempath, isize)

    ! allocate and load based on memtype
    select case (this%struct_vectors(icol)%memtype)
    case (MTYPE_INT)
      if (isize > -1) then
        ! variable exists, reallocate and append
        call mem_setptr(p_int1d, varname, this%mempath)

        if (overwrite) then
          ! overwrite existing array
          if (this%nrow > isize) then
            ! reallocate
            call mem_reallocate(p_int1d, this%nrow, varname, this%mempath)
          end if

          ! write new data
          do i = 1, this%nrow
            p_int1d(i) = this%struct_vectors(icol)%int1d(i)
          end do

          if (isize > this%nrow) then
            ! initialize excess space
            do i = this%nrow + 1, isize
              p_int1d(i) = IZERO
            end do
          end if
        else
          ! reallocate to new size
          call mem_reallocate(p_int1d, this%nrow + isize, varname, this%mempath)

          ! write new data after existing
          do i = 1, this%nrow
            p_int1d(isize + i) = this%struct_vectors(icol)%int1d(i)
          end do
        end if
      else
        ! allocate memory manager vector
        call mem_allocate(p_int1d, this%nrow, varname, this%mempath)

        ! load local vector to managed memory
        do i = 1, this%nrow
          p_int1d(i) = this%struct_vectors(icol)%int1d(i)
        end do
      end if

      ! deallocate local memory
      deallocate (this%struct_vectors(icol)%int1d)

      ! update structvector
      this%struct_vectors(icol)%int1d => p_int1d
      this%struct_vectors(icol)%size = this%nrow
    case (MTYPE_DBL)
      if (isize > -1) then
        call mem_setptr(p_dbl1d, varname, this%mempath)

        if (overwrite) then
          if (this%nrow > isize) then
            call mem_reallocate(p_dbl1d, this%nrow, varname, this%mempath)
          end if

          do i = 1, this%nrow
            p_dbl1d(i) = this%struct_vectors(icol)%dbl1d(i)
          end do

          if (isize > this%nrow) then
            do i = this%nrow + 1, isize
              p_dbl1d(i) = DZERO
            end do
          end if
        else
          call mem_reallocate(p_dbl1d, this%nrow + isize, varname, &
                              this%mempath)
          do i = 1, this%nrow
            p_dbl1d(isize + i) = this%struct_vectors(icol)%dbl1d(i)
          end do
        end if
      else
        call mem_allocate(p_dbl1d, this%nrow, varname, this%mempath)

        do i = 1, this%nrow
          p_dbl1d(i) = this%struct_vectors(icol)%dbl1d(i)
        end do
      end if

      deallocate (this%struct_vectors(icol)%dbl1d)

      this%struct_vectors(icol)%dbl1d => p_dbl1d
      this%struct_vectors(icol)%size = this%nrow
      !
    case (MTYPE_STR)
      if (isize > -1) then
        call mem_setptr(p_charstr1d, varname, this%mempath)

        if (overwrite) then
          if (this%nrow > isize) then
            call mem_reallocate(p_charstr1d, this%struct_vectors(icol)%charlen, &
                                this%nrow, varname, this%mempath)
          end if

          do i = 1, this%nrow
            p_charstr1d(i) = this%struct_vectors(icol)%charstr1d(i)
          end do

          if (isize > this%nrow) then
            do i = this%nrow + 1, isize
              p_charstr1d(i) = ''
            end do
          end if
        else
          call mem_reallocate(p_charstr1d, this%struct_vectors(icol)%charlen, &
                              this%nrow + isize, varname, this%mempath)
          do i = 1, this%nrow
            p_charstr1d(isize + i) = this%struct_vectors(icol)%charstr1d(i)
          end do
        end if
      else
        call mem_allocate(p_charstr1d, this%struct_vectors(icol)%charlen, &
                          this%nrow, varname, this%mempath)
        do i = 1, this%nrow
          p_charstr1d(i) = this%struct_vectors(icol)%charstr1d(i)
          call this%struct_vectors(icol)%charstr1d(i)%destroy()
        end do
      end if

      deallocate (this%struct_vectors(icol)%charstr1d)

      this%struct_vectors(icol)%charstr1d => p_charstr1d
      this%struct_vectors(icol)%size = this%nrow
    case (MTYPE_INTVEC) ! intvector reallocate unimplemented
      errmsg = 'StructArray::load_deferred_vector &
               &intvector reallocate unimplemented.'
      call store_error(errmsg, terminate=.TRUE.)
    case (MTYPE_INT2D)
      if (isize > -1) then
        errmsg = 'StructArray::load_deferred_vector &
                 &int2d reallocate unimplemented.'
        call store_error(errmsg, terminate=.TRUE.)
      else
        call mem_allocate(p_int2d, this%struct_vectors(icol)%intshape, &
                          this%nrow, varname, this%mempath)
        do i = 1, this%nrow
          do j = 1, this%struct_vectors(icol)%intshape
            p_int2d(j, i) = this%struct_vectors(icol)%int2d(j, i)
          end do
        end do
      end if

      deallocate (this%struct_vectors(icol)%int2d)

      this%struct_vectors(icol)%int2d => p_int2d
      this%struct_vectors(icol)%size = this%nrow
    case (MTYPE_DBL2D)
      if (isize > -1) then
        errmsg = 'StructArray::load_deferred_vector &
                 &dbl2d reallocate unimplemented.'
        call store_error(errmsg, terminate=.TRUE.)
      else
        call mem_allocate(p_dbl2d, this%struct_vectors(icol)%intshape, &
                          this%nrow, varname, this%mempath)
        do i = 1, this%nrow
          do j = 1, this%struct_vectors(icol)%intshape
            p_dbl2d(j, i) = this%struct_vectors(icol)%dbl2d(j, i)
          end do
        end do
      end if

      deallocate (this%struct_vectors(icol)%dbl2d)

      this%struct_vectors(icol)%dbl2d => p_dbl2d
      this%struct_vectors(icol)%size = this%nrow
    case default
    end select
  end subroutine load_deferred_vector

  !> @brief load deferred vectors into managed memory
  !<
  subroutine memload_vectors(this)
    class(StructArrayType) :: this !< StructArrayType
    integer(I4B) :: icol, j
    integer(I4B), dimension(:), pointer, contiguous :: p_intvector
    integer(I4B), dimension(:), pointer, contiguous :: p_intvector_ia
    character(len=LENVARNAME) :: varname

    do icol = 1, this%ncol
      ! set varname
      varname = this%struct_vectors(icol)%idt%mf6varname

      if (this%struct_vectors(icol)%memtype == MTYPE_INTVEC) then
        ! intvectors always need to be loaded
        ! size intvector to number of values read
        call this%struct_vectors(icol)%intvector%shrink_to_fit()

        ! allocate memory manager vector
        call mem_allocate(p_intvector, &
                          this%struct_vectors(icol)%intvector%size, &
                          varname, this%mempath)

        ! load local vector to managed memory
        do j = 1, this%struct_vectors(icol)%intvector%size
          p_intvector(j) = this%struct_vectors(icol)%intvector%at(j)
        end do

        ! cleanup local memory
        call this%struct_vectors(icol)%intvector%destroy()
        deallocate (this%struct_vectors(icol)%intvector)
        nullify (this%struct_vectors(icol)%intvector_shape)

        ! publish the parallel CSR-style row-offset vector as <TAGNAME>_IA
        call mem_allocate(p_intvector_ia, &
                          this%struct_vectors(icol)%intvector_ia%size, &
                          trim(varname)//'_IA', this%mempath)
        do j = 1, this%struct_vectors(icol)%intvector_ia%size
          p_intvector_ia(j) = this%struct_vectors(icol)%intvector_ia%at(j)
        end do
        call this%struct_vectors(icol)%intvector_ia%destroy()
        deallocate (this%struct_vectors(icol)%intvector_ia)
        nullify (this%struct_vectors(icol)%intvector_ia)
      else if (this%deferred_shape) then
        ! load as shape wasn't known
        call this%load_deferred_vector(icol)
      end if
    end do
  end subroutine memload_vectors

  !> @brief log information about the StructArrayType
  !<
  subroutine log_structarray_vars(this, iout)
    class(StructArrayType) :: this !< StructArrayType
    integer(I4B), intent(in) :: iout !< unit number for output
    integer(I4B) :: j, nts
    integer(I4B), dimension(:), pointer, contiguous :: int1d
    character(len=LINELENGTH) :: ts_count_str

    ! idm variable logging
    do j = 1, this%ncol
      ! log based on memtype
      select case (this%struct_vectors(j)%memtype)
      case (MTYPE_INT)
        call idm_log_var(this%struct_vectors(j)%int1d, &
                         this%struct_vectors(j)%idt%tagname, &
                         this%mempath, iout)
      case (MTYPE_DBL)
        nts = this%struct_vectors(j)%ts_strlocs%count()
        if (nts > 0) then
          write (ts_count_str, '(i0, " time-series bound entries")') nts
          call idm_log_var(this%struct_vectors(j)%idt%tagname, &
                           this%mempath, iout, .false., trim(ts_count_str))
        else
          call idm_log_var(this%struct_vectors(j)%dbl1d, &
                           this%struct_vectors(j)%idt%tagname, &
                           this%mempath, iout)
        end if
      case (MTYPE_INTVEC)
        call mem_setptr(int1d, this%struct_vectors(j)%idt%mf6varname, &
                        this%mempath)
        call idm_log_var(int1d, this%struct_vectors(j)%idt%tagname, &
                         this%mempath, iout)
      case (MTYPE_INT2D)
        call idm_log_var(this%struct_vectors(j)%int2d, &
                         this%struct_vectors(j)%idt%tagname, &
                         this%mempath, iout)
      case (MTYPE_DBL2D)
        nts = this%struct_vectors(j)%ts_strlocs%count()
        if (nts > 0) then
          write (ts_count_str, '(i0, " time-series bound entries")') nts
          call idm_log_var(this%struct_vectors(j)%idt%tagname, &
                           this%mempath, iout, .false., trim(ts_count_str))
        else
          call idm_log_var(this%struct_vectors(j)%dbl2d, &
                           this%struct_vectors(j)%idt%tagname, &
                           this%mempath, iout)
        end if
      end select
    end do
  end subroutine log_structarray_vars

  !> @brief reallocate local memory for deferred vectors if necessary
  !<
  subroutine check_reallocate(this)
    class(StructArrayType) :: this !< StructArrayType
    integer(I4B) :: i, j, k, newsize
    integer(I4B), dimension(:), pointer, contiguous :: p_int1d
    integer(I4B), dimension(:, :), pointer, contiguous :: p_int2d
    real(DP), dimension(:), pointer, contiguous :: p_dbl1d
    real(DP), dimension(:, :), pointer, contiguous :: p_dbl2d
    type(CharacterStringType), dimension(:), pointer, contiguous :: p_charstr1d
    integer(I4B) :: reallocate_mult

    ! set growth rate
    reallocate_mult = 2

    do j = 1, this%ncol
      ! reallocate based on memtype
      select case (this%struct_vectors(j)%memtype)
      case (MTYPE_INT)
        ! check if more space needed
        if (this%nrow > this%struct_vectors(j)%size) then
          ! calculate new size
          newsize = this%struct_vectors(j)%size * reallocate_mult
          ! allocate new vector
          allocate (p_int1d(newsize))

          ! copy from old to new
          do i = 1, this%struct_vectors(j)%size
            p_int1d(i) = this%struct_vectors(j)%int1d(i)
          end do

          ! deallocate old vector
          deallocate (this%struct_vectors(j)%int1d)

          ! update struct array object
          this%struct_vectors(j)%int1d => p_int1d
          this%struct_vectors(j)%size = newsize
        end if
      case (MTYPE_DBL)
        if (this%nrow > this%struct_vectors(j)%size) then
          newsize = this%struct_vectors(j)%size * reallocate_mult
          allocate (p_dbl1d(newsize))

          do i = 1, this%struct_vectors(j)%size
            p_dbl1d(i) = this%struct_vectors(j)%dbl1d(i)
          end do

          deallocate (this%struct_vectors(j)%dbl1d)

          this%struct_vectors(j)%dbl1d => p_dbl1d
          this%struct_vectors(j)%size = newsize
        end if
        !
      case (MTYPE_STR)
        if (this%nrow > this%struct_vectors(j)%size) then
          newsize = this%struct_vectors(j)%size * reallocate_mult
          allocate (p_charstr1d(newsize))

          do i = 1, this%struct_vectors(j)%size
            p_charstr1d(i) = this%struct_vectors(j)%charstr1d(i)
            call this%struct_vectors(j)%charstr1d(i)%destroy()
          end do

          deallocate (this%struct_vectors(j)%charstr1d)

          this%struct_vectors(j)%charstr1d => p_charstr1d
          this%struct_vectors(j)%size = newsize
        end if
      case (MTYPE_INT2D)
        if (this%nrow > this%struct_vectors(j)%size) then
          newsize = this%struct_vectors(j)%size * reallocate_mult
          allocate (p_int2d(this%struct_vectors(j)%intshape, newsize))

          do i = 1, this%struct_vectors(j)%size
            do k = 1, this%struct_vectors(j)%intshape
              p_int2d(k, i) = this%struct_vectors(j)%int2d(k, i)
            end do
          end do

          deallocate (this%struct_vectors(j)%int2d)

          this%struct_vectors(j)%int2d => p_int2d
          this%struct_vectors(j)%size = newsize
        end if
      case (MTYPE_DBL2D)
        if (this%nrow > this%struct_vectors(j)%size) then
          newsize = this%struct_vectors(j)%size * reallocate_mult
          allocate (p_dbl2d(this%struct_vectors(j)%intshape, newsize))

          do i = 1, this%struct_vectors(j)%size
            do k = 1, this%struct_vectors(j)%intshape
              p_dbl2d(k, i) = this%struct_vectors(j)%dbl2d(k, i)
            end do
          end do

          deallocate (this%struct_vectors(j)%dbl2d)

          this%struct_vectors(j)%dbl2d => p_dbl2d
          this%struct_vectors(j)%size = newsize
        end if
      case (MTYPE_UNDEF, MTYPE_INTVEC)
        ! metadata-only or unsupported: skip reallocation check
      case default
        errmsg = 'IDM unimplemented. StructArray::check_reallocate &
                 &unsupported memtype.'
        call store_error(errmsg, terminate=.TRUE.)
      end select
    end do
  end subroutine check_reallocate

  subroutine read_param(this, parser, sv_col, irow, timeseries, iout)
    use InputOutputModule, only: upcase
    class(StructArrayType) :: this !< StructArrayType
    type(BlockParserType), intent(inout) :: parser !< block parser to read from
    integer(I4B), intent(in) :: sv_col
    integer(I4B), intent(in) :: irow
    logical(LGP), intent(in) :: timeseries
    integer(I4B), intent(in) :: iout !< unit number for output
    integer(I4B) :: n, intval, numval, icol
    character(len=LINELENGTH) :: str
    character(len=:), allocatable :: line
    logical(LGP) :: preserve_case, success

    select case (this%struct_vectors(sv_col)%memtype)
    case (MTYPE_UNDEF)
      ! MTYPE_UNDEF vectors are metadata-only (KEYWORD dispatch headers).
      write (errmsg, '(a,i0)') &
        'IDM read_param called for MTYPE_UNDEF metadata vector at column ', sv_col
      call store_error(errmsg, .true.)
    case (MTYPE_INT)
      ! if reloadable block and first col, store blocknum
      if (sv_col == 1 .and. this%blocknum > 0) then
        ! store blocknum
        this%struct_vectors(sv_col)%int1d(irow) = this%blocknum
      else
        ! read and store int
        this%struct_vectors(sv_col)%int1d(irow) = parser%GetInteger()
      end if
    case (MTYPE_DBL)
      if (this%struct_vectors(sv_col)%idt%timeseries .and. timeseries) then
        call parser%GetString(str)
        this%struct_vectors(sv_col)%dbl1d(irow) = &
          this%struct_vectors(sv_col)%read_token(str, this%startidx(sv_col), &
                                                 1, irow)
      else if (sv_col == this%ncol .and. &
               .not. this%struct_vectors(sv_col)%idt%required) then
        call parser%TryGetDouble(this%struct_vectors(sv_col)%dbl1d(irow), success)
        if (.not. success) &
          this%struct_vectors(sv_col)%dbl1d(irow) = DNODATA
      else
        this%struct_vectors(sv_col)%dbl1d(irow) = parser%GetDouble()
      end if
    case (MTYPE_STR)
      if (this%struct_vectors(sv_col)%idt%shape /= '' .and. &
          sv_col == this%ncol) then
        ! last column with any shape: store rest of line
        call parser%GetRemainingLine(line)
        this%struct_vectors(sv_col)%charstr1d(irow) = line
        deallocate (line)
      else
        ! read string token; a shape on a non-last column marks something
        ! other than "rest of line", so it reads the same as unshaped
        preserve_case = (.not. this%struct_vectors(sv_col)%idt%preserve_case)
        call parser%GetString(str, preserve_case)
        this%struct_vectors(sv_col)%charstr1d(irow) = str
      end if
    case (MTYPE_INTVEC)
      if (this%struct_vectors(sv_col)%intvector_ragged) then
        ! read to end of record; consumers compare the actual count read
        ! against whatever width they independently expect
        numval = 0
        success = .true.
        do while (success)
          call parser%TryGetInteger(intval, success)
          if (success) then
            call this%struct_vectors(sv_col)%intvector%push_back(intval)
            numval = numval + 1
          end if
        end do
      else
        ! get shape for this row
        numval = this%struct_vectors(sv_col)%intvector_shape(irow)
        ! read and store row values
        do n = 1, numval
          intval = parser%GetInteger()
          call this%struct_vectors(sv_col)%intvector%push_back(intval)
        end do
      end if
      ! extend the CSR-style row-offset vector with this row's running total
      call this%struct_vectors(sv_col)%intvector_ia%push_back( &
        this%struct_vectors(sv_col)%intvector_ia%at( &
        this%struct_vectors(sv_col)%intvector_ia%size) + numval)
    case (MTYPE_INT2D)
      ! read and store row values
      ! handle 'NONE' keyword (SFR unconnected reaches) for backward compatibility
      if (trim(this%mf6_input%subcomponent_type) == 'SFR' .and. &
          this%struct_vectors(sv_col)%idt%tagname == 'CELLID') then
        call parser%GetString(str)
        call upcase(str)
        if (str == 'NONE') then
          ! NONE means unconnected; store zeros for all dimensions
          do n = 1, this%struct_vectors(sv_col)%intshape
            this%struct_vectors(sv_col)%int2d(n, irow) = 0
          end do
        else
          ! first token already read as str; parse as integer and read the rest
          read (str, *, iostat=numval) intval
          if (numval /= 0) then
            write (errmsg, '(a,a,a)') &
              'CELLID must be an integer or the keyword NONE, got: ', &
              trim(str), '.'
            call store_error(errmsg, terminate=.TRUE.)
          end if
          this%struct_vectors(sv_col)%int2d(1, irow) = intval
          do n = 2, this%struct_vectors(sv_col)%intshape
            this%struct_vectors(sv_col)%int2d(n, irow) = parser%GetInteger()
          end do
        end if
      else
        do n = 1, this%struct_vectors(sv_col)%intshape
          this%struct_vectors(sv_col)%int2d(n, irow) = parser%GetInteger()
        end do
      end if
    case (MTYPE_DBL2D)
      ! read and store row values
      do n = 1, this%struct_vectors(sv_col)%intshape
        if (this%struct_vectors(sv_col)%idt%timeseries .and. timeseries) then
          call parser%GetString(str)
          icol = this%startidx(sv_col) + n - 1
          this%struct_vectors(sv_col)%dbl2d(n, irow) = &
            this%struct_vectors(sv_col)%read_token(str, icol, n, irow)
        else
          this%struct_vectors(sv_col)%dbl2d(n, irow) = parser%GetDouble()
        end if
      end do
    end select
  end subroutine read_param

  !> @brief True if idt is AUXVAL: its AUX index is resolved dynamically
  !! from a sibling AUXNAME, not feature-indexed by its own mf6varname.
  !<
  function is_auxval(idt) result(res)
    type(InputParamDefinitionType), intent(in) :: idt
    logical(LGP) :: res

    res = (trim(idt%tagname) == 'AUXVAL')
  end function is_auxval

  !> @brief Find the AUX array position matching auxname, 0 if none.
  !<
  function find_auxname_index(auxname, auxnames, naux) result(jj)
    character(len=*), intent(in) :: auxname
    type(CharacterStringType), dimension(:), intent(in) :: auxnames
    integer(I4B), intent(in) :: naux
    integer(I4B) :: jj
    character(len=LINELENGTH) :: thisauxname
    integer(I4B) :: n

    jj = 0
    do n = 1, naux
      thisauxname = auxnames(n)
      if (trim(auxname) == trim(thisauxname)) then
        jj = n
        return
      end if
    end do
  end function find_auxname_index

  !> @brief read from the block parser to fill the StructArrayType
  !<
  function read_from_parser(this, parser, timeseries, iout, input_name) &
    result(irow)
    class(StructArrayType) :: this !< StructArrayType
    type(BlockParserType), intent(inout) :: parser !< block parser to read from
    logical(LGP), intent(in) :: timeseries
    integer(I4B), intent(in) :: iout !< unit number for output
    character(len=*), intent(in) :: input_name !< input filename for error messages
    integer(I4B) :: irow, j
    logical(LGP) :: endOfBlock

    ! initialize index irow
    irow = 0

    ! reset nrow if deferred shape
    if (this%deferred_shape) then
      this%nrow = 0
    end if

    ! read entire block
    do
      ! read next line
      call parser%GetNextLine(endOfBlock)
      if (endOfBlock) then
        ! no more lines
        exit
      else if (this%deferred_shape) then
        ! shape unknown, track lines read
        this%nrow = this%nrow + 1
        ! check and update memory allocation
        call this%check_reallocate()
      end if
      ! update irow index
      irow = irow + 1
      if (this%deferred_shape) then
      else
        ! check allocated array size against user bound
        if (irow > this%nrow) then
          write (errmsg, '(a,i0,a)') &
            'Input error: line count exceeds input dimension. Expected rows=', &
            this%nrow, '.'
          call store_error(errmsg)
          call store_error_filename(input_name)
        end if
      end if
      ! handle line reads by column memtype
      do j = 1, this%ncol
        call this%read_param(parser, j, irow, timeseries, iout)
      end do
    end do
    ! if deferred shape vectors were read, load to input path
    call this%memload_vectors()
    ! log loaded variables
    if (iout > 0) then
      call this%log_structarray_vars(iout)
    end if
  end function read_from_parser

  !> @brief read keystring period block into the StructArrayType
  !!
  !! Each input line contains nleading fixed columns followed by a dispatch
  !! keyword.  Two dispatch modes are supported:
  !!
  !!   Simple dispatch: keyword matches a DOUBLE/STRING/INTEGER column.
  !!   One value token is read from the parser into that column.
  !!   All other member columns receive their sentinel for that row.
  !!
  !!   Compound dispatch: keyword matches a KEYWORD-type column (e.g.
  !!   FLOWING_WELL).  No parser token is read for the KEYWORD column —
  !!   the dispatch keyword itself is stored.  Subsequent non-KEYWORD
  !!   columns (the compound sub-members, e.g. FWELEV/FWCOND/FWRLEN)
  !!   are read from the parser in order until the next KEYWORD column
  !!   or the end of the member columns.
  !!
  !!   No-value KEYWORD dispatch: a KEYWORD column with no sub-members
  !!   immediately following stores the dispatch keyword and reads
  !!   nothing further.
  !!
  !<
  function read_from_parser_keystring(this, parser, timeseries, nleading, &
                                      iout, input_name) result(irow)
    use InputOutputModule, only: upcase
    use SimModule, only: store_error_filename
    class(StructArrayType) :: this !< StructArrayType
    type(BlockParserType), intent(inout) :: parser !< block parser to read from
    logical(LGP), intent(in) :: timeseries !< .true. when TS files loaded
    integer(I4B), intent(in) :: nleading !< number of leading (fixed) columns
    integer(I4B), intent(in) :: iout !< unit number for output
    character(len=*), intent(in) :: input_name !< input filename for error messages
    integer(I4B) :: irow
    logical(LGP) :: endOfBlock, is_keyword_dispatch
    character(len=LINELENGTH) :: keyword
    integer(I4B) :: icol, found_col, last_set_col, setting_icol

    irow = 0

    ! SETTING column is always at nleading+1 when present; detect by tagname
    setting_icol = 0
    if (nleading + 1 <= this%ncol) then
      if (trim(this%struct_vectors(nleading + 1)%idt%tagname) == 'SETTING') then
        setting_icol = nleading + 1
      end if
    end if

    ! reset nrow if deferred shape
    if (this%deferred_shape) then
      this%nrow = 0
    end if

    do
      call parser%GetNextLine(endOfBlock)
      if (endOfBlock) exit

      if (this%deferred_shape) then
        this%nrow = this%nrow + 1
        call this%check_reallocate()
      end if
      irow = irow + 1

      ! bounds check for pre-allocated (non-deferred) arrays
      if (.not. this%deferred_shape) then
        if (irow > this%nrow) then
          write (errmsg, '(a,i0,a)') &
            'Input error: keystring row count exceeds pre-allocated maxbound=', &
            this%nrow, '.'
          call store_error(errmsg)
          call store_error_filename(input_name)
          exit
        end if
      end if

      ! read leading fixed columns (e.g. CELLID, IFNO)
      do icol = 1, nleading
        call this%read_param(parser, icol, irow, .false., iout)
      end do

      ! read dispatch keyword
      call parser%GetString(keyword)
      call upcase(keyword)

      ! match the keystring-member column, skipping SETTING and a KEYWORD
      ! header's own sub-members (reachable only through their header)
      found_col = 0
      icol = nleading + 1
      do while (icol <= this%ncol)
        if (icol == setting_icol) then
          icol = icol + 1
          cycle
        end if
        if (trim(this%struct_vectors(icol)%idt%tagname) == trim(keyword)) then
          found_col = icol
          exit
        end if
        if (this%struct_vectors(icol)%head_nbody > 0) then
          icol = icol + this%struct_vectors(icol)%head_nbody + 1
        else
          icol = icol + 1
        end if
      end do

      if (found_col < 1) then
        write (errmsg, '(a,a,a)') &
          'Unrecognized keystring keyword "', trim(keyword), &
          '" in PERIOD block.'
        call store_error(errmsg)
        call store_error_filename(input_name)
        cycle
      end if

      ! write mf6varname, not tagname, since SETTING is also used as
      ! a memory-manager name and tagname can exceed LENVARNAME
      if (setting_icol > 0) then
        this%struct_vectors(setting_icol)%charstr1d(irow) = &
          trim(this%struct_vectors(found_col)%idt%mf6varname)
      end if

      ! determine dispatch mode and set/read matched column(s)
      is_keyword_dispatch = &
        (this%struct_vectors(found_col)%idt%datatype == 'KEYWORD')

      if (is_keyword_dispatch) then
        ! compound/no-value KEYWORD dispatch has no data of its own;
        ! read its body members starting at body_start instead
        last_set_col = found_col
        if (this%struct_vectors(found_col)%body_start > 0) then
          do icol = this%struct_vectors(found_col)%body_start, &
            this%struct_vectors(found_col)%body_start + &
            this%struct_vectors(found_col)%head_nbody - 1
            if (icol > this%ncol) exit
            call this%read_param(parser, icol, irow, timeseries, iout)
            last_set_col = icol
          end do
        end if
      else
        ! Simple single-value dispatch: read one value for the matched column
        call this%read_param(parser, found_col, irow, timeseries, iout)
        last_set_col = found_col
      end if

      ! fill sentinels for all non-matched member columns
      do icol = nleading + 1, this%ncol
        ! skip SETTING column (always written above when present)
        if (icol == setting_icol) cycle
        ! skip metadata vectors (MTYPE_UNDEF, no allocated data arrays)
        if (this%struct_vectors(icol)%memtype == MTYPE_UNDEF) cycle
        if (icol >= found_col .and. icol <= last_set_col) cycle
        select case (this%struct_vectors(icol)%memtype)
        case (MTYPE_INT) ! INTEGER: use IZERO sentinel
          this%struct_vectors(icol)%int1d(irow) = IZERO
        case (MTYPE_DBL) ! DOUBLE: use DNODATA sentinel
          this%struct_vectors(icol)%dbl1d(irow) = DNODATA
        case (MTYPE_STR) ! STRING or KEYWORD: use empty string sentinel
          this%struct_vectors(icol)%charstr1d(irow) = ''
        end select
      end do
    end do

    call this%memload_vectors()

    if (iout > 0) then
      call this%log_structarray_vars(iout)
    end if
  end function read_from_parser_keystring

  !> @brief read from binary input to fill the StructArrayType
  !<
  function read_from_binary(this, inunit, iout) result(irow)
    class(StructArrayType) :: this !< StructArrayType
    integer(I4B), intent(in) :: inunit !< unit number for binary input
    integer(I4B), intent(in) :: iout !< unit number for output
    integer(I4B) :: irow, ierr
    integer(I4B) :: j, k
    integer(I4B) :: intval, numval
    character(len=LINELENGTH) :: fname
    character(len=*), parameter :: fmtlsterronly = &
      "('Error reading LIST from file: ',&
      &1x,a,1x,' on UNIT: ',I0)"

    ! set error and exit if deferred shape
    if (this%deferred_shape) then
      errmsg = 'IDM unimplemented. StructArray::read_from_binary deferred shape &
               &not supported for binary inputs.'
      call store_error(errmsg, terminate=.TRUE.)
    end if
    ! initialize
    irow = 0
    ierr = 0
    readloop: do
      ! update irow index
      irow = irow + 1
      ! handle line reads by column memtype
      do j = 1, this%ncol
        select case (this%struct_vectors(j)%memtype)
        case (MTYPE_INT)
          read (inunit, iostat=ierr) this%struct_vectors(j)%int1d(irow)
        case (MTYPE_DBL)
          read (inunit, iostat=ierr) this%struct_vectors(j)%dbl1d(irow)
        case (MTYPE_STR)
          errmsg = 'List style binary inputs not supported &
                   &for text columns, tag='// &
                   trim(this%struct_vectors(j)%idt%tagname)//'.'
          call store_error(errmsg, terminate=.TRUE.)
        case (MTYPE_INTVEC)
          if (this%struct_vectors(j)%intvector_ragged) then
            errmsg = 'List style binary inputs not supported for &
                     &self-sizing (ragged) columns, tag='// &
                     trim(this%struct_vectors(j)%idt%tagname)//'.'
            call store_error(errmsg, terminate=.TRUE.)
          end if
          ! get shape for this row
          numval = this%struct_vectors(j)%intvector_shape(irow)
          ! read and store row values
          do k = 1, numval
            if (ierr == 0) then
              read (inunit, iostat=ierr) intval
              call this%struct_vectors(j)%intvector%push_back(intval)
            end if
          end do
        case (MTYPE_INT2D)
          ! read and store row values
          do k = 1, this%struct_vectors(j)%intshape
            if (ierr == 0) then
              read (inunit, iostat=ierr) this%struct_vectors(j)%int2d(k, irow)
            end if
          end do
        case (MTYPE_DBL2D)
          do k = 1, this%struct_vectors(j)%intshape
            if (ierr == 0) then
              read (inunit, iostat=ierr) this%struct_vectors(j)%dbl2d(k, irow)
            end if
          end do
        end select

        ! handle error cases
        select case (ierr)
        case (0)
          ! no error
        case (:-1)
          ! End of block was encountered
          irow = irow - 1
          exit readloop
        case (1:)
          ! Error
          inquire (unit=inunit, name=fname)
          write (errmsg, fmtlsterronly) trim(adjustl(fname)), inunit
          call store_error(errmsg, terminate=.TRUE.)
        case default
        end select
      end do
      if (irow == this%nrow) exit readloop
    end do readloop

    ! Stop if errors were detected
    !if (count_errors() > 0) then
    !  call store_error_unit(inunit)
    !end if

    ! if deferred shape vectors were read, load to input path
    call this%memload_vectors()

    ! log loaded variables
    if (iout > 0) then
      call this%log_structarray_vars(iout)
    end if
  end function read_from_binary

  !> @brief link time-series strings in this struct array to a tsmanager
  !!
  !! Iterates over struct vectors that carry deferred TS tokens and
  !! registers each with the supplied tsmanager.  Handles both BND
  !! (MTYPE_DBL / dbl1d) and AUX (MTYPE_DBL2D / dbl2d) columns.
  !! Pass auxname_cst only when AUX columns may carry time series.
  !!
  !<
  subroutine ts_update(this, tsmanager, subcomp_name, iprpak, input_name, &
                       auxname_cst, clear_strlocs, ifno_map)
    class(StructArrayType), intent(inout) :: this
    type(TimeSeriesManagerType), pointer, intent(inout) :: tsmanager
    character(len=*), intent(in) :: subcomp_name
    integer(I4B), intent(in) :: iprpak
    character(len=*), intent(in) :: input_name
    type(CharacterStringType), dimension(:), pointer, intent(in), &
      optional :: auxname_cst
    logical(LGP), optional, intent(in) :: clear_strlocs !< if .false. strlocs are preserved for re-registration (default .true.)
    integer(I4B), dimension(:), optional, intent(in) :: ifno_map !< if present, maps ts_strloc%row (block row) to its key, used as the TS link row address
    type(TSStringLocType), pointer :: ts_strloc
    type(TimeSeriesLinkType), pointer :: tsLink
    real(DP), pointer :: bndElem
    character(len=LENBOUNDNAME) :: boundname
    integer(I4B) :: m, n, iboundname, irow
    logical(LGP) :: do_clear

    do_clear = .true.
    if (present(clear_strlocs)) do_clear = clear_strlocs

    ! find BOUNDNAME column (0 = none)
    iboundname = 0
    do m = 1, this%ncol
      if (this%struct_vectors(m)%idt%mf6varname == 'BOUNDNAME') then
        iboundname = m
        exit
      end if
    end do

    do m = 1, this%ncol
      if (.not. this%struct_vectors(m)%idt%timeseries) cycle
      do n = 1, this%struct_vectors(m)%ts_strlocs%count()
        ts_strloc => this%struct_vectors(m)%get_ts_strloc(n)
        nullify (tsLink)
        irow = ts_strloc%row
        if (present(ifno_map)) irow = ifno_map(ts_strloc%row)
        select case (this%struct_vectors(m)%memtype)
        case (MTYPE_DBL) ! dbl1d (BND)
          bndElem => this%struct_vectors(m)%dbl1d(ts_strloc%row)
          ! -- JCol=0, consistent with ts_update_indexed, so a stale
          ! -- PACKAGEDATA-level link is found and cleared like AUX's
          call read_value_or_time_series(ts_strloc%token, irow, &
                                         0, bndElem, &
                                         subcomp_name, 'BND', tsmanager, &
                                         iprpak, tsLink)
          if (associated(tsLink)) then
            tsLink%Text = this%struct_vectors(m)%idt%mf6varname
            if (iboundname > 0) then
              boundname = &
                this%struct_vectors(iboundname)%charstr1d(ts_strloc%row)
              tsLink%BndName = boundname
            end if
          end if
        case (MTYPE_DBL2D) ! dbl2d (AUX)
          if (.not. present(auxname_cst)) cycle
          if (.not. associated(auxname_cst)) cycle
          bndElem => this%struct_vectors(m)%dbl2d(ts_strloc%col, ts_strloc%row)
          ! -- JCol is the AUX array position (ts_strloc%col), not the
          ! -- row-schema column, so remove_existing_link can find it
          call read_value_or_time_series(ts_strloc%token, irow, &
                                         ts_strloc%col, bndElem, &
                                         subcomp_name, 'AUX', tsmanager, &
                                         iprpak, tsLink)
          if (associated(tsLink)) then
            tsLink%Text = auxname_cst(ts_strloc%col)
            if (iboundname > 0) then
              boundname = &
                this%struct_vectors(iboundname)%charstr1d(ts_strloc%row)
              tsLink%BndName = boundname
            end if
          end if
        end select
      end do
      if (do_clear) call this%struct_vectors(m)%clear()
    end do

    if (count_errors() > 0) then
      call store_error_filename(input_name)
    end if
  end subroutine ts_update

  !> @brief Shared dedup-aware TS resolution for one PERIOD-block column:
  !! TS-linked rows resolve via their preserved token, remaining literal
  !! rows via remove_existing_link, then clear(). naux=1 (via both rank
  !! remaps in ts_update_indexed) covers the single-column BND case.
  !<
  subroutine ts_update_dedup(this, icol, tsmanager, subcomp_name, iprpak, &
                             nrows, addr_map, category, names, featarr2d, &
                             raw2d)
    class(StructArrayType), intent(inout) :: this
    integer(I4B), intent(in) :: icol
    type(TimeSeriesManagerType), pointer, intent(inout) :: tsmanager
    character(len=*), intent(in) :: subcomp_name
    character(len=*), intent(in) :: category !< 'AUX' or 'BND'
    integer(I4B), intent(in) :: iprpak
    integer(I4B), intent(in) :: nrows !< rows read this period
    integer(I4B), dimension(:), intent(in) :: addr_map !< PERIOD row -> feature index
    character(len=LENVARNAME), dimension(:), intent(in) :: names !< size naux
    real(DP), dimension(:, :), pointer, intent(in) :: featarr2d !< (naux, nfeatures) permanent target
    real(DP), dimension(:, :), pointer, intent(in) :: raw2d !< (naux, nrows) raw column source
    type(TSStringLocType), pointer :: ts_strloc
    real(DP), pointer :: bndElem
    logical(LGP) :: found
    integer(I4B) :: n, j, k, nts, i, naux
    logical(LGP), dimension(:, :), allocatable :: handled2

    naux = size(names)
    allocate (handled2(naux, nrows))
    handled2 = .false.

    ! time-series-linked rows: resolve via their preserved token
    nts = this%struct_vectors(icol)%ts_strlocs%count()
    do k = 1, nts
      ts_strloc => this%struct_vectors(icol)%get_ts_strloc(k)
      i = addr_map(ts_strloc%row)
      if (i < 1 .or. i > size(featarr2d, 2)) cycle
      bndElem => featarr2d(ts_strloc%col, i)
      call read_value_or_time_series_adv( &
        ts_strloc%token, i, ts_strloc%col, bndElem, subcomp_name, &
        category, tsmanager, iprpak, trim(names(ts_strloc%col)))
      handled2(ts_strloc%col, ts_strloc%row) = .true.
    end do

    ! literal rows: clear any stale link, then assign; DNODATA means
    ! unset this row -- leave the value and any link untouched
    do n = 1, nrows
      i = addr_map(n)
      if (i < 1 .or. i > size(featarr2d, 2)) cycle
      do j = 1, naux
        if (handled2(j, n)) cycle
        if (raw2d(j, n) == DNODATA) cycle
        found = remove_existing_link(tsmanager, i, j, subcomp_name, &
                                     category, trim(names(j)))
        featarr2d(j, i) = raw2d(j, n)
      end do
    end do
    deallocate (handled2)

    ! clear strlocs so a later period's parse (different row indexing)
    ! doesn't reprocess these against a mismatched addr_map
    call this%struct_vectors(icol)%clear()
  end subroutine ts_update_dedup

  !> @brief Dedup-aware counterpart to ts_update for one MTYPE_DBL2D
  !! (AUX) PERIOD-block column.
  !<
  subroutine ts_update_adv(this, icol, tsmanager, subcomp_name, iprpak, &
                           nrows, ifno_map, auxname_cst, featarr2d)
    class(StructArrayType), intent(inout) :: this
    integer(I4B), intent(in) :: icol
    type(TimeSeriesManagerType), pointer, intent(inout) :: tsmanager
    character(len=*), intent(in) :: subcomp_name
    integer(I4B), intent(in) :: iprpak
    integer(I4B), intent(in) :: nrows !< rows read this period
    integer(I4B), dimension(:), intent(in) :: ifno_map !< PERIOD row -> feature index
    type(CharacterStringType), dimension(:), pointer, intent(in) :: auxname_cst !< AUX column names, indexed 1..naux
    real(DP), dimension(:, :), pointer, intent(in) :: featarr2d !< permanent dbl2d (AUX) target
    character(len=LENVARNAME) :: names(size(auxname_cst))
    integer(I4B) :: j

    do j = 1, size(auxname_cst)
      names(j) = auxname_cst(j)
    end do
    call this%ts_update_dedup(icol, tsmanager, subcomp_name, iprpak, &
                              nrows, ifno_map, 'AUX', names, featarr2d, &
                              this%struct_vectors(icol)%dbl2d)
  end subroutine ts_update_adv

  !> @brief Dedup-aware resolution of one MTYPE_DBL PERIOD-block column
  !! into its permanent array, shared by both loaders. nrows is explicit
  !! since the list loader's row_addr is a permanent, maxbound-sized
  !! array, not sized to nrows.
  !<
  subroutine ts_update_indexed(this, icol, tsmanager, subcomp_name, &
                               iprpak, nrows, row_addr, varname, featarr)
    class(StructArrayType), intent(inout) :: this
    integer(I4B), intent(in) :: icol
    type(TimeSeriesManagerType), pointer, intent(inout) :: tsmanager
    character(len=*), intent(in) :: subcomp_name
    integer(I4B), intent(in) :: iprpak
    integer(I4B), intent(in) :: nrows !< rows to process this period
    integer(I4B), dimension(:), intent(in) :: row_addr
    character(len=*), intent(in) :: varname
    real(DP), dimension(:), pointer, contiguous, intent(in) :: featarr
    real(DP), dimension(:, :), pointer :: featarr2d, raw2d
    character(len=LENVARNAME) :: names(1)

    ! naux=1 rank remaps onto the shared 2D core; neither is a copy
    featarr2d(1:1, 1:size(featarr)) => featarr
    raw2d(1:1, 1:nrows) => this%struct_vectors(icol)%dbl1d(1:nrows)
    names(1) = varname
    call this%ts_update_dedup(icol, tsmanager, subcomp_name, iprpak, &
                              nrows, row_addr, 'BND', names, featarr2d, &
                              raw2d)
  end subroutine ts_update_indexed

  !> @brief input mempath of the exchange that owns an exchange subpackage
  !!
  !! Exchange subpackage names are '\<EXCHANGE NAME\>-\<TYPE\>'.
  !<
  function parent_exg_mempath(subpkg_name) result(mempath)
    use MemoryHelperModule, only: create_mem_path
    use SimVariablesModule, only: idm_context
    character(len=*), intent(in) :: subpkg_name !< exchange subpackage name
    character(len=LENMEMPATH) :: mempath
    integer(I4B) :: idx
    idx = index(subpkg_name, '-')
    mempath = create_mem_path('EXG', subpkg_name(1:idx - 1), idm_context)
  end function parent_exg_mempath

end module StructArrayModule
