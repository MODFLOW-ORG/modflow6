module TestProfiler
  use KindModule, only: I4B, DP, LGP
  use ConstantsModule, only: LENMEMPATH, LINELENGTH
  use CharacterStringModule, only: CharacterStringType
  use MemoryHelperModule, only: create_mem_path
  use MemoryManagerModule, only: mem_allocate, mem_deallocate
  use ProfilerModule, only: ProfilerType
  use SimVariablesModule, only: idm_context, ireturnerr
  use testdrive, only: error_type, unittest_type, new_unittest, check

  implicit none
  private
  public :: collect_profiler

contains

  subroutine collect_profiler(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)

    testsuite = [ &
                new_unittest("expand_sections", test_expand_sections) &
                ]
  end subroutine collect_profiler

  !> @brief Time more sections than are allocated initially
  !<
  subroutine test_expand_sections(error)
    type(error_type), allocatable, intent(out) :: error
    ! local
    integer(I4B), parameter :: NSECTIONS = 200
    type(ProfilerType) :: prof
    type(CharacterStringType), dimension(:), pointer, contiguous :: slntype
    character(len=6), pointer :: prprof
    character(len=LENMEMPATH) :: mempath
    character(len=LINELENGTH) :: line
    character(len=16) :: title
    integer(I4B) :: itmr_outer
    integer(I4B) :: itmr(NSECTIONS)
    integer(I4B) :: ireturnerr_old
    integer(I4B) :: i, n, iu, istat
    logical(LGP) :: found(NSECTIONS)
    real(DP) :: t0, t1

    ! a stop in the profiler must fail the test
    ireturnerr_old = ireturnerr
    ireturnerr = 1

    ! simulation input read by the profiler, for one solution
    nullify (slntype, prprof)
    mempath = create_mem_path('SIM', 'NAM', idm_context)
    call mem_allocate(slntype, 6, 1, 'SLNTYPE', mempath)
    call mem_allocate(prprof, 6, 'PRPROF', mempath)
    slntype(1) = 'IMS6'
    prprof = 'DETAIL'

    call prof%pre_init()
    call prof%initialize()

    ! enter each section twice, so the handles are used after expanding
    itmr_outer = -1
    do i = 1, NSECTIONS
      itmr(i) = -1
      found(i) = .false.
    end do
    do n = 1, 2
      ! print needs a title at least as long as its totals, such as this one
      call prof%start("Outer profiled section", itmr_outer)
      do i = 1, NSECTIONS
        write (title, '(a,i0)') "Section ", i
        call prof%start(title, itmr(i))
        call prof%stop(itmr(i))
      end do
      call prof%stop(itmr_outer)
    end do

    ! print divides by the run time, which is zero until the clock advances
    call cpu_time(t0)
    do
      call cpu_time(t1)
      if (t1 > t0) exit
    end do
    call prof%stop(prof%tmr_run)

    ! every section is printed as a child of the outer section
    open (newunit=iu, status='scratch', action='readwrite')
    call prof%print(iu)
    rewind (iu)
    do
      read (iu, '(a)', iostat=istat) line
      if (istat /= 0) exit
      do i = 1, NSECTIONS
        write (title, '(a,i0,a)') "Section ", i, ":"
        if (index(line, trim(title)) > 0 .and. index(line, "(2x)") > 0 .and. &
            index(line, "........[") > 0) found(i) = .true.
      end do
    end do
    close (iu)

    call prof%destroy()
    call mem_deallocate(slntype, 'SLNTYPE', mempath)
    call mem_deallocate(prprof, 'PRPROF', mempath)
    ireturnerr = ireturnerr_old

    do i = 1, NSECTIONS
      write (title, '(a,i0)') "Section ", i
      call check(error, found(i), trim(title)//" not printed with two calls")
      if (allocated(error)) return
    end do
  end subroutine test_expand_sections

end module TestProfiler
