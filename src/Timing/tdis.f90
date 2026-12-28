!> @brief Temporal discretization (TDIS) module.
!!
!! Internal clock variables (kper, kstp, totim, totimc, pertim, endofperiod,
!! endofsimulation) always advance monotonically forward in execution order
!! from 0 to totalsimtime. When backward is true, clock time tau relates to
!! simulation time t by tau = totalsimtime - t; user-facing input and output
!! convert between clock time and simulation time/indices via tdis_io_kper,
!! tdis_io_kstp, tdis_is_last_step, tdis_io_time, tdis_io_totim,
!! tdis_io_pertim, tdis_clock_time, and tdis_register_io_times.
!<
module TdisModule

  use KindModule, only: DP, I4B, LGP
  use SimVariablesModule, only: iout, isim_level
  use ConstantsModule, only: LINELENGTH, LENDATETIME, LENMEMPATH, VALL
  use AdaptiveTimeStepModule, only: AtsType
  use AtsFactoryModule, only: create_ats
  !
  implicit none
  !
  private
  public :: tdis_cr
  public :: tdis_set_counters
  public :: tdis_set_timestep
  public :: tdis_delt_reset
  public :: tdis_ot
  public :: tdis_da
  public :: tdis_io_kper
  public :: tdis_io_kstp
  public :: tdis_is_last_step
  public :: tdis_io_time
  public :: tdis_clock_time
  public :: tdis_register_io_times
  public :: tdis_io_pertim
  public :: tdis_io_totim
  public :: ats
  !
  integer(I4B), public, pointer :: nper => null() !< number of stress period
  integer(I4B), public, pointer :: itmuni => null() !< flag indicating time units
  integer(I4B), public, pointer :: kper => null() !< current stress period number
  integer(I4B), public, pointer :: kstp => null() !< current time step number
  integer(I4B), public, pointer :: inats => null() !< flag indicating ats active for simulation
  logical(LGP), public, pointer :: backward => null() !< flag indicating that the simulation runs backward in time
  logical(LGP), public, pointer :: readnewdata => null() !< flag indicating time to read new data
  logical(LGP), public, pointer :: endofperiod => null() !< flag indicating end of stress period
  logical(LGP), public, pointer :: endofsimulation => null() !< flag indicating end of simulation
  real(DP), public, pointer :: delt => null() !< length of the current time step
  real(DP), public, pointer :: pertim => null() !< time relative to start of stress period
  real(DP), public, pointer :: topertim => null() !< simulation time at start of stress period
  real(DP), public, pointer :: totim => null() !< time relative to start of simulation
  real(DP), public, pointer :: totimc => null() !< simulation time at start of time step
  real(DP), public, pointer :: deltsav => null() !< saved value for delt, used for subtiming
  real(DP), public, pointer :: totimsav => null() !< saved value for totim, used for subtiming
  real(DP), public, pointer :: pertimsav => null() !< saved value for pertim, used for subtiming
  real(DP), public, pointer :: totalsimtime => null() !< time at end of simulation
  real(DP), public, dimension(:), pointer, contiguous :: perlen => null() !< length of each stress period
  integer(I4B), public, dimension(:), pointer, contiguous :: nstp => null() !< number of time steps in each stress period
  real(DP), public, dimension(:), pointer, contiguous :: tsmult => null() !< time step multiplier for each stress period
  character(len=LENDATETIME), public, pointer :: datetime0 => null() !< starting date and time for the simulation
  character(len=LENMEMPATH), pointer :: input_mempath => null() !< input context mempath for tdis
  character(len=LINELENGTH), pointer :: input_fname => null() !< input filename for tdis

  class(AtsType), pointer :: ats => null()
  real(DP), allocatable :: input_clock_times(:) !< clock times converted from input, sorted
  real(DP), allocatable :: input_times(:) !< input times, in the order of input_clock_times
  !
contains

  !> @brief Create temporal discretization
  !<
  subroutine tdis_cr(fname, inmempath)
    ! -- modules
    use ConstantsModule, only: LINELENGTH, LENMEMPATH, DZERO
    use MemoryManagerModule, only: mem_setptr
    use CharacterStringModule, only: CharacterStringType
    ! -- dummy
    character(len=*), intent(in) :: fname
    character(len=*), intent(in) :: inmempath
    ! -- local
    type(CharacterStringType), dimension(:), contiguous, &
      pointer :: ats6_mempaths
    character(len=LENMEMPATH) :: ats_mempath
    ! -- formats
    character(len=*), parameter :: fmtheader = &
     "(1X,/1X,'TDIS -- TEMPORAL DISCRETIZATION PACKAGE,',   /                  &
      &' VERSION 1 : 11/13/2014 - INPUT READ FROM MEMPATH: ', A)"
    !
    ! -- Allocate the scalar variables
    call tdis_allocate_scalars()
    !
    ! -- set input context and fname
    input_fname = fname
    input_mempath = inmempath
    !
    ! -- Identify package
    write (iout, fmtheader) input_mempath
    !
    ! -- Source options
    call tdis_source_options()
    !
    ! -- Source dimensions and then allocate arrays
    call tdis_source_dimensions()
    call tdis_allocate_arrays()
    !
    ! -- Source timing
    call tdis_source_timing()
    !
    ats => create_ats()
    if (inats > 0) then
      call mem_setptr(ats6_mempaths, 'ATS6_MEMPATH', input_mempath)
      ats_mempath = ats6_mempaths(1)
      call ats%ats_init(ats_mempath, nper)
    end if
  end subroutine tdis_cr

  !> @brief Set kstp and kper
  !<
  subroutine tdis_set_counters()
    ! -- modules
    use ConstantsModule, only: DONE, DZERO, MNORMAL, MVALIDATE, DNODATA
    use SimVariablesModule, only: isim_mode
    use MessageModule, only: write_message
    ! -- local
    character(len=LINELENGTH) :: line
    character(len=4) :: cpref
    character(len=10) :: cend
    ! -- formats
    character(len=*), parameter :: fmtspts = &
      &"(a, 'Solving:  Stress period: ',i5,4x, 'Time step: ',i5,4x, a)"
    character(len=*), parameter :: fmtvspts = &
      &"(' Validating:  Stress period: ',i5,4x,'Time step: ',i5,4x)"
    character(len=*), parameter :: fmtspi = &
      "('1',/1X,'STRESS PERIOD NO. ',I0,', LENGTH =',G15.7,/ &
      &1X,42('-'))"
    character(len=*), parameter :: fmtspits = &
      "(1X,'NUMBER OF TIME STEPS = ',I0,/ &
      &1X,'MULTIPLIER FOR DELT =',F10.3)"
    !
    ! -- Initialize variables for this step
    if (inats > 0) ats%dtstable = DNODATA
    readnewdata = .false.
    cpref = '    '
    cend = ''
    !
    ! -- Increment kstp and kper
    if (endofperiod) then
      kstp = 1
      kper = kper + 1
      readnewdata = .true.
    else
      kstp = kstp + 1
    end if
    !
    ! -- Print stress period and time step to console
    select case (isim_mode)
    case (MVALIDATE)
      write (line, fmtvspts) tdis_io_kper(), tdis_io_kstp()
    case (MNORMAL)
      write (line, fmtspts) cpref, tdis_io_kper(), tdis_io_kstp(), trim(cend)
    end select
    if (isim_level >= VALL) &
      call write_message(line)
    call write_message(line, iunit=iout, skipbefore=1, skipafter=1)
    !
    ! -- Write message if first time step
    if (kstp == 1) then
      write (iout, fmtspi) tdis_io_kper(), perlen(kper)
      if (ats%isAdaptivePeriod(kper)) then
        call ats%ats_period_message(kper)
      else
        write (iout, fmtspits) nstp(kper), tsmult(kper)
      end if
    end if
  end subroutine tdis_set_counters

  !> @brief Set time step length
  !<
  subroutine tdis_set_timestep()
    ! -- modules
    use ConstantsModule, only: DONE, DZERO
    ! -- local
    logical(LGP) :: adaptivePeriod
    ! -- format
    character(len=*), parameter :: fmttsi = &
                                   "(1X,'INITIAL TIME STEP SIZE =',G15.7)"
    !
    ! -- Initialize
    adaptivePeriod = ats%isAdaptivePeriod(kper)
    if (kstp == 1) then
      pertim = DZERO
      topertim = DZERO
    end if
    !
    ! -- Set delt
    if (adaptivePeriod) then
      call ats%ats_set_delt(kstp, kper, pertim, perlen(kper), delt)
    else
      call tdis_set_delt()
      if (kstp == 1) then
        write (iout, fmttsi) delt
      end if
    end if
    !
    ! -- Advance timers and update totim and pertim based on delt
    totimsav = totim
    pertimsav = pertim
    totimc = totimsav
    totim = totimsav + delt
    pertim = pertimsav + delt
    !
    ! -- Set end of period and simulation indicators
    call tdis_set_end_flags(adaptivePeriod)
    if (endofperiod) then
      pertim = perlen(kper)
    end if
  end subroutine tdis_set_timestep

  !> @brief Reset delt and update timing variables and indicators
  !!
  !! This routine is called when a timestep fails to converge, and so it is
  !! retried using a smaller time step (deltnew).
  !<
  subroutine tdis_delt_reset(deltnew)
    ! -- modules
    use ConstantsModule, only: DONE, DZERO
    ! -- dummy
    real(DP), intent(in) :: deltnew
    ! -- local
    logical(LGP) :: adaptivePeriod
    !
    ! -- Set values
    adaptivePeriod = ats%isAdaptivePeriod(kper)
    delt = deltnew
    totim = totimsav + delt
    pertim = pertimsav + delt
    !
    ! -- Reevaluate end of period and simulation indicators, since
    !    the failed step may have set them
    call tdis_set_end_flags(adaptivePeriod)
    if (endofsimulation) then
      totim = totalsimtime
    end if
  end subroutine tdis_delt_reset

  !> @brief Set end of period and end of simulation indicators
  !!
  !! Evaluate the indicators for the current time step. Called when a time
  !! step is set and when a failed time step is retried, so both evaluate
  !! the indicators the same way.
  !<
  subroutine tdis_set_end_flags(adaptivePeriod)
    ! -- dummy
    logical(LGP), intent(in) :: adaptivePeriod
    !
    ! -- Set end of period indicator
    endofperiod = .false.
    if (adaptivePeriod) then
      call ats%ats_set_endofperiod(kper, pertim, perlen(kper), endofperiod)
    else
      if (kstp == nstp(kper)) then
        endofperiod = .true.
      end if
    end if
    !
    ! -- Set end of simulation indicator
    endofsimulation = endofperiod .and. kper == nper
  end subroutine tdis_set_end_flags

  !> @brief Return the current stress period's number in input and output
  !!
  !! Periods have the same numbers when they run in reverse.
  !<
  function tdis_io_kper() result(n)
    integer(I4B) :: n
    !
    n = kper
    if (backward) n = nper - kper + 1
  end function tdis_io_kper

  !> @brief Return the current time step's number in input and output
  !!
  !! Time steps have the same numbers when they run in reverse.
  !<
  function tdis_io_kstp() result(n)
    integer(I4B) :: n
    !
    n = kstp
    if (backward) n = nstp(kper) - kstp + 1
  end function tdis_io_kstp

  !> @brief Return the time in input and output for a time on the clock
  !!
  !! When periods run in reverse, the clock counts the time elapsed since
  !! the end of the simulation, and input and output use the simulation
  !! time it corresponds to. A time registered via tdis_register_io_times is
  !! given back as it was in the input.
  !<
  elemental function tdis_io_time(time) result(t)
    real(DP), intent(in) :: time !< time on the clock
    real(DP) :: t
    ! -- local
    integer(I4B) :: lo, hi, mid
    !
    t = time
    if (.not. backward) return
    t = totalsimtime - time
    if (.not. allocated(input_clock_times)) return
    lo = 1
    hi = size(input_clock_times)
    do while (lo <= hi)
      mid = (lo + hi) / 2
      if (input_clock_times(mid) == time) then
        t = input_times(mid)
        return
      else if (input_clock_times(mid) < time) then
        lo = mid + 1
      else
        hi = mid - 1
      end if
    end do
  end function tdis_io_time

  !> @brief Return the time on the clock for a time in input
  !<
  pure elemental function tdis_clock_time(t) result(time)
    real(DP), intent(in) :: t !< time in input
    real(DP) :: time
    !
    time = t
    if (backward) time = totalsimtime - t
  end function tdis_clock_time

  !> @brief Register input times so tdis_io_time returns them unchanged
  !!
  !! When periods run in reverse, keeps a sorted, deduplicated table mapping
  !! clock times back to the exact input values they were converted from.
  !<
  subroutine tdis_register_io_times(t)
    ! -- modules
    use SortModule, only: qsort
    ! -- dummy
    real(DP), intent(in) :: t(:) !< times in input
    ! -- local
    integer(I4B), allocatable :: indx(:)
    real(DP), allocatable :: ctmp(:), ttmp(:)
    integer(I4B) :: i, n, nuniq
    !
    if (.not. backward .or. size(t) == 0) return
    if (.not. allocated(input_clock_times)) then
      allocate (input_clock_times(0), input_times(0))
    end if
    ctmp = [input_clock_times, totalsimtime - t]
    ttmp = [input_times, t]
    n = size(ctmp)
    indx = [(i, i=1, n)]
    call qsort(indx, ctmp)
    ttmp = ttmp(indx)
    nuniq = 1
    do i = 2, n
      if (ctmp(i) /= ctmp(nuniq)) then
        nuniq = nuniq + 1
        ctmp(nuniq) = ctmp(i)
        ttmp(nuniq) = ttmp(i)
      end if
    end do
    input_clock_times = ctmp(1:nuniq)
    input_times = ttmp(1:nuniq)
  end subroutine tdis_register_io_times

  !> @brief Return the time at the end of the time step, in output
  !!
  !! When periods run in reverse it is the simulation time at which the time
  !! step ended in the simulation, so output for a time step has the same
  !! time in either direction.
  !<
  function tdis_io_totim() result(t)
    real(DP) :: t
    !
    t = totim
    if (backward) t = tdis_io_time(totimc)
  end function tdis_io_totim

  !> @brief Return the time since the start of the stress period at the end
  !! of the time step, in output. When periods run in reverse it is the time
  !! at which the time step ended in the simulation.
  !<
  function tdis_io_pertim() result(t)
    real(DP) :: t
    !
    t = pertim
    if (backward) t = perlen(kper) - (pertim - delt)
  end function tdis_io_pertim

  !> @brief Return whether the current time step has the last number in its
  !! stress period. When periods run in reverse it is the first to run.
  !<
  function tdis_is_last_step() result(last)
    logical(LGP) :: last
    !
    last = endofperiod
    if (backward) last = kstp == 1
  end function tdis_is_last_step

  !> @brief Set time step length
  !<
  subroutine tdis_set_delt()
    ! -- modules
    use ConstantsModule, only: DONE
    !
    if (kstp == 1) then
      ! -- Calculate the first value of delt for this stress period
      topertim = totim
      if (tsmult(kper) /= DONE) then
        ! -- Timestep length has a geometric progression
        delt = perlen(kper) * (DONE - tsmult(kper)) / &
               (DONE - tsmult(kper)**nstp(kper))
      else
        ! -- Timestep length is constant
        delt = perlen(kper) / float(nstp(kper))
      end if
    elseif (kstp == nstp(kper)) then
      ! -- Calculate exact last delt to avoid accumulation errors
      delt = topertim + perlen(kper) - totim
    else
      delt = tsmult(kper) * delt
    end if
  end subroutine tdis_set_delt

  !> @brief Print simulation time
  !<
  subroutine tdis_ot(iout)
    ! -- modules
    use ConstantsModule, only: DZERO, DONE, DSIXTY, DSECPERHR, DHRPERDAY, &
                               DDYPERYR, DSECPERDY, DSECPERYR
    ! -- dummy
    integer(I4B), intent(in) :: iout
    ! -- local
    real(DP) :: cnv, delsec, totsec, persec, delmn, delhr, totmn, tothr, &
                totdy, totyr, permn, perhr, perdy, peryr, deldy, delyr
    ! -- format
    character(len=*), parameter :: fmttmsmry = "(1X, ///9X, &
      &'TIME SUMMARY AT END OF TIME STEP', I5,' IN STRESS PERIOD ', I4)"
    character(len=*), parameter :: fmttmstpmsg = &
      &"(21X, '     TIME STEP LENGTH =', G15.6 / &
      & 21X, '   STRESS PERIOD TIME =', G15.6 / &
      & 21X, 'TOTAL SIMULATION TIME =', G15.6)"
    character(len=*), parameter :: fmttottmmsg = &
      &"(19X, ' SECONDS     MINUTES      HOURS', 7X, &
      &'DAYS        YEARS'/20X, 59('-'))"
    character(len=*), parameter :: fmtdelttm = &
      &"(1X, '  TIME STEP LENGTH', 1P, 5G12.5)"
    character(len=*), parameter :: fmtpertm = &
      &"(1X, 'STRESS PERIOD TIME', 1P, 5G12.5)"
    character(len=*), parameter :: fmttottm = &
      &"(1X, '        TOTAL TIME', 1P, 5G12.5,/)"
    !
    ! -- Write header message for the information that follows
    write (iout, fmttmsmry) tdis_io_kstp(), tdis_io_kper()
    !
    ! -- Use time unit indicator to get factor to convert to seconds
    cnv = DZERO
    if (itmuni == 1) cnv = DONE
    if (itmuni == 2) cnv = DSIXTY
    if (itmuni == 3) cnv = DSECPERHR
    if (itmuni == 4) cnv = DSECPERDY
    if (itmuni == 5) cnv = DSECPERYR
    !
    ! -- If FACTOR=0 then time units are non-standard
    if (cnv == DZERO) then
      ! -- Print times in non-standard time units
      write (iout, fmttmstpmsg) delt, tdis_io_pertim(), tdis_io_totim()
    else
      ! -- Calculate length of time step & elapsed time in seconds
      delsec = cnv * delt
      totsec = cnv * tdis_io_totim()
      persec = cnv * tdis_io_pertim()
      !
      ! -- Calculate times in minutes, hours, days, and years
      delmn = delsec / DSIXTY
      delhr = delmn / DSIXTY
      deldy = delhr / DHRPERDAY
      delyr = deldy / DDYPERYR
      totmn = totsec / DSIXTY
      tothr = totmn / DSIXTY
      totdy = tothr / DHRPERDAY
      totyr = totdy / DDYPERYR
      permn = persec / DSIXTY
      perhr = permn / DSIXTY
      perdy = perhr / DHRPERDAY
      peryr = perdy / DDYPERYR
      !
      ! -- Print time step length and elapsed times in all time units
      write (iout, fmttottmmsg)
      write (iout, fmtdelttm) delsec, delmn, delhr, deldy, delyr
      write (iout, fmtpertm) persec, permn, perhr, perdy, peryr
      write (iout, fmttottm) totsec, totmn, tothr, totdy, totyr
    end if
  end subroutine tdis_ot

  !> @brief Deallocate memory
  !<
  subroutine tdis_da()
    ! -- modules
    use MemoryManagerModule, only: mem_deallocate
    !
    ! -- ats
    if (inats > 0) then
      call ats%ats_da()
    end if
    deallocate (ats)
    !
    ! -- Scalars
    call mem_deallocate(nper)
    call mem_deallocate(itmuni)
    call mem_deallocate(kper)
    call mem_deallocate(kstp)
    call mem_deallocate(inats)
    call mem_deallocate(backward)
    call mem_deallocate(readnewdata)
    call mem_deallocate(endofperiod)
    call mem_deallocate(endofsimulation)
    call mem_deallocate(delt)
    call mem_deallocate(pertim)
    call mem_deallocate(topertim)
    call mem_deallocate(totim)
    call mem_deallocate(totimc)
    call mem_deallocate(deltsav)
    call mem_deallocate(totimsav)
    call mem_deallocate(pertimsav)
    call mem_deallocate(totalsimtime)
    !
    ! -- strings
    deallocate (datetime0)
    deallocate (input_mempath)
    deallocate (input_fname)
    !
    ! -- Arrays
    call mem_deallocate(perlen)
    call mem_deallocate(nstp)
    call mem_deallocate(tsmult)
    if (allocated(input_clock_times)) deallocate (input_clock_times)
    if (allocated(input_times)) deallocate (input_times)
  end subroutine tdis_da

  !> @brief Source the timing discretization options
  !<
  subroutine tdis_source_options()
    ! -- modules
    use ConstantsModule, only: LINELENGTH
    use SimModule, only: store_error, store_error_filename
    use MemoryManagerExtModule, only: mem_set_value
    use SourceCommonModule, only: filein_fname
    use SimTdisInputModule, only: SimTdisParamFoundType
    ! -- local
    type(SimTdisParamFoundType) :: found
    character(len=LINELENGTH), dimension(6) :: time_units = &
      &[character(len=LINELENGTH) :: 'UNKNOWN', 'SECONDS', 'MINUTES', 'HOURS', &
                                     'DAYS', 'YEARS']
    character(len=LINELENGTH) :: fname
    ! -- formats
    character(len=*), parameter :: fmtitmuni = &
      &"(4x,'SIMULATION TIME UNIT IS ',A)"
    character(len=*), parameter :: fmtdatetime0 = &
      &"(4x,'SIMULATION STARTING DATE AND TIME IS ',A)"
    !
    ! -- initialize time unit to undefined
    itmuni = 0
    !
    ! -- source options from input context
    call mem_set_value(itmuni, 'TIME_UNITS', input_mempath, time_units, &
                       found%time_units)
    call mem_set_value(datetime0, 'START_DATE_TIME', input_mempath, &
                       found%start_date_time)
    call mem_set_value(backward, 'BACKWARD', input_mempath, found%backward)
    !
    if (found%time_units) then
      if (itmuni == 0) then
        call store_error('Unrecognized input value for TIME_UNITS option.')
        call store_error_filename(input_fname)
      else
        !
        ! -- adjust to 0-based indexing for itmuni
        itmuni = itmuni - 1
      end if
    end if
    !
    ! -- enforce 0 or 1 ATS6_FILENAME entries in option block; ATS input
    !    is loaded to its own input context
    if (filein_fname(fname, 'ATS6_FILENAME', input_mempath, &
                     input_fname)) then
      inats = 1
    end if
    !
    ! -- adaptive time steps can't be run in reverse
    if (backward .and. inats > 0) then
      call store_error('BACKWARD cannot be used with adaptive time steps (ATS).')
      call store_error_filename(input_fname)
    end if
    !
    ! -- log values to list file
    write (iout, '(1x,a)') 'PROCESSING TDIS OPTIONS'
    !
    if (found%time_units) then
      select case (itmuni)
      case (0)
        write (iout, fmtitmuni) 'UNDEFINED'
      case (1)
        write (iout, fmtitmuni) 'SECONDS'
      case (2)
        write (iout, fmtitmuni) 'MINUTES'
      case (3)
        write (iout, fmtitmuni) 'HOURS'
      case (4)
        write (iout, fmtitmuni) 'DAYS'
      case (5)
        write (iout, fmtitmuni) 'YEARS'
      case default
      end select
    else
      write (iout, fmtitmuni) 'UNDEFINED'
    end if
    !
    if (found%start_date_time) then
      write (iout, fmtdatetime0) datetime0
    end if
    !
    if (backward) then
      write (iout, '(4x,a)') 'SIMULATION WILL RUN BACKWARD IN TIME'
    end if
    !
    write (iout, '(1x,a)') 'END OF TDIS OPTIONS'
  end subroutine tdis_source_options

  !> @brief Allocate tdis scalars
  !<
  subroutine tdis_allocate_scalars()
    ! -- modules
    use MemoryManagerModule, only: mem_allocate
    use ConstantsModule, only: DZERO
    !
    ! -- memory manager variables
    call mem_allocate(nper, 'NPER', 'TDIS')
    call mem_allocate(itmuni, 'ITMUNI', 'TDIS')
    call mem_allocate(kper, 'KPER', 'TDIS')
    call mem_allocate(kstp, 'KSTP', 'TDIS')
    call mem_allocate(inats, 'INATS', 'TDIS')
    call mem_allocate(backward, 'BACKWARD', 'TDIS')
    call mem_allocate(readnewdata, 'READNEWDATA', 'TDIS')
    call mem_allocate(endofperiod, 'ENDOFPERIOD', 'TDIS')
    call mem_allocate(endofsimulation, 'ENDOFSIMULATION', 'TDIS')
    call mem_allocate(delt, 'DELT', 'TDIS')
    call mem_allocate(pertim, 'PERTIM', 'TDIS')
    call mem_allocate(topertim, 'TOPERTIM', 'TDIS')
    call mem_allocate(totim, 'TOTIM', 'TDIS')
    call mem_allocate(totimc, 'TOTIMC', 'TDIS')
    call mem_allocate(deltsav, 'DELTSAV', 'TDIS')
    call mem_allocate(totimsav, 'TOTIMSAV', 'TDIS')
    call mem_allocate(pertimsav, 'PERTIMSAV', 'TDIS')
    call mem_allocate(totalsimtime, 'TOTALSIMTIME', 'TDIS')
    !
    ! -- strings
    allocate (datetime0)
    allocate (input_mempath)
    allocate (input_fname)
    !
    ! -- Initialize variables
    nper = 0
    itmuni = 0
    kper = 0
    kstp = 0
    inats = 0
    backward = .false.
    readnewdata = .true.
    endofperiod = .true.
    endofsimulation = .false.
    delt = DZERO
    pertim = DZERO
    topertim = DZERO
    totim = DZERO
    totimc = DZERO
    deltsav = DZERO
    totimsav = DZERO
    pertimsav = DZERO
    totalsimtime = DZERO
    datetime0 = ''
  end subroutine tdis_allocate_scalars

  !> @brief Allocate tdis arrays
  !<
  subroutine tdis_allocate_arrays()
    ! -- modules
    use MemoryManagerModule, only: mem_allocate
    !
    call mem_allocate(perlen, nper, 'PERLEN', 'TDIS')
    call mem_allocate(nstp, nper, 'NSTP', 'TDIS')
    call mem_allocate(tsmult, nper, 'TSMULT', 'TDIS')
  end subroutine tdis_allocate_arrays

  !> @brief Source dimension NPER
  !<
  subroutine tdis_source_dimensions()
    ! -- modules
    use ConstantsModule, only: LINELENGTH
    use MemoryManagerExtModule, only: mem_set_value
    use SourceCommonModule, only: filein_fname
    use SimTdisInputModule, only: SimTdisParamFoundType
    ! -- local
    type(SimTdisParamFoundType) :: found
    ! -- formats
    character(len=*), parameter :: fmtnper = &
                                   "(1X,I4,' STRESS PERIOD(S) IN SIMULATION')"
    !
    ! -- source dimensions from input context
    call mem_set_value(nper, 'NPER', input_mempath, found%nper)
    !
    ! -- log values to list file
    write (iout, '(1x,a)') 'PROCESSING TDIS DIMENSIONS'
    !
    if (found%nper) then
      write (iout, fmtnper) nper
    end if
    !
    write (iout, '(1x,a)') 'END OF TDIS DIMENSIONS'
  end subroutine tdis_source_dimensions

  !> @brief Source timing information
  !<
  subroutine tdis_source_timing()
    ! -- modules
    use ConstantsModule, only: LINELENGTH, DZERO
    use SimModule, only: store_error_filename, count_errors
    use MemoryManagerExtModule, only: mem_set_value
    use SourceCommonModule, only: filein_fname
    use SimTdisInputModule, only: SimTdisParamFoundType
    ! -- local
    type(SimTdisParamFoundType) :: found
    integer(I4B) :: n
    ! -- formats
    character(len=*), parameter :: fmtheader = &
      "(1X,//1X,'STRESS PERIOD     LENGTH       TIME STEPS', &
       &'     MULTIPLIER FOR DELT',/1X,76('-'))"
    character(len=*), parameter :: fmtrow = &
                                   "(1X,I8,1PG21.7,I7,0PF25.3)"
    !
    ! -- source perioddata from input context
    call mem_set_value(perlen, 'PERLEN', input_mempath, found%perlen)
    call mem_set_value(nstp, 'NSTP', input_mempath, found%nstp)
    call mem_set_value(tsmult, 'TSMULT', input_mempath, found%tsmult)
    !
    ! -- Check timing information
    call check_tdis_timing(nper, perlen, nstp, tsmult)
    !
    ! -- Check for errors
    if (count_errors() > 0) then
      call store_error_filename(input_fname)
    end if
    !
    ! -- log timing
    write (iout, '(1x,a)') 'PROCESSING TDIS PERIODDATA'
    write (iout, fmtheader)
    !
    do n = 1, size(perlen)
      write (iout, fmtrow) n, perlen(n), nstp(n), tsmult(n)
      totalsimtime = totalsimtime + perlen(n)
    end do
    !
    write (iout, '(1x,a)') 'END OF TDIS PERIODDATA'
    !
    if (backward) call reverse_timing()
  end subroutine tdis_source_timing

  !> @brief Reverse the order of the stress periods and their time steps
  !!
  !! The reciprocal of a period's time step multiplier gives the same time
  !! steps in reverse order.
  !<
  subroutine reverse_timing()
    ! -- modules
    use ConstantsModule, only: DONE
    !
    perlen = perlen(nper:1:-1)
    nstp = nstp(nper:1:-1)
    tsmult = DONE / tsmult(nper:1:-1)
  end subroutine reverse_timing

  !> @brief Check the tdis timing information
  !!
  !! Check every stress period and store an error for each invalid one. The
  !! caller checks the error count afterward so the StoreErrorUnit routine can
  !! be called to assign the correct file name. Time step lengths are only
  !! checked for periods that pass the other checks and are not zero length.
  !<
  subroutine check_tdis_timing(nper, perlen, nstp, tsmult)
    ! -- modules
    use ConstantsModule, only: LINELENGTH, DZERO, DONE
    use SimModule, only: store_error
    ! -- dummy
    integer(I4B), intent(in) :: nper
    real(DP), dimension(:), contiguous, intent(in) :: perlen
    integer(I4B), dimension(:), contiguous, intent(in) :: nstp
    real(DP), dimension(:), contiguous, intent(in) :: tsmult
    ! -- local
    integer(I4B) :: kper, kstp
    real(DP) :: tstart, tend, dt
    logical(LGP) :: valid
    character(len=LINELENGTH) :: errmsg
    ! -- formats
    character(len=*), parameter :: fmtpwarn = &
      "(1X,/1X,'PERLEN is zero for stress period ', I0, &
      &'. PERLEN must not be zero for transient periods.')"
    character(len=*), parameter :: fmtsperror = &
      &"(A,' for stress period ', I0)"
    character(len=*), parameter :: fmtdterror = &
      "('Time step length of ', G0, ' is too small in period ', I0, &
      &' and time step ', I0)"
    !
    ! -- Initialize
    tstart = DZERO
    !
    ! -- Go through and check each stress period
    do kper = 1, nper
      valid = .true.
      !
      ! -- Error if nstp less than or equal to zero
      if (nstp(kper) <= 0) then
        write (errmsg, fmtsperror) 'Number of time steps less than one ', kper
        call store_error(errmsg)
        valid = .false.
      end if
      !
      ! -- Error if tsmult is less than zero
      if (tsmult(kper) <= DZERO) then
        write (errmsg, fmtsperror) 'TSMULT must be greater than 0.0 ', kper
        call store_error(errmsg)
        valid = .false.
      end if
      !
      ! -- Error if negative period length
      if (perlen(kper) < DZERO) then
        write (errmsg, fmtsperror) 'PERLEN cannot be less than 0.0 ', kper
        call store_error(errmsg)
        valid = .false.
      end if
      !
      ! -- Skip the time step checks for an invalid period
      if (.not. valid) cycle
      !
      ! -- Warn if perlen is zero, and skip the time step checks
      if (perlen(kper) == DZERO) then
        write (iout, fmtpwarn) kper
        cycle
      end if
      !
      ! -- Go through all time step lengths and make sure they are valid
      do kstp = 1, nstp(kper)
        if (kstp == 1) then
          dt = perlen(kper) / float(nstp(kper))
          if (tsmult(kper) /= DONE) &
            dt = perlen(kper) * (DONE - tsmult(kper)) / &
                 (DONE - tsmult(kper)**nstp(kper))
        else
          dt = dt * tsmult(kper)
        end if
        tend = tstart + dt
        !
        ! -- Error condition if tstart == tend
        if (tstart == tend) then
          write (errmsg, fmtdterror) dt, kper, kstp
          call store_error(errmsg)
          exit
        end if
      end do
      !
      ! -- reset tstart = tend
      tstart = tend
      !
    end do
  end subroutine check_tdis_timing

end module TdisModule

