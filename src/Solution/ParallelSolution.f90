module ParallelSolutionModule
  use KindModule, only: DP, LGP, I4B
  use ConstantsModule, only: LENPAKLOC, DONE, DZERO
  use ProfilerModule
  use NumericalSolutionModule, only: NumericalSolutionType, idvscale_flag
  use mpi
  use MpiWorldModule
  implicit none
  private

  public :: ParallelSolutionType

  type, extends(NumericalSolutionType) :: ParallelSolutionType
    integer(I4B) :: tmr_convergence = -1 !< timer for convergence check
    integer(I4B) :: tmr_pkg_cnvg = -1 !< timer for package convergence check
    integer(I4B) :: tmr_sync_nur = -1 !< timer for NUR synchronization
    integer(I4B) :: tmr_nur_cnvg = -1 !< timer for NUR convergence check
    integer(I4B) :: tmr_calcptc = -1 !< timer for PTC calculation
    integer(I4B) :: tmr_underrelax = -1 !< timer for underrelaxation
    integer(I4B) :: tmr_backtracking = -1 !< timer for backtracking
  contains
    ! override
    procedure :: sln_has_converged => par_has_converged
    procedure :: sln_package_convergence => par_package_convergence
    procedure :: sln_sync_newtonur_flag => par_sync_newtonur_flag
    procedure :: sln_nur_has_converged => par_nur_has_converged
    procedure :: sln_calc_ptc => par_calc_ptc
    procedure :: sln_underrelax => par_underrelax
    procedure :: sln_backtracking_xupdate => par_backtracking_xupdate
    procedure :: sln_maxval => par_maxval
    procedure :: sln_get_idvscale => par_get_idvscale
    procedure :: sln_sum_columns => par_sum_columns
    procedure :: sln_merge_isolated => par_merge_isolated
    procedure :: sln_has_gwf => par_has_gwf

  end type ParallelSolutionType

contains

  !> @brief Return true if any process has a GWF model in the solution
  !!
  !! A process can hold none of the solution's models, so the result is
  !! reduced over all processes to keep the collective calls that follow
  !! the same on each.
  !<
  function par_has_gwf(this) result(has_gwf)
    class(ParallelSolutionType) :: this !< parallel solution
    logical(LGP) :: has_gwf !< True, when any process has a GWF model
    ! local
    logical :: has_gwf_local, has_gwf_global
    integer :: ierr
    type(MpiWorldType), pointer :: mpi_world

    mpi_world => get_mpi_world()

    has_gwf_local = this%NumericalSolutionType%sln_has_gwf()
    call MPI_Allreduce(has_gwf_local, has_gwf_global, 1, MPI_LOGICAL, &
                       MPI_LOR, mpi_world%comm, ierr)
    call CHECK_MPI(ierr)
    has_gwf = has_gwf_global

  end function par_has_gwf

  !> @brief Check global convergence. The local maximum dependent
  !! variable change is reduced over MPI with all other processes
  !< that are running this parallel numerical solution.
  function par_has_converged(this, max_dvc) result(has_converged)
    class(ParallelSolutionType) :: this !< parallel solution
    real(DP) :: max_dvc !< the LOCAL maximum dependent variable change
    logical(LGP) :: has_converged !< True, when GLOBALLY converged
    ! local
    real(DP) :: global_max_dvc
    real(DP) :: abs_max_dvc
    integer :: ierr
    type(MpiWorldType), pointer :: mpi_world

    call g_prof%start("Parallel Solution (cnvg check)", this%tmr_convergence)

    mpi_world => get_mpi_world()

    has_converged = .false.
    abs_max_dvc = abs(max_dvc)
    call MPI_Allreduce(abs_max_dvc, global_max_dvc, 1, MPI_DOUBLE_PRECISION, &
                       MPI_MAX, mpi_world%comm, ierr)
    call CHECK_MPI(ierr)
    if (global_max_dvc <= this%dvclose) then
      has_converged = .true.
    end if

    call g_prof%stop(this%tmr_convergence)

  end function par_has_converged

  function par_package_convergence(this, dpak, cpakout, iend) &
    result(icnvg_global)
    class(ParallelSolutionType) :: this !< parallel solution instance
    real(DP), intent(in) :: dpak !< Newton Under-relaxation flag
    character(len=LENPAKLOC), intent(in) :: cpakout
    integer(I4B), intent(in) :: iend
    ! local
    integer(I4B) :: icnvg_global
    integer(I4B) :: icnvg_local
    integer :: ierr
    type(MpiWorldType), pointer :: mpi_world

    call g_prof%start("Parallel Solution (package cnvg)", this%tmr_pkg_cnvg)

    mpi_world => get_mpi_world()

    icnvg_local = &
      this%NumericalSolutionType%sln_package_convergence(dpak, cpakout, iend)

    call MPI_Allreduce(icnvg_local, icnvg_global, 1, MPI_INTEGER, &
                       MPI_MIN, mpi_world%comm, ierr)
    call CHECK_MPI(ierr)

    call g_prof%stop(this%tmr_pkg_cnvg)

  end function par_package_convergence

  function par_sync_newtonur_flag(this, inewtonur) result(ivalue)
    class(ParallelSolutionType) :: this !< parallel solution instance
    integer(I4B), intent(in) :: inewtonur !< local Newton Under-relaxation flag
    ! local
    integer(I4B) :: ivalue !< Maximum of all local values (1 = under-relaxation applied)
    integer :: ierr
    type(MpiWorldType), pointer :: mpi_world

    call g_prof%start("Parallel Solution (NUR)", this%tmr_sync_nur)

    mpi_world => get_mpi_world()
    call MPI_Allreduce(inewtonur, ivalue, 1, MPI_INTEGER, &
                       MPI_MAX, mpi_world%comm, ierr)
    call CHECK_MPI(ierr)

    call g_prof%stop(this%tmr_sync_nur)

  end function par_sync_newtonur_flag

  function par_nur_has_converged(this, dxold_max, hncg) &
    result(has_converged)
    class(ParallelSolutionType) :: this !< parallel solution instance
    real(DP), intent(in) :: dxold_max !< the maximum dependent variable change for cells not adjusted by NUR
    real(DP), intent(in) :: hncg !< largest dep. var. change at end of Picard iter.
    logical(LGP) :: has_converged !< True, when converged
    ! local
    integer(I4B) :: icnvg_local
    integer(I4B) :: icnvg_global
    integer :: ierr
    type(MpiWorldType), pointer :: mpi_world

    call g_prof%start("Parallel Solution (NUR cnvg)", this%tmr_nur_cnvg)

    mpi_world => get_mpi_world()

    has_converged = .false.
    icnvg_local = 0
    if (this%NumericalSolutionType%sln_nur_has_converged( &
        dxold_max, hncg)) then
      icnvg_local = 1
    end if

    call MPI_Allreduce(icnvg_local, icnvg_global, 1, MPI_INTEGER, &
                       MPI_MIN, mpi_world%comm, ierr)
    call CHECK_MPI(ierr)
    if (icnvg_global == 1) has_converged = .true.

    call g_prof%stop(this%tmr_nur_cnvg)

  end function par_nur_has_converged

  !> @brief Calculate pseudo-transient continuation factor
  !< for the parallel case
  subroutine par_calc_ptc(this, iptc, ptcf)
    class(ParallelSolutionType) :: this !< parallel solution
    integer(I4B) :: iptc !< PTC (1) or not (0)
    real(DP) :: ptcf !< the (global) PTC factor calculated
    ! local
    integer(I4B) :: iptc_loc
    real(DP) :: ptcf_loc, ptcf_glo_max
    integer :: ierr
    type(MpiWorldType), pointer :: mpi_world

    call g_prof%start("Parallel Solution (PTC calc)", this%tmr_calcptc)

    mpi_world => get_mpi_world()
    call this%NumericalSolutionType%sln_calc_ptc(iptc_loc, ptcf_loc)
    if (iptc_loc == 0) ptcf_loc = DZERO

    ! now reduce
    call MPI_Allreduce(ptcf_loc, ptcf_glo_max, 1, MPI_DOUBLE_PRECISION, &
                       MPI_MAX, mpi_world%comm, ierr)
    call CHECK_MPI(ierr)

    iptc = 0
    ptcf = DZERO
    if (ptcf_glo_max > DZERO) then
      iptc = 1
      ptcf = ptcf_glo_max
    end if

    call g_prof%stop(this%tmr_calcptc)

  end subroutine par_calc_ptc

  !> @brief apply under-relaxation in sync over all processes
  !<
  subroutine par_underrelax(this, kiter, bigch, neq, active, x, xtemp)
    class(ParallelSolutionType) :: this !< parallel instance
    integer(I4B), intent(in) :: kiter !< Picard iteration number
    real(DP), intent(in) :: bigch !< maximum dependent-variable change
    integer(I4B), intent(in) :: neq !< number of equations
    integer(I4B), dimension(neq), intent(in) :: active !< active cell flag (1)
    real(DP), dimension(neq), intent(inout) :: x !< current dependent-variable
    real(DP), dimension(neq), intent(in) :: xtemp !< previous dependent-variable
    ! local
    real(DP) :: dvc_global_max, dvc_global_min
    integer :: ierr
    type(MpiWorldType), pointer :: mpi_world

    call g_prof%start("Parallel Solution (underrelax)", this%tmr_underrelax)

    mpi_world => get_mpi_world()

    ! first reduce largest change over all processes
    call MPI_Allreduce(bigch, dvc_global_max, 1, MPI_DOUBLE_PRECISION, &
                       MPI_MAX, mpi_world%comm, ierr)
    call CHECK_MPI(ierr)
    call MPI_Allreduce(bigch, dvc_global_min, 1, MPI_DOUBLE_PRECISION, &
                       MPI_MIN, mpi_world%comm, ierr)
    call CHECK_MPI(ierr)

    if (abs(dvc_global_min) > abs(dvc_global_max)) then
      dvc_global_max = dvc_global_min
    end if

    ! call local underrelax routine
    call this%NumericalSolutionType%sln_underrelax(kiter, dvc_global_max, &
                                                   neq, active, x, xtemp)

    call g_prof%stop(this%tmr_underrelax)

  end subroutine par_underrelax

  !> @brief synchronize backtracking flag over processes
  !<
  subroutine par_backtracking_xupdate(this, bt_flag)
    ! -- dummy variables
    class(ParallelSolutionType), intent(inout) :: this !< ParallelSolutionType instance
    integer(I4B), intent(inout) :: bt_flag !< global backtracking flag (1) backtracking performed (0) backtracking not performed
    ! -- local variables
    integer(I4B) :: btflag_local
    type(MpiWorldType), pointer :: mpi_world
    integer :: ierr

    call g_prof%start("Parallel Solution (backtrack)", this%tmr_backtracking)

    mpi_world => get_mpi_world()

    ! get local bt flag
    btflag_local = this%NumericalSolutionType%get_backtracking_flag()

    ! reduce into global decision (if any, then all)
    call MPI_Allreduce(btflag_local, bt_flag, 1, MPI_INTEGER, &
                       MPI_MAX, mpi_world%comm, ierr)
    call CHECK_MPI(ierr)

    ! perform backtracking if ...
    if (bt_flag > 0) then
      call this%NumericalSolutionType%apply_backtracking()
    end if

    call g_prof%stop(this%tmr_backtracking)

  end subroutine par_backtracking_xupdate

  !> @brief Get the dependent variable scaling flag over all processes
  !!
  !! Sum the number of models that scale and the number of models over all
  !! processes, so models on different processes must agree.
  !<
  function par_get_idvscale(this) result(idv_scale_global)
    ! -- dummy variables
    class(ParallelSolutionType) :: this !< ParallelSolutionType instance
    integer(I4B) :: idv_scale_global !< global flag (1) all scale (0) none scale (-1) error
    ! -- local variables
    integer(I4B), dimension(2) :: counts_local
    integer(I4B), dimension(2) :: counts_global
    type(MpiWorldType), pointer :: mpi_world
    integer :: ierr

    mpi_world => get_mpi_world()

    ! count local models that scale and local models
    call this%sln_count_idvscale(counts_local(1), counts_local(2))

    ! sum the counts over all processes
    call MPI_Allreduce(counts_local, counts_global, 2, MPI_INTEGER, &
                       MPI_SUM, mpi_world%comm, ierr)
    call CHECK_MPI(ierr)

    idv_scale_global = idvscale_flag(counts_global(1), counts_global(2))

  end function par_get_idvscale

  !> @brief synchronize maxval over processes
  !<
  subroutine par_maxval(this, nsize, v, vmax)
    ! -- dummy variables
    class(ParallelSolutionType) :: this !< ParallelSolutionType instance
    integer(I4B), intent(in) :: nsize !< length of vector
    real(DP), dimension(nsize), intent(in) :: v !< input vector
    real(DP), intent(inout) :: vmax !< maximum value
    ! -- local variables
    real(DP) :: vmax_local
    real(DP) :: vmin_global
    type(MpiWorldType), pointer :: mpi_world
    integer :: ierr

    mpi_world => get_mpi_world()

    ! determine local vmax
    call this%NumericalSolutionType%sln_maxval(nsize, v, vmax_local)

    ! reduce into global decision (if any, then all)
    call MPI_Allreduce(vmax_local, vmax, 1, MPI_DOUBLE_PRECISION, &
                       MPI_MAX, mpi_world%comm, ierr)
    call CHECK_MPI(ierr)

    call MPI_Allreduce(vmax_local, vmin_global, 1, MPI_DOUBLE_PRECISION, &
                       MPI_MIN, mpi_world%comm, ierr)
    call CHECK_MPI(ierr)

    if (abs(vmin_global) > abs(vmax)) then
      vmax = vmin_global
    end if

  end subroutine par_maxval

  !> @brief Add the terms of rows on other processes to the column sums
  !!
  !! Every process gathers the off-process terms of all processes and adds
  !! those in its own columns.
  !<
  subroutine par_sum_columns(this, nrow, roff, nlink, lrow, lval, colsum, &
                             colmax)
    ! -- modules
    use IsolatedCellsModule, only: add_remote_terms
    ! -- dummy
    class(ParallelSolutionType) :: this !< parallel solution
    integer(I4B), intent(in) :: nrow !< number of local rows
    integer(I4B), intent(in) :: roff !< global number of the row before the first
    integer(I4B), intent(in) :: nlink !< number of links to other processes
    integer(I4B), dimension(nlink), intent(in) :: lrow !< remote row
    real(DP), dimension(nlink), intent(in) :: lval !< term
    real(DP), dimension(nrow), intent(inout) :: colsum !< column sums
    real(DP), dimension(nrow), intent(inout) :: colmax !< largest column terms
    ! -- local
    integer(I4B), dimension(:), allocatable :: lrow_all
    real(DP), dimension(:), allocatable :: lval_all
    integer(I4B) :: nl_all, idum
    !
    call allgather_int(nlink, lrow, nl_all, lrow_all, idum)
    call allgather_dbl(nlink, lval, nl_all, lval_all)
    call add_remote_terms(nrow, roff, nl_all, lrow_all, lval_all, colsum, &
                          colmax)
    deallocate (lrow_all, lval_all)
  end subroutine par_sum_columns

  !> @brief Merge groups of cells that cross processes
  !!
  !! Every process gathers the boundary rows, groups, and links of all
  !! processes and merges them the same way, so no result is sent back.
  !<
  subroutine par_merge_isolated(this, nrow, roff, group_determined, nbrow, &
                                brow, bgid, nlink, lgid, lrow)
    ! -- modules
    use IsolatedCellsModule, only: merge_groups
    ! -- dummy
    class(ParallelSolutionType) :: this !< parallel solution
    integer(I4B), intent(in) :: nrow !< number of local rows
    integer(I4B), intent(in) :: roff !< global number of the row before the first
    integer(I4B), dimension(nrow), intent(inout) :: &
      group_determined !< determined flags of each group
    integer(I4B), intent(in) :: nbrow !< number of boundary rows
    integer(I4B), dimension(nbrow), intent(in) :: brow !< global boundary rows
    integer(I4B), dimension(nbrow), intent(in) :: bgid !< their groups
    integer(I4B), intent(in) :: nlink !< number of links to other processes
    integer(I4B), dimension(nlink), intent(in) :: lgid !< local group
    integer(I4B), dimension(nlink), intent(in) :: lrow !< remote row
    ! -- local
    integer(I4B), dimension(:), allocatable :: mark, gid, bgroup_determined
    integer(I4B), dimension(:), allocatable :: brow_all, bgid_all
    integer(I4B), dimension(:), allocatable :: gid_all, determined_all
    integer(I4B), dimension(:), allocatable :: lgid_all, lrow_all
    integer(I4B) :: i, n, ng, nb_all, ng_all, nl_all, ioff, idum
    !
    ! -- the local groups that have boundary rows, once each
    allocate (mark(nrow))
    do n = 1, nrow
      mark(n) = 0
    end do
    ng = 0
    do i = 1, nbrow
      n = bgid(i) - roff
      if (mark(n) == 0) then
        ng = ng + 1
        mark(n) = ng
      end if
    end do
    allocate (gid(ng), bgroup_determined(ng))
    do i = 1, nbrow
      n = bgid(i) - roff
      gid(mark(n)) = bgid(i)
      bgroup_determined(mark(n)) = group_determined(n)
    end do
    !
    ! -- gather from every process and merge
    call allgather_int(nbrow, brow, nb_all, brow_all, idum)
    call allgather_int(nbrow, bgid, nb_all, bgid_all, idum)
    call allgather_int(ng, gid, ng_all, gid_all, ioff)
    call allgather_int(ng, bgroup_determined, ng_all, determined_all, idum)
    call allgather_int(nlink, lgid, nl_all, lgid_all, idum)
    call allgather_int(nlink, lrow, nl_all, lrow_all, idum)
    call merge_groups(nb_all, brow_all, bgid_all, ng_all, gid_all, &
                      determined_all, nl_all, lgid_all, lrow_all)
    !
    ! -- update the local groups from their place in the gathered list
    do i = 1, ng
      group_determined(gid(i) - roff) = determined_all(ioff + i)
    end do
    !
    deallocate (mark, gid, bgroup_determined, brow_all, bgid_all, gid_all, &
                determined_all, lgid_all, lrow_all)
  end subroutine par_merge_isolated

  !> @brief Gather integer arrays of any length from every process
  !<
  subroutine allgather_int(n, vals, nall, vals_all, ioff)
    integer(I4B), intent(in) :: n !< number of local values
    integer(I4B), dimension(n), intent(in) :: vals !< local values
    integer(I4B), intent(out) :: nall !< number of values from all processes
    integer(I4B), dimension(:), allocatable, intent(out) :: vals_all !< all values
    integer(I4B), intent(out) :: ioff !< position before this process's values
    ! -- local
    type(MpiWorldType), pointer :: mpi_world
    integer(I4B), dimension(:), allocatable :: cnt, dsp
    integer(I4B) :: ip, nproc
    integer :: ierr

    mpi_world => get_mpi_world()
    nproc = mpi_world%world_size
    allocate (cnt(nproc), dsp(nproc))
    call MPI_Allgather(n, 1, MPI_INTEGER, cnt, 1, MPI_INTEGER, &
                       mpi_world%comm, ierr)
    call CHECK_MPI(ierr)
    dsp(1) = 0
    do ip = 2, nproc
      dsp(ip) = dsp(ip - 1) + cnt(ip - 1)
    end do
    nall = dsp(nproc) + cnt(nproc)
    ioff = dsp(mpi_world%mpi_rank + 1)
    allocate (vals_all(max(1, nall)))
    call MPI_Allgatherv(vals, n, MPI_INTEGER, vals_all, cnt, dsp, &
                        MPI_INTEGER, mpi_world%comm, ierr)
    call CHECK_MPI(ierr)
    deallocate (cnt, dsp)
  end subroutine allgather_int

  !> @brief Gather real arrays of any length from every process
  !<
  subroutine allgather_dbl(n, vals, nall, vals_all)
    integer(I4B), intent(in) :: n !< number of local values
    real(DP), dimension(n), intent(in) :: vals !< local values
    integer(I4B), intent(out) :: nall !< number of values from all processes
    real(DP), dimension(:), allocatable, intent(out) :: vals_all !< all values
    ! -- local
    type(MpiWorldType), pointer :: mpi_world
    integer(I4B), dimension(:), allocatable :: cnt, dsp
    integer(I4B) :: ip, nproc
    integer :: ierr

    mpi_world => get_mpi_world()
    nproc = mpi_world%world_size
    allocate (cnt(nproc), dsp(nproc))
    call MPI_Allgather(n, 1, MPI_INTEGER, cnt, 1, MPI_INTEGER, &
                       mpi_world%comm, ierr)
    call CHECK_MPI(ierr)
    dsp(1) = 0
    do ip = 2, nproc
      dsp(ip) = dsp(ip - 1) + cnt(ip - 1)
    end do
    nall = dsp(nproc) + cnt(nproc)
    allocate (vals_all(max(1, nall)))
    call MPI_Allgatherv(vals, n, MPI_DOUBLE_PRECISION, vals_all, cnt, dsp, &
                        MPI_DOUBLE_PRECISION, mpi_world%comm, ierr)
    call CHECK_MPI(ierr)
    deallocate (cnt, dsp)
  end subroutine allgather_dbl

end module ParallelSolutionModule
