module TestImsLinear
  use KindModule, only: I4B, DP
  use ConstantsModule, only: DZERO, DONE
  use testdrive, only: check, error_type, new_unittest, test_failed, &
                       to_string, unittest_type
  use ConvergenceSummaryModule, only: ConvergenceSummaryType
  use ImsLinearSettingsModule, only: IPC_ILU0, IPC_MILU0, LINACC_CG, &
                                     LINACC_BICGSTAB, SCALING_DIAGONAL, &
                                     SCALING_L2NORM, ORDER_NONE, ORDER_RCM, &
                                     CNVG_INF_NORM, INNER_NOT_CONVERGED
  use IMSLinearBaseModule, only: ims_base_cg, ims_base_bcgs, &
                                 ims_base_scale, ims_base_cnvg_scale, &
                                 ims_base_pccrs, ims_base_pcilu0, &
                                 ims_base_residual, ims_base_calc_order, &
                                 ims_base_pcu, ims_base_ilu0a, &
                                 PCFLAG_OK, PCFLAG_BADPIVOT
  implicit none
  private
  public :: collect_imslinear

  interface
    subroutine ilut(n, a, ja, ia, lfil, droptol, alu, jlu, ju, iwk, w, jw, &
                    ierr, relax, izero, delta)
      integer(kind=4) :: n
      real(kind=8) :: a(*), alu(*), w(n + 1), droptol
      integer(kind=4) :: ja(*), ia(n + 1), jlu(*), ju(n), jw(2 * n), lfil, &
                         iwk, ierr
      real(kind=8) :: relax
      integer(kind=4) :: izero
      real(kind=8) :: delta
    end subroutine ilut
    subroutine lusol(n, y, x, alu, jlu, ju)
      integer(kind=4) :: n
      real(kind=8) :: x(n), y(n), alu(*)
      integer(kind=4) :: jlu(*), ju(*)
    end subroutine lusol
  end interface

  ! 4 by 4 five-point grid
  integer(I4B), parameter :: NC = 4
  integer(I4B), parameter :: NEQ = NC * NC
  integer(I4B), parameter :: NJA = NEQ + 4 * NC * (NC - 1)
  real(DP), parameter :: RTOL = 1.0d-8

contains

  subroutine collect_imslinear(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)
    testsuite = [ &
                new_unittest("cnvg_scale_reorder", test_cnvg_scale_reorder), &
                new_unittest("cg_diagonal", test_cg_diagonal), &
                new_unittest("cg_l2norm", test_cg_l2norm), &
                new_unittest("bcgs_diagonal", test_bcgs_diagonal), &
                new_unittest("bcgs_l2norm", test_bcgs_l2norm), &
                new_unittest("cg_diagonal_rcm", test_cg_diagonal_rcm), &
                new_unittest("bcgs_l2norm_rcm", test_bcgs_l2norm_rcm), &
                new_unittest("pcilu0_bad_pivot", test_pcilu0_bad_pivot), &
                new_unittest("pcu_bad_pivot", test_pcu_bad_pivot), &
                new_unittest("pcu_milu0_wetting_front", &
                             test_pcu_milu0_wetting_front), &
                new_unittest("lusol_apply_exact", test_lusol_apply_exact), &
                new_unittest("lusol_bit_identical", test_lusol_bit_identical), &
                new_unittest("ilu0_apply_exact", test_ilu0_apply_exact), &
                new_unittest("ilu0_apply_inverse", test_ilu0_apply_inverse) &
                ]
  end subroutine collect_imslinear

  !> @brief Build a grid with conductances from 1e3 to 1e5, diagonal first
  !<
  subroutine setup_grid(ia, ja, a, b)
    integer(I4B), dimension(NEQ + 1), intent(out) :: ia
    integer(I4B), dimension(NJA), intent(out) :: ja
    real(DP), dimension(NJA), intent(out) :: a
    real(DP), dimension(NEQ), intent(out) :: b
    integer(I4B) :: i, j, n, m, k, idiag
    real(DP) :: c

    k = 0
    do n = 1, NEQ
      i = (n - 1) / NC + 1
      j = n - (i - 1) * NC
      k = k + 1
      ia(n) = k
      idiag = k
      ja(k) = n
      a(k) = DONE
      do m = 1, NEQ
        if (m == n) cycle
        if (.not. ((abs(m - n) == NC) .or. &
                   (abs(m - n) == 1 .and. (m - 1) / NC == (n - 1) / NC))) &
          cycle
        c = 10.0d0**(3.0d0 + 2.0d0 * modulo(3 * min(m, n) + max(m, n), 7) &
                     / 6.0d0)
        k = k + 1
        ja(k) = m
        a(k) = -c
        a(idiag) = a(idiag) + c
      end do
      b(n) = 1.0d3 * real(n, DP)
    end do
    ia(NEQ + 1) = k + 1
  end subroutine setup_grid

  !> @brief Return the largest absolute value of a vector
  !<
  function absmax(v) result(vmax)
    real(DP), dimension(:), intent(in) :: v
    real(DP) :: vmax
    integer(I4B) :: n

    vmax = DZERO
    do n = 1, size(v)
      vmax = max(vmax, abs(v(n)))
    end do
  end function absmax

  !> @brief Run one inner iteration and compare the reported head change
  !! and residual with model unit values from the unscaled system
  !<
  subroutine check_one_iteration(error, ilinmeth, iscl, iord)
    type(error_type), allocatable, intent(out) :: error
    integer(I4B), intent(in) :: ilinmeth
    integer(I4B), intent(in) :: iscl
    integer(I4B), intent(in) :: iord
    integer(I4B), dimension(NEQ + 1) :: ia, iao, iapc
    integer(I4B), dimension(NJA) :: ja, jao, japc
    integer(I4B), dimension(NEQ) :: iw, lorder, iorder, idum
    integer(I4B), dimension(1) :: jlu
    integer(I4B), dimension(2) :: convmodstart
    integer(I4B), dimension(:), pointer :: bounds
    real(DP), dimension(NJA) :: a, a0, ao, apc
    real(DP), dimension(NEQ) :: b, b0, x, d, p, q, z, t, v, dhat, phat, qhat
    real(DP), dimension(NEQ) :: w, dscale, dscale2, rscale, hscale
    real(DP), dimension(NEQ) :: x0, xm, dx, r
    character(len=31), dimension(1) :: caccel
    type(ConvergenceSummaryType), pointer :: summary
    integer(I4B) :: n, icnvg, innerit, ipcflag, nmoved
    real(DP) :: l2norm0, dvexp, rexp

    call setup_grid(ia, ja, a0, b0)
    do n = 1, NJA
      a(n) = a0(n)
    end do
    do n = 1, NEQ
      b(n) = b0(n)
      x(n) = DZERO
    end do

    ! scale and reorder as imslinear_ap does, then set the factors and the
    ! preconditioner
    call ims_base_scale(0, iscl, NEQ, NJA, ia, ja, a, x, b, dscale, dscale2)
    do n = 1, NEQ
      x0(n) = x(n) * dscale2(n)
    end do
    if (iord /= ORDER_NONE) then
      call ims_base_calc_order(iord, NEQ, NJA, ia, ja, lorder, iorder)
      nmoved = 0
      do n = 1, NEQ
        if (lorder(n) /= n) nmoved = nmoved + 1
      end do
      call check(error, nmoved > 0, 'reordering is the identity')
      if (allocated(error)) return
      call dperm(NEQ, a, ja, ia, ao, jao, iao, lorder, idum, 1)
      call dvperm(NEQ, x, lorder)
      call dvperm(NEQ, b, lorder)
    else
      do n = 1, NEQ + 1
        iao(n) = ia(n)
      end do
      do n = 1, NJA
        jao(n) = ja(n)
        ao(n) = a(n)
      end do
    end if
    call ims_base_cnvg_scale(NEQ, iord, dscale, dscale2, lorder, rscale, &
                             hscale)
    call ims_base_pccrs(NEQ, NJA, iao, jao, iapc, japc)
    ipcflag = PCFLAG_OK
    call ims_base_pcilu0(NJA, NEQ, ao, iao, jao, apc, iapc, japc, iw, w, &
                         DZERO, ipcflag, DZERO)
    call ims_base_residual(NEQ, NJA, x, b, d, ao, iao, jao)
    l2norm0 = DONE

    allocate (summary, bounds(2))
    bounds(1) = 1
    bounds(2) = NEQ
    ! a memory path for each case, since each init allocates new entries
    call summary%init(1, bounds, 'IMSTEST'//to_string(ilinmeth)// &
                      to_string(iscl)//to_string(iord))
    convmodstart(1) = 1
    convmodstart(2) = NEQ + 1
    icnvg = INNER_NOT_CONVERGED
    jlu(1) = 0
    if (ilinmeth == LINACC_CG) then
      call ims_base_cg(icnvg, 1, innerit, NEQ, NJA, NEQ, NJA, IPC_ILU0, &
                       CNVG_INF_NORM, 0, iscl, rscale, hscale, 1.0d-30, &
                       1.0d-30, l2norm0, DONE, iao, jao, ao, iapc, japc, apc, &
                       x, b, d, p, q, z, 1, iw, jlu, 1, 1, convmodstart, &
                       caccel, summary)
    else
      call ims_base_bcgs(icnvg, 1, innerit, NEQ, NJA, NEQ, NJA, IPC_ILU0, &
                         CNVG_INF_NORM, 0, iscl, rscale, hscale, 1.0d-30, &
                         1.0d-30, l2norm0, DONE, iao, jao, ao, iapc, japc, &
                         apc, x, b, d, p, q, t, v, dhat, phat, qhat, 1, iw, &
                         jlu, 1, 1, convmodstart, caccel, summary)
    end if

    ! head change and residual of the unscaled system in model order
    if (iord /= ORDER_NONE) call dvperm(NEQ, x, iorder)
    do n = 1, NEQ
      xm(n) = x(n) * dscale2(n)
      dx(n) = xm(n) - x0(n)
    end do
    call ims_base_residual(NEQ, NJA, xm, b0, r, a0, ia, ja)
    dvexp = absmax(dx)
    rexp = absmax(r)

    call check(error, abs(abs(summary%dvmax(1)) - dvexp) <= RTOL * dvexp, &
               'head change '//to_string(abs(summary%dvmax(1)))// &
               ' expected '//to_string(dvexp))
    if (.not. allocated(error)) &
      call check(error, abs(abs(summary%rmax(1)) - rexp) <= RTOL * rexp, &
                 'residual '//to_string(abs(summary%rmax(1)))// &
                 ' expected '//to_string(rexp))

    call summary%destroy()
    deallocate (summary, bounds)
  end subroutine check_one_iteration

  !> @brief Factors follow the reordering of the system
  !<
  subroutine test_cnvg_scale_reorder(error)
    type(error_type), allocatable, intent(out) :: error
    integer(I4B), parameter :: N4 = 4
    integer(I4B), dimension(N4) :: lorder, lorder0
    real(DP), dimension(N4) :: dscale, dscale2, rscale, hscale, node
    integer(I4B) :: n, k

    lorder0 = [3, 1, 4, 2]
    do n = 1, N4
      lorder(n) = lorder0(n)
      dscale(n) = real(n, DP)
      dscale2(n) = 1.0d1 * real(n, DP)
      node(n) = real(n, DP)
    end do
    call ims_base_cnvg_scale(N4, 1, dscale, dscale2, lorder, rscale, hscale)

    ! the node at each position of the reordered system
    call dvperm(N4, node, lorder)
    do n = 1, N4
      k = nint(node(n))
      call check(error, rscale(n) == DONE / dscale(k), &
                 'rscale at '//to_string(n))
      if (allocated(error)) return
      call check(error, hscale(n) == dscale2(k), 'hscale at '//to_string(n))
      if (allocated(error)) return
      call check(error, lorder(n) == lorder0(n), 'lorder at '//to_string(n))
      if (allocated(error)) return
    end do
  end subroutine test_cnvg_scale_reorder

  subroutine test_cg_diagonal(error)
    type(error_type), allocatable, intent(out) :: error
    call check_one_iteration(error, LINACC_CG, SCALING_DIAGONAL, ORDER_NONE)
  end subroutine test_cg_diagonal

  subroutine test_cg_l2norm(error)
    type(error_type), allocatable, intent(out) :: error
    call check_one_iteration(error, LINACC_CG, SCALING_L2NORM, ORDER_NONE)
  end subroutine test_cg_l2norm

  subroutine test_bcgs_diagonal(error)
    type(error_type), allocatable, intent(out) :: error
    call check_one_iteration(error, LINACC_BICGSTAB, SCALING_DIAGONAL, &
                             ORDER_NONE)
  end subroutine test_bcgs_diagonal

  subroutine test_bcgs_l2norm(error)
    type(error_type), allocatable, intent(out) :: error
    call check_one_iteration(error, LINACC_BICGSTAB, SCALING_L2NORM, &
                             ORDER_NONE)
  end subroutine test_bcgs_l2norm

  subroutine test_cg_diagonal_rcm(error)
    type(error_type), allocatable, intent(out) :: error
    call check_one_iteration(error, LINACC_CG, SCALING_DIAGONAL, ORDER_RCM)
  end subroutine test_cg_diagonal_rcm

  subroutine test_bcgs_l2norm_rcm(error)
    type(error_type), allocatable, intent(out) :: error
    call check_one_iteration(error, LINACC_BICGSTAB, SCALING_L2NORM, ORDER_RCM)
  end subroutine test_bcgs_l2norm_rcm

  !> @brief Build a 3 by 3 matrix whose MILU0 pivot changes sign
  !<
  subroutine setup_bad_pivot(ia, ja, a, iapc, japc)
    integer(I4B), dimension(4), intent(out) :: ia, iapc
    integer(I4B), dimension(7), intent(out) :: ja, japc
    real(DP), dimension(7), intent(out) :: a
    real(DP), parameter :: c = 0.95d0

    ia = [1, 4, 6, 8]
    ja = [1, 2, 3, 2, 1, 3, 1]
    a = [DONE, c, c, DONE, c, DONE, c]
    call ims_base_pccrs(3, 7, ia, ja, iapc, japc)
  end subroutine setup_bad_pivot

  !> @brief A bad pivot is reported to the caller
  !<
  subroutine test_pcilu0_bad_pivot(error)
    type(error_type), allocatable, intent(out) :: error
    integer(I4B), dimension(4) :: ia, iapc
    integer(I4B), dimension(7) :: ja, japc
    integer(I4B), dimension(3) :: iw
    real(DP), dimension(7) :: a, apc
    real(DP), dimension(3) :: w
    integer(I4B) :: ipcflag

    call setup_bad_pivot(ia, ja, a, iapc, japc)
    ipcflag = PCFLAG_OK
    call ims_base_pcilu0(7, 3, a, ia, ja, apc, iapc, japc, iw, w, &
                         0.97d0, ipcflag, DZERO)
    call check(error, ipcflag == PCFLAG_BADPIVOT, 'ipcflag '//to_string(ipcflag))
  end subroutine test_pcilu0_bad_pivot

  !> @brief The retries end with a complete, finite factorization
  !<
  subroutine test_pcu_bad_pivot(error)
    use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
    type(error_type), allocatable, intent(out) :: error
    integer(I4B), dimension(4) :: ia, iapc
    integer(I4B), dimension(7) :: ja, japc
    integer(I4B), dimension(3) :: iw
    integer(I4B), dimension(1) :: jlu, jw
    real(DP), dimension(7) :: a, apc
    real(DP), dimension(3) :: w, r, d
    real(DP), dimension(1) :: wlu
    real(DP), parameter :: SENTINEL = -9.0d30
    integer(I4B) :: iout, n

    call setup_bad_pivot(ia, ja, a, iapc, japc)
    do n = 1, 7
      apc(n) = SENTINEL
    end do
    open (newunit=iout, status='scratch')
    call ims_base_pcu(iout, 7, 3, 3, 7, IPC_MILU0, 0.97d0, a, ia, ja, &
                      apc, iapc, japc, iw, w, 0, DZERO, 1, 1, 1, jlu, jw, wlu)
    close (iout)
    do n = 1, 7
      call check(error, apc(n) /= SENTINEL, &
                 'apc not set at '//to_string(n))
      if (allocated(error)) return
    end do

    do n = 1, 3
      r(n) = DONE
    end do
    call ims_base_ilu0a(7, 3, apc, iapc, japc, r, d)
    do n = 1, 3
      call check(error, ieee_is_finite(d(n)), 'd not finite at '//to_string(n))
      if (allocated(error)) return
    end do
  end subroutine test_pcu_bad_pivot

  !> @brief Build a Newton matrix for a wetting front on a 3 by 3 grid
  !!
  !! A = -dR/dh with unit conductances, upstream relative permeability kr
  !! and storage 1e-3. Cells 1 and 2 are wet (kr = 1, dkr/dh = 1), the
  !! others dry (kr = 0.01, dkr/dh = 0); the head drops by one per cell
  !! away from the wet cells. Every Newton term kr' |dh| is added to the
  !! diagonal of the upstream row and subtracted in the same column of the
  !! downstream row, so all column sums equal the storage and A is an
  !! M-matrix. The rows just ahead of the front have negative row sums.
  !<
  subroutine setup_wetting_front(ia, ja, a, iapc, japc)
    integer(I4B), parameter :: NF = 3
    integer(I4B), dimension(NF*NF + 1), intent(out) :: ia, iapc
    integer(I4B), dimension(5*NF*NF - 4*NF), intent(out) :: ja, japc
    real(DP), dimension(5*NF*NF - 4*NF), intent(out) :: a
    real(DP), dimension(NF*NF) :: h, kr, dkr
    integer(I4B) :: n, m, k, idiag, nup

    h = -real([0, 0, 1, 1, 1, 2, 2, 2, 3], DP)
    kr = 1.0d-2
    kr(1:2) = DONE
    dkr = DZERO
    dkr(1:2) = DONE

    k = 0
    do n = 1, NF * NF
      k = k + 1
      ia(n) = k
      idiag = k
      ja(k) = n
      a(k) = 1.0d-3
      do m = 1, NF * NF
        if (m == n) cycle
        if (.not. ((abs(m - n) == NF) .or. &
                   (abs(m - n) == 1 .and. (m - 1) / NF == (n - 1) / NF))) &
          cycle
        nup = m
        if (h(n) > h(m)) nup = n
        k = k + 1
        ja(k) = m
        a(k) = -kr(nup)
        a(idiag) = a(idiag) + kr(nup)
        if (nup == n) then
          a(idiag) = a(idiag) + dkr(n) * abs(h(n) - h(m))
        else
          a(k) = a(k) - dkr(m) * abs(h(n) - h(m))
        end if
      end do
    end do
    ia(NF * NF + 1) = k + 1
    call ims_base_pccrs(NF * NF, k, ia, ja, iapc, japc)
  end subroutine setup_wetting_front

  !> @brief A relaxed MILU0 factorization that breaks down on a wetting
  !! front is redone as ILU0, which exists for the M-matrix, instead of
  !! modifying the diagonal
  !<
  subroutine test_pcu_milu0_wetting_front(error)
    type(error_type), allocatable, intent(out) :: error
    integer(I4B), parameter :: NF = 9
    integer(I4B), parameter :: NJF = 33
    integer(I4B), dimension(NF + 1) :: ia, iapc
    integer(I4B), dimension(NJF) :: ja, japc
    integer(I4B), dimension(NF) :: iw
    integer(I4B), dimension(1) :: jlu, jw
    real(DP), dimension(NJF) :: a, apc, apc_ilu0
    real(DP), dimension(NF) :: w
    real(DP), dimension(1) :: wlu
    integer(I4B) :: ipcflag, iout, n

    call setup_wetting_front(ia, ja, a, iapc, japc)

    ! the relaxed factorization breaks down, the unmodified one does not
    ipcflag = 0
    call ims_base_pcilu0(NJF, NF, a, ia, ja, apc, iapc, japc, iw, w, &
                         0.97d0, ipcflag, DZERO)
    call check(error, ipcflag == 1, 'MILU0 ipcflag '//to_string(ipcflag))
    if (allocated(error)) return
    ipcflag = 0
    call ims_base_pcilu0(NJF, NF, a, ia, ja, apc_ilu0, iapc, japc, iw, w, &
                         DZERO, ipcflag, DZERO)
    call check(error, ipcflag == 0, 'ILU0 ipcflag '//to_string(ipcflag))
    if (allocated(error)) return

    ! MILU0 through ims_base_pcu gives the ILU0 factors
    open (newunit=iout, status='scratch')
    call ims_base_pcu(iout, NJF, NF, NF, NJF, IPC_MILU0, 0.97d0, a, ia, ja, &
                      apc, iapc, japc, iw, w, 0, DZERO, 1, 1, 1, jlu, jw, wlu)
    close (iout)
    do n = 1, NJF
      call check(error, apc(n) == apc_ilu0(n), &
                 'apc differs from ILU0 at '//to_string(n))
      if (allocated(error)) return
    end do
  end subroutine test_pcu_milu0_wetting_front

  !> @brief ILUT and MILUT factor a tridiagonal matrix exactly, so lusol
  !! returns the solution
  !<
  subroutine test_lusol_apply_exact(error)
    type(error_type), allocatable, intent(out) :: error
    integer(I4B), parameter :: NT = 6
    integer(I4B), parameter :: NNZ = 3 * NT - 2
    integer(I4B), parameter :: IWK = 2 * NNZ + NT + 1
    integer(I4B), dimension(NT + 1) :: ia
    integer(I4B), dimension(NNZ) :: ja
    integer(I4B), dimension(IWK) :: jlu
    integer(I4B), dimension(NT) :: ju
    integer(I4B), dimension(2*NT) :: jw
    real(DP), dimension(NNZ) :: a
    real(DP), dimension(IWK) :: alu
    real(DP), dimension(NT + 1) :: w
    real(DP), dimension(NT) :: xtrue, y, x
    real(DP) :: relax
    integer(I4B) :: i, k, n, ierr, izero

    k = 0
    do n = 1, NT
      ia(n) = k + 1
      if (n > 1) then
        k = k + 1
        ja(k) = n - 1
        a(k) = -1.0d0
      end if
      k = k + 1
      ja(k) = n
      a(k) = 4.0d0
      if (n < NT) then
        k = k + 1
        ja(k) = n + 1
        a(k) = -2.0d0
      end if
      xtrue(n) = real(n, DP)
    end do
    ia(NT + 1) = k + 1
    do n = 1, NT
      y(n) = DZERO
      do i = ia(n), ia(n + 1) - 1
        y(n) = y(n) + a(i) * xtrue(ja(i))
      end do
    end do

    do i = 0, 1
      relax = real(i, DP)
      izero = 0
      call ilut(NT, a, ja, ia, NT, DZERO, alu, jlu, ju, IWK, w, jw, ierr, &
                relax, izero, DZERO)
      call check(error, ierr == 0, 'ierr '//to_string(ierr))
      if (allocated(error)) return
      call lusol(NT, y, x, alu, jlu, ju)
      do n = 1, NT
        call check(error, abs(x(n) - xtrue(n)) <= 1.0d-12 * xtrue(n), &
                   'x wrong at '//to_string(n))
        if (allocated(error)) return
      end do
    end do
  end subroutine test_lusol_apply_exact

  !> @brief lusol gives the same result, to the bit, as the original
  !! sparskit algorithm for an inexact factorization, also in place
  !<
  subroutine test_lusol_bit_identical(error)
    type(error_type), allocatable, intent(out) :: error
    integer(I4B), parameter :: IWK = 1000
    integer(I4B), dimension(NEQ + 1) :: ia
    integer(I4B), dimension(NJA) :: ja
    integer(I4B), dimension(IWK) :: jlu
    integer(I4B), dimension(NEQ) :: ju
    integer(I4B), dimension(2*NEQ) :: jw
    real(DP), dimension(NJA) :: a
    real(DP), dimension(IWK) :: alu
    real(DP), dimension(NEQ + 1) :: w
    real(DP), dimension(NEQ) :: b, y, x, xref
    integer(I4B) :: i, n, ierr, izero

    call setup_grid(ia, ja, a, b)
    ! nonsymmetric off-diagonals; lfil of 3 keeps up to two entries in each
    ! row of U, which counts the diagonal, so fill is dropped
    do n = 1, NEQ
      do i = ia(n) + 1, ia(n + 1) - 1
        a(i) = a(i) * (DONE + 0.1d0 * real(n, DP))
      end do
      y(n) = real(n, DP) - 8.5d0
    end do
    izero = 0
    call ilut(NEQ, a, ja, ia, 3, 1.0d-3, alu, jlu, ju, IWK, w, jw, ierr, &
              DZERO, izero, DZERO)
    call check(error, ierr == 0, 'ierr '//to_string(ierr))
    if (allocated(error)) return

    call lusol_reference(NEQ, y, xref, alu, jlu, ju)
    call lusol(NEQ, y, x, alu, jlu, ju)
    do n = 1, NEQ
      call check(error, x(n) == xref(n), 'x differs at '//to_string(n))
      if (allocated(error)) return
    end do

    ! in place
    do n = 1, NEQ
      x(n) = y(n)
    end do
    call lusol(NEQ, x, x, alu, jlu, ju)
    do n = 1, NEQ
      call check(error, x(n) == xref(n), &
                 'in place x differs at '//to_string(n))
      if (allocated(error)) return
    end do
  end subroutine test_lusol_bit_identical

  !> @brief ILU0 and MILU0 factor a tridiagonal matrix exactly, so
  !! ims_base_ilu0a returns the solution, also after refactoring
  !<
  subroutine test_ilu0_apply_exact(error)
    type(error_type), allocatable, intent(out) :: error
    integer(I4B), parameter :: NT = 6
    integer(I4B), parameter :: NNZ = 3 * NT - 2
    integer(I4B), dimension(NT + 1) :: ia, iapc
    integer(I4B), dimension(NNZ) :: ja, japc
    integer(I4B), dimension(NT) :: iw
    real(DP), dimension(NNZ) :: a, apc
    real(DP), dimension(NT) :: w, xtrue, y, x
    real(DP) :: relax
    integer(I4B) :: i, k, n, ifac, ipcflag

    k = 0
    do n = 1, NT
      ia(n) = k + 1
      k = k + 1
      ja(k) = n
      a(k) = 4.0d0
      if (n > 1) then
        k = k + 1
        ja(k) = n - 1
        a(k) = -1.0d0
      end if
      if (n < NT) then
        k = k + 1
        ja(k) = n + 1
        a(k) = -2.0d0
      end if
      xtrue(n) = real(n, DP)
    end do
    ia(NT + 1) = k + 1
    do n = 1, NT
      y(n) = DZERO
      do i = ia(n), ia(n + 1) - 1
        y(n) = y(n) + a(i) * xtrue(ja(i))
      end do
    end do
    call ims_base_pccrs(NT, NNZ, ia, ja, iapc, japc)

    do i = 0, 1
      relax = 0.97d0 * real(i, DP)
      do ifac = 1, 2
        ipcflag = PCFLAG_OK
        call ims_base_pcilu0(NNZ, NT, a, ia, ja, apc, iapc, japc, iw, w, &
                             relax, ipcflag, DZERO)
        call check(error, ipcflag == PCFLAG_OK, 'ipcflag '//to_string(ipcflag))
        if (allocated(error)) return
      end do
      call ims_base_ilu0a(NNZ, NT, apc, iapc, japc, y, x)
      do n = 1, NT
        call check(error, abs(x(n) - xtrue(n)) <= 1.0d-12 * xtrue(n), &
                   'x wrong at '//to_string(n))
        if (allocated(error)) return
      end do
    end do
  end subroutine test_ilu0_apply_exact

  !> @brief For an inexact ILU0 or MILU0 factorization, multiplying the
  !! result of ims_base_ilu0a by the factors returns the input vector
  !<
  subroutine test_ilu0_apply_inverse(error)
    type(error_type), allocatable, intent(out) :: error
    integer(I4B), dimension(NEQ + 1) :: ia, iapc
    integer(I4B), dimension(NJA) :: ja, japc
    integer(I4B), dimension(NEQ) :: iw
    real(DP), dimension(NJA) :: a, apc
    real(DP), dimension(NEQ) :: b, w, y, z, u, v
    real(DP) :: relax, ymax
    integer(I4B) :: i, j, n, ipcflag

    call setup_grid(ia, ja, a, b)
    ! nonsymmetric off-diagonals
    ymax = DZERO
    do n = 1, NEQ
      do i = ia(n) + 1, ia(n + 1) - 1
        a(i) = a(i) * (DONE + 0.1d0 * real(n, DP))
      end do
      y(n) = real(n, DP) - 8.5d0
      ymax = max(ymax, abs(y(n)))
    end do
    call ims_base_pccrs(NEQ, NJA, ia, ja, iapc, japc)

    do i = 0, 1
      relax = 0.97d0 * real(i, DP)
      ipcflag = PCFLAG_OK
      call ims_base_pcilu0(NJA, NEQ, a, ia, ja, apc, iapc, japc, iw, w, &
                           relax, ipcflag, DZERO)
      call check(error, ipcflag == PCFLAG_OK, 'ipcflag '//to_string(ipcflag))
      if (allocated(error)) return
      call ims_base_ilu0a(NJA, NEQ, apc, iapc, japc, y, z)

      ! u = U z, with the upper entries stored scaled by the inverse of
      ! the diagonal, then v = L u, with a unit diagonal
      do n = 1, NEQ
        u(n) = z(n)
        do j = japc(n), iapc(n + 1) - 1
          u(n) = u(n) + apc(j) * z(japc(j))
        end do
        u(n) = u(n) / apc(n)
      end do
      do n = 1, NEQ
        v(n) = u(n)
        do j = iapc(n), japc(n) - 1
          v(n) = v(n) + apc(j) * u(japc(j))
        end do
        call check(error, abs(v(n) - y(n)) <= 1.0d-12 * ymax, &
                   'relax '//to_string(relax)//' v wrong at '// &
                   to_string(n))
        if (allocated(error)) return
      end do
    end do
  end subroutine test_ilu0_apply_inverse

  !> @brief The original sparskit lusol, which sums in x(i)
  !<
  subroutine lusol_reference(n, y, x, alu, jlu, ju)
    integer(I4B), intent(in) :: n
    real(DP), dimension(n), intent(in) :: y
    real(DP), dimension(n), intent(inout) :: x
    real(DP), dimension(*), intent(in) :: alu
    integer(I4B), dimension(*), intent(in) :: jlu, ju
    integer(I4B) :: i, k

    do i = 1, n
      x(i) = y(i)
      do k = jlu(i), ju(i) - 1
        x(i) = x(i) - alu(k) * x(jlu(k))
      end do
    end do
    do i = n, 1, -1
      do k = ju(i), jlu(i + 1) - 1
        x(i) = x(i) - alu(k) * x(jlu(k))
      end do
      x(i) = alu(i) * x(i)
    end do
  end subroutine lusol_reference

end module TestImsLinear
