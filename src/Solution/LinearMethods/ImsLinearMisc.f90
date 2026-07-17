MODULE IMSLinearMisc

  use KindModule, only: DP, I4B
  use ConstantsModule, only: DZERO, DONE, DEM6, DEM30

  private
  public :: ims_misc_dvscale
  public :: ims_base_pccrs
  public :: ims_base_pcilu0
  public :: ims_base_ilu0a
  public :: ims_base_isort
  public :: PCFLAG_OK, PCFLAG_BADPIVOT, PCFLAG_REPLACE

  !> @brief ILU pivot flags used by the preconditioner factorization
  !<
  enum, bind(C)
    enumerator :: PCFLAG_OK = 0 !< no bad pivot
    enumerator :: PCFLAG_BADPIVOT = 1 !< bad pivot found, retry with a larger shift
    enumerator :: PCFLAG_REPLACE = 2 !< replace bad pivots with a small value
  end enum

CONTAINS

  !
  !> @brief Scale X and RHS
  !!
  !!  Scale X and B to avoid big or small values. Scaling value is the
  !!  maximum ABS(X).
  !<
  SUBROUTINE ims_misc_dvscale(IOPT, NEQ, DSCALE, X, B)
    ! -- dummy variables
    integer(I4B), INTENT(IN) :: IOPT !< flag to scale (0) or unscale the system of equations
    integer(I4B), INTENT(IN) :: NEQ !< number of equations
    real(DP), INTENT(INOUT) :: DSCALE !< scaling value
    real(DP), DIMENSION(NEQ), INTENT(INOUT) :: X !< dependent variable
    real(DP), DIMENSION(NEQ), INTENT(INOUT) :: B !< right-hand side
    ! -- local variables
    integer(I4B) :: n
    !
    ! -- SCALE SCALE AMAT, X, AND B
    IF (IOPT == 0) THEN
      DSCALE = ABS(DSCALE)
      if (DSCALE < DEM30) then
        DSCALE = DONE
      end if
      DO n = 1, NEQ
        B(n) = B(n) / DSCALE
        X(n) = X(n) / DSCALE
      END DO
      !
      ! -- UNSCALE X, AND B
    ELSE
      DO n = 1, NEQ
        B(n) = B(n) * DSCALE
        X(n) = X(n) * DSCALE
      END DO
    END IF
  end SUBROUTINE ims_misc_dvscale

  SUBROUTINE ims_base_pcilu0(NJA, NEQ, AMAT, IA, JA, &
                             APC, IAPC, JAPC, IW, W, &
                             RELAX, IPCFLAG, DELTA)
    ! -- dummy variables
    integer(I4B), INTENT(IN) :: NJA !< number of non-zero entries
    integer(I4B), INTENT(IN) :: NEQ !< number of equations
    real(DP), DIMENSION(NJA), INTENT(IN) :: AMAT !< coefficient matrix
    integer(I4B), DIMENSION(NEQ + 1), INTENT(IN) :: IA !< CRS row pointers
    integer(I4B), DIMENSION(NJA), INTENT(IN) :: JA !< CRS column pointers
    real(DP), DIMENSION(NJA), INTENT(INOUT) :: APC !< preconditioned matrix
    integer(I4B), DIMENSION(NEQ + 1), INTENT(INOUT) :: IAPC !< preconditioner CRS row pointers
    integer(I4B), DIMENSION(NJA), INTENT(INOUT) :: JAPC !< preconditioner CRS column pointers
    integer(I4B), DIMENSION(NEQ), INTENT(INOUT) :: IW !< preconditioner integer work vector
    real(DP), DIMENSION(NEQ), INTENT(INOUT) :: W !< preconditioner work vector
    real(DP), INTENT(IN) :: RELAX !< MILU0 preconditioner relaxation factor
    integer(I4B), INTENT(INOUT) :: IPCFLAG !< preconditioner error flag
    real(DP), INTENT(IN) :: DELTA !< factor used to correct non-diagonally dominant matrices
    ! -- local variables
    integer(I4B) :: ic0, ic1
    integer(I4B) :: iic0, iic1
    integer(I4B) :: iu, iiu
    integer(I4B) :: j, n
    integer(I4B) :: jj
    integer(I4B) :: jcol, jw
    integer(I4B) :: jjcol
    real(DP) :: drelax
    real(DP) :: sd1
    real(DP) :: tl
    real(DP) :: rs
    real(DP) :: d
    !
    ! -- initialize local variables
    drelax = RELAX
    DO n = 1, NEQ
      IW(n) = 0
      W(n) = DZERO
    END DO
    MAIN: DO n = 1, NEQ
      ic0 = IA(n)
      ic1 = IA(n + 1) - 1
      DO j = ic0, ic1
        jcol = JA(j)
        IW(jcol) = 1
        W(jcol) = W(jcol) + AMAT(j)
      END DO
      ic0 = IAPC(n)
      ic1 = IAPC(n + 1) - 1
      iu = JAPC(n)
      rs = DZERO
      LOWER: DO j = ic0, iu - 1
        jcol = JAPC(j)
        iic0 = IAPC(jcol)
        iic1 = IAPC(jcol + 1) - 1
        iiu = JAPC(jcol)
        tl = W(jcol) * APC(jcol)
        W(jcol) = tl
        DO jj = iiu, iic1
          jjcol = JAPC(jj)
          jw = IW(jjcol)
          IF (jw .NE. 0) THEN
            W(jjcol) = W(jjcol) - tl * APC(jj)
          ELSE
            rs = rs + tl * APC(jj)
          END IF
        END DO
      END DO LOWER
      !
      ! -- DIAGONAL - CALCULATE INVERSE OF DIAGONAL FOR SOLUTION
      d = W(n)
      tl = (DONE + DELTA) * d - (drelax * rs)
      !
      ! -- ENSURE THAT THE SIGN OF THE DIAGONAL HAS NOT CHANGED AND IS
      sd1 = SIGN(d, tl)
      IF (sd1 .NE. d) THEN
        !
        ! -- USE SMALL VALUE IF DIAGONAL SCALING IS NOT EFFECTIVE FOR
        !    PIVOTS THAT CHANGE THE SIGN OF THE DIAGONAL
        IF (IPCFLAG == PCFLAG_REPLACE) THEN
          tl = SIGN(DEM6, d)
          !
          ! -- DIAGONAL SCALING CONTINUES TO BE EFFECTIVE
        ELSE
          IPCFLAG = PCFLAG_BADPIVOT
          EXIT MAIN
        END IF
      END IF
      IF (ABS(tl) == DZERO) THEN
        !
        ! -- USE SMALL VALUE IF DIAGONAL SCALING IS NOT EFFECTIVE FOR
        !    ZERO PIVOTS
        IF (IPCFLAG == PCFLAG_REPLACE) THEN
          tl = SIGN(DEM6, d)
          !
          ! -- DIAGONAL SCALING CONTINUES TO BE EFFECTIVE FOR ELIMINATING
        ELSE
          IPCFLAG = PCFLAG_BADPIVOT
          EXIT MAIN
        END IF
      END IF
      APC(n) = DONE / tl
      !
      ! -- RESET POINTER FOR IW TO ZERO
      IW(n) = 0
      W(n) = DZERO
      DO j = ic0, ic1
        jcol = JAPC(j)
        APC(j) = W(jcol)
        IW(jcol) = 0
        W(jcol) = DZERO
      END DO
    END DO MAIN
    !
    ! -- AFTER SUCCESSFUL COMPLETION OF MAIN, WHICH LEAVES n = NEQ + 1, SCALE
    !    THE UPPER ENTRIES BY THE INVERSE OF THE DIAGONAL AND RESET IPCFLAG;
    !    AFTER EXIT MAIN IPCFLAG STAYS 1 SO THE CALLER RETRIES
    IF (n > NEQ) THEN
      DO n = 1, NEQ
        DO j = JAPC(n), IAPC(n + 1) - 1
          APC(j) = APC(j) * APC(n)
        END DO
      END DO
      IPCFLAG = PCFLAG_OK
    END IF
  end SUBROUTINE ims_base_pcilu0

  SUBROUTINE ims_base_ilu0a(NJA, NEQ, APC, IAPC, JAPC, R, D)
    ! -- dummy variables
    integer(I4B), INTENT(IN) :: NJA !< number of non-zero entries
    integer(I4B), INTENT(IN) :: NEQ !< number of equations
    real(DP), DIMENSION(NJA), INTENT(IN) :: APC !< ILU0/MILU0 preconditioner matrix
    integer(I4B), DIMENSION(NEQ + 1), INTENT(IN) :: IAPC !< ILU0/MILU0 preconditioner CRS row pointers
    integer(I4B), DIMENSION(NJA), INTENT(IN) :: JAPC !< ILU0/MILU0 preconditioner CRS column pointers
    real(DP), DIMENSION(NEQ), INTENT(IN) :: R !< input vector
    real(DP), DIMENSION(NEQ), INTENT(INOUT) :: D !< output vector after applying APC to R
    ! -- local variables
    integer(I4B) :: ic0, ic1
    integer(I4B) :: iu
    integer(I4B) :: jcol
    integer(I4B) :: j, n
    real(DP) :: tv
    !
    ! -- FORWARD SOLVE - APC * D = R
    FORWARD: DO n = 1, NEQ
      tv = R(n)
      ic0 = IAPC(n)
      ic1 = IAPC(n + 1) - 1
      iu = JAPC(n) - 1
      LOWER: DO j = ic0, iu
        jcol = JAPC(j)
        tv = tv - APC(j) * D(jcol)
      END DO LOWER
      D(n) = tv
    END DO FORWARD
    !
    ! -- BACKWARD SOLVE - D = D / U, WITH THE NEAREST COLUMN SUBTRACTED
    !    LAST TO SHORTEN THE DEPENDENCY CHAIN
    BACKWARD: DO n = NEQ, 1, -1
      ic1 = IAPC(n + 1) - 1
      iu = JAPC(n)
      tv = D(n) * APC(n)
      UPPER: DO j = ic1, iu, -1
        jcol = JAPC(j)
        tv = tv - APC(j) * D(jcol)
      END DO UPPER
      D(n) = tv
    END DO BACKWARD
  end SUBROUTINE ims_base_ilu0a

  SUBROUTINE ims_base_pccrs(NEQ, NJA, IA, JA, &
                            IAPC, JAPC)
    ! -- dummy variables
    integer(I4B), INTENT(IN) :: NEQ !<
    integer(I4B), INTENT(IN) :: NJA !<
    integer(I4B), DIMENSION(NEQ + 1), INTENT(IN) :: IA !<
    integer(I4B), DIMENSION(NJA), INTENT(IN) :: JA !<
    integer(I4B), DIMENSION(NEQ + 1), INTENT(INOUT) :: IAPC !<
    integer(I4B), DIMENSION(NJA), INTENT(INOUT) :: JAPC !<
    ! -- local variables
    integer(I4B) :: n, j
    integer(I4B) :: i0, i1
    integer(I4B) :: nlen
    integer(I4B) :: ic, ip
    integer(I4B) :: jcol
    integer(I4B), DIMENSION(:), ALLOCATABLE :: iarr
    ! -- code
    ip = NEQ + 1
    DO n = 1, NEQ
      i0 = IA(n)
      i1 = IA(n + 1) - 1
      nlen = i1 - i0
      ALLOCATE (iarr(nlen))
      ic = 0
      DO j = i0, i1
        jcol = JA(j)
        IF (jcol == n) CYCLE
        ic = ic + 1
        iarr(ic) = jcol
      END DO
      CALL ims_base_isort(nlen, iarr)
      IAPC(n) = ip
      DO j = 1, nlen
        jcol = iarr(j)
        JAPC(ip) = jcol
        ip = ip + 1
      END DO
      DEALLOCATE (iarr)
    END DO
    IAPC(NEQ + 1) = NJA + 1
    !
    ! -- POSITION OF THE FIRST UPPER ENTRY FOR ROW
    DO n = 1, NEQ
      i0 = IAPC(n)
      i1 = IAPC(n + 1) - 1
      JAPC(n) = IAPC(n + 1)
      DO j = i0, i1
        jcol = JAPC(j)
        IF (jcol > n) THEN
          JAPC(n) = j
          EXIT
        END IF
      END DO
    END DO
  end SUBROUTINE ims_base_pccrs

  SUBROUTINE ims_base_isort(NVAL, IARRAY)
    ! -- dummy variables
    integer(I4B), INTENT(IN) :: NVAL !< length of the integer array
    integer(I4B), DIMENSION(NVAL), INTENT(INOUT) :: IARRAY !< integer array to be sorted
    ! -- local variables
    integer(I4B) :: i, j, itemp
    ! -- code
    DO i = 1, NVAL - 1
      DO j = i + 1, NVAL
        if (IARRAY(i) > IARRAY(j)) then
          itemp = IARRAY(j)
          IARRAY(j) = IARRAY(i)
          IARRAY(i) = itemp
        END IF
      END DO
    END DO
  end SUBROUTINE ims_base_isort

END MODULE IMSLinearMisc
