module TernarySolveUtils

  use, intrinsic :: iso_c_binding, only: c_double
  use KindModule, only: I4B, DP, LGP
  use GeomUtilModule, only: skew
  use ConstantsModule, only: DSAME, DZERO, DONE, DTEN
  use MathUtilModule, only: f1d, zero_ch, zero_br, is_close
  use ErrorUtilModule, only: pstop

  private
  public :: traverse_triangle
  public :: canonical
  public :: get_w
  public :: solve_coefs
  public :: step_analytical
  public :: find_exit_bary
  public :: get_t_alpt
  public :: get_bet_outflow_bary
  public :: get_bet_soln_limits
  public :: soln_brent
  public :: soln_chand
  public :: alpfun
  public :: DSAMEBARY

  !> Barycentric coordinates this close are treated as equal. Narrower
  !! than the nudge that moves a particle off a subcell face.
  real(DP), parameter :: DSAMEBARY = DTEN * DSAME

  ! global data
  real(DP) alpst, betst !< Start point of the analytical solution
  real(DP) ualp, ubet !< Velocity at the start point
  real(DP) waa, wab, wba, wbb !< Elements of the "velocity matrix," W
  real(DP) :: cv0(2), cv1(2), cv2(2) !< "Canonical" velocity components at corners of triangular subcell

  interface
    pure function c_expm1(x) bind(c, name="expm1") result(y)
      import :: c_double
      real(c_double), value :: x
      real(c_double) :: y
    end function c_expm1
    pure function c_log1p(x) bind(c, name="log1p") result(y)
      import :: c_double
      real(c_double), value :: x
      real(c_double) :: y
    end function c_log1p
  end interface

contains

  !> @brief Traverse triangular cell
  !!
  !! Exit times within roundoff are tied, as at a cell corner.
  !! Ties go to the lowest-numbered face, so the cell face first.
  !<
  subroutine traverse_triangle(isolv, tol, texit, &
                               alpexit, betexit, &
                               itrifaceenter, itrifaceexit, &
                               alp1, bet1, alp2, bet2, alpi, beti)
    ! dummy
    integer(I4B), intent(in) :: isolv !< solution method
    real(DP), intent(in) :: tol !< solution tolerance
    real(DP), intent(inout) :: texit !< time particle exits the cell
    real(DP), intent(inout) :: alpexit
    real(DP), intent(inout) :: betexit !< alpha and beta coefficients
    integer(I4B), intent(in) :: itrifaceenter
    integer(I4B), intent(inout) :: itrifaceexit !< entry and exit faces
    real(DP), intent(in) :: alp1
    real(DP), intent(in) :: bet1
    real(DP), intent(in) :: alp2
    real(DP), intent(in) :: bet2
    real(DP), intent(in) :: alpi
    real(DP), intent(in) :: beti !< alpha and beta coefficients
    ! local
    real(DP) :: texit0
    real(DP) :: alpexit0
    real(DP) :: betexit0
    real(DP) :: texit1
    real(DP) :: alpexit1
    real(DP) :: betexit1
    real(DP) :: texit2
    real(DP) :: alpexit2
    real(DP) :: betexit2

    ! Compute elements of matrix W
    call get_w(alp1, bet1, alp2, bet2, waa, wab, wba, wbb)

    ! Determine alpha and beta analytically as functions of time
    call solve_coefs(alpi, beti)

    ! Compute exit time (travel time to exit) and exit location
    call find_exit_bary(isolv, 0, itrifaceenter, &
                        alpi, beti, tol, &
                        texit0, alpexit0, betexit0)
    call find_exit_bary(isolv, 1, itrifaceenter, &
                        alpi, beti, tol, &
                        texit1, alpexit1, betexit1)
    call find_exit_bary(isolv, 2, itrifaceenter, &
                        alpi, beti, tol, &
                        texit2, alpexit2, betexit2)
    texit = min(texit0, texit1, texit2)

    ! Note that while the numbering of triangle faces is generally zero-based
    ! (0, 1, 2), itrifaceexit, which gets passed out, is one-based (1, 2, 3).
    if (is_close(texit0, texit)) then
      texit = texit0
      alpexit = alpexit0
      betexit = betexit0
      itrifaceexit = 1
    else if (is_close(texit1, texit)) then
      texit = texit1
      alpexit = alpexit1
      betexit = betexit1
      itrifaceexit = 2
    else
      texit = texit2
      alpexit = alpexit2
      betexit = betexit2
      itrifaceexit = 3
    end if
    if (texit .eq. huge(1d0)) then
      itrifaceexit = 0
      call exit_at_vertex(beti, texit, alpexit, betexit, itrifaceexit)
    end if

  end subroutine

  !> @brief Exit at a vertex when no face finds an exit
  !!
  !! A trajectory that leaves the triangle crosses a face. When none
  !! reports a crossing, roundoff has put the crossing just past a vertex,
  !! where two faces meet. Beta is monotone along the trajectory, so if it
  !! reaches 0 the particle exits through face 0 (beta = 0) at that time,
  !! at the nearer end of it, and if it reaches 1 it exits at vertex 2
  !! (beta = 1). If beta reaches neither, the particle approaches a
  !! stagnation point and no exit is set.
  !<
  subroutine exit_at_vertex(beti, texit, alpexit, betexit, itrifaceexit)
    ! dummy
    real(DP), intent(in) :: beti
    real(DP), intent(inout) :: texit
    real(DP), intent(inout) :: alpexit
    real(DP), intent(inout) :: betexit
    integer(I4B), intent(inout) :: itrifaceexit
    ! local
    real(DP) :: betsollo
    real(DP) :: betsolhi
    real(DP) :: t
    real(DP) :: alpt
    integer(I4B) :: ibettrend

    call get_bet_soln_limits(beti, betsollo, betsolhi, ibettrend)
    if (ibettrend .lt. 0 .and. betsollo .lt. DZERO) then
      call get_t_alpt(DZERO, t, alpt)
      if (t .le. DZERO) return
      texit = t
      alpexit = min(max(alpt, DZERO), DONE)
      betexit = DZERO
      itrifaceexit = 1
    else if (ibettrend .gt. 0 .and. betsolhi .gt. DONE) then
      call get_t_alpt(DONE, t, alpt)
      if (t .le. DZERO) return
      texit = t
      alpexit = DZERO
      betexit = DONE
      itrifaceexit = 2
    end if

  end subroutine

  !> @brief Set coordinates to "canonical" configuration
  subroutine canonical(x0, y0, x1, y1, x2, y2, &
                       v0x, v0y, v1x, v1y, v2x, v2y, &
                       xi, yi, &
                       rxx, rxy, ryx, ryy, &
                       sxx, sxy, syy, &
                       alp0, bet0, alp1, bet1, alp2, bet2, alpi, beti)
    ! dummy
    real(DP), intent(in) :: x0
    real(DP), intent(in) :: y0
    real(DP), intent(in) :: x1
    real(DP), intent(in) :: y1
    real(DP), intent(in) :: x2
    real(DP), intent(in) :: y2
    real(DP), intent(in) :: v0x
    real(DP), intent(in) :: v0y
    real(DP), intent(in) :: v1x
    real(DP), intent(in) :: v1y
    real(DP), intent(in) :: v2x
    real(DP), intent(in) :: v2y
    real(DP), intent(in) :: xi
    real(DP), intent(in) :: yi
    real(DP), intent(out) :: rxx
    real(DP), intent(out) :: rxy
    real(DP), intent(out) :: ryx
    real(DP), intent(out) :: ryy !< rotation matrix
    real(DP), intent(out) :: sxx, sxy, syy !< skew matrix entries (top left, top right, bottom right)
    real(DP), intent(out) :: alp0
    real(DP), intent(out) :: bet0
    real(DP), intent(out) :: alp1
    real(DP), intent(out) :: bet1
    real(DP), intent(out) :: alp2
    real(DP), intent(out) :: bet2
    real(DP), intent(out) :: alpi
    real(DP), intent(out) :: beti !< alpha and beta coefficients
    ! local
    real(DP) :: baselen
    real(DP) :: oobaselen
    real(DP) :: sinomega
    real(DP) :: cosomega
    real(DP) :: x1diff
    real(DP) :: y1diff
    real(DP) :: x2diff
    real(DP) :: y2diff
    real(DP) :: xidiff
    real(DP) :: yidiff
    real(DP) :: rot(2, 2), res(2)

    ! Translate and rotate coordinates to "canonical" configuration
    x1diff = x1 - x0
    y1diff = y1 - y0
    x2diff = x2 - x0
    y2diff = y2 - y0
    baselen = dsqrt(x1diff * x1diff + y1diff * y1diff)
    oobaselen = DONE / baselen
    cosomega = x1diff * oobaselen
    sinomega = y1diff * oobaselen
    rxx = cosomega
    rxy = sinomega
    ryx = -sinomega
    ryy = cosomega
    alp0 = DZERO
    bet0 = DZERO
    alp1 = baselen
    bet1 = DZERO

    rot = reshape((/rxx, ryx, rxy, ryy/), shape(rot))
    res = matmul(rot, (/x2diff, y2diff/))
    alp2 = res(1)
    bet2 = res(2)

    cv0 = matmul(rot, (/v0x, v0y/))
    cv1 = matmul(rot, (/v1x, v1y/))
    cv2 = matmul(rot, (/v2x, v2y/))

    xidiff = xi - x0
    yidiff = yi - y0
    res = matmul(rot, (/xidiff, yidiff/))
    alpi = res(1)
    beti = res(2)

    sxx = DONE / alp1
    syy = DONE / bet2
    sxy = -alp2 * sxx * syy
    alp1 = DONE
    alp2 = DZERO
    bet2 = DONE
    cv0 = skew(cv0, (/sxx, sxy, syy/))
    cv1 = skew(cv1, (/sxx, sxy, syy/))
    cv2 = skew(cv2, (/sxx, sxy, syy/))
    res = (/alpi, beti/)
    res = skew(res, (/sxx, sxy, syy/))
    alpi = res(1)
    beti = res(2)

  end subroutine

  !> @brief Compute elements of W matrix
  subroutine get_w( &
    alp1, bet1, alp2, bet2, &
    waa, wab, wba, wbb)
    ! dummy
    real(DP) :: alp1
    real(DP) :: bet1
    real(DP) :: alp2
    real(DP) :: bet2 !< triangle face points
    real(DP) :: waa
    real(DP) :: wab
    real(DP) :: wba
    real(DP) :: wbb !< w matrix
    ! local
    real(DP) :: v1alpdiff
    real(DP) :: v2alpdiff
    real(DP) :: v2betdiff

    ! Note: wab is the "alpha,beta" entry in matrix W
    !    and the alpha component of the w^(beta) vector
    v1alpdiff = cv1(1) - cv0(1)
    v2alpdiff = cv2(1) - cv0(1)
    v2betdiff = cv2(2) - cv0(2)
    waa = v1alpdiff
    wab = v2alpdiff
    wba = DZERO
    wbb = v2betdiff

  end subroutine

  !> @brief Set up the analytical solution from the start point
  !!
  !! The solution of
  !!   d(alpha)/dt = cv0(1) + waa*alpha + wab*beta
  !!   d(beta)/dt = cv0(2) + wbb*beta
  !! is written in terms of the start point, the velocity there, and
  !! phi1(z) = (exp(z) - 1)/z, which avoids subtracting large terms
  !! when the gradients are small relative to the velocity.
  !<
  subroutine solve_coefs(alpi, beti)
    ! dummy
    real(DP) :: alpi
    real(DP) :: beti
    ! local
    real(DP) :: vmax

    alpst = alpi
    betst = beti
    ualp = cv0(1) + waa * alpi + wab * beti
    ubet = cv0(2) + wbb * beti

    ! Beta velocity within roundoff of zero means constant beta
    vmax = max(maxval(abs(cv0)), maxval(abs(cv1)), maxval(abs(cv2)))
    if (abs(ubet) <= DSAME * vmax) ubet = DZERO

  end subroutine

  !> @brief Step (evaluate) analytically
  subroutine step_analytical(t, alp, bet)
    ! dummy
    real(DP), intent(in) :: t
    real(DP) :: alp
    real(DP) :: bet

    alp = alp_at(t)
    bet = betst + ubet * t * phi1(wbb * t)

  end subroutine

  !> @brief Evaluate alpha at time t
  pure function alp_at(t) result(alp)
    real(DP), intent(in) :: t
    real(DP) :: alp

    alp = alpst + ualp * t * phi1(waa * t) &
          + wab * ubet * t * t * dphi1(wbb * t, waa * t)
  end function alp_at

  !> @brief (exp(z) - 1)/z
  pure function phi1(z)
    real(DP), intent(in) :: z
    real(DP) :: phi1

    if (z == DZERO) then
      phi1 = DONE
    else
      phi1 = c_expm1(z) / z
    end if
  end function phi1

  !> @brief log(1 + z)/z, the inverse of phi1 in the sense t*phi1(w*t) = s
  !! when t = s*log1prel(w*s)
  !<
  pure function log1prel(z)
    real(DP), intent(in) :: z
    real(DP) :: log1prel

    if (z == DZERO) then
      log1prel = DONE
    else
      log1prel = c_log1p(z) / z
    end if
  end function log1prel

  !> @brief Divided difference (phi1(x) - phi1(y))/(x - y), and its limit
  !! phi1'(x) as y approaches x
  !<
  pure function dphi1(x, y) result(d)
    real(DP), intent(in) :: x
    real(DP), intent(in) :: y
    real(DP) :: d
    ! local
    real(DP) :: lo, hi, hk, yk, fact
    integer(I4B) :: k

    if (max(abs(x), abs(y)) <= 1.5_DP) then
      ! phi1(z) = sum_k z^k/(k+1)!, so d = sum_k h(k-1)/(k+1)!, where
      ! h(k) = sum_j x^j y^(k-j) = x*h(k-1) + y^k
      hk = DONE
      yk = DONE
      fact = 2.0_DP
      d = 0.5_DP
      do k = 2, 30
        yk = yk * y
        hk = x * hk + yk
        fact = fact * (k + 1)
        d = d + hk / fact
      end do
    else if (abs(x - y) >= 0.5_DP) then
      d = (phi1(x) - phi1(y)) / (x - y)
    else
      ! x and y share a sign and exceed 1 in magnitude
      lo = min(x, y)
      hi = max(x, y)
      d = (exp(lo) * phi1(hi - lo) - phi1(lo)) / hi
    end if
  end function dphi1

  !> @brief Find the exit time and location in barycentric coordinates.
  subroutine find_exit_bary(isolv, itriface, itrifaceenter, &
                            alpi, beti, tol, &
                            texit, alpexit, betexit)
    ! dummy
    integer(I4B) :: isolv
    integer(I4B) :: itriface
    integer(I4B) :: itrifaceenter
    real(DP) :: alpi
    real(DP) :: beti
    real(DP) :: tol
    real(DP) :: texit
    real(DP) :: alpexit
    real(DP) :: betexit
    ! local
    real(DP) :: alplo
    real(DP) :: alphi
    real(DP) :: alpt
    real(DP) :: fax
    real(DP) :: fbx
    real(DP) :: t
    real(DP) :: tlo
    real(DP) :: thi
    real(DP) :: dalp
    real(DP) :: v1n
    real(DP) :: v2n
    real(DP) :: vbeti
    real(DP) :: betlo
    real(DP) :: bethi
    real(DP) :: betsollo
    real(DP) :: betsolhi
    real(DP) :: betoutlo
    real(DP) :: betouthi
    integer(I4B) :: ibettrend

    ! Use iterative scheme or numerical integration indicated by isolv.
    if (itriface .eq. 0) then
      ! Checking for exit on canonical face 0 (beta = 0)
      if (itrifaceenter .eq. 0) then
        ! Entrance face, so no exit. (Normal velocity is uniform along face 0,
        ! so it cannot be both an entrance and an exit.)
        texit = huge(1d0)
      else
        ! Not the entrance face, so check for outflow
        if (cv0(2) .ge. DZERO) then ! check beta velocity along beta=0 face
          ! Inflow or no flow, so no exit
          texit = huge(DONE)
        else
          ! Outflow, so check beta-velocity at the initial location,
          ! recognizing that it will never change sign along the
          ! trajectory (and will not be blocked from zero by an asymptote)
          vbeti = cv0(2) + wbb * beti
          if (vbeti .ge. DZERO) then
            ! Can't exit along beta = 0
            texit = huge(DONE)
          else
            ! get alpt and check it, allowing roundoff at corners
            call get_t_alpt(DZERO, t, alpt)
            if ((alpt .ge. -DSAMEBARY) .and. (alpt .le. DONE + DSAMEBARY)) then
              ! alpt within the edge, so exit found
              texit = t
              alpexit = min(max(alpt, DZERO), DONE)
              betexit = DZERO
            else
              ! alpt not within the edge, so not an exit
              texit = huge(DONE)
            end if
          end if
        end if
      end if
      ! End canonical face 0 (beta = 0)
    else
      ! Checking for exit on canonical face 1 (gamma = 0.) or 2 (alpha = 0.)
      if (itriface .eq. 1) then
        ! Normal velocities (gamma components) at ends of canonical face 1
        v1n = -cv1(1) - cv1(2)
        v2n = -cv2(1) - cv2(2)
      else
        ! Normal velocities (alpha components) at ends of canonical face 2
        v1n = cv0(1)
        v2n = cv2(1)
      end if
      if ((v1n .ge. DZERO) .and. (v2n .ge. DZERO)) then
        ! No outflow at vn1 and vn2 corners; no outflow interval, so no exit.
        texit = huge(DONE)
      else
        ! Find outflow interval
        call get_bet_outflow_bary(v1n, v2n, betoutlo, betouthi)
        ! Find trend of and limits on beta from beta{t} solution
        call get_bet_soln_limits(beti, betsollo, betsolhi, ibettrend)
        ! Look for exit
        if (ibettrend .eq. 0) then
          ! Beta is constant, so check if it's within the outflow interval;
          ! if not, no exit; if so, solve for t and alpha
          if ((beti .gt. betouthi) .or. (beti .lt. betoutlo)) then
            texit = huge(1d0)
          else
            ! Check alpha-velocity at the initial location,
            ! recognizing that it will never change sign along the
            ! trajectory (and will not be blocked from zero by an asymptote)
            ! in this special case
            if ((itriface .eq. 1) .and. (ualp .le. DZERO)) then
              ! Can't exit along gamma = 0.
              texit = huge(DONE)
            else if ((itriface .eq. 2) .and. (ualp .ge. DZERO)) then
              ! Can't exit along alpha = 0.
              texit = huge(DONE)
            else
              ! get exit
              if (itriface .eq. 1) then
                alpexit = DONE - beti
              else
                alpexit = DZERO
              end if
              betexit = beti
              dalp = alpexit - alpi
              texit = dalp / ualp * log1prel(waa * dalp / ualp)
            end if
          end if
          ! End constant-beta case
        else
          ! Beta varies along trajectory; combine outflow and soln limits on beta
          bethi = min(betouthi, betsolhi)
          betlo = max(betoutlo, betsollo)
          if (betlo .gt. bethi) then
            ! If bounds on bet leave no feasible interval, no exit
            texit = huge(DONE)
          else
            ! Check sign of function value at beta bounds
            call get_t_alpt(bethi, thi, alphi)
            call get_t_alpt(betlo, tlo, alplo)
            if (itriface .eq. 1) then
              fax = DONE - betlo - alplo
              fbx = DONE - bethi - alphi
            else
              fax = alplo
              fbx = alphi
            end if
            if (fax * fbx .gt. DZERO) then
              ! Root not bracketed; no exit
              texit = huge(DONE)
            else
              if (isolv .eq. 1) then
                ! Use Brent's method with initial bounds on beta of betlo and bethi,
                ! assuming they bound the root
                call soln_brent(itriface, betlo, bethi, tol, texit, &
                                alpexit, betexit)
              else if (isolv .eq. 2) then
                ! Use Chandrupatla's method with initial bounds on beta of betlo and bethi,
                ! assuming they bound the root
                call soln_chand(itriface, betlo, bethi, tol, texit, &
                                alpexit, betexit)
              else
                call pstop(1, "Invalid isolv, expected one of: 1, 2")
              end if
            end if
          end if
          ! End variable-beta case
        end if
      end if
      ! End canonical face 1 (gamma = 0.) or 2 (alpha = 0.)
    end if

    if (texit .ne. huge(DONE) .and. texit .lt. DZERO) then
      call pstop(1, "texit is negative (unexpected)") ! shouldn't get here
    end if

  end subroutine

  !> @brief Brent's method applied to canonical face 1 (gamma = 0)
  function fbary1(bet) result(fb)
    ! dummy
    real(DP), intent(in) :: bet
    real(DP) :: fb
    ! local
    real(DP) :: t
    real(DP) :: alpt

    ! Evaluate gamma{t{beta}} = 1. - alpha{t{beta}} - beta
    call get_t_alpt(bet, t, alpt)
    fb = DONE - alpt - bet
  end function

  !> @brief Brent's method applied to canonical face 2 (alpha = 0)
  function fbary2(bet) result(fb)
    ! dummy
    real(DP), intent(in) :: bet
    real(DP) :: fb
    ! local
    real(DP) :: t
    real(DP) :: alpt

    ! Evaluate alpha{t{beta}}
    call get_t_alpt(bet, t, alpt)
    fb = alpt
  end function

  !> @brief Given beta evaluate t and alpha
  subroutine get_t_alpt(bet, t, alp)
    ! dummy
    real(DP), intent(in) :: bet
    real(DP) :: t
    real(DP) :: alp
    ! local
    real(DP) :: zerotol
    real(DP) :: dbet
    real(DP) :: z
    real(DP) :: waatlim
    real(DP) :: ewaatlim

    ! assumes ubet <> 0
    zerotol = 1d-10 ! todo AMP: consider tolerance
    waatlim = 50.0_DP
    ewaatlim = 5d+21 ! approx. e^waatlim

    ! Invert beta{t}: exp(wbb*t) = 1 + z, kept at least zerotol
    dbet = bet - betst
    z = wbb * dbet / ubet
    if (z < zerotol - DONE) then
      z = zerotol - DONE
      dbet = z * ubet / wbb
    end if
    t = dbet / ubet * log1prel(z)

    if (waa * t > waatlim) then
      alp = sign(ewaatlim, alp_at(waatlim / waa))
    else
      alp = alp_at(t)
    end if

  end subroutine

  !> @brief Find outflow interval
  subroutine get_bet_outflow_bary(vn1, vn2, betoutlo, betouthi)
    ! dummy
    real(DP) :: vn1
    real(DP) :: vn2
    real(DP) :: betoutlo
    real(DP) :: betouthi
    ! local
    real(DP) :: vndiff

    vndiff = vn2 - vn1
    if (vn1 .lt. DZERO) then
      ! Outflow at vn1 corner
      betoutlo = DZERO
      if (vn2 .le. DZERO) then
        ! Outflow along entire edge (except possibly no-flow right at vn2 corner)
        betouthi = DONE
      else
        ! Outflow along part of edge
        betouthi = -vn1 / vndiff
      end if
    else
      ! Outflow at vn2 corner
      betouthi = DONE
      if (vn1 .le. DZERO) then
        ! Outflow along entire edge (except possibly no-flow right at vn1 corner)
        betoutlo = DZERO
      else
        ! Outflow along part of edge
        betoutlo = -vn1 / vndiff
      end if
    end if

  end subroutine

  !> @brief Find trend of and limits on beta from beta{t} solution
  subroutine get_bet_soln_limits(beti, betsollo, betsolhi, ibettrend)
    ! dummy
    real(DP), intent(in) :: beti
    real(DP) :: betsollo
    real(DP) :: betsolhi
    integer(I4B), intent(inout) :: ibettrend

    ! Beta moves monotonically from beti in the direction of ubet. With
    ! wbb < 0 it approaches an asymptote; otherwise it is unbounded.
    if (ubet .gt. DZERO) then
      betsolhi = huge(DONE)
      betsollo = beti
      ibettrend = 1
    else if (ubet .lt. DZERO) then
      betsolhi = beti
      betsollo = -huge(DONE)
      ibettrend = -1
    else
      betsolhi = beti
      betsollo = beti
      ibettrend = 0
    end if
    if (ibettrend .ne. 0 .and. wbb .lt. DZERO) then
      if (ibettrend .gt. 0) then
        betsolhi = beti - ubet / wbb
      else
        betsollo = beti - ubet / wbb
      end if
    end if

  end subroutine

  !> @brief Use Brent's method with initial bounds on beta of betlo and bethi
  subroutine soln_brent(itriface, betlo, bethi, tol, &
                        texit, alpexit, betexit)
    ! dummy
    integer(I4B), intent(in) :: itriface
    real(DP) :: betlo
    real(DP) :: bethi
    real(DP), intent(in) :: tol
    real(DP) :: texit
    real(DP) :: alpexit
    real(DP) :: betexit
    ! local
    real(DP) :: blo
    real(DP) :: bhi
    procedure(f1d), pointer :: f

    ! assuming betlo and bethi bracket the root
    blo = betlo
    bhi = bethi
    if (itriface .eq. 1) then
      f => fbary1
      betexit = zero_br(blo, bhi, f, tol)
    else
      f => fbary2
      betexit = zero_br(blo, bhi, f, tol)
    end if
    call get_t_alpt(betexit, texit, alpexit)

  end subroutine

  !> @brief Use Chandrupatla's method with initial bounds on beta of betlo and bethi
  subroutine soln_chand(itriface, betlo, bethi, tol, &
                        texit, alpexit, betexit)
    ! dummy
    integer(I4B), intent(in) :: itriface
    real(DP) :: betlo
    real(DP) :: bethi
    real(DP), intent(in) :: tol
    real(DP) :: texit
    real(DP) :: alpexit
    real(DP) :: betexit
    ! local
    real(DP) :: blo
    real(DP) :: bhi
    procedure(f1d), pointer :: f

    ! note: assuming betlo and bethi bracket the root
    blo = betlo
    bhi = bethi
    if (itriface .eq. 1) then
      f => fbary1
      betexit = zero_ch(blo, bhi, f, tol)
    else
      f => fbary2
      betexit = zero_ch(blo, bhi, f, tol)
    end if
    call get_t_alpt(betexit, texit, alpexit)

  end subroutine

end module TernarySolveUtils
