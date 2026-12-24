!> @brief General-purpose hydrogeologic functions.
module HGeoUtilModule
  use KindModule, only: DP, I4B
  use ConstantsModule, only: DZERO, DONE, DTWO, DFOUR, DEIGHT, DEM6, DPI
  use MathUtilModule, only: bessel_k0e, bessel_k1e
  use PseudoInverseModule, only: pinv

  implicit none
  private
  public :: hyeff, pseudo_skin, slant_skin
  public :: hfb_conductance, hfb_fraction_removed

contains

  !> @brief Calculate the effective horizontal hydraulic conductivity from an
  !! ellipse using a specified direction (unit vector vg1, vg2, vg3)
  !!
  !! k11 is the hydraulic conductivity of the major ellipse axis
  !! k22 is the hydraulic conductivity of first minor axis
  !! k33 is the hydraulic conductivity of the second minor axis
  !! ang1 is the counter-clockwise rotation (radians) of the ellipse in
  !!   the (x, y) plane
  !! ang2 is the rotation of the conductivity ellipsoid upward or
  !!   downward from the (x, y) plane
  !! ang3 is the rotation of the conductivity ellipsoid about the major
  !!   axis
  !! vg1, vg2, and vg3 are the components of a unit vector in model coordinates
  !!   in the direction of the connection between cell n and m
  !!iavgmeth is the averaging method.  If zero, then use harmonic averaging.
  !!   if one, then use arithmetic averaging.
  !<
  function hyeff(k11, k22, k33, ang1, ang2, ang3, vg1, vg2, vg3, &
                 iavgmeth) result(K)
    ! -- return
    real(DP) :: K
    ! -- dummy
    real(DP), intent(in) :: k11
    real(DP), intent(in) :: k22
    real(DP), intent(in) :: k33
    real(DP), intent(in) :: ang1
    real(DP), intent(in) :: ang2
    real(DP), intent(in) :: ang3
    real(DP), intent(in) :: vg1
    real(DP), intent(in) :: vg2
    real(DP), intent(in) :: vg3
    integer(I4B), intent(in) :: iavgmeth
    ! -- local
    real(DP) :: s1, s2, s3, c1, c2, c3
    real(DP), dimension(3, 3) :: r
    real(DP) :: ve1, ve2, ve3
    real(DP) :: denom, dnum, d1, d2, d3
    !
    ! -- Sin and cos of angles
    s1 = sin(ang1)
    c1 = cos(ang1)
    s2 = sin(ang2)
    c2 = cos(ang2)
    s3 = sin(ang3)
    c3 = cos(ang3)
    !
    ! -- Rotation matrix
    r(1, 1) = c1 * c2
    r(1, 2) = c1 * s2 * s3 - s1 * c3
    r(1, 3) = -c1 * s2 * c3 - s1 * s3
    r(2, 1) = s1 * c2
    r(2, 2) = s1 * s2 * s3 + c1 * c3
    r(2, 3) = -s1 * s2 * c3 + c1 * s3
    r(3, 1) = s2
    r(3, 2) = -c2 * s3
    r(3, 3) = c2 * c3
    !
    ! -- Unit vector in direction of n-m connection in a local coordinate
    !    system aligned with the ellipse axes
    ve1 = r(1, 1) * vg1 + r(2, 1) * vg2 + r(3, 1) * vg3
    ve2 = r(1, 2) * vg1 + r(2, 2) * vg2 + r(3, 2) * vg3
    ve3 = r(1, 3) * vg1 + r(2, 3) * vg2 + r(3, 3) * vg3
    !
    ! -- Effective hydraulic conductivity calculated using harmonic (1)
    !    or arithmetic (2) weighting
    K = DZERO
    if (iavgmeth == 0) then
      !
      ! -- Arithmetic weighting.  If principal direction corresponds exactly with
      !    unit vector then set to principal direction.  Otherwise weight it.
      dnum = DONE
      d1 = ve1**2
      d2 = ve2**2
      d3 = ve3**2
      if (ve1 /= DZERO) then
        dnum = dnum * k11
        d2 = d2 * k11
        d3 = d3 * k11
      end if
      if (ve2 /= DZERO) then
        dnum = dnum * k22
        d1 = d1 * k22
        d3 = d3 * k22
      end if
      if (ve3 /= DZERO) then
        dnum = dnum * k33
        d1 = d1 * k33
        d2 = d2 * k33
      end if
      denom = d1 + d2 + d3
      if (denom > DZERO) K = dnum / denom
    else if (iavgmeth == 1) then
      ! -- arithmetic
      K = ve1**2 * k11 + ve2**2 * k22 + ve3**2 * k33
    end if

  end function hyeff

  !> @brief Pseudo-skin of a well open over part of a confined layer
  !!
  !! Steady solution of Yildiz and Cinar (1997, eqs. A-24 to A-26, A-34, and
  !! A-36 to A-38) for one or more open intervals with one well head.
  !<
  pure subroutine pseudo_skin(hwd, hbd, hpd, sd, sp, qd)
    ! -- dummy variables
    real(DP), intent(in) :: hwd !< (h / rw) sqrt(kh / kz)
    real(DP), dimension(:), intent(in) :: hbd !< interval bottom height, over h
    real(DP), dimension(:), intent(in) :: hpd !< interval length over h, greater than zero
    real(DP), dimension(:), intent(in) :: sd !< skin of each interval
    real(DP), intent(out) :: sp !< pseudo-skin
    real(DP), dimension(:), intent(out) :: qd !< flow fraction of each interval
    ! -- local variables
    real(DP), parameter :: tol = DEM6 !< bound on the series truncation error
    real(DP), parameter :: mmax = 1.0e8_DP !< limit on the number of series terms
    integer(I4B) :: nint
    integer(I4B) :: i
    integer(I4B) :: j
    integer(I4B) :: m
    integer(I4B) :: n
    real(DP) :: hpmin
    real(DP) :: hpt
    real(DP) :: lam
    real(DP) :: c
    real(DP) :: rm
    real(DP), dimension(size(hpd)) :: rz
    real(DP), dimension(size(hpd), size(hpd)) :: t
    real(DP), dimension(size(hpd) + 1, size(hpd) + 1) :: a
    real(DP), dimension(size(hpd) + 1, size(hpd) + 1) :: ainv
    !
    nint = size(hpd)
    hpmin = hpd(1)
    hpt = DZERO
    do i = 1, nint
      hpmin = min(hpmin, hpd(i))
      hpt = hpt + hpd(i)
      do j = 1, nint
        t(j, i) = DZERO
      end do
    end do
    !
    ! -- K0 / K1 tends to one, so a term is at most 4 hwd / (pi n**3) and the
    !    terms after m add less than tol to any coefficient
    rm = sqrt(DFOUR * hwd / (DPI**3 * hpmin**2 * tol))
    m = int(min(rm, mmax), I4B) + 1
    !
    ! -- series terms of the coefficients (eqs. A-25, A-26, A-36)
    do n = 1, m
      lam = n * DPI / hwd
      c = bessel_k_ratio(lam) / (real(n, DP)**2 * lam)
      do i = 1, nint
        rz(i) = sin(n * DPI * (hbd(i) + hpd(i))) - sin(n * DPI * hbd(i))
      end do
      do i = 1, nint
        do j = 1, i
          t(j, i) = t(j, i) + c * rz(j) * rz(i)
        end do
      end do
    end do
    !
    ! -- scale the coefficients and fill the lower triangle
    do i = 1, nint
      do j = 1, i
        t(j, i) = DTWO / (DPI**2 * hpd(j) * hpd(i)) * t(j, i)
        t(i, j) = t(j, i)
      end do
    end do
    !
    ! -- one interval carries all of the flow
    if (nint == 1) then
      qd(1) = DONE
      sp = t(1, 1)
      return
    end if
    !
    ! -- well head and interval flows (eq. A-24, with D = 0 and the skin of
    !    each interval on the diagonal); the right-hand side is one in the
    !    first row and zero elsewhere, so the solution is the first column of
    !    the inverse
    a(1, 1) = DZERO
    do i = 1, nint
      a(1, i + 1) = DONE
      a(i + 1, 1) = DONE
      do j = 1, nint
        a(j + 1, i + 1) = -t(j, i)
      end do
      a(i + 1, i + 1) = a(i + 1, i + 1) - sd(i) / hpd(i)
    end do
    ainv = pinv(a)
    !
    ! -- the well head is the total skin; remove the interval skins
    !    (eqs. A-33, A-35)
    sp = ainv(1, 1)
    do i = 1, nint
      qd(i) = ainv(i + 1, 1)
      sp = sp - qd(i) * sd(i) / hpt
    end do
  end subroutine pseudo_skin

  !> @brief Pseudo-skin of a slanted well that crosses a confined layer
  !!
  !! Besson (1990, eq. 39), which reduces to eq. 23 for kh = kv.
  !<
  pure function slant_skin(h, lw, rw, kh, kv) result(sg)
    ! -- dummy variables
    real(DP), intent(in) :: h !< layer thickness
    real(DP), intent(in) :: lw !< well length in the layer, not less than h
    real(DP), intent(in) :: rw !< well radius
    real(DP), intent(in) :: kh !< horizontal hydraulic conductivity
    real(DP), intent(in) :: kv !< vertical hydraulic conductivity
    ! -- return
    real(DP) :: sg
    ! -- local variables
    real(DP) :: alpha
    real(DP) :: gamma
    real(DP) :: cos_theta
    !
    alpha = sqrt(kh / kv)
    cos_theta = h / lw
    gamma = sqrt(DONE / alpha**2 + cos_theta**2 * (DONE - DONE / alpha**2))
    sg = log(DFOUR * rw / (lw * alpha * gamma)) + &
         cos_theta / gamma * &
         log(sqrt(lw * h) / (DFOUR * rw) * &
             DTWO * alpha * sqrt(gamma) / (DONE + DONE / gamma))
  end function slant_skin

  !> @brief Face conductance with a horizontal flow barrier
  !!
  !! A positive condhfb is the barrier conductance, in series with cond; zero
  !! or less is the negative of a multiplier of cond.
  !<
  pure function hfb_conductance(cond, condhfb) result(c)
    ! -- dummy variables
    real(DP), intent(in) :: cond !< face conductance without the barrier
    real(DP), intent(in) :: condhfb !< barrier conductance, or -multiplier
    ! -- return
    real(DP) :: c
    !
    if (condhfb > DZERO) then
      c = cond * condhfb / (cond + condhfb)
    else
      c = -cond * condhfb
    end if
  end function hfb_conductance

  !> @brief Fraction of the face conductance removed by a horizontal flow
  !! barrier
  !!
  !! cond * (1 - fraction) is hfb_conductance(cond, condhfb).
  !<
  pure function hfb_fraction_removed(cond, condhfb) result(fraction)
    ! -- dummy variables
    real(DP), intent(in) :: cond !< face conductance without the barrier
    real(DP), intent(in) :: condhfb !< barrier conductance, or -multiplier
    ! -- return
    real(DP) :: fraction
    !
    if (condhfb > DZERO) then
      fraction = cond / (cond + condhfb)
    else
      fraction = DONE + condhfb
    end if
  end function hfb_fraction_removed

  !> @brief Ratio K0(z) / K1(z) of the modified Bessel functions
  !!
  !! Asymptotic series of each function for z >= 15, where its error is about
  !! 1e-14.
  !<
  pure function bessel_k_ratio(z) result(r)
    ! -- dummy variables
    real(DP), intent(in) :: z !< argument, greater than zero
    real(DP) :: r
    ! -- local variables
    real(DP), parameter :: zasym = 15.0_DP !< asymptotic series above this
    integer(I4B), parameter :: nterm = 30 !< terms of the asymptotic series
    integer(I4B) :: k
    real(DP) :: a0
    real(DP) :: a1
    real(DP) :: s0
    real(DP) :: s1
    real(DP) :: f
    !
    if (z < zasym) then
      r = bessel_k0e(z) / bessel_k1e(z)
    else
      a0 = DONE
      a1 = DONE
      s0 = DONE
      s1 = DONE
      do k = 1, nterm
        f = real(2 * k - 1, DP)**2
        a0 = -a0 * f / (k * DEIGHT * z)
        a1 = a1 * (DFOUR - f) / (k * DEIGHT * z)
        s0 = s0 + a0
        s1 = s1 + a1
      end do
      r = s0 / s1
    end if
  end function bessel_k_ratio

end module HGeoUtilModule
