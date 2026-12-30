!> @brief General-purpose hydrogeologic functions.
module HGeoUtilModule
  use KindModule, only: DP, I4B, LGP
  use ConstantsModule, only: DZERO, DHALF, DONE, DTWO, DTHREE, DFOUR, DSIX, &
                             DEIGHT, DEM6, DPI
  use MathUtilModule, only: bessel_k0e, bessel_k1e
  use PseudoInverseModule, only: pinv

  implicit none
  private
  public :: hyeff, pseudo_skin, slant_skin
  public :: hfb_conductance_fraction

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
  !! A-36 to A-38) for one or more open intervals, which must not overlap, with
  !! one well head. The large-argument part of K0 / K1 is summed in closed form.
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
    real(DP) :: g
    real(DP) :: qsum
    real(DP), dimension(size(hpd)) :: rz
    real(DP), dimension(size(hpd)) :: zc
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
    ! -- interval centers
    do i = 1, nint
      zc(i) = hbd(i) + DHALF * hpd(i)
    end do
    !
    ! -- K0 / K1 = 1 - 1 / (2 lam) + r with |r| <= 3 / (8 lam**2); the first
    !    two parts are summed in closed form below, and the terms of r after m
    !    add less than tol to any coefficient
    g = hwd / DPI
    rm = (DTHREE * g**3 / (DFOUR * DPI**2 * hpmin**2 * tol))**0.25_DP
    m = int(min(rm, mmax), I4B) + 1
    !
    ! -- series terms of the coefficients (eqs. A-25, A-26, A-36), with
    !    sin(n pi (b + p)) - sin(n pi b) = 2 cos(n pi zc) sin(n pi p / 2),
    !    summed from the smallest terms because the first terms are large
    do n = m, 1, -1
      lam = n * DPI / hwd
      c = (bessel_k_ratio(lam) - DONE + DHALF / lam) / (real(n, DP)**2 * lam)
      do i = 1, nint
        rz(i) = DTWO * cos(n * DPI * zc(i)) * sin(DHALF * n * DPI * hpd(i))
      end do
      do i = 1, nint
        do j = 1, i
          t(j, i) = t(j, i) + c * rz(j) * rz(i)
        end do
      end do
    end do
    !
    ! -- closed-form sums of the 1 and -1 / (2 lam) parts
    do i = 1, nint
      do j = 1, i
        t(j, i) = t(j, i) + &
                  g * cos3_pair_sum(hbd(j), hpd(j), hbd(i), hpd(i)) - &
                  DHALF * g**2 * cos4_pair_sum(hbd(j), hpd(j), hbd(i), hpd(i), &
                                               i == j)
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
    ! -- flow fractions, scaled to sum to one as the first equation requires
    qsum = DZERO
    do i = 1, nint
      qsum = qsum + ainv(i + 1, 1)
    end do
    !
    ! -- the well head is the total skin; remove the interval skins
    !    (eqs. A-33, A-35)
    sp = ainv(1, 1)
    do i = 1, nint
      qd(i) = ainv(i + 1, 1) / qsum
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

  !> @brief Fraction of the face conductance left by a horizontal flow barrier
  !!
  !! barrier is the barrier conductance when the hydraulic characteristic
  !! (HYDCHR) is positive, and HYDCHR itself when it is zero or less.
  !<
  pure function hfb_conductance_fraction(face_cond, barrier) result(fraction)
    ! -- dummy variables
    real(DP), intent(in) :: face_cond !< face conductance without the barrier
    real(DP), intent(in) :: barrier !< barrier conductance, or HYDCHR <= 0
    ! -- return
    real(DP) :: fraction
    !
    if (barrier > DZERO) then
      ! -- a barrier conductance in series with the face conductance
      fraction = barrier / (face_cond + barrier)
    else
      ! -- HYDCHR is the negative of a multiplier of the face conductance
      fraction = -barrier
    end if
  end function hfb_conductance_fraction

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

  !> @brief Sum over n of rz_j rz_i / n**3, without cancellation
  !!
  !! (pi**2 / 2) times the integral of cos1(pi |x - y|) + cos1(pi (x + y))
  !! over intervals i and j, which must be the same or not overlap.
  !<
  pure function cos3_pair_sum(bj, lenj, bi, leni) result(s)
    ! -- dummy variables
    real(DP), intent(in) :: bj !< bottom of interval j, over h
    real(DP), intent(in) :: lenj !< length of interval j, over h
    real(DP), intent(in) :: bi !< bottom of interval i, over h
    real(DP), intent(in) :: leni !< length of interval i, over h
    real(DP) :: s
    ! -- local variables
    integer(I4B) :: k
    real(DP) :: plo
    real(DP) :: phi
    real(DP) :: sc
    real(DP) :: tc
    real(DP) :: d
    real(DP) :: u0
    real(DP) :: u1
    real(DP) :: w0
    real(DP) :: w1
    real(DP) :: wz
    real(DP) :: jplus
    real(DP) :: jminus
    real(DP), dimension(4) :: vp
    real(DP), dimension(4) :: vm
    real(DP), dimension(4) :: wp
    !
    plo = min(lenj, leni)
    phi = max(lenj, leni)
    wp(1) = DZERO
    wp(2) = plo
    wp(3) = plo
    wp(4) = DZERO
    !
    ! -- x + y = sc + v for v from 0 to lenj + leni, and 2 - (x + y) = tc - v;
    !    tc is built from the gaps to the top, which keeps its small value
    !    accurate when both intervals reach the top; 2 - sc rounds it
    sc = bj + bi
    tc = (DONE - bj - lenj) + (DONE - bi - leni) + lenj + leni
    vp(1) = DZERO
    vp(2) = plo
    vp(3) = phi
    vp(4) = lenj + leni
    jplus = DZERO
    do k = 1, 3
      jplus = jplus + cos1_integral(sc + vp(k), tc - vp(k), vp(k + 1) - vp(k), &
                                    wp(k), wp(k + 1))
    end do
    !
    ! -- x - y = d + v for v from -leni to lenj, split where x - y = 0
    d = bj - bi
    vm(1) = -leni
    vm(2) = -leni + plo
    vm(3) = lenj - plo
    vm(4) = lenj
    jminus = DZERO
    do k = 1, 3
      u0 = d + vm(k)
      u1 = d + vm(k + 1)
      if (u1 <= u0) cycle
      w0 = wp(k)
      w1 = wp(k + 1)
      if (u0 < DZERO .and. u1 > DZERO) then
        wz = w0 - (w1 - w0) * u0 / (u1 - u0)
        jminus = jminus + cos1_integral(DZERO, DTWO, -u0, wz, w0) + &
                 cos1_integral(DZERO, DTWO, u1, wz, w1)
      else if (u1 <= DZERO) then
        jminus = jminus + cos1_integral(-u1, DTWO + u1, vm(k + 1) - vm(k), w1, w0)
      else
        jminus = jminus + cos1_integral(u0, DTWO - u0, vm(k + 1) - vm(k), w0, w1)
      end if
    end do
    s = DHALF * DPI**2 * (jminus + jplus)
  end function cos3_pair_sum

  !> @brief Integral of w(s) cos1(pi s), cos1(pi s) = -ln(2 sin(pi s / 2))
  !!
  !! Logarithms at s = 0 and 2 are integrated exactly near them, the rest by
  !! 10-point Gauss-Legendre quadrature.
  !<
  pure function cos1_integral(s0, t0, h, w0, w1) result(v)
    ! -- dummy variables
    real(DP), intent(in) :: s0 !< start of the piece, at least zero
    real(DP), intent(in) :: t0 !< 2 - s0
    real(DP), intent(in) :: h !< length of the piece
    real(DP), intent(in) :: w0 !< weight at s0
    real(DP), intent(in) :: w1 !< weight at s0 + h
    real(DP) :: v
    ! -- local variables
    real(DP), dimension(5), parameter :: gx = [0.14887433898163122_DP, &
                                               0.43339539412924716_DP, &
                                               0.67940956829902444_DP, &
                                               0.86506336668898454_DP, &
                                               0.97390652851717174_DP] !< Gauss-Legendre nodes on [0, 1]
    real(DP), dimension(5), parameter :: gw = [0.29552422471475304_DP, &
                                               0.26926671930999685_DP, &
                                               0.21908636251598226_DP, &
                                               0.14945134915058050_DP, &
                                               0.06667134430868729_DP] !< their weights
    integer(I4B) :: k
    integer(I4B) :: l
    logical(LGP) :: near0
    logical(LGP) :: near2
    real(DP) :: beta
    real(DP) :: x
    real(DP) :: s
    real(DP) :: t
    real(DP) :: g
    !
    v = DZERO
    if (h <= DZERO) return
    near0 = s0 < h
    near2 = t0 - h < h
    beta = (w1 - w0) / h
    do k = 1, 5
      do l = 1, 2
        x = DHALF * h * (DONE + merge(gx(k), -gx(k), l == 1))
        s = s0 + x
        t = t0 - x
        ! -- cos1, without the logarithms that are integrated exactly
        g = -log(DTWO * sin(DHALF * DPI * min(s, t)) / (s * t))
        if (.not. near0) g = g - log(s)
        if (.not. near2) g = g - log(t)
        v = v + DHALF * h * gw(k) * (w0 + beta * x) * g
      end do
    end do
    if (near0) v = v + neg_log_moment(s0, s0 + h, w0 - beta * s0, beta)
    if (near2) v = v + neg_log_moment(t0 - h, t0, w0 + beta * t0, -beta)
  end function cos1_integral

  !> @brief Integral of (a + b t) (-ln t) for t from t0 to t1, with t0 >= 0
  !<
  pure function neg_log_moment(t0, t1, a, b) result(v)
    real(DP), intent(in) :: t0 !< lower limit
    real(DP), intent(in) :: t1 !< upper limit
    real(DP), intent(in) :: a !< constant coefficient
    real(DP), intent(in) :: b !< linear coefficient
    real(DP) :: v
    v = log_moment_antiderivative(t0, a, b) - &
        log_moment_antiderivative(t1, a, b)
  end function neg_log_moment

  !> @brief Antiderivative of (a + b t) ln t, zero at t = 0
  !<
  pure function log_moment_antiderivative(t, a, b) result(f)
    real(DP), intent(in) :: t !< argument, at least zero
    real(DP), intent(in) :: a !< constant coefficient
    real(DP), intent(in) :: b !< linear coefficient
    real(DP) :: f
    real(DP) :: lt
    f = DZERO
    if (t <= DZERO) return
    lt = log(t)
    f = a * (t * lt - t) + b * (DHALF * t * t * lt - DHALF * DHALF * t * t)
  end function log_moment_antiderivative

  !> @brief Sum over n of rz_j rz_i / n**4, without cancellation
  !!
  !! (pi**2 / 2) times the integral of cos_sum2(|x - y|) + cos_sum2(x + y)
  !! over intervals i and j, which must be the same or not overlap.
  !<
  pure function cos4_pair_sum(bj, lenj, bi, leni, same) result(s)
    ! -- dummy variables
    real(DP), intent(in) :: bj !< bottom of interval j, over h
    real(DP), intent(in) :: lenj !< length of interval j, over h
    real(DP), intent(in) :: bi !< bottom of interval i, over h
    real(DP), intent(in) :: leni !< length of interval i, over h
    logical(LGP), intent(in) :: same !< intervals i and j are the same
    real(DP) :: s
    ! -- local variables
    real(DP), parameter :: g1 = DHALF - DHALF / sqrt(DTHREE) !< Gauss point
    real(DP), dimension(2), parameter :: gauss = [g1, DONE - g1]
    integer(I4B) :: k
    integer(I4B) :: l
    real(DP) :: x
    real(DP) :: y
    real(DP) :: splus
    real(DP) :: sminus
    !
    splus = DZERO
    sminus = DZERO
    do k = 1, 2
      x = bj + gauss(k) * lenj
      do l = 1, 2
        y = bi + gauss(l) * leni
        splus = splus + cos_sum2(x + y)
        if (.not. same) sminus = sminus + cos_sum2(abs(x - y))
      end do
    end do
    splus = DHALF * DHALF * lenj * leni * splus
    if (same) then
      ! -- integral of cos_sum2(|x - y|) over one interval, in closed form
      sminus = DPI**2 * &
               (lenj**2 / DSIX - lenj**3 / DSIX + lenj**4 / (DFOUR * DSIX))
    else
      sminus = DHALF * DHALF * lenj * leni * sminus
    end if
    s = DHALF * DPI**2 * (splus + sminus)
  end function cos4_pair_sum

  !> @brief Sum of cos(n pi u) / n**2 for n >= 1, for 0 <= u <= 2
  !<
  pure function cos_sum2(u) result(s)
    real(DP), intent(in) :: u !< argument over pi
    real(DP) :: s
    s = DPI**2 * (DONE / DSIX - DHALF * u + DHALF * DHALF * u * u)
  end function cos_sum2

end module HGeoUtilModule
