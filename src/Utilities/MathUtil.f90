module MathUtilModule
  use KindModule, only: DP, I4B, LGP
  use ErrorUtilModule, only: pstop
  use ConstantsModule, only: MAXCHARLEN, LENHUGELINE, &
                             DZERO, DPREC, DSAME, DHALF, DONE, DTWO, DTHREE, &
                             LINELENGTH, LENHUGELINE, VSUMMARY

  implicit none
  private
  public :: f1d, is_close, mod_offset, zero_ch, zero_br, &
            get_perturbation, arange, linspace, &
            bessel_k0, bessel_k1, bessel_k0e, bessel_k1e

  interface mod_offset
    module procedure :: mod_offset_int, mod_offset_dbl
  end interface mod_offset

  interface
    function f1d(x) result(fx)
      import DP
      real(DP), intent(in) :: x
      real(DP) :: fx
    end function
  end interface

contains

  !> @brief Check if a real value is approximately equal to another.
  !!
  !! By default the determination is symmetric in a and b, as in
  !! Python's math.isclose, with relative difference scaled by a
  !! factor of the larger absolute value of a and b. The formula
  !! is: abs(a - b) <= max(rtol * max(abs(a), abs(b)), atol).
  !!
  !! If symmetric is set to false the test is asymmetric in a and
  !! b, with b taken to be the reference value, and the alternate
  !! formula (abs(a - b) <= (atol + rtol * abs(b))) is used. This
  !! is the approach taken by numpy.allclose.
  !!
  !! Defaults for rtol and atol are DSAME and DZERO, respectively.
  !! If a or b are near 0 (especially if either is 0), an absolute
  !! tolerance suitable for the particular case should be provided.
  !! For a justification of a zero absolute tolerance default see:
  !! https://peps.python.org/pep-0485/#absolute-tolerance-default
  !<
  pure logical function is_close(a, b, rtol, atol, symmetric)
    ! dummy
    real(DP), intent(in) :: a !< first real
    real(DP), intent(in) :: b !< second real (reference value if asymmetric)
    real(DP), intent(in), optional :: rtol !< relative tolerance (default=DSAME)
    real(DP), intent(in), optional :: atol !< absolute tolerance (default=DZERO)
    logical(LGP), intent(in), optional :: symmetric !< toggle (a)symmetric comparison
    ! local
    real(DP) :: lrtol, latol
    logical(LGP) :: lsymmetric

    ! check for exact equality
    if (a == b) then
      is_close = .true.
      return
    end if

    ! process optional arguments
    if (.not. present(rtol)) then
      lrtol = DSAME
    else
      lrtol = rtol
    end if
    if (.not. present(atol)) then
      latol = DZERO
    else
      latol = atol
    end if
    if (.not. present(symmetric)) then
      lsymmetric = .true.
    else
      lsymmetric = symmetric
    end if

    if (lsymmetric) then
      ! "weak" symmetric test, https://peps.python.org/pep-0485/#which-symmetric-test
      is_close = abs(a - b) <= max(lrtol * max(abs(a), abs(b)), latol)
    else
      ! asymmetric, https://numpy.org/doc/stable/reference/generated/numpy.isclose.html
      is_close = (abs(a - b) <= (latol + lrtol * abs(b)))
    end if
  end function is_close

  !> @brief Modulo with offset for integer values.
  pure function mod_offset_int(a, n, d) result(mo)
    ! -- dummy
    integer(I4B), intent(in) :: a !< dividend
    integer(I4B), intent(in) :: n !< divisor
    integer(I4B), intent(in), optional :: d !< offset
    integer(I4B) :: mo
    ! -- local
    integer(I4B) :: ld

    if (present(d)) then
      ld = d
    else
      ld = 0
    end if
    mo = a - n * floor(real(a - ld) / n)
  end function mod_offset_int

  !> @brief Modulo with offset for double precision values.
  pure function mod_offset_dbl(a, n, d) result(mo)
    ! -- dummy
    real(DP), intent(in) :: a !< dividend
    real(DP), intent(in) :: n !< divisor
    real(DP), intent(in), optional :: d !< offset
    real(DP) :: mo
    ! -- local
    real(DP) :: ld

    if (present(d)) then
      ld = d
    else
      ld = 0
    end if
    mo = a - n * floor((a - ld) / n)
  end function mod_offset_dbl

  !> @brief Compute zeros on an interval using Chadrupatla's method
  !!
  !! A zero of the function f{x} is computed in the interval (x0, x1)
  !! given tolerance epsa using Chandrupatla's method. FORTRAN code based
  !! generally on pseudocode in Scherer, POJ (2013) "Computational Physics:
  !! Simulation of Classical and Quantum Systems," 2nd ed., Springer, New York.
  !<
  function zero_ch(x0, x1, f, epsa) result(z)
    ! -- dummy
    real(DP) :: x0, x1
    procedure(f1d), pointer, intent(in) :: f
    real(DP) :: epsa
    real(DP) :: z
    ! -- local
    real(DP) :: epsm
    real(DP) :: a, b, c, t
    real(DP) :: aminusb, cminusb
    real(DP) :: fa, fb, fc, fm, ft
    real(DP) :: faminusfb, fcminusfb
    real(DP) :: phi, philo, phihi
    real(DP) :: racb, rcab, rbca
    real(DP) :: tol, tl, tlc
    real(DP) :: xi, xm, xt

    epsm = epsilon(x0)
    b = x0
    a = x1
    c = x1
    aminusb = a - b
    fb = f(b)
    fa = f(a)
    fc = f(c)
    t = 5d-1

    ! check whether a or b is the solution
    if (fa == DZERO) then
      z = a
      return
    else if (fb == DZERO) then
      z = b
      return
    end if

    do while (.true.)
      xt = a - t * aminusb
      ft = f(xt)
      if (sign(ft, fa) == ft) then
        c = a
        fc = fa
        a = xt
        fa = ft
      else
        c = b
        b = a
        a = xt
        fc = fb
        fb = fa
        fa = ft
      end if
      aminusb = a - b
      cminusb = c - b
      faminusfb = fa - fb
      fcminusfb = fc - fb
      xm = a
      fm = fa
      if (dabs(fb) < dabs(fa)) then
        xm = b
        fm = fb
      end if
      tol = DTWO * epsm * dabs(xm) + epsa
      tl = tol / dabs(cminusb)
      if ((tl > 5d-1) .or. (fm == DZERO)) then
        z = xm
        return
      end if
      xi = aminusb / cminusb
      phi = faminusfb / fcminusfb
      philo = DONE - dsqrt(DONE - xi)
      phihi = dsqrt(xi)
      if ((phi > philo) .and. (phi < phihi)) then
        racb = fa / fcminusfb
        rcab = fc / faminusfb
        rbca = fb / (fc - fa)
        t = racb * (rcab - rbca * (c - a) / aminusb)
        if (t < tl) then
          t = tl
        else
          tlc = DONE - tl
          if (t > tlc) then
            t = tlc
          end if
        end if
      else
        t = 5d-1
      end if
    end do
  end function

  !> @brief Compute a zero of the function f(x) in the interval (x0, x1).
  !!
  !! A zero of the function  f(x)  is computed in the interval ax,bx.
  !!
  !! Input:
  !!
  !! ax     left endpoint of initial interval
  !! bx     right endpoint of initial interval
  !! f      function subprogram which evaluates f(x) for any x in
  !!        the interval  ax,bx
  !! tol    desired length of the interval of uncertainty of the
  !!        final result (.ge.0.)
  !!
  !! Output:
  !!
  !! zero_br abscissa approximating a zero of  f  in the interval ax,bx
  !!
  !!     it is assumed  that   f(ax)   and   f(bx)   have  opposite  signs
  !! this is checked, and an error message is printed if this is not
  !! satisfied.   zero_br  returns a zero  x  in the given interval
  !! ax,bx  to within a tolerance  4*macheps*abs(x)+tol, where macheps  is
  !! the  relative machine precision defined as the smallest representable
  !! number such that  1.+macheps .gt. 1.
  !!     this function subprogram is a slightly  modified  translation  of
  !! the algol 60 procedure  zero  given in  richard brent, algorithms for
  !! minimization without derivatives, prentice-hall, inc. (1973).
  !!
  !! This subroutine was obtained by the authors of MODFLOW 6 from
  !! netlib.org with the understanding that it is freely available. It
  !! has subsequently undergone minor modification to suit the current
  !! application.
  !<
  function zero_br(ax, bx, f, tol) result(z)
    ! -- dummy
    real(DP) :: ax, bx
    procedure(f1d), pointer, intent(in) :: f
    real(DP) :: tol
    real(DP) :: z
    ! -- local
    real(DP) :: eps
    real(DP) :: a, b, c, d, e, s, p, q
    real(DP) :: fa, fb, fc, r, tol1, xm
    logical(LGP) :: rs

    eps = epsilon(ax)
    tol1 = eps + DONE

    a = ax
    b = bx
    fa = f(a)
    fb = f(b)

    ! check if a or b is the solution
    if (fa == DZERO) then
      z = a
      return
    else if (fb == DZERO) then
      z = b
      return
    end if

    ! check that f(ax) and f(bx) have opposite sign
    if (fa * (fb / dabs(fb)) .ge. DZERO) &
      call pstop(1, 'f(ax) and f(bx) do not have different signs,')

    rs = .true. ! var reset
    do while (.true.)
      if (rs) then
        c = a
        fc = fa
        d = b - a
        e = d
      end if

      if (.not. (dabs(fc) .ge. dabs(fb))) then
        a = b
        b = c
        c = a
        fa = fb
        fb = fc
        fc = fa
      end if

      tol1 = DTWO * eps * dabs(b) + DHALF * tol
      xm = DHALF * (c - b)
      if ((dabs(xm) .le. tol1) .or. (fb .eq. DZERO)) then
        z = b
        return
      end if

      ! see if a bisection is forced
      if ((dabs(e) .ge. tol1) .and. (dabs(fa) .gt. dabs(fb))) then
        s = fb / fa
        if (a .ne. c) then
          ! inverse quadratic interpolation
          q = fa / fc
          r = fb / fc
          p = s * (DTWO * xm * q * (q - r) - (b - a) * (r - DONE))
          q = (q - DONE) * (r - DONE) * (s - DONE)
        else
          ! linear interpolation
          p = DTWO * xm * s
          q = DONE - s
        end if

        if (p .le. DZERO) then
          p = -p
        else
          q = -q
        end if
        s = e
        e = d
        if (((DTWO * p) .ge. (DTHREE * xm * q - dabs(tol1 * q))) .or. &
            (p .ge. dabs(DHALF * s * q))) then
          d = xm
          e = d
        else
          d = p / q
        end if
      else
        d = xm
        e = d
      end if

      a = b
      fa = fb

      if (dabs(d) .le. tol1) then
        if (xm .le. DZERO) then
          b = b - tol1
        else
          b = b + tol1
        end if
      else
        b = b + d
      end if

      fb = f(b)
      rs = (fb * (fc / dabs(fc))) .gt. DZERO
    end do
  end function zero_br

  !> @brief Calculate a numerical perturbation given the value of x
  !!
  !! Calculate a perturbation value to use for a numerical derivative
  !! calculation.  Taken from the book "Solving Nonlinear Equations with
  !! Newton's Method" 2003, by C.T. Kelley.  Method also used in the
  !! SWR Process for MODFLOW-2005.
  !<
  function get_perturbation(x) result(res)
    use ConstantsModule, only: DPRECSQRT, DONE
    real(DP), intent(in) :: x !< value that will be perturbed by the result
    real(DP) :: res !< calculated perturbation value
    res = DPRECSQRT * max(abs(x), DONE) * sign(DONE, x)
  end function get_perturbation

  !> @brief Return reals separated by the given step over the given interval.
  !!
  !! This function is designed to behave like NumPy's arange.
  !! Adapted from https://stackoverflow.com/a/65839162/6514033.
  !<
  pure function arange(start, stop, step) result(array)
    ! dummy
    real(DP), intent(in) :: start, stop
    real(DP), intent(in), optional :: step
    real(DP), allocatable :: array(:)
    ! local
    real(DP) :: lstep
    integer(I4B) :: i, n

    if (present(step)) then
      lstep = step
    else
      lstep = DONE
    end if

    if (lstep <= 0) then
      allocate (array(0))
    else
      n = ceiling((stop - start) / lstep)
      allocate (array(n))
      do i = 0, n - 1
        array(i + 1) = start + lstep * i
      end do
    end if
  end function arange

  !> @brief Return evenly spaced reals over the given interval.
  !!
  !! This function is designed to behave like NumPy's linspace.
  !! Adapted from https://stackoverflow.com/a/57211848/6514033.
  !<
  pure function linspace(start, stop, num) result(array)
    ! dummy
    real(DP), intent(in) :: start, stop
    integer(I4B), intent(in) :: num
    real(DP), allocatable :: array(:)
    ! local
    real(DP) :: range
    integer(I4B) :: i

    allocate (array(num))
    range = stop - start

    if (num == 0) return
    if (num == 1) then
      array(1) = start
      return
    end if
    do i = 1, num
      array(i) = start + range * (i - 1) / (num - 1)
    end do
  end function linspace

  !> @brief Modified Bessel function of the second kind of order zero, K0(x)
  !!
  !! Returns huge(x) for x not greater than zero.
  !<
  elemental function bessel_k0(x) result(v)
    real(DP), intent(in) :: x !< argument
    real(DP) :: v
    if (x <= DZERO) then
      v = huge(x)
    else
      v = exp(-x) * bessel_k_scaled(0, x)
    end if
  end function bessel_k0

  !> @brief Modified Bessel function of the second kind of order one, K1(x)
  !!
  !! Returns huge(x) for x not greater than zero.
  !<
  elemental function bessel_k1(x) result(v)
    real(DP), intent(in) :: x !< argument
    real(DP) :: v
    if (x <= DZERO) then
      v = huge(x)
    else
      v = exp(-x) * bessel_k_scaled(1, x)
    end if
  end function bessel_k1

  !> @brief Exponentially scaled modified Bessel function, exp(x) K0(x)
  !!
  !! Returns huge(x) for x not greater than zero.
  !<
  elemental function bessel_k0e(x) result(v)
    real(DP), intent(in) :: x !< argument
    real(DP) :: v
    if (x <= DZERO) then
      v = huge(x)
    else
      v = bessel_k_scaled(0, x)
    end if
  end function bessel_k0e

  !> @brief Exponentially scaled modified Bessel function, exp(x) K1(x)
  !!
  !! Returns huge(x) for x not greater than zero.
  !<
  elemental function bessel_k1e(x) result(v)
    real(DP), intent(in) :: x !< argument
    real(DP) :: v
    if (x <= DZERO) then
      v = huge(x)
    else
      v = bessel_k_scaled(1, x)
    end if
  end function bessel_k1e

  !> @brief Scaled modified Bessel function exp(x) K_nu(x) for nu = 0 or 1
  !!
  !! Trapezoid rule on exp(-x (cosh t - 1)) cosh(nu t) for t from 0 to
  !! infinity (DLMF 10.32.9; Trefethen and Weideman, 2014).
  !<
  pure function bessel_k_scaled(nu, x) result(v)
    integer(I4B), intent(in) :: nu !< order, 0 or 1
    real(DP), intent(in) :: x !< argument, greater than zero
    real(DP) :: v
    ! -- local
    real(DP), parameter :: euler = 0.57721566490153286_DP !< Euler's constant
    real(DP), parameter :: xsmall = 1.0e-10_DP !< below this, series terms
    real(DP), parameter :: hmax = 0.25_DP !< largest step
    real(DP), parameter :: hfac = 0.4_DP !< step is hfac / sqrt(x) for large x
    real(DP), parameter :: rtol = 1.0e-18_DP !< relative size of last term
    integer(I4B), parameter :: kmax = 100000 !< limit on the number of terms
    integer(I4B) :: k
    real(DP) :: h
    real(DP) :: t
    real(DP) :: e
    real(DP) :: term
    real(DP) :: s
    !
    ! -- leading terms of the series for small x
    if (x < xsmall) then
      if (nu == 0) then
        v = -(log(DHALF * x) + euler)
      else
        v = DONE / x
      end if
      v = v * exp(x)
      return
    end if
    !
    ! -- trapezoid rule, accurate to about 1e-15 for x from 1e-14 to 1e8;
    !    the step shrinks as 1 / sqrt(x) because the integrand narrows,
    !    cosh(t) - 1 is written as 2 sinh(t / 2)**2 to keep its precision for
    !    small t, and the sum stops past the peak of the integrand once the
    !    terms are negligible
    h = min(hmax, hfac / sqrt(x))
    s = DHALF
    do k = 1, kmax
      t = k * h
      e = DTWO * x * sinh(DHALF * t)**2
      if (nu == 0) then
        term = exp(-e)
      else
        term = DHALF * (exp(t - e) + exp(-t - e))
      end if
      s = s + term
      if (term < rtol * s .and. e > DONE) exit
    end do
    v = h * s
  end function bessel_k_scaled

end module MathUtilModule
