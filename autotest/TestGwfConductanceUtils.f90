module TestGwfConductanceUtils
  use KindModule, only: I4B, DP
  use ConstantsModule, only: DZERO, DONE, C3D_VERTICAL, C3D_HORIZONTAL, &
                             C3D_STAGGERED
  use testdrive, only: check, error_type, new_unittest, unittest_type
  use MathUtilModule, only: is_close
  use GwfConductanceUtilsModule, only: hcond, vcond, condmean, thksatnm, &
                                       staggered_thkfrac, flow_area, &
                                       CCOND_HMEAN, CCOND_LMEAN, &
                                       CCOND_AMTLMK, CCOND_AMTHMK
  implicit none
  private
  public :: collect_gwfconductanceutils

  ! -- two cells used by most tests, with their top, bottom, and saturated
  !    fraction: n from 0 to 10 and m from 4 to 12, so a staggered connection
  !    overlaps from 4 to 10
  real(DP), parameter :: TOPN = 10.0_DP
  real(DP), parameter :: BOTN = 0.0_DP
  real(DP), parameter :: TOPM = 12.0_DP
  real(DP), parameter :: BOTM = 4.0_DP
  real(DP), parameter :: SATN = 0.8_DP !< water level 8 in cell n
  real(DP), parameter :: SATM = 0.6_DP !< water level 8.8 in cell m

contains

  subroutine collect_gwfconductanceutils(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)
    testsuite = [ &
                new_unittest("thksatnm_confined", test_thksatnm_confined), &
                new_unittest("thksatnm_upstream", test_thksatnm_upstream), &
                new_unittest("thksatnm_convertible", &
                             test_thksatnm_convertible), &
                new_unittest("staggered_thkfrac", test_staggered_thkfrac), &
                new_unittest("flow_area", test_flow_area), &
                new_unittest("condmean", test_condmean), &
                new_unittest("hcond", test_hcond), &
                new_unittest("vcond", test_vcond) &
                ]
  end subroutine collect_gwfconductanceutils

  !> @brief Inactive and non-convertible cells
  subroutine test_thksatnm_confined(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: thk
    !
    ! -- an inactive cell gives no thickness
    thk = thksatnm(0, 1, 0, 0, 0, C3D_HORIZONTAL, DZERO, DZERO, DONE, DONE, &
                   TOPN, TOPM, BOTN, BOTM)
    call check(error, is_close(thk, DZERO), "inactive cell")
    if (allocated(error)) return
    thk = thksatnm(1, 0, 0, 0, 0, C3D_HORIZONTAL, DZERO, DZERO, DONE, DONE, &
                   TOPN, TOPM, BOTN, BOTM)
    call check(error, is_close(thk, DZERO), "cell m inactive")
    if (allocated(error)) return
    !
    ! -- the mean of the two cell thicknesses, (10 + 8) / 2
    thk = thksatnm(1, 1, 0, 0, 0, C3D_HORIZONTAL, DZERO, DZERO, DONE, DONE, &
                   TOPN, TOPM, BOTN, BOTM)
    call check(error, is_close(thk, 9.0_DP), "confined horizontal")
    if (allocated(error)) return
    !
    ! -- a staggered connection uses the overlap, 10 - 4
    thk = thksatnm(1, 1, 0, 0, 0, C3D_STAGGERED, DZERO, DZERO, DONE, DONE, &
                   TOPN, TOPM, BOTN, BOTM)
    call check(error, is_close(thk, 6.0_DP), "confined staggered")
    if (allocated(error)) return
    !
    ! -- cells that do not overlap give no thickness
    thk = thksatnm(1, 1, 0, 0, 0, C3D_STAGGERED, DZERO, DZERO, DONE, DONE, &
                   TOPN, 20.0_DP, BOTN, 12.0_DP)
    call check(error, is_close(thk, DZERO), "staggered without overlap")
  end subroutine test_thksatnm_confined

  !> @brief Upstream weighting uses the saturated thickness of the upstream
  !! cell, and the larger one for equal heads
  subroutine test_thksatnm_upstream(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: thk
    !
    ! -- n upstream: 0.8 * 10
    thk = thksatnm(1, 1, 1, 1, 1, C3D_HORIZONTAL, 8.0_DP, 6.0_DP, SATN, SATM, &
                   TOPN, TOPM, BOTN, BOTM)
    call check(error, is_close(thk, 8.0_DP), "cell n upstream")
    if (allocated(error)) return
    !
    ! -- m upstream: 0.6 * 8
    thk = thksatnm(1, 1, 1, 1, 1, C3D_HORIZONTAL, 6.0_DP, 8.0_DP, SATN, SATM, &
                   TOPN, TOPM, BOTN, BOTM)
    call check(error, is_close(thk, 4.8_DP), "cell m upstream")
    if (allocated(error)) return
    !
    ! -- equal heads: the larger of 8 and 4.8
    thk = thksatnm(1, 1, 1, 1, 1, C3D_HORIZONTAL, 8.0_DP, 8.0_DP, SATN, SATM, &
                   TOPN, TOPM, BOTN, BOTM)
    call check(error, is_close(thk, 8.0_DP), "equal heads")
    if (allocated(error)) return
    !
    ! -- equal heads, cell m thicker: the larger of 0.6 * 10 and 0.8 * 8
    thk = thksatnm(1, 1, 1, 1, 1, C3D_HORIZONTAL, 8.0_DP, 8.0_DP, SATM, SATN, &
                   TOPN, TOPM, BOTN, BOTM)
    call check(error, is_close(thk, 6.4_DP), "equal heads, cell m thicker")
  end subroutine test_thksatnm_upstream

  !> @brief Convertible cells without upstream weighting
  subroutine test_thksatnm_convertible(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: thk
    !
    ! -- the mean saturated thickness, (8 + 4.8) / 2
    thk = thksatnm(1, 1, 1, 1, 0, C3D_HORIZONTAL, DZERO, DZERO, SATN, SATM, &
                   TOPN, TOPM, BOTN, BOTM)
    call check(error, is_close(thk, 6.4_DP), "convertible horizontal")
    if (allocated(error)) return
    !
    ! -- one convertible cell is enough to use the saturated thicknesses
    thk = thksatnm(1, 1, 1, 0, 0, C3D_HORIZONTAL, DZERO, DZERO, SATN, SATM, &
                   TOPN, TOPM, BOTN, BOTM)
    call check(error, is_close(thk, 6.4_DP), "one convertible cell")
    if (allocated(error)) return
    !
    ! -- staggered: water levels 8 and 8.8 above the sill bottom at 4,
    !    (4 + 4.8) / 2
    thk = thksatnm(1, 1, 1, 1, 0, C3D_STAGGERED, DZERO, DZERO, SATN, SATM, &
                   TOPN, TOPM, BOTN, BOTM)
    call check(error, is_close(thk, 4.4_DP), "convertible staggered")
  end subroutine test_thksatnm_convertible

  !> @brief Saturated thickness of a cell within the overlap of a staggered
  !! connection
  subroutine test_staggered_thkfrac(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: thk
    !
    ! -- full: the overlap, 10 - 4
    thk = staggered_thkfrac(TOPN, BOTN, DONE, TOPM, BOTM)
    call check(error, is_close(thk, 6.0_DP), "full cell")
    if (allocated(error)) return
    !
    ! -- full cell m: water level 12 is cut at the top of the overlap, 10 - 4
    thk = staggered_thkfrac(TOPM, BOTM, DONE, TOPN, BOTN)
    call check(error, is_close(thk, 6.0_DP), "full cell above the overlap")
    if (allocated(error)) return
    !
    ! -- water level 8: 8 - 4
    thk = staggered_thkfrac(TOPN, BOTN, SATN, TOPM, BOTM)
    call check(error, is_close(thk, 4.0_DP), "partly saturated")
    if (allocated(error)) return
    !
    ! -- water level 3, below the overlap
    thk = staggered_thkfrac(TOPN, BOTN, 0.3_DP, TOPM, BOTM)
    call check(error, is_close(thk, DZERO), "below the overlap")
  end subroutine test_staggered_thkfrac

  !> @brief Saturated flow area of a cell face
  subroutine test_flow_area(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: hwva = 5.0_DP
    real(DP) :: area
    !
    ! -- a vertical connection uses the area as given
    area = flow_area(C3D_VERTICAL, hwva, TOPN, BOTN, SATN, TOPM, BOTM)
    call check(error, is_close(area, hwva), "vertical")
    if (allocated(error)) return
    !
    ! -- 0.8 * 10 * 5
    area = flow_area(C3D_HORIZONTAL, hwva, TOPN, BOTN, SATN, TOPM, BOTM)
    call check(error, is_close(area, 40.0_DP), "horizontal")
    if (allocated(error)) return
    !
    ! -- (8 - 4) * 5
    area = flow_area(C3D_STAGGERED, hwva, TOPN, BOTN, SATN, TOPM, BOTM)
    call check(error, is_close(area, 20.0_DP), "staggered")
  end subroutine test_flow_area

  !> @brief The four averaging methods for the conductance between two cells
  subroutine test_condmean(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: cl = 5.0_DP !< distance from each center to the face
    real(DP), parameter :: width = 20.0_DP !< twice (cl1 + cl2), so the ratio shows
    real(DP), parameter :: ln4 = log(4.0_DP)
    real(DP) :: cond
    !
    ! -- harmonic mean, equal cells: K b W / (cl1 + cl2) = 2 * 10 * 20 / 10
    cond = condmean(2.0_DP, 2.0_DP, 10.0_DP, 10.0_DP, cl, cl, width, &
                    CCOND_HMEAN)
    call check(error, is_close(cond, 40.0_DP), "harmonic, equal cells")
    if (allocated(error)) return
    !
    ! -- harmonic mean of transmissivities 10 and 40: 20 * 400 / 250
    cond = condmean(DONE, 4.0_DP, 10.0_DP, 10.0_DP, cl, cl, width, &
                    CCOND_HMEAN)
    call check(error, is_close(cond, 32.0_DP), "harmonic")
    if (allocated(error)) return
    !
    ! -- a zero transmissivity gives no conductance
    cond = condmean(DONE, DZERO, 10.0_DP, 10.0_DP, cl, cl, width, &
                    CCOND_HMEAN)
    call check(error, is_close(cond, DZERO), "harmonic, zero K")
    if (allocated(error)) return
    !
    ! -- logarithmic mean of transmissivities 10 and 40, 30 / ln 4, times
    !    20 / 10
    cond = condmean(DONE, 4.0_DP, 10.0_DP, 10.0_DP, cl, cl, width, &
                    CCOND_LMEAN)
    call check(error, is_close(cond, 60.0_DP / ln4), "logarithmic")
    if (allocated(error)) return
    !
    ! -- nearly equal transmissivities use the arithmetic mean, 10.005, times
    !    20 / 10
    cond = condmean(DONE, 1.001_DP, 10.0_DP, 10.0_DP, cl, cl, width, &
                    CCOND_LMEAN)
    call check(error, is_close(cond, 20.01_DP), "logarithmic, near equal")
    if (allocated(error)) return
    !
    ! -- logarithmic-mean K (3 / ln 4) and mean thickness 15, times 20 / 10
    cond = condmean(DONE, 4.0_DP, 10.0_DP, 20.0_DP, cl, cl, width, &
                    CCOND_AMTLMK)
    call check(error, is_close(cond, 30.0_DP * 3.0_DP / ln4), &
               "arithmetic thickness, logarithmic K")
    if (allocated(error)) return
    !
    ! -- harmonic-mean K (4 / 25) and mean thickness 15: 0.16 * 15 * 20
    cond = condmean(DONE, 4.0_DP, 10.0_DP, 20.0_DP, cl, cl, width, &
                    CCOND_AMTHMK)
    call check(error, is_close(cond, 48.0_DP), &
               "arithmetic thickness, harmonic K")
    if (allocated(error)) return
    !
    ! -- unequal distances to the face (2 and 8): harmonic mean of
    !    transmissivities 10 and 40, 20 * 400 / (10 * 8 + 40 * 2)
    cond = condmean(DONE, 4.0_DP, 10.0_DP, 10.0_DP, 2.0_DP, 8.0_DP, width, &
                    CCOND_HMEAN)
    call check(error, is_close(cond, 50.0_DP), "harmonic, unequal distances")
    if (allocated(error)) return
    !
    ! -- unequal distances: harmonic-mean K 4 / (1 * 8 + 4 * 2) and mean
    !    thickness 15, 0.25 * 15 * 20
    cond = condmean(DONE, 4.0_DP, 10.0_DP, 20.0_DP, 2.0_DP, 8.0_DP, width, &
                    CCOND_AMTHMK)
    call check(error, is_close(cond, 75.0_DP), &
               "arithmetic thickness, harmonic K, unequal distances")
    if (allocated(error)) return
    !
    ! -- the larger transmissivity first gives the same logarithmic mean
    cond = condmean(4.0_DP, DONE, 10.0_DP, 10.0_DP, cl, cl, width, &
                    CCOND_LMEAN)
    call check(error, is_close(cond, 60.0_DP / ln4), "logarithmic, K1 > K2")
    if (allocated(error)) return
    !
    ! -- unequal distances (2 and 8) with the same sum give the same values
    cond = condmean(DONE, 4.0_DP, 10.0_DP, 10.0_DP, 2.0_DP, 8.0_DP, width, &
                    CCOND_LMEAN)
    call check(error, is_close(cond, 60.0_DP / ln4), &
               "logarithmic, unequal distances")
    if (allocated(error)) return
    cond = condmean(DONE, 4.0_DP, 10.0_DP, 20.0_DP, 2.0_DP, 8.0_DP, width, &
                    CCOND_AMTLMK)
    call check(error, is_close(cond, 30.0_DP * 3.0_DP / ln4), &
               "arithmetic thickness, logarithmic K, unequal distances")
    if (allocated(error)) return
    !
    ! -- a zero K gives no conductance with the other three methods; for the
    !    harmonic-mean K, both are zero so that the denominator is zero too
    cond = condmean(DONE, DZERO, 10.0_DP, 10.0_DP, cl, cl, width, &
                    CCOND_LMEAN)
    call check(error, is_close(cond, DZERO), "logarithmic, zero K")
    if (allocated(error)) return
    cond = condmean(DONE, DZERO, 10.0_DP, 10.0_DP, cl, cl, width, &
                    CCOND_AMTLMK)
    call check(error, is_close(cond, DZERO), &
               "arithmetic thickness, logarithmic K, zero K")
    if (allocated(error)) return
    cond = condmean(DZERO, DZERO, 10.0_DP, 10.0_DP, cl, cl, width, &
                    CCOND_AMTHMK)
    call check(error, is_close(cond, DZERO), &
               "arithmetic thickness, harmonic K, zero K")
  end subroutine test_condmean

  !> @brief Horizontal conductance for inactive, confined, upstream-weighted,
  !! and convertible cells
  subroutine test_hcond(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: condsat = 7.5_DP
    real(DP), parameter :: hk = 2.0_DP !< K of both cells
    real(DP), parameter :: cl = 5.0_DP !< distance from each center to the face
    real(DP), parameter :: width = 10.0_DP
    real(DP), parameter :: hn = 8.0_DP
    real(DP), parameter :: hm = 6.0_DP
    real(DP) :: cond
    !
    cond = hcond(0, 1, 0, 0, 0, C3D_HORIZONTAL, CCOND_HMEAN, condsat, hn, hm, &
                 SATN, SATM, hk, hk, TOPN, TOPM, BOTN, BOTM, cl, cl, width)
    call check(error, is_close(cond, DZERO), "inactive cell")
    if (allocated(error)) return
    cond = hcond(1, 0, 0, 0, 0, C3D_HORIZONTAL, CCOND_HMEAN, condsat, hn, hm, &
                 SATN, SATM, hk, hk, TOPN, TOPM, BOTN, BOTM, cl, cl, width)
    call check(error, is_close(cond, DZERO), "cell m inactive")
    if (allocated(error)) return
    !
    cond = hcond(1, 1, 0, 0, 0, C3D_HORIZONTAL, CCOND_HMEAN, condsat, hn, hm, &
                 SATN, SATM, hk, hk, TOPN, TOPM, BOTN, BOTM, cl, cl, width)
    call check(error, is_close(cond, condsat), "confined")
    if (allocated(error)) return
    !
    ! -- upstream weighting does not apply to confined cells
    cond = hcond(1, 1, 0, 0, 1, C3D_HORIZONTAL, CCOND_HMEAN, condsat, hn, hm, &
                 SATN, SATM, hk, hk, TOPN, TOPM, BOTN, BOTM, cl, cl, width)
    call check(error, is_close(cond, condsat), "confined, upstream weighting")
    if (allocated(error)) return
    !
    ! -- upstream weighting, n upstream: 0.8 * 7.5
    cond = hcond(1, 1, 1, 1, 1, C3D_HORIZONTAL, CCOND_HMEAN, condsat, hn, hm, &
                 SATN, SATM, hk, hk, TOPN, TOPM, BOTN, BOTM, cl, cl, width)
    call check(error, is_close(cond, 6.0_DP), "upstream weighted")
    if (allocated(error)) return
    !
    ! -- upstream weighting, m upstream: 0.6 * 7.5
    cond = hcond(1, 1, 1, 1, 1, C3D_HORIZONTAL, CCOND_HMEAN, condsat, hm, hn, &
                 SATN, SATM, hk, hk, TOPN, TOPM, BOTN, BOTM, cl, cl, width)
    call check(error, is_close(cond, 4.5_DP), "upstream weighted, m upstream")
    if (allocated(error)) return
    !
    ! -- equal heads use the larger saturation, here cell m's: 0.8 * 7.5
    cond = hcond(1, 1, 1, 1, 1, C3D_HORIZONTAL, CCOND_HMEAN, condsat, hn, hn, &
                 SATM, SATN, hk, hk, TOPN, TOPM, BOTN, BOTM, cl, cl, width)
    call check(error, is_close(cond, 6.0_DP), "upstream weighted, equal heads")
    if (allocated(error)) return
    cond = hcond(1, 1, 1, 1, 1, C3D_HORIZONTAL, CCOND_HMEAN, condsat, hn, hn, &
                 SATN, SATM, hk, hk, TOPN, TOPM, BOTN, BOTM, cl, cl, width)
    call check(error, is_close(cond, 6.0_DP), &
               "upstream weighted, equal heads, larger saturation first")
    if (allocated(error)) return
    !
    ! -- saturated thicknesses 8 and 4.8: harmonic mean of transmissivities
    !    16 and 9.6, 10 * 16 * 9.6 / (16 * 5 + 9.6 * 5)
    cond = hcond(1, 1, 1, 1, 0, C3D_HORIZONTAL, CCOND_HMEAN, condsat, hn, hm, &
                 SATN, SATM, hk, hk, TOPN, TOPM, BOTN, BOTM, cl, cl, width)
    call check(error, is_close(cond, 12.0_DP), "convertible")
    if (allocated(error)) return
    !
    ! -- one convertible cell is enough to use the saturated thicknesses
    cond = hcond(1, 1, 1, 0, 0, C3D_HORIZONTAL, CCOND_HMEAN, condsat, hn, hm, &
                 SATN, SATM, hk, hk, TOPN, TOPM, BOTN, BOTM, cl, cl, width)
    call check(error, is_close(cond, 12.0_DP), "one convertible cell")
    if (allocated(error)) return
    !
    ! -- K 1 and 4 and distances 2 and 8: transmissivities 8 and 19.2,
    !    10 * 8 * 19.2 / (8 * 8 + 19.2 * 2)
    cond = hcond(1, 1, 1, 1, 0, C3D_HORIZONTAL, CCOND_HMEAN, condsat, hn, hm, &
                 SATN, SATM, DONE, 4.0_DP, TOPN, TOPM, BOTN, BOTM, 2.0_DP, &
                 8.0_DP, width)
    call check(error, is_close(cond, 15.0_DP), "unequal K and distances")
    if (allocated(error)) return
    !
    ! -- arithmetic-mean thickness and harmonic-mean K: 2 * 2 / (2 * 5 + 2 * 5)
    !    times the mean thickness 6.4 and the width 10
    cond = hcond(1, 1, 1, 1, 0, C3D_HORIZONTAL, CCOND_AMTHMK, condsat, hn, hm, &
                 SATN, SATM, hk, hk, TOPN, TOPM, BOTN, BOTM, cl, cl, width)
    call check(error, is_close(cond, 12.8_DP), "convertible, another mean")
    if (allocated(error)) return
    !
    ! -- staggered: thicknesses 4 and 4.8 within the overlap, transmissivities
    !    8 and 9.6, 10 * 8 * 9.6 / (8 * 5 + 9.6 * 5)
    cond = hcond(1, 1, 1, 1, 0, C3D_STAGGERED, CCOND_HMEAN, condsat, hn, hm, &
                 SATN, SATM, hk, hk, TOPN, TOPM, BOTN, BOTM, cl, cl, width)
    call check(error, is_close(cond, 96.0_DP / 11.0_DP), "convertible staggered")
    if (allocated(error)) return
    !
    ! -- staggered with K 1 and 4 and distances 3 and 7: transmissivities 4 and
    !    19.2, 10 * 4 * 19.2 / (4 * 7 + 19.2 * 3)
    cond = hcond(1, 1, 1, 1, 0, C3D_STAGGERED, CCOND_HMEAN, condsat, hn, hm, &
                 SATN, SATM, DONE, 4.0_DP, TOPN, TOPM, BOTN, BOTM, 3.0_DP, &
                 7.0_DP, width)
    call check(error, is_close(cond, 768.0_DP / 85.6_DP), &
               "convertible staggered, unequal K and distances")
  end subroutine test_hcond

  !> @brief Vertical conductance for inactive, constant, saturated, and
  !! partly saturated cells
  subroutine test_vcond(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: condsat = 3.0_DP
    real(DP), parameter :: area = 100.0_DP
    ! -- cell n from 5 to 10 above cell m from 0 to 5
    real(DP), parameter :: topu = 10.0_DP
    real(DP), parameter :: botu = 5.0_DP
    real(DP), parameter :: topl = 5.0_DP
    real(DP), parameter :: botl = 0.0_DP
    real(DP) :: cond
    !
    ! -- the head in the lower cell is chosen to reach each branch, not to be
    !    consistent with the water table in the upper cell
    cond = vcond(0, 1, 1, 1, 0, 1, 0, condsat, 7.5_DP, 4.0_DP, DONE, &
                 2.0_DP, 0.5_DP, DONE, topu, topl, botu, botl, area)
    call check(error, is_close(cond, DZERO), "inactive cell")
    if (allocated(error)) return
    !
    ! -- without variable vertical conductance
    cond = vcond(1, 1, 1, 1, 0, 0, 0, condsat, 7.5_DP, 4.0_DP, DONE, &
                 2.0_DP, 0.5_DP, DONE, topu, topl, botu, botl, area)
    call check(error, is_close(cond, condsat), "constant")
    if (allocated(error)) return
    !
    ! -- two confined cells keep the saturated conductance
    cond = vcond(1, 1, 0, 0, 0, 1, 0, condsat, 7.5_DP, 4.0_DP, DONE, &
                 2.0_DP, 0.5_DP, DONE, topu, topl, botu, botl, area)
    call check(error, is_close(cond, condsat), "both cells confined")
    if (allocated(error)) return
    !
    ! -- both cells full
    cond = vcond(1, 1, 1, 1, 0, 1, 0, condsat, 11.0_DP, 6.0_DP, DONE, &
                 2.0_DP, DONE, DONE, topu, topl, botu, botl, area)
    call check(error, is_close(cond, condsat), "both cells full")
    if (allocated(error)) return
    !
    ! -- upper cell half full; the saturation of 0.5 given for the lower cell
    !    is replaced by one: 100 / (0.5 * 5 / 2 / 1 + 5 / 2 / 2)
    cond = vcond(1, 1, 1, 1, 0, 1, 0, condsat, 7.5_DP, 4.0_DP, DONE, &
                 2.0_DP, 0.5_DP, 0.5_DP, topu, topl, botu, botl, area)
    call check(error, is_close(cond, 40.0_DP), "upper cell half full")
    if (allocated(error)) return
    !
    ! -- with DEWATERED, a lower cell that is not full adds no resistance:
    !    100 / (0.5 * 5 / 2 / 1)
    cond = vcond(1, 1, 1, 1, 0, 1, 1, condsat, 7.5_DP, 4.0_DP, DONE, &
                 2.0_DP, 0.5_DP, 0.5_DP, topu, topl, botu, botl, area)
    call check(error, is_close(cond, 80.0_DP), "dewatered")
    if (allocated(error)) return
    !
    ! -- cell m inactive
    cond = vcond(1, 0, 1, 1, 0, 1, 0, condsat, 7.5_DP, 4.0_DP, DONE, &
                 2.0_DP, 0.5_DP, DONE, topu, topl, botu, botl, area)
    call check(error, is_close(cond, DZERO), "cell m inactive")
    if (allocated(error)) return
    !
    ! -- cell n below cell m, the same two cells: 100 / (5 / 2 / 2 + 0.5 * 5 /
    !    2 / 1)
    cond = vcond(1, 1, 1, 1, 0, 1, 0, condsat, 4.0_DP, 7.5_DP, 2.0_DP, &
                 DONE, 0.5_DP, 0.5_DP, topl, topu, botl, botu, area)
    call check(error, is_close(cond, 40.0_DP), "cell n below")
    if (allocated(error)) return
    !
    ! -- cell n below, DEWATERED: 100 / (0.5 * 5 / 2 / 1)
    cond = vcond(1, 1, 1, 1, 0, 1, 1, condsat, 4.0_DP, 7.5_DP, 2.0_DP, &
                 DONE, 0.5_DP, 0.5_DP, topl, topu, botl, botu, area)
    call check(error, is_close(cond, 80.0_DP), "cell n below, dewatered")
    if (allocated(error)) return
    !
    ! -- DEWATERED with an empty upper cell and a lower cell that is not full
    !    has no resistance to divide by, and gives no conductance
    cond = vcond(1, 1, 1, 1, 0, 1, 1, condsat, 5.0_DP, 4.0_DP, DONE, &
                 2.0_DP, DZERO, 0.5_DP, topu, topl, botu, botl, area)
    call check(error, is_close(cond, DZERO), "dewatered, no resistance")
    if (allocated(error)) return
    !
    ! -- one convertible cell is enough to recalculate the conductance
    cond = vcond(1, 1, 0, 1, 0, 1, 0, condsat, 7.5_DP, 4.0_DP, DONE, &
                 2.0_DP, 0.5_DP, 0.5_DP, topu, topl, botu, botl, area)
    call check(error, is_close(cond, 40.0_DP), "one convertible cell")
    if (allocated(error)) return
    !
    ! -- upper cell full, lower cell not: recalculated with both taken as full,
    !    100 / (5 / 2 / 1 + 5 / 2 / 2)
    cond = vcond(1, 1, 1, 1, 0, 1, 0, condsat, 11.0_DP, 4.0_DP, DONE, &
                 2.0_DP, DONE, 0.8_DP, topu, topl, botu, botl, area)
    call check(error, is_close(cond, 80.0_DP / 3.0_DP), "only the upper full")
    if (allocated(error)) return
    !
    ! -- a lower cell 8 thick, from -3 to 5: 100 / (0.5 * 5 / 2 / 1 + 8 / 2 / 2)
    cond = vcond(1, 1, 1, 1, 0, 1, 0, condsat, 7.5_DP, 4.0_DP, DONE, &
                 2.0_DP, 0.5_DP, 0.5_DP, topu, topl, botu, -3.0_DP, area)
    call check(error, is_close(cond, 400.0_DP / 13.0_DP), "unequal thicknesses")
    if (allocated(error)) return
    !
    ! -- lower cell full, upper cell half full: recalculated,
    !    100 / (0.5 * 5 / 2 / 1 + 5 / 2 / 2), with or without DEWATERED
    cond = vcond(1, 1, 1, 1, 0, 1, 0, condsat, 7.5_DP, 6.0_DP, DONE, &
                 2.0_DP, 0.5_DP, DONE, topu, topl, botu, botl, area)
    call check(error, is_close(cond, 40.0_DP), "only the lower full")
    if (allocated(error)) return
    cond = vcond(1, 1, 1, 1, 0, 1, 1, condsat, 7.5_DP, 6.0_DP, DONE, &
                 2.0_DP, 0.5_DP, DONE, topu, topl, botu, botl, area)
    call check(error, is_close(cond, 40.0_DP), "only the lower full, dewatered")
  end subroutine test_vcond

end module TestGwfConductanceUtils
