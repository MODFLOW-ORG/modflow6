module TestGwfStorageUtils
  use KindModule, only: I4B, DP
  use ConstantsModule, only: DZERO, DHALF, DONE
  use testdrive, only: check, error_type, new_unittest, to_string, &
                       unittest_type
  use MathUtilModule, only: is_close
  use GwfStorageUtilsModule, only: SsTerms, SyTerms, StoredVolume
  use SmoothingModule, only: sQuadraticSaturation
  implicit none
  private
  public :: collect_gwfstorageutils

  ! -- cell, storage capacities, and saturation smoothing
  real(DP), parameter :: TOP = 10.0_DP
  real(DP), parameter :: BOT = 2.0_DP
  real(DP), parameter :: SC1 = 1.0e-3_DP
  real(DP), parameter :: SC2 = 20.0_DP
  real(DP), parameter :: OMEGA = 1.0e-6_DP
  ! -- heads at the bottom, partially saturated, and above the top
  real(DP), dimension(5), parameter :: HEADS = &
                                       [2.0_DP, 2.5_DP, 6.0_DP, 9.9_DP, &
                                        14.0_DP]

contains

  subroutine collect_gwfstorageutils(testsuite)
    type(unittest_type), allocatable, intent(out) :: testsuite(:)
    testsuite = [ &
                new_unittest("stored_volume_confined", &
                             test_stored_volume_confined), &
                new_unittest("stored_volume_convertible", &
                             test_stored_volume_convertible), &
                new_unittest("stored_volume_conf_ss", &
                             test_stored_volume_conf_ss), &
                new_unittest("stored_volume_orig_ss", &
                             test_stored_volume_orig_ss), &
                new_unittest("stored_volume_budget", test_stored_volume_budget), &
                new_unittest("stored_volume_budget_tvs", &
                             test_stored_volume_budget_tvs) &
                ]
  end subroutine collect_gwfstorageutils

  !> @brief A confined cell holds the specific storage volume above the cell
  !! center, or above the cell top with specific storage only when confined
  !<
  subroutine test_stored_volume_confined(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: h, vol, expected
    integer(I4B) :: i

    do i = 1, size(HEADS)
      h = HEADS(i)
      vol = StoredVolume(0, 0, 0, TOP, BOT, SC1, SC2, DONE, h)
      expected = SC1 * (h - DHALF * (TOP + BOT))
      call check(error, is_close(vol, expected), &
                 'confined, head '//to_string(h)//': '//to_string(vol))
      if (allocated(error)) return
      vol = StoredVolume(0, 0, 1, TOP, BOT, SC1, SC2, DONE, h)
      expected = SC1 * (h - TOP)
      call check(error, is_close(vol, expected), &
                 'confined, iconf_ss, head '//to_string(h)//': '// &
                 to_string(vol))
      if (allocated(error)) return
    end do
  end subroutine test_stored_volume_confined

  !> @brief A convertible cell holds specific yield and specific storage
  !! volumes that depend on its saturation
  !<
  subroutine test_stored_volume_convertible(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: h, sn, vol, expected

    ! -- partially saturated
    h = 6.0_DP
    sn = (h - BOT) / (TOP - BOT)
    vol = StoredVolume(1, 0, 0, TOP, BOT, SC1, SC2, sn, h)
    expected = SC1 * sn * DHALF * (h - BOT) + SC2 * (h - BOT)
    call check(error, is_close(vol, expected), &
               'partially saturated: '//to_string(vol))
    if (allocated(error)) return

    ! -- above the top, specific storage acts above the cell center
    h = 14.0_DP
    vol = StoredVolume(1, 0, 0, TOP, BOT, SC1, SC2, DONE, h)
    expected = SC1 * (h - DHALF * (TOP + BOT)) + SC2 * (TOP - BOT)
    call check(error, is_close(vol, expected), &
               'above the top: '//to_string(vol))
    if (allocated(error)) return

    ! -- at the bottom the cell is empty
    vol = StoredVolume(1, 0, 0, TOP, BOT, SC1, SC2, DZERO, BOT)
    call check(error, is_close(vol, DZERO), 'at the bottom: '//to_string(vol))
  end subroutine test_stored_volume_convertible

  !> @brief With specific storage only under confined conditions, it acts
  !! only above the top
  !<
  subroutine test_stored_volume_conf_ss(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: h, sn, vol, expected

    h = 6.0_DP
    sn = (h - BOT) / (TOP - BOT)
    vol = StoredVolume(1, 0, 1, TOP, BOT, SC1, SC2, sn, h)
    expected = SC2 * (h - BOT)
    call check(error, is_close(vol, expected), &
               'partially saturated: '//to_string(vol))
    if (allocated(error)) return

    h = 14.0_DP
    vol = StoredVolume(1, 0, 1, TOP, BOT, SC1, SC2, DONE, h)
    expected = SC1 * (h - TOP) + SC2 * (TOP - BOT)
    call check(error, is_close(vol, expected), &
               'above the top: '//to_string(vol))
  end subroutine test_stored_volume_conf_ss

  !> @brief With the original formulation, specific storage is measured from
  !! elevation zero
  !<
  subroutine test_stored_volume_orig_ss(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP) :: h, sn, vol, expected

    h = 6.0_DP
    sn = (h - BOT) / (TOP - BOT)
    vol = StoredVolume(1, 1, 0, TOP, BOT, SC1, SC2, sn, h)
    expected = SC1 * sn * h + SC2 * (h - BOT)
    call check(error, is_close(vol, expected), &
               'partially saturated: '//to_string(vol))
    if (allocated(error)) return

    h = 14.0_DP
    vol = StoredVolume(1, 1, 0, TOP, BOT, SC1, SC2, DONE, h)
    expected = SC1 * h + SC2 * (TOP - BOT)
    call check(error, is_close(vol, expected), &
               'above the top: '//to_string(vol))
  end subroutine test_stored_volume_orig_ss

  !> @brief The difference in stored volume between two heads is the volume
  !! the storage budget reports for that change in head
  !<
  subroutine test_stored_volume_budget(error)
    type(error_type), allocatable, intent(out) :: error
    integer(I4B) :: iconvert, iorig_ss, iconf_ss, i, j
    real(DP) :: h0, h1, sn0, sn1, aterm, rhsterm, rate, budget, dvol
    character(len=80) :: label

    do iconvert = 0, 1
      do iorig_ss = 0, 1
        do iconf_ss = 0, 1
          do i = 1, size(HEADS)
            do j = 1, size(HEADS)
              h0 = HEADS(i)
              h1 = HEADS(j)
              if (iconvert == 0) then
                sn0 = DONE
                sn1 = DONE
              else
                sn0 = sQuadraticSaturation(TOP, BOT, h0, OMEGA)
                sn1 = sQuadraticSaturation(TOP, BOT, h1, OMEGA)
              end if
              ! -- storage budget for one time step of unit length
              call SsTerms(iconvert, iorig_ss, iconf_ss, TOP, BOT, SC1, SC1, &
                           sn1, sn0, h1, h0, aterm, rhsterm, rate)
              budget = rate
              if (iconvert /= 0) then
                call SyTerms(TOP, BOT, SC2, SC2, sn1, sn0, aterm, rhsterm, rate)
                budget = budget + rate
              end if
              dvol = StoredVolume(iconvert, iorig_ss, iconf_ss, TOP, BOT, &
                                  SC1, SC2, sn0, h0) - &
                     StoredVolume(iconvert, iorig_ss, iconf_ss, TOP, BOT, &
                                  SC1, SC2, sn1, h1)
              write (label, '(a,3(i0,1x),a,g0,a,g0)') 'options ', iconvert, &
                iorig_ss, iconf_ss, 'heads ', h0, ' to ', h1
              call check(error, abs(dvol - budget) < 1.0e-10_DP, &
                         trim(label)//': '//to_string(dvol)//' /= '// &
                         to_string(budget))
              if (allocated(error)) return
            end do
          end do
        end do
      end do
    end do
  end subroutine test_stored_volume_budget

  !> @brief With capacities that change over the step, the difference in
  !! stored volume at the old and new capacities is the storage budget
  !<
  subroutine test_stored_volume_budget_tvs(error)
    type(error_type), allocatable, intent(out) :: error
    real(DP), parameter :: SC1OLD = 4.0e-3_DP
    real(DP), parameter :: SC2OLD = 5.0_DP
    integer(I4B) :: iconvert, iorig_ss, iconf_ss, i, j
    real(DP) :: h0, h1, sn0, sn1, aterm, rhsterm, rate, budget, dvol
    character(len=80) :: label

    do iconvert = 0, 1
      do iorig_ss = 0, 1
        do iconf_ss = 0, 1
          do i = 1, size(HEADS)
            do j = 1, size(HEADS)
              h0 = HEADS(i)
              h1 = HEADS(j)
              if (iconvert == 0) then
                sn0 = DONE
                sn1 = DONE
              else
                sn0 = sQuadraticSaturation(TOP, BOT, h0, OMEGA)
                sn1 = sQuadraticSaturation(TOP, BOT, h1, OMEGA)
              end if
              ! -- storage budget for one time step of unit length
              call SsTerms(iconvert, iorig_ss, iconf_ss, TOP, BOT, SC1, &
                           SC1OLD, sn1, sn0, h1, h0, aterm, rhsterm, rate)
              budget = rate
              if (iconvert /= 0) then
                call SyTerms(TOP, BOT, SC2, SC2OLD, sn1, sn0, aterm, rhsterm, &
                             rate)
                budget = budget + rate
              end if
              dvol = StoredVolume(iconvert, iorig_ss, iconf_ss, TOP, BOT, &
                                  SC1OLD, SC2OLD, sn0, h0) - &
                     StoredVolume(iconvert, iorig_ss, iconf_ss, TOP, BOT, &
                                  SC1, SC2, sn1, h1)
              write (label, '(a,3(i0,1x),a,g0,a,g0)') 'options ', iconvert, &
                iorig_ss, iconf_ss, 'heads ', h0, ' to ', h1
              call check(error, abs(dvol - budget) < 1.0e-10_DP, &
                         trim(label)//': '//to_string(dvol)// &
                         ' /= '//to_string(budget))
              if (allocated(error)) return
            end do
          end do
        end do
      end do
    end do
  end subroutine test_stored_volume_budget_tvs

end module TestGwfStorageUtils
