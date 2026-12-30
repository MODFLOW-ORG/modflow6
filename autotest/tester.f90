program tester
  use, intrinsic :: iso_fortran_env, only: error_unit
  use testdrive, only: run_testsuite, new_testsuite, testsuite_type, &
    & select_suite, run_selected, get_argument
  use TestArrayHandlers, only: collect_arrayhandlers
  use TestAts, only: collect_ats
  use TestBinaryFileReader, only: collect_binaryfilereader
  use TestBmi, only: collect_bmi
  use TestBudget, only: collect_budget
  use TestCompactionUtil, only: collect_compactionutil
  use TestDisjointSet, only: collect_disjointset
  use TestFeatureFlags, only: collect_feature_flags
  use TestGeomUtil, only: collect_geomutil
  use TestGridFileReader, only: collect_gridfilereader
  use TestGwfConductanceUtils, only: collect_gwfconductanceutils
  use TestGwfSfrCommon, only: collect_gwfsfrcommon
  use TestGwfStorageUtils, only: collect_gwfstorageutils
  use TestGwfTac, only: collect_gwftac
  use TestHashTable, only: collect_hashtable
  use TestHGeoUtil, only: collect_hgeoutil
  use TestImsLinear, only: collect_imslinear
  use TestInputOutput, only: collect_inputoutput
  use TestIsolatedCells, only: collect_isolatedcells
  use TestKeyValueList, only: collect_keyvaluelist
  use TestLinearAlgebraUtils, only: collect_linearalgebrautils
  use TestList, only: collect_list
  use TestListIterator, only: collect_listiterator
  use TestMathUtil, only: collect_mathutil
  use TestMawConductance, only: collect_mawconductance
  use TestMawNonVertical, only: collect_mawnonvertical
  use TestMawNur, only: collect_mawnur
  use TestMemoryAlias, only: collect_memoryalias
  use TestMemoryContainerIterator, only: collect_memorycontaineriterator
  use TestMemoryStore, only: collect_memorystore
  use TestMessage, only: collect_message
  use TestNeighborFill, only: collect_neighborfill
  use TestNumericalModel, only: collect_numericalmodel
  use TestProfiler, only: collect_profiler
  use TestPseudoInverse, only: collect_pinv
  use TestPtrHashTable, only: collect_ptrhashtable
  use TestSfrCrossSectionUtils, only: collect_sfrcrosssectionutils
  use TestSim, only: collect_sim
  use TestSmoothing, only: collect_smoothing
  use TestSort, only: collect_sort
  use TestStorageProvider, only: collect_storageprovider
  use TestSVD, only: collect_svd
  use TestSwfUtils, only: collect_swfutils
  use TestTernarySolveUtils, only: collect_ternarysolveutils
  use TestTimeSelect, only: collect_timeselect
  use TestTimeStepSelect, only: collect_timestepselect
  use TestUzfCellGroup, only: collect_uzfcellgroup
  use TestUzfEtUtil, only: collect_uzfetutil
  use TestXmi, only: collect_xmi

  implicit none
  integer :: stat, is
  character(len=:), allocatable :: suite_name, test_name
  type(testsuite_type), allocatable :: testsuites(:)
  character(len=*), parameter :: fmt = '("#", *(1x, a))'

  stat = 0
  testsuites = [ &
               new_testsuite("ArrayHandlers", collect_arrayhandlers), &
               new_testsuite("Ats", collect_ats), &
               new_testsuite("BinaryFileReader", collect_binaryfilereader), &
               new_testsuite("Bmi", collect_bmi), &
               new_testsuite("Budget", collect_budget), &
               new_testsuite("CompactionUtil", collect_compactionutil), &
               new_testsuite("DisjointSet", collect_disjointset), &
               new_testsuite("FeatureFlags", collect_feature_flags), &
               new_testsuite("GeomUtil", collect_geomutil), &
               new_testsuite("GridFileReader", collect_gridfilereader), &
               new_testsuite("GwfConductanceUtils", &
                             collect_gwfconductanceutils), &
               new_testsuite("GwfSfrCommon", collect_gwfsfrcommon), &
               new_testsuite("GwfStorageUtils", collect_gwfstorageutils), &
               new_testsuite("GwfTac", collect_gwftac), &
               new_testsuite("HashTable", collect_hashtable), &
               new_testsuite("HGeoUtil", collect_hgeoutil), &
               new_testsuite("ImsLinear", collect_imslinear), &
               new_testsuite("InputOutput", collect_inputoutput), &
               new_testsuite("IsolatedCells", collect_isolatedcells), &
               new_testsuite("KeyValueList", collect_keyvaluelist), &
               new_testsuite("LinearAlgebraUtils", &
                             collect_linearalgebrautils), &
               new_testsuite("List", collect_list), &
               new_testsuite("ListIterator", collect_listiterator), &
               new_testsuite("MathUtil", collect_mathutil), &
               new_testsuite("MawConductance", collect_mawconductance), &
               new_testsuite("MawNonVertical", collect_mawnonvertical), &
               new_testsuite("MawNur", collect_mawnur), &
               new_testsuite("MemoryAlias", collect_memoryalias), &
               new_testsuite("MemoryContainerIterator", &
                             collect_memorycontaineriterator), &
               new_testsuite("MemoryStore", collect_memorystore), &
               new_testsuite("Message", collect_message), &
               new_testsuite("NeighborFill", collect_neighborfill), &
               new_testsuite("NumericalModel", collect_numericalmodel), &
               new_testsuite("Profiler", collect_profiler), &
               new_testsuite("PseudoInverse", collect_pinv), &
               new_testsuite("PtrHashTable", collect_ptrhashtable), &
               new_testsuite("SfrCrossSectionUtils", &
                             collect_sfrcrosssectionutils), &
               new_testsuite("Sim", collect_sim), &
               new_testsuite("Smoothing", collect_smoothing), &
               new_testsuite("Sort", collect_sort), &
               new_testsuite("StorageProvider", collect_storageprovider), &
               new_testsuite("SVD", collect_svd), &
               new_testsuite("SwfUtils", collect_swfutils), &
               new_testsuite("TernarySolveUtils", collect_ternarysolveutils), &
               new_testsuite("TimeSelect", collect_timeselect), &
               new_testsuite("TimeStepSelect", collect_timestepselect), &
               new_testsuite("UzfCellGroup", collect_uzfcellgroup), &
               new_testsuite("UzfEtUtil", collect_uzfetutil), &
               new_testsuite("Xmi", collect_xmi) &
               ]

  call get_argument(1, suite_name)
  call get_argument(2, test_name)

  if (allocated(suite_name)) then
    is = select_suite(testsuites, suite_name)
    if (is > 0 .and. is <= size(testsuites)) then
      if (allocated(test_name)) then
        write (error_unit, fmt) "Suite:", testsuites(is)%name
        call run_selected(testsuites(is)%collect, test_name, error_unit, stat)
        if (stat < 0) then
          error stop 1
        end if
      else
        write (error_unit, fmt) "Testing:", testsuites(is)%name
        call run_testsuite(testsuites(is)%collect, error_unit, stat)
      end if
    else
      write (error_unit, fmt) "Available testsuites"
      do is = 1, size(testsuites)
        write (error_unit, fmt) "-", testsuites(is)%name
      end do
      error stop 1
    end if
  else
    do is = 1, size(testsuites)
      write (error_unit, fmt) "Testing:", testsuites(is)%name
      call run_testsuite(testsuites(is)%collect, error_unit, stat)
    end do
  end if

  if (stat > 0) then
    write (error_unit, '(i0, 1x, a)') stat, "test(s) failed!"
    error stop 1
  end if

end program tester
