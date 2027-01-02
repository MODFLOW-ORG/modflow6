! ** Do Not Modify! MODFLOW 6 system generated file. **
module IdmUtlDfnSelectorModule

  use ConstantsModule, only: LENVARNAME
  use SimModule, only: store_error
  use InputDefinitionModule, only: InputParamDefinitionType, &
                                   InputBlockDefinitionType
  use UtlHpcInputModule
  use UtlLaktabInputModule
  use UtlNcfInputModule
  use UtlObsInputModule
  use UtlSfrtabInputModule
  use UtlTvgInputModule
  use UtlTvkInputModule
  use UtlTvsInputModule
  use UtlSpcInputModule
  use UtlSpcaInputModule
  use UtlAtsInputModule

  implicit none
  private
  public :: utl_param_definitions
  public :: utl_aggregate_definitions
  public :: utl_block_definitions
  public :: utl_idm_multi_package
  public :: utl_idm_is_advanced
  public :: utl_idm_developmode
  public :: utl_idm_subpackages
  public :: utl_idm_integrated

contains

  subroutine set_param_pointer(input_dfn, input_dfn_target)
    type(InputParamDefinitionType), dimension(:), pointer :: input_dfn
    type(InputParamDefinitionType), dimension(:), target :: input_dfn_target
    input_dfn => input_dfn_target
  end subroutine set_param_pointer

  subroutine set_block_pointer(input_dfn, input_dfn_target)
    type(InputBlockDefinitionType), dimension(:), pointer :: input_dfn
    type(InputBlockDefinitionType), dimension(:), target :: input_dfn_target
    input_dfn => input_dfn_target
  end subroutine set_block_pointer

  subroutine set_subpkg_pointer(subpkg_list, subpkg_list_target)
    character(len=16), dimension(:), pointer :: subpkg_list
    character(len=16), dimension(:), target :: subpkg_list_target
    subpkg_list => subpkg_list_target
  end subroutine set_subpkg_pointer

  function utl_param_definitions(subcomponent) result(input_definition)
    character(len=*), intent(in) :: subcomponent
    type(InputParamDefinitionType), dimension(:), pointer :: input_definition
    nullify (input_definition)
    select case (subcomponent)
    case ('HPC')
      call set_param_pointer(input_definition, utl_hpc_param_definitions)
    case ('LAKTAB')
      call set_param_pointer(input_definition, utl_laktab_param_definitions)
    case ('NCF')
      call set_param_pointer(input_definition, utl_ncf_param_definitions)
    case ('OBS')
      call set_param_pointer(input_definition, utl_obs_param_definitions)
    case ('SFRTAB')
      call set_param_pointer(input_definition, utl_sfrtab_param_definitions)
    case ('TVG')
      call set_param_pointer(input_definition, utl_tvg_param_definitions)
    case ('TVK')
      call set_param_pointer(input_definition, utl_tvk_param_definitions)
    case ('TVS')
      call set_param_pointer(input_definition, utl_tvs_param_definitions)
    case ('SPC')
      call set_param_pointer(input_definition, utl_spc_param_definitions)
    case ('SPCA')
      call set_param_pointer(input_definition, utl_spca_param_definitions)
    case ('ATS')
      call set_param_pointer(input_definition, utl_ats_param_definitions)
    case default
    end select
    return
  end function utl_param_definitions

  function utl_aggregate_definitions(subcomponent) result(input_definition)
    character(len=*), intent(in) :: subcomponent
    type(InputParamDefinitionType), dimension(:), pointer :: input_definition
    nullify (input_definition)
    select case (subcomponent)
    case ('HPC')
      call set_param_pointer(input_definition, utl_hpc_aggregate_definitions)
    case ('LAKTAB')
      call set_param_pointer(input_definition, utl_laktab_aggregate_definitions)
    case ('NCF')
      call set_param_pointer(input_definition, utl_ncf_aggregate_definitions)
    case ('OBS')
      call set_param_pointer(input_definition, utl_obs_aggregate_definitions)
    case ('SFRTAB')
      call set_param_pointer(input_definition, utl_sfrtab_aggregate_definitions)
    case ('TVG')
      call set_param_pointer(input_definition, utl_tvg_aggregate_definitions)
    case ('TVK')
      call set_param_pointer(input_definition, utl_tvk_aggregate_definitions)
    case ('TVS')
      call set_param_pointer(input_definition, utl_tvs_aggregate_definitions)
    case ('SPC')
      call set_param_pointer(input_definition, utl_spc_aggregate_definitions)
    case ('SPCA')
      call set_param_pointer(input_definition, utl_spca_aggregate_definitions)
    case ('ATS')
      call set_param_pointer(input_definition, utl_ats_aggregate_definitions)
    case default
    end select
    return
  end function utl_aggregate_definitions

  function utl_block_definitions(subcomponent) result(input_definition)
    character(len=*), intent(in) :: subcomponent
    type(InputBlockDefinitionType), dimension(:), pointer :: input_definition
    nullify (input_definition)
    select case (subcomponent)
    case ('HPC')
      call set_block_pointer(input_definition, utl_hpc_block_definitions)
    case ('LAKTAB')
      call set_block_pointer(input_definition, utl_laktab_block_definitions)
    case ('NCF')
      call set_block_pointer(input_definition, utl_ncf_block_definitions)
    case ('OBS')
      call set_block_pointer(input_definition, utl_obs_block_definitions)
    case ('SFRTAB')
      call set_block_pointer(input_definition, utl_sfrtab_block_definitions)
    case ('TVG')
      call set_block_pointer(input_definition, utl_tvg_block_definitions)
    case ('TVK')
      call set_block_pointer(input_definition, utl_tvk_block_definitions)
    case ('TVS')
      call set_block_pointer(input_definition, utl_tvs_block_definitions)
    case ('SPC')
      call set_block_pointer(input_definition, utl_spc_block_definitions)
    case ('SPCA')
      call set_block_pointer(input_definition, utl_spca_block_definitions)
    case ('ATS')
      call set_block_pointer(input_definition, utl_ats_block_definitions)
    case default
    end select
    return
  end function utl_block_definitions

  function utl_idm_multi_package(subcomponent) result(multi_package)
    character(len=*), intent(in) :: subcomponent
    logical :: multi_package
    select case (subcomponent)
    case ('HPC')
      multi_package = utl_hpc_multi_package
    case ('LAKTAB')
      multi_package = utl_laktab_multi_package
    case ('NCF')
      multi_package = utl_ncf_multi_package
    case ('OBS')
      multi_package = utl_obs_multi_package
    case ('SFRTAB')
      multi_package = utl_sfrtab_multi_package
    case ('TVG')
      multi_package = utl_tvg_multi_package
    case ('TVK')
      multi_package = utl_tvk_multi_package
    case ('TVS')
      multi_package = utl_tvs_multi_package
    case ('SPC')
      multi_package = utl_spc_multi_package
    case ('SPCA')
      multi_package = utl_spca_multi_package
    case ('ATS')
      multi_package = utl_ats_multi_package
    case default
      call store_error('Idm selector subcomponent not found; '//&
                       &'component="UTL"'//&
                       &', subcomponent="'//trim(subcomponent)//'".', .true.)
    end select
    return
  end function utl_idm_multi_package

  function utl_idm_is_advanced(subcomponent) result(is_advanced)
    character(len=*), intent(in) :: subcomponent
    logical :: is_advanced
    select case (subcomponent)
    case ('HPC')
      is_advanced = utl_hpc_is_advanced
    case ('LAKTAB')
      is_advanced = utl_laktab_is_advanced
    case ('NCF')
      is_advanced = utl_ncf_is_advanced
    case ('OBS')
      is_advanced = utl_obs_is_advanced
    case ('SFRTAB')
      is_advanced = utl_sfrtab_is_advanced
    case ('TVG')
      is_advanced = utl_tvg_is_advanced
    case ('TVK')
      is_advanced = utl_tvk_is_advanced
    case ('TVS')
      is_advanced = utl_tvs_is_advanced
    case ('SPC')
      is_advanced = utl_spc_is_advanced
    case ('SPCA')
      is_advanced = utl_spca_is_advanced
    case ('ATS')
      is_advanced = utl_ats_is_advanced
    case default
      call store_error('Idm selector subcomponent not found; '//&
                       &'component="UTL"'//&
                       &', subcomponent="'//trim(subcomponent)//'".', .true.)
    end select
    return
  end function utl_idm_is_advanced

  function utl_idm_developmode(subcomponent) result(developmode)
    character(len=*), intent(in) :: subcomponent
    logical :: developmode
    select case (subcomponent)
    case ('HPC')
      developmode = utl_hpc_developmode
    case ('LAKTAB')
      developmode = utl_laktab_developmode
    case ('NCF')
      developmode = utl_ncf_developmode
    case ('OBS')
      developmode = utl_obs_developmode
    case ('SFRTAB')
      developmode = utl_sfrtab_developmode
    case ('TVG')
      developmode = utl_tvg_developmode
    case ('TVK')
      developmode = utl_tvk_developmode
    case ('TVS')
      developmode = utl_tvs_developmode
    case ('SPC')
      developmode = utl_spc_developmode
    case ('SPCA')
      developmode = utl_spca_developmode
    case ('ATS')
      developmode = utl_ats_developmode
    case default
      call store_error('Idm selector subcomponent not found; '//&
                       &'component="UTL"'//&
                       &', subcomponent="'//trim(subcomponent)//'".', .true.)
    end select
    return
  end function utl_idm_developmode

  function utl_idm_subpackages(subcomponent) result(subpackages)
    character(len=*), intent(in) :: subcomponent
    character(len=16), dimension(:), pointer :: subpackages
    select case (subcomponent)
    case ('HPC')
      call set_subpkg_pointer(subpackages, utl_hpc_subpackages)
    case ('LAKTAB')
      call set_subpkg_pointer(subpackages, utl_laktab_subpackages)
    case ('NCF')
      call set_subpkg_pointer(subpackages, utl_ncf_subpackages)
    case ('OBS')
      call set_subpkg_pointer(subpackages, utl_obs_subpackages)
    case ('SFRTAB')
      call set_subpkg_pointer(subpackages, utl_sfrtab_subpackages)
    case ('TVG')
      call set_subpkg_pointer(subpackages, utl_tvg_subpackages)
    case ('TVK')
      call set_subpkg_pointer(subpackages, utl_tvk_subpackages)
    case ('TVS')
      call set_subpkg_pointer(subpackages, utl_tvs_subpackages)
    case ('SPC')
      call set_subpkg_pointer(subpackages, utl_spc_subpackages)
    case ('SPCA')
      call set_subpkg_pointer(subpackages, utl_spca_subpackages)
    case ('ATS')
      call set_subpkg_pointer(subpackages, utl_ats_subpackages)
    case default
    end select
    return
  end function utl_idm_subpackages

  function utl_idm_integrated(subcomponent) result(integrated)
    character(len=*), intent(in) :: subcomponent
    logical :: integrated
    integrated = .false.
    select case (subcomponent)
    case ('HPC')
      integrated = .true.
    case ('LAKTAB')
      integrated = .true.
    case ('NCF')
      integrated = .true.
    case ('OBS')
      integrated = .true.
    case ('SFRTAB')
      integrated = .true.
    case ('TVG')
      integrated = .true.
    case ('TVK')
      integrated = .true.
    case ('TVS')
      integrated = .true.
    case ('SPC')
      integrated = .true.
    case ('SPCA')
      integrated = .true.
    case ('ATS')
      integrated = .true.
    case default
    end select
    return
  end function utl_idm_integrated

end module IdmUtlDfnSelectorModule
