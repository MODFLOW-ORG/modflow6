! ** Do Not Modify! MODFLOW 6 system generated file. **
module IdmSlnDfnSelectorModule

  use ConstantsModule, only: LENVARNAME
  use SimModule, only: store_error
  use InputDefinitionModule, only: InputParamDefinitionType, &
                                   InputBlockDefinitionType
  use SlnImsInputModule
  use SlnEmsInputModule

  implicit none
  private
  public :: sln_param_definitions
  public :: sln_aggregate_definitions
  public :: sln_block_definitions
  public :: sln_idm_multi_package
  public :: sln_idm_is_advanced
  public :: sln_idm_developmode
  public :: sln_idm_subpackages
  public :: sln_idm_integrated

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

  function sln_param_definitions(subcomponent) result(input_definition)
    character(len=*), intent(in) :: subcomponent
    type(InputParamDefinitionType), dimension(:), pointer :: input_definition
    nullify (input_definition)
    select case (subcomponent)
    case ('IMS')
      call set_param_pointer(input_definition, sln_ims_param_definitions)
    case ('EMS')
      call set_param_pointer(input_definition, sln_ems_param_definitions)
    case default
    end select
    return
  end function sln_param_definitions

  function sln_aggregate_definitions(subcomponent) result(input_definition)
    character(len=*), intent(in) :: subcomponent
    type(InputParamDefinitionType), dimension(:), pointer :: input_definition
    nullify (input_definition)
    select case (subcomponent)
    case ('IMS')
      call set_param_pointer(input_definition, sln_ims_aggregate_definitions)
    case ('EMS')
      call set_param_pointer(input_definition, sln_ems_aggregate_definitions)
    case default
    end select
    return
  end function sln_aggregate_definitions

  function sln_block_definitions(subcomponent) result(input_definition)
    character(len=*), intent(in) :: subcomponent
    type(InputBlockDefinitionType), dimension(:), pointer :: input_definition
    nullify (input_definition)
    select case (subcomponent)
    case ('IMS')
      call set_block_pointer(input_definition, sln_ims_block_definitions)
    case ('EMS')
      call set_block_pointer(input_definition, sln_ems_block_definitions)
    case default
    end select
    return
  end function sln_block_definitions

  function sln_idm_multi_package(subcomponent) result(multi_package)
    character(len=*), intent(in) :: subcomponent
    logical :: multi_package
    select case (subcomponent)
    case ('IMS')
      multi_package = sln_ims_multi_package
    case ('EMS')
      multi_package = sln_ems_multi_package
    case default
      call store_error('Idm selector subcomponent not found; '//&
                       &'component="SLN"'//&
                       &', subcomponent="'//trim(subcomponent)//'".', .true.)
    end select
    return
  end function sln_idm_multi_package

  function sln_idm_is_advanced(subcomponent) result(is_advanced)
    character(len=*), intent(in) :: subcomponent
    logical :: is_advanced
    select case (subcomponent)
    case ('IMS')
      is_advanced = sln_ims_is_advanced
    case ('EMS')
      is_advanced = sln_ems_is_advanced
    case default
      call store_error('Idm selector subcomponent not found; '//&
                       &'component="SLN"'//&
                       &', subcomponent="'//trim(subcomponent)//'".', .true.)
    end select
    return
  end function sln_idm_is_advanced

  function sln_idm_developmode(subcomponent) result(developmode)
    character(len=*), intent(in) :: subcomponent
    logical :: developmode
    select case (subcomponent)
    case ('IMS')
      developmode = sln_ims_developmode
    case ('EMS')
      developmode = sln_ems_developmode
    case default
      call store_error('Idm selector subcomponent not found; '//&
                       &'component="SLN"'//&
                       &', subcomponent="'//trim(subcomponent)//'".', .true.)
    end select
    return
  end function sln_idm_developmode

  function sln_idm_subpackages(subcomponent) result(subpackages)
    character(len=*), intent(in) :: subcomponent
    character(len=16), dimension(:), pointer :: subpackages
    select case (subcomponent)
    case ('IMS')
      call set_subpkg_pointer(subpackages, sln_ims_subpackages)
    case ('EMS')
      call set_subpkg_pointer(subpackages, sln_ems_subpackages)
    case default
    end select
    return
  end function sln_idm_subpackages

  function sln_idm_integrated(subcomponent) result(integrated)
    character(len=*), intent(in) :: subcomponent
    logical :: integrated
    integrated = .false.
    select case (subcomponent)
    case ('IMS')
      integrated = .true.
    case ('EMS')
      integrated = .true.
    case default
    end select
    return
  end function sln_idm_integrated

end module IdmSlnDfnSelectorModule
