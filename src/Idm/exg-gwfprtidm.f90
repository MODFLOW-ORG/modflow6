! ** Do Not Modify! MODFLOW 6 system generated file. **
module ExgGwfprtInputModule
  use ConstantsModule, only: LENVARNAME
  use InputDefinitionModule, only: InputParamDefinitionType, &
                                   InputBlockDefinitionType
  private
  public exg_gwfprt_param_definitions
  public exg_gwfprt_aggregate_definitions
  public exg_gwfprt_block_definitions
  public ExgGwfprtParamFoundType
  public exg_gwfprt_multi_package
  public exg_gwfprt_is_advanced
  public exg_gwfprt_developmode
  public exg_gwfprt_subpackages

  type ExgGwfprtParamFoundType
  end type ExgGwfprtParamFoundType

  logical :: exg_gwfprt_multi_package = .false.
  logical :: exg_gwfprt_is_advanced = .false.
  logical :: exg_gwfprt_developmode = .false.

  character(len=16), parameter :: &
    exg_gwfprt_subpackages(*) = &
    [ &
    '                ' &
    ]

  type(InputParamDefinitionType), parameter :: &
    exg_gwfprt_param_definitions(*) = &
    [ &
    InputParamDefinitionType &
    ( &
    '', & ! component
    '', & ! subcomponent
    '', & ! block
    '', & ! tag name
    '', & ! fortran variable
    '', & ! type
    '', & ! shape
    '', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .false., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    ) &
    ]

  type(InputParamDefinitionType), parameter :: &
    exg_gwfprt_aggregate_definitions(*) = &
    [ &
    InputParamDefinitionType &
    ( &
    '', & ! component
    '', & ! subcomponent
    '', & ! block
    '', & ! tag name
    '', & ! fortran variable
    '', & ! type
    '', & ! shape
    '', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .false., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    ) &
    ]

  type(InputBlockDefinitionType), parameter :: &
    exg_gwfprt_block_definitions(*) = &
    [ &
    InputBlockDefinitionType &
    ( &
    '', & ! blockname
    .false., & ! required
    .false., & ! aggregate
    .false. & ! block_variable
    ) &
    ]

end module ExgGwfprtInputModule
