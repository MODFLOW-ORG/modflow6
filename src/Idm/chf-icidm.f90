! ** Do Not Modify! MODFLOW 6 system generated file. **
module ChfIcInputModule
  use ConstantsModule, only: LENVARNAME
  use InputDefinitionModule, only: InputParamDefinitionType, &
                                   InputBlockDefinitionType
  private
  public chf_ic_param_definitions
  public chf_ic_aggregate_definitions
  public chf_ic_block_definitions
  public ChfIcParamFoundType
  public chf_ic_multi_package
  public chf_ic_is_advanced
  public chf_ic_developmode
  public chf_ic_subpackages

  type ChfIcParamFoundType
    logical :: export_ascii = .false.
    logical :: strt = .false.
  end type ChfIcParamFoundType

  logical :: chf_ic_multi_package = .false.
  logical :: chf_ic_is_advanced = .false.
  logical :: chf_ic_developmode = .false.

  character(len=16), parameter :: &
    chf_ic_subpackages(*) = &
    [ &
    '                ' &
    ]

  type(InputParamDefinitionType), parameter :: &
    chfic_export_ascii = InputParamDefinitionType &
    ( &
    'CHF', & ! component
    'IC', & ! subcomponent
    'OPTIONS', & ! block
    'EXPORT_ARRAY_ASCII', & ! tag name
    'EXPORT_ASCII', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    'export array variables to layered ascii files.', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    chfic_strt = InputParamDefinitionType &
    ( &
    'CHF', & ! component
    'IC', & ! subcomponent
    'GRIDDATA', & ! block
    'STRT', & ! tag name
    'STRT', & ! fortran variable
    'DOUBLE1D', & ! type
    'NODES', & ! shape
    'starting concentration', & ! longname
    .true., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .true., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    chf_ic_param_definitions(*) = &
    [ &
    chfic_export_ascii, &
    chfic_strt &
    ]

  type(InputParamDefinitionType), parameter :: &
    chf_ic_aggregate_definitions(*) = &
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
    chf_ic_block_definitions(*) = &
    [ &
    InputBlockDefinitionType( &
    'OPTIONS', & ! blockname
    .false., & ! required
    .false., & ! aggregate
    .false. & ! block_variable
    ), &
    InputBlockDefinitionType( &
    'GRIDDATA', & ! blockname
    .true., & ! required
    .false., & ! aggregate
    .false. & ! block_variable
    ) &
    ]

end module ChfIcInputModule
