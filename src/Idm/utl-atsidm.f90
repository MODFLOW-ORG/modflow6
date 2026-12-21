! ** Do Not Modify! MODFLOW 6 system generated file. **
module UtlAtsInputModule
  use ConstantsModule, only: LENVARNAME
  use InputDefinitionModule, only: InputParamDefinitionType, &
                                   InputBlockDefinitionType
  private
  public utl_ats_param_definitions
  public utl_ats_aggregate_definitions
  public utl_ats_block_definitions
  public UtlAtsParamFoundType
  public utl_ats_multi_package
  public utl_ats_is_advanced
  public utl_ats_developmode
  public utl_ats_subpackages

  type UtlAtsParamFoundType
    logical :: maxats = .false.
    logical :: iperats = .false.
    logical :: dt0 = .false.
    logical :: dtmin = .false.
    logical :: dtmax = .false.
    logical :: dtadj = .false.
    logical :: dtfailadj = .false.
  end type UtlAtsParamFoundType

  logical :: utl_ats_multi_package = .false.
  logical :: utl_ats_is_advanced = .false.
  logical :: utl_ats_developmode = .false.

  character(len=16), parameter :: &
    utl_ats_subpackages(*) = &
    [ &
    '                ' &
    ]

  type(InputParamDefinitionType), parameter :: &
    utlats_maxats = InputParamDefinitionType &
    ( &
    'UTL', & ! component
    'ATS', & ! subcomponent
    'DIMENSIONS', & ! block
    'MAXATS', & ! tag name
    'MAXATS', & ! fortran variable
    'INTEGER', & ! type
    '', & ! shape
    'number of ATS periods', & ! longname
    .true., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    utlats_iperats = InputParamDefinitionType &
    ( &
    'UTL', & ! component
    'ATS', & ! subcomponent
    'PERIODDATA', & ! block
    'IPERATS', & ! tag name
    'IPERATS', & ! fortran variable
    'INTEGER', & ! type
    '', & ! shape
    'stress period indicator', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    utlats_dt0 = InputParamDefinitionType &
    ( &
    'UTL', & ! component
    'ATS', & ! subcomponent
    'PERIODDATA', & ! block
    'DT0', & ! tag name
    'DT0', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'initial time step length', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    utlats_dtmin = InputParamDefinitionType &
    ( &
    'UTL', & ! component
    'ATS', & ! subcomponent
    'PERIODDATA', & ! block
    'DTMIN', & ! tag name
    'DTMIN', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'minimum time step length', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    utlats_dtmax = InputParamDefinitionType &
    ( &
    'UTL', & ! component
    'ATS', & ! subcomponent
    'PERIODDATA', & ! block
    'DTMAX', & ! tag name
    'DTMAX', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'maximum time step length', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    utlats_dtadj = InputParamDefinitionType &
    ( &
    'UTL', & ! component
    'ATS', & ! subcomponent
    'PERIODDATA', & ! block
    'DTADJ', & ! tag name
    'DTADJ', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'time step multiplier factor', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    utlats_dtfailadj = InputParamDefinitionType &
    ( &
    'UTL', & ! component
    'ATS', & ! subcomponent
    'PERIODDATA', & ! block
    'DTFAILADJ', & ! tag name
    'DTFAILADJ', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'divisor for failed time steps', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    utl_ats_param_definitions(*) = &
    [ &
    utlats_maxats, &
    utlats_iperats, &
    utlats_dt0, &
    utlats_dtmin, &
    utlats_dtmax, &
    utlats_dtadj, &
    utlats_dtfailadj &
    ]

  type(InputParamDefinitionType), parameter :: &
    utlats_perioddata = InputParamDefinitionType &
    ( &
    'UTL', & ! component
    'ATS', & ! subcomponent
    'PERIODDATA', & ! block
    'PERIODDATA', & ! tag name
    'PERIODDATA', & ! fortran variable
    'RECARRAY IPERATS DT0 DTMIN DTMAX DTADJ DTFAILADJ', & ! type
    'MAXATS', & ! shape
    'stress period ats time information', & ! longname
    .true., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    utl_ats_aggregate_definitions(*) = &
    [ &
    utlats_perioddata &
    ]

  type(InputBlockDefinitionType), parameter :: &
    utl_ats_block_definitions(*) = &
    [ &
    InputBlockDefinitionType( &
    'OPTIONS', & ! blockname
    .false., & ! required
    .false., & ! aggregate
    .false. & ! block_variable
    ), &
    InputBlockDefinitionType( &
    'DIMENSIONS', & ! blockname
    .true., & ! required
    .false., & ! aggregate
    .false. & ! block_variable
    ), &
    InputBlockDefinitionType( &
    'PERIODDATA', & ! blockname
    .true., & ! required
    .true., & ! aggregate
    .false. & ! block_variable
    ) &
    ]

end module UtlAtsInputModule
