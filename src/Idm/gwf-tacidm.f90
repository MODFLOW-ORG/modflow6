! ** Do Not Modify! MODFLOW 6 system generated file. **
module GwfTacInputModule
  use ConstantsModule, only: LENVARNAME
  use InputDefinitionModule, only: InputParamDefinitionType, &
                                   InputBlockDefinitionType
  private
  public gwf_tac_param_definitions
  public gwf_tac_aggregate_definitions
  public gwf_tac_block_definitions
  public GwfTacParamFoundType
  public gwf_tac_multi_package
  public gwf_tac_is_advanced
  public gwf_tac_developmode
  public gwf_tac_subpackages

  type GwfTacParamFoundType
    logical :: print_input = .false.
    logical :: ts_filerecord = .false.
    logical :: ts6 = .false.
    logical :: filein = .false.
    logical :: ts6_filename = .false.
    logical :: cellstatfilerec = .false.
    logical :: cellstatus = .false.
    logical :: fileout = .false.
    logical :: cellstatusfile = .false.
    logical :: istatus = .false.
    logical :: cellid = .false.
    logical :: inactive = .false.
    logical :: head = .false.
    logical :: headprevious = .false.
    logical :: headneighbor = .false.
    logical :: headnbr_weighted = .false.
  end type GwfTacParamFoundType

  logical :: gwf_tac_multi_package = .false.
  logical :: gwf_tac_is_advanced = .false.
  logical :: gwf_tac_developmode = .false.

  character(len=16), parameter :: &
    gwf_tac_subpackages(*) = &
    [ &
    '                ' &
    ]

  type(InputParamDefinitionType), parameter :: &
    gwftac_print_input = InputParamDefinitionType &
    ( &
    'GWF', & ! component
    'TAC', & ! subcomponent
    'OPTIONS', & ! block
    'PRINT_INPUT', & ! tag name
    'PRINT_INPUT', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    'print input to listing file', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwftac_ts_filerecord = InputParamDefinitionType &
    ( &
    'GWF', & ! component
    'TAC', & ! subcomponent
    'OPTIONS', & ! block
    'TS_FILERECORD', & ! tag name
    'TS_FILERECORD', & ! fortran variable
    'RECORD TS6 FILEIN TS6_FILENAME', & ! type
    '', & ! shape
    '', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwftac_ts6 = InputParamDefinitionType &
    ( &
    'GWF', & ! component
    'TAC', & ! subcomponent
    'OPTIONS', & ! block
    'TS6', & ! tag name
    'TS6', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    'head keyword', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwftac_filein = InputParamDefinitionType &
    ( &
    'GWF', & ! component
    'TAC', & ! subcomponent
    'OPTIONS', & ! block
    'FILEIN', & ! tag name
    'FILEIN', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    'file keyword', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwftac_ts6_filename = InputParamDefinitionType &
    ( &
    'GWF', & ! component
    'TAC', & ! subcomponent
    'OPTIONS', & ! block
    'TS6_FILENAME', & ! tag name
    'TS6_FILENAME', & ! fortran variable
    'STRING', & ! type
    '', & ! shape
    'file name of time series information', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! tagged
    .true., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwftac_cellstatfilerec = InputParamDefinitionType &
    ( &
    'GWF', & ! component
    'TAC', & ! subcomponent
    'OPTIONS', & ! block
    'CELLSTATUS_FILERECORD', & ! tag name
    'CELLSTATFILEREC', & ! fortran variable
    'RECORD CELLSTATUS FILEOUT CELLSTATUSFILE', & ! type
    '', & ! shape
    '', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwftac_cellstatus = InputParamDefinitionType &
    ( &
    'GWF', & ! component
    'TAC', & ! subcomponent
    'OPTIONS', & ! block
    'CELLSTATUS', & ! tag name
    'CELLSTATUS', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    'cell status keyword', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwftac_fileout = InputParamDefinitionType &
    ( &
    'GWF', & ! component
    'TAC', & ! subcomponent
    'OPTIONS', & ! block
    'FILEOUT', & ! tag name
    'FILEOUT', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    'file keyword', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwftac_cellstatusfile = InputParamDefinitionType &
    ( &
    'GWF', & ! component
    'TAC', & ! subcomponent
    'OPTIONS', & ! block
    'CELLSTATUSFILE', & ! tag name
    'CELLSTATUSFILE', & ! fortran variable
    'STRING', & ! type
    '', & ! shape
    'file name of cell status output', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! tagged
    .true., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwftac_istatus = InputParamDefinitionType &
    ( &
    'GWF', & ! component
    'TAC', & ! subcomponent
    'GRIDDATA', & ! block
    'ISTATUS', & ! tag name
    'ISTATUS', & ! fortran variable
    'INTEGER1D', & ! type
    'NODES', & ! shape
    'starting cell status', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .true., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwftac_cellid = InputParamDefinitionType &
    ( &
    'GWF', & ! component
    'TAC', & ! subcomponent
    'PERIOD', & ! block
    'CELLID', & ! tag name
    'CELLID', & ! fortran variable
    'INTEGER1D', & ! type
    'NCELLDIM', & ! shape
    'cell identifier', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwftac_inactive = InputParamDefinitionType &
    ( &
    'GWF', & ! component
    'TAC', & ! subcomponent
    'PERIOD', & ! block
    'INACTIVE', & ! tag name
    'INACTIVE', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    'deactivate the cell', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwftac_head = InputParamDefinitionType &
    ( &
    'GWF', & ! component
    'TAC', & ! subcomponent
    'PERIOD', & ! block
    'HEAD', & ! tag name
    'HEAD', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'reactivation head (L)', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .true. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwftac_headprevious = InputParamDefinitionType &
    ( &
    'GWF', & ! component
    'TAC', & ! subcomponent
    'PERIOD', & ! block
    'HEADPREVIOUS', & ! tag name
    'HEADPREVIOUS', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    'reactivate with the previous head', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwftac_headneighbor = InputParamDefinitionType &
    ( &
    'GWF', & ! component
    'TAC', & ! subcomponent
    'PERIOD', & ! block
    'HEADNEIGHBOR', & ! tag name
    'HEADNEIGHBOR', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    'reactivate with the mean head of neighbors', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwftac_headnbr_weighted = InputParamDefinitionType &
    ( &
    'GWF', & ! component
    'TAC', & ! subcomponent
    'PERIOD', & ! block
    'HEADNBR_WEIGHTED', & ! tag name
    'HEADNBR_WEIGHTED', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    'reactivate with the conductance-weighted mean head of '// &
    'neighbors', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwf_tac_param_definitions(*) = &
    [ &
    gwftac_print_input, &
    gwftac_ts_filerecord, &
    gwftac_ts6, &
    gwftac_filein, &
    gwftac_ts6_filename, &
    gwftac_cellstatfilerec, &
    gwftac_cellstatus, &
    gwftac_fileout, &
    gwftac_cellstatusfile, &
    gwftac_istatus, &
    gwftac_cellid, &
    gwftac_inactive, &
    gwftac_head, &
    gwftac_headprevious, &
    gwftac_headneighbor, &
    gwftac_headnbr_weighted &
    ]

  type(InputParamDefinitionType), parameter :: &
    gwftac_perioddata = InputParamDefinitionType &
    ( &
    'GWF', & ! component
    'TAC', & ! subcomponent
    'PERIOD', & ! block
    'PERIODDATA', & ! tag name
    'PERIODDATA', & ! fortran variable
    'RECARRAY CELLID TACSETTING', & ! type
    '', & ! shape
    '', & ! longname
    .true., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwftac_tacsetting = InputParamDefinitionType &
    ( &
    'GWF', & ! component
    'TAC', & ! subcomponent
    'PERIOD', & ! block
    'TACSETTING', & ! tag name
    'TACSETTING', & ! fortran variable
    'KEYSTRING INACTIVE HEAD HEADPREVIOUS HEADNEIGHBOR '// &
    'HEADNBR_WEIGHTED', & ! type
    '', & ! shape
    '', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwf_tac_aggregate_definitions(*) = &
    [ &
    gwftac_perioddata, &
    gwftac_tacsetting &
    ]

  type(InputBlockDefinitionType), parameter :: &
    gwf_tac_block_definitions(*) = &
    [ &
    InputBlockDefinitionType( &
    'OPTIONS', & ! blockname
    .false., & ! required
    .false., & ! aggregate
    .false. & ! block_variable
    ), &
    InputBlockDefinitionType( &
    'GRIDDATA', & ! blockname
    .false., & ! required
    .false., & ! aggregate
    .false. & ! block_variable
    ), &
    InputBlockDefinitionType( &
    'PERIOD', & ! blockname
    .true., & ! required
    .true., & ! aggregate
    .true. & ! block_variable
    ) &
    ]

end module GwfTacInputModule
