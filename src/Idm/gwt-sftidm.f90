! ** Do Not Modify! MODFLOW 6 system generated file. **
module GwtSftInputModule
  use ConstantsModule, only: LENVARNAME
  use InputDefinitionModule, only: InputParamDefinitionType, &
                                   InputBlockDefinitionType
  private
  public gwt_sft_param_definitions
  public gwt_sft_aggregate_definitions
  public gwt_sft_block_definitions
  public GwtSftParamFoundType
  public gwt_sft_multi_package
  public gwt_sft_is_advanced
  public gwt_sft_subpackages

  type GwtSftParamFoundType
    logical :: flow_pkg_name = .false.
    logical :: auxiliary = .false.
    logical :: fp_aux_name = .false.
    logical :: boundnames = .false.
    logical :: iprpak = .false.
    logical :: iprconc = .false.
    logical :: iprflow = .false.
    logical :: ipakcb = .false.
    logical :: conc_filerec = .false.
    logical :: options_concentration = .false.
    logical :: concfile = .false.
    logical :: strandtol = .false.
    logical :: stranded_filerecord = .false.
    logical :: stranded = .false.
    logical :: strandedfile = .false.
    logical :: budfilerec = .false.
    logical :: budget = .false.
    logical :: fileout = .false.
    logical :: budgetfile = .false.
    logical :: budcsvfilerec = .false.
    logical :: budgetcsv = .false.
    logical :: budgetcsvfile = .false.
    logical :: ts_filerecord = .false.
    logical :: ts6 = .false.
    logical :: filein = .false.
    logical :: ts6_filename = .false.
    logical :: obs_filerecord = .false.
    logical :: obs6 = .false.
    logical :: obs6_filename = .false.
    logical :: dev_nonexpanding = .false.
    logical :: packagedata_ifno = .false.
    logical :: strt = .false.
    logical :: aux = .false.
    logical :: boundname = .false.
    logical :: strand_ifno = .false.
    logical :: stranded_mass = .false.
    logical :: stranded_volume = .false.
    logical :: largest_volume = .false.
    logical :: ifno = .false.
    logical :: status = .false.
    logical :: concentration = .false.
    logical :: rainfall = .false.
    logical :: evaporation = .false.
    logical :: runoff = .false.
    logical :: inflow = .false.
    logical :: auxiliaryrecord = .false.
    logical :: period_auxiliary = .false.
    logical :: auxname = .false.
    logical :: auxval = .false.
  end type GwtSftParamFoundType

  logical :: gwt_sft_multi_package = .true.
  logical :: gwt_sft_is_advanced = .true.

  character(len=16), parameter :: &
    gwt_sft_subpackages(*) = &
    [ &
    '                ' &
    ]

  type(InputParamDefinitionType), parameter :: &
    gwtsft_flow_pkg_name = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'FLOW_PACKAGE_NAME', & ! tag name
    'FLOW_PKG_NAME', & ! fortran variable
    'STRING', & ! type
    '', & ! shape
    'keyword to specify name of corresponding flow package', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_auxiliary = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'AUXILIARY', & ! tag name
    'AUXILIARY', & ! fortran variable
    'STRING', & ! type
    'NAUX', & ! shape
    'keyword to specify aux variables', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_fp_aux_name = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'FLOW_PACKAGE_AUXILIARY_NAME', & ! tag name
    'FP_AUX_NAME', & ! fortran variable
    'STRING', & ! type
    '', & ! shape
    'keyword to specify name of concentration auxiliary variable '// &
    'in flow package', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_boundnames = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'BOUNDNAMES', & ! tag name
    'BOUNDNAMES', & ! fortran variable
    'KEYWORD', & ! type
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
    gwtsft_iprpak = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'PRINT_INPUT', & ! tag name
    'IPRPAK', & ! fortran variable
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
    gwtsft_iprconc = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'PRINT_CONCENTRATION', & ! tag name
    'IPRCONC', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    'print calculated concentrations to listing file', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_iprflow = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'PRINT_FLOWS', & ! tag name
    'IPRFLOW', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    'print calculated flows to listing file', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_ipakcb = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'SAVE_FLOWS', & ! tag name
    'IPAKCB', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    'save reach flows to budget file', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_conc_filerec = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'CONCENTRATION_FILERECORD', & ! tag name
    'CONC_FILEREC', & ! fortran variable
    'RECORD CONCENTRATION FILEOUT CONCFILE', & ! type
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
    gwtsft_options_concentration = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'CONCENTRATION', & ! tag name
    'CONCENTRATION', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    'concentration keyword', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_concfile = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'CONCFILE', & ! tag name
    'CONCFILE', & ! fortran variable
    'STRING', & ! type
    '', & ! shape
    'file keyword', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! tagged
    .true., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_strandtol = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'STRANDED_TOLERANCE', & ! tag name
    'STRANDTOL', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'tolerance for holding the solute of a dry reach', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_stranded_filerecord = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'STRANDED_FILERECORD', & ! tag name
    'STRANDED_FILERECORD', & ! fortran variable
    'RECORD STRANDED FILEOUT STRANDEDFILE', & ! type
    '', & ! shape
    '', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_stranded = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'STRANDED', & ! tag name
    'STRANDED', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    'stranded keyword', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_strandedfile = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'STRANDEDFILE', & ! tag name
    'STRANDEDFILE', & ! fortran variable
    'STRING', & ! type
    '', & ! shape
    'file keyword', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_budfilerec = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'BUDGET_FILERECORD', & ! tag name
    'BUDFILEREC', & ! fortran variable
    'RECORD BUDGET FILEOUT BUDGETFILE', & ! type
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
    gwtsft_budget = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'BUDGET', & ! tag name
    'BUDGET', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    'budget keyword', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_fileout = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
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
    gwtsft_budgetfile = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'BUDGETFILE', & ! tag name
    'BUDGETFILE', & ! fortran variable
    'STRING', & ! type
    '', & ! shape
    'file keyword', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! tagged
    .true., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_budcsvfilerec = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'BUDGETCSV_FILERECORD', & ! tag name
    'BUDCSVFILEREC', & ! fortran variable
    'RECORD BUDGETCSV FILEOUT BUDGETCSVFILE', & ! type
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
    gwtsft_budgetcsv = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'BUDGETCSV', & ! tag name
    'BUDGETCSV', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    'budget keyword', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_budgetcsvfile = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'BUDGETCSVFILE', & ! tag name
    'BUDGETCSVFILE', & ! fortran variable
    'STRING', & ! type
    '', & ! shape
    'file keyword', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! tagged
    .true., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_ts_filerecord = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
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
    gwtsft_ts6 = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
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
    gwtsft_filein = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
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
    gwtsft_ts6_filename = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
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
    gwtsft_obs_filerecord = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'OBS_FILERECORD', & ! tag name
    'OBS_FILERECORD', & ! fortran variable
    'RECORD OBS6 FILEIN OBS6_FILENAME', & ! type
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
    gwtsft_obs6 = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'OBS6', & ! tag name
    'OBS6', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    'obs keyword', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_obs6_filename = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'OBS6_FILENAME', & ! tag name
    'OBS6_FILENAME', & ! fortran variable
    'STRING', & ! type
    '', & ! shape
    'obs6 input filename', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! tagged
    .true., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_dev_nonexpanding = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'OPTIONS', & ! block
    'DEV_NONEXPANDING_MATRIX', & ! tag name
    'DEV_NONEXPANDING', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    'do not add rows to the solution matrix', & ! longname
    .false., & ! required
    .true., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_packagedata_ifno = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'PACKAGEDATA', & ! block
    'IFNO', & ! tag name
    'PACKAGEDATA_IFNO', & ! fortran variable
    'INTEGER', & ! type
    '', & ! shape
    'reach number for this entry', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_strt = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'PACKAGEDATA', & ! block
    'STRT', & ! tag name
    'STRT', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'starting reach concentration', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_aux = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'PACKAGEDATA', & ! block
    'AUX', & ! tag name
    'AUX', & ! fortran variable
    'DOUBLE1D', & ! type
    'NAUX', & ! shape
    'auxiliary variables', & ! longname
    .false., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .true. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_boundname = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'PACKAGEDATA', & ! block
    'BOUNDNAME', & ! tag name
    'BOUNDNAME', & ! fortran variable
    'STRING', & ! type
    '', & ! shape
    'well name', & ! longname
    .false., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_strand_ifno = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'STRANDEDDATA', & ! block
    'IFNO', & ! tag name
    'STRAND_IFNO', & ! fortran variable
    'INTEGER', & ! type
    '', & ! shape
    'reach number for this entry', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_stranded_mass = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'STRANDEDDATA', & ! block
    'STRANDED_MASS', & ! tag name
    'STRANDED_MASS', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'held mass', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_stranded_volume = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'STRANDEDDATA', & ! block
    'STRANDED_VOLUME', & ! tag name
    'STRANDED_VOLUME', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'volume holding the mass', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_largest_volume = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'STRANDEDDATA', & ! block
    'LARGEST_VOLUME', & ! tag name
    'LARGEST_VOLUME', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'largest volume since dry', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_ifno = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'PERIOD', & ! block
    'IFNO', & ! tag name
    'IFNO', & ! fortran variable
    'INTEGER', & ! type
    '', & ! shape
    'reach number for this entry', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_status = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'PERIOD', & ! block
    'STATUS', & ! tag name
    'STATUS', & ! fortran variable
    'STRING', & ! type
    '', & ! shape
    'reach concentration status', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_concentration = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'PERIOD', & ! block
    'CONCENTRATION', & ! tag name
    'CONCENTRATION', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'reach concentration', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .true. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_rainfall = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'PERIOD', & ! block
    'RAINFALL', & ! tag name
    'RAINFALL', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'rainfall concentration', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .true. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_evaporation = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'PERIOD', & ! block
    'EVAPORATION', & ! tag name
    'EVAPORATION', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'evaporation concentration', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .true. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_runoff = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'PERIOD', & ! block
    'RUNOFF', & ! tag name
    'RUNOFF', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'runoff concentration', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .true. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_inflow = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'PERIOD', & ! block
    'INFLOW', & ! tag name
    'INFLOW', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'inflow concentration', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .true. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_auxiliaryrecord = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'PERIOD', & ! block
    'AUXILIARYRECORD', & ! tag name
    'AUXILIARYRECORD', & ! fortran variable
    'RECORD AUXILIARY AUXNAME AUXVAL', & ! type
    '', & ! shape
    '', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_period_auxiliary = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'PERIOD', & ! block
    'AUXILIARY', & ! tag name
    'PERIOD_AUXILIARY', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    '', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_auxname = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'PERIOD', & ! block
    'AUXNAME', & ! tag name
    'AUXNAME', & ! fortran variable
    'STRING', & ! type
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
    gwtsft_auxval = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'PERIOD', & ! block
    'AUXVAL', & ! tag name
    'AUXVAL', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'auxiliary variable value', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .true. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwt_sft_param_definitions(*) = &
    [ &
    gwtsft_flow_pkg_name, &
    gwtsft_auxiliary, &
    gwtsft_fp_aux_name, &
    gwtsft_boundnames, &
    gwtsft_iprpak, &
    gwtsft_iprconc, &
    gwtsft_iprflow, &
    gwtsft_ipakcb, &
    gwtsft_conc_filerec, &
    gwtsft_options_concentration, &
    gwtsft_concfile, &
    gwtsft_strandtol, &
    gwtsft_stranded_filerecord, &
    gwtsft_stranded, &
    gwtsft_strandedfile, &
    gwtsft_budfilerec, &
    gwtsft_budget, &
    gwtsft_fileout, &
    gwtsft_budgetfile, &
    gwtsft_budcsvfilerec, &
    gwtsft_budgetcsv, &
    gwtsft_budgetcsvfile, &
    gwtsft_ts_filerecord, &
    gwtsft_ts6, &
    gwtsft_filein, &
    gwtsft_ts6_filename, &
    gwtsft_obs_filerecord, &
    gwtsft_obs6, &
    gwtsft_obs6_filename, &
    gwtsft_dev_nonexpanding, &
    gwtsft_packagedata_ifno, &
    gwtsft_strt, &
    gwtsft_aux, &
    gwtsft_boundname, &
    gwtsft_strand_ifno, &
    gwtsft_stranded_mass, &
    gwtsft_stranded_volume, &
    gwtsft_largest_volume, &
    gwtsft_ifno, &
    gwtsft_status, &
    gwtsft_concentration, &
    gwtsft_rainfall, &
    gwtsft_evaporation, &
    gwtsft_runoff, &
    gwtsft_inflow, &
    gwtsft_auxiliaryrecord, &
    gwtsft_period_auxiliary, &
    gwtsft_auxname, &
    gwtsft_auxval &
    ]

  type(InputParamDefinitionType), parameter :: &
    gwtsft_packagedata = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'PACKAGEDATA', & ! block
    'PACKAGEDATA', & ! tag name
    'PACKAGEDATA', & ! fortran variable
    'RECARRAY IFNO STRT AUX BOUNDNAME', & ! type
    'NREACHES', & ! shape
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
    gwtsft_strandeddata = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'STRANDEDDATA', & ! block
    'STRANDEDDATA', & ! tag name
    'STRANDEDDATA', & ! fortran variable
    'RECARRAY IFNO STRANDED_MASS STRANDED_VOLUME LARGEST_VOLUME', & ! type
    'NREACHES', & ! shape
    '', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    gwtsft_reachperioddata = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'PERIOD', & ! block
    'REACHPERIODDATA', & ! tag name
    'REACHPERIODDATA', & ! fortran variable
    'RECARRAY IFNO REACHSETTING', & ! type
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
    gwtsft_reachsetting = InputParamDefinitionType &
    ( &
    'GWT', & ! component
    'SFT', & ! subcomponent
    'PERIOD', & ! block
    'REACHSETTING', & ! tag name
    'REACHSETTING', & ! fortran variable
    'KEYSTRING STATUS CONCENTRATION RAINFALL EVAPORATION RUNOFF '// &
    'INFLOW AUXILIARYRECORD', & ! type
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
    gwt_sft_aggregate_definitions(*) = &
    [ &
    gwtsft_packagedata, &
    gwtsft_strandeddata, &
    gwtsft_reachperioddata, &
    gwtsft_reachsetting &
    ]

  type(InputBlockDefinitionType), parameter :: &
    gwt_sft_block_definitions(*) = &
    [ &
    InputBlockDefinitionType( &
    'OPTIONS', & ! blockname
    .false., & ! required
    .false., & ! aggregate
    .false. & ! block_variable
    ), &
    InputBlockDefinitionType( &
    'PACKAGEDATA', & ! blockname
    .true., & ! required
    .true., & ! aggregate
    .false. & ! block_variable
    ), &
    InputBlockDefinitionType( &
    'STRANDEDDATA', & ! blockname
    .false., & ! required
    .true., & ! aggregate
    .false. & ! block_variable
    ), &
    InputBlockDefinitionType( &
    'PERIOD', & ! blockname
    .true., & ! required
    .true., & ! aggregate
    .true. & ! block_variable
    ) &
    ]

end module GwtSftInputModule
