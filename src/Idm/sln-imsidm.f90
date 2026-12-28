! ** Do Not Modify! MODFLOW 6 system generated file. **
module SlnImsInputModule
  use ConstantsModule, only: LENVARNAME
  use InputDefinitionModule, only: InputParamDefinitionType, &
                                   InputBlockDefinitionType
  private
  public sln_ims_param_definitions
  public sln_ims_aggregate_definitions
  public sln_ims_block_definitions
  public SlnImsParamFoundType
  public sln_ims_multi_package
  public sln_ims_is_advanced
  public sln_ims_developmode
  public sln_ims_subpackages

  type SlnImsParamFoundType
    logical :: print_option = .false.
    logical :: complexity = .false.
    logical :: outcsvfilerec = .false.
    logical :: csv_outer_output = .false.
    logical :: fileout = .false.
    logical :: outer_csvfile = .false.
    logical :: incsvfilerec = .false.
    logical :: csv_inner_output = .false.
    logical :: inner_csvfile = .false.
    logical :: no_ptcrecord = .false.
    logical :: no_ptc = .false.
    logical :: no_ptc_option = .false.
    logical :: atsfrac = .false.
    logical :: dev_ptc = .false.
    logical :: ptcfilerec = .false.
    logical :: dev_ptc_output = .false.
    logical :: dev_ptcfile = .false.
    logical :: dev_ptc_option = .false.
    logical :: dev_ptc_exponent = .false.
    logical :: dev_ptc_del0 = .false.
    logical :: outer_dvclose = .false.
    logical :: outer_maximum = .false.
    logical :: under_relaxation = .false.
    logical :: gamma = .false.
    logical :: theta = .false.
    logical :: akappa = .false.
    logical :: amomentum = .false.
    logical :: numtrack = .false.
    logical :: btol = .false.
    logical :: breduc = .false.
    logical :: res_lim = .false.
    logical :: inner_maximum = .false.
    logical :: inner_dvclose = .false.
    logical :: rcloserecord = .false.
    logical :: inner_rclose = .false.
    logical :: rclose_option = .false.
    logical :: linear_accel = .false.
    logical :: ipctype = .false.
    logical :: relax = .false.
    logical :: level = .false.
    logical :: droptol = .false.
    logical :: nsmooth = .false.
    logical :: smoother_type = .false.
    logical :: strthresh = .false.
    logical :: north = .false.
    logical :: scaling_method = .false.
    logical :: reorder_method = .false.
  end type SlnImsParamFoundType

  logical :: sln_ims_multi_package = .false.
  logical :: sln_ims_is_advanced = .false.
  logical :: sln_ims_developmode = .false.

  character(len=16), parameter :: &
    sln_ims_subpackages(*) = &
    [ &
    '                ' &
    ]

  type(InputParamDefinitionType), parameter :: &
    slnims_print_option = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'OPTIONS', & ! block
    'PRINT_OPTION', & ! tag name
    'PRINT_OPTION', & ! fortran variable
    'STRING', & ! type
    '', & ! shape
    'print option', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_complexity = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'OPTIONS', & ! block
    'COMPLEXITY', & ! tag name
    'COMPLEXITY', & ! fortran variable
    'STRING', & ! type
    '', & ! shape
    'solver complexity', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_outcsvfilerec = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'OPTIONS', & ! block
    'CSV_OUTER_OUTPUT_FILERECORD', & ! tag name
    'OUTCSVFILEREC', & ! fortran variable
    'RECORD CSV_OUTER_OUTPUT FILEOUT OUTER_CSVFILE', & ! type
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
    slnims_csv_outer_output = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'OPTIONS', & ! block
    'CSV_OUTER_OUTPUT', & ! tag name
    'CSV_OUTER_OUTPUT', & ! fortran variable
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
    slnims_fileout = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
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
    slnims_outer_csvfile = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'OPTIONS', & ! block
    'OUTER_CSVFILE', & ! tag name
    'OUTER_CSVFILE', & ! fortran variable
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
    slnims_incsvfilerec = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'OPTIONS', & ! block
    'CSV_INNER_OUTPUT_FILERECORD', & ! tag name
    'INCSVFILEREC', & ! fortran variable
    'RECORD CSV_INNER_OUTPUT FILEOUT INNER_CSVFILE', & ! type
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
    slnims_csv_inner_output = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'OPTIONS', & ! block
    'CSV_INNER_OUTPUT', & ! tag name
    'CSV_INNER_OUTPUT', & ! fortran variable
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
    slnims_inner_csvfile = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'OPTIONS', & ! block
    'INNER_CSVFILE', & ! tag name
    'INNER_CSVFILE', & ! fortran variable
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
    slnims_no_ptcrecord = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'OPTIONS', & ! block
    'NO_PTCRECORD', & ! tag name
    'NO_PTCRECORD', & ! fortran variable
    'RECORD NO_PTC NO_PTC_OPTION', & ! type
    '', & ! shape
    'no_ptc record', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_no_ptc = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'OPTIONS', & ! block
    'NO_PTC', & ! tag name
    'NO_PTC', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    'no pseudo-transient continuation', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_no_ptc_option = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'OPTIONS', & ! block
    'NO_PTC_OPTION', & ! tag name
    'NO_PTC_OPTION', & ! fortran variable
    'STRING', & ! type
    '', & ! shape
    'no pseudo-transient continuation option', & ! longname
    .false., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_atsfrac = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'OPTIONS', & ! block
    'ATS_OUTER_MAXIMUM_FRACTION', & ! tag name
    'ATSFRAC', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'fraction of outer maximum used with ats', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_dev_ptc = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'OPTIONS', & ! block
    'DEV_PTC', & ! tag name
    'DEV_PTC', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    'activate pseudo-transient continuation', & ! longname
    .false., & ! required
    .true., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_ptcfilerec = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'OPTIONS', & ! block
    'DEV_PTC_OUTPUT_FILERECORD', & ! tag name
    'PTCFILEREC', & ! fortran variable
    'RECORD DEV_PTC_OUTPUT FILEOUT DEV_PTCFILE', & ! type
    '', & ! shape
    '', & ! longname
    .false., & ! required
    .true., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_dev_ptc_output = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'OPTIONS', & ! block
    'DEV_PTC_OUTPUT', & ! tag name
    'DEV_PTC_OUTPUT', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    'pseudo-transient continuation output keyword', & ! longname
    .true., & ! required
    .true., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_dev_ptcfile = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'OPTIONS', & ! block
    'DEV_PTCFILE', & ! tag name
    'DEV_PTCFILE', & ! fortran variable
    'STRING', & ! type
    '', & ! shape
    'file keyword', & ! longname
    .true., & ! required
    .true., & ! developmode
    .true., & ! multi-record
    .false., & ! tagged
    .true., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_dev_ptc_option = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'OPTIONS', & ! block
    'DEV_PTC_OPTION', & ! tag name
    'DEV_PTC_OPTION', & ! fortran variable
    'KEYWORD', & ! type
    '', & ! shape
    'use the norms to set the initial pseudo-transient '// &
    'continuation value', & ! longname
    .false., & ! required
    .true., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_dev_ptc_exponent = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'OPTIONS', & ! block
    'DEV_PTC_EXPONENT', & ! tag name
    'DEV_PTC_EXPONENT', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'pseudo-transient continuation exponent', & ! longname
    .false., & ! required
    .true., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_dev_ptc_del0 = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'OPTIONS', & ! block
    'DEV_PTC_DEL0', & ! tag name
    'DEV_PTC_DEL0', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'initial pseudo-transient continuation value', & ! longname
    .false., & ! required
    .true., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_outer_dvclose = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'NONLINEAR', & ! block
    'OUTER_DVCLOSE', & ! tag name
    'OUTER_DVCLOSE', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'dependent-variable change criterion', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_outer_maximum = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'NONLINEAR', & ! block
    'OUTER_MAXIMUM', & ! tag name
    'OUTER_MAXIMUM', & ! fortran variable
    'INTEGER', & ! type
    '', & ! shape
    'outer maximum iterations', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_under_relaxation = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'NONLINEAR', & ! block
    'UNDER_RELAXATION', & ! tag name
    'UNDER_RELAXATION', & ! fortran variable
    'STRING', & ! type
    '', & ! shape
    'under relaxation scheme', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_gamma = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'NONLINEAR', & ! block
    'UNDER_RELAXATION_GAMMA', & ! tag name
    'GAMMA', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'relaxation factor for SIMPLE or the history or memory term '// &
    'factor for the Cooley and delta-bar-delta algorithms', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_theta = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'NONLINEAR', & ! block
    'UNDER_RELAXATION_THETA', & ! tag name
    'THETA', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'under relaxation reduction factor', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_akappa = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'NONLINEAR', & ! block
    'UNDER_RELAXATION_KAPPA', & ! tag name
    'AKAPPA', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'under relaxation increment for the learning rate', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_amomentum = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'NONLINEAR', & ! block
    'UNDER_RELAXATION_MOMENTUM', & ! tag name
    'AMOMENTUM', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'fraction of past history changes that is added as a momentum '// &
    'term', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_numtrack = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'NONLINEAR', & ! block
    'BACKTRACKING_NUMBER', & ! tag name
    'NUMTRACK', & ! fortran variable
    'INTEGER', & ! type
    '', & ! shape
    'maximum number of backtracking iterations', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_btol = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'NONLINEAR', & ! block
    'BACKTRACKING_TOLERANCE', & ! tag name
    'BTOL', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'tolerance for residual change that is allowed for residual '// &
    'reduction', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_breduc = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'NONLINEAR', & ! block
    'BACKTRACKING_REDUCTION_FACTOR', & ! tag name
    'BREDUC', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'reduction in step size used for residual reduction '// &
    'computations', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_res_lim = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'NONLINEAR', & ! block
    'BACKTRACKING_RESIDUAL_LIMIT', & ! tag name
    'RES_LIM', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'limit to which the residual is reduced with backtracking', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_inner_maximum = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'LINEAR', & ! block
    'INNER_MAXIMUM', & ! tag name
    'INNER_MAXIMUM', & ! fortran variable
    'INTEGER', & ! type
    '', & ! shape
    'maximum number of inner iterations', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_inner_dvclose = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'LINEAR', & ! block
    'INNER_DVCLOSE', & ! tag name
    'INNER_DVCLOSE', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'dependent-variable change tolerance', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_rcloserecord = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'LINEAR', & ! block
    'RCLOSERECORD', & ! tag name
    'RCLOSERECORD', & ! fortran variable
    'RECORD INNER_RCLOSE RCLOSE_OPTION', & ! type
    '', & ! shape
    'rclose record', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_inner_rclose = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'LINEAR', & ! block
    'INNER_RCLOSE', & ! tag name
    'INNER_RCLOSE', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'flow residual tolerance', & ! longname
    .true., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_rclose_option = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'LINEAR', & ! block
    'RCLOSE_OPTION', & ! tag name
    'RCLOSE_OPTION', & ! fortran variable
    'STRING', & ! type
    '', & ! shape
    'flow residual tolerance', & ! longname
    .false., & ! required
    .false., & ! developmode
    .true., & ! multi-record
    .false., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_linear_accel = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'LINEAR', & ! block
    'LINEAR_ACCELERATION', & ! tag name
    'LINEAR_ACCEL', & ! fortran variable
    'STRING', & ! type
    '', & ! shape
    'linear acceleration method', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_ipctype = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'LINEAR', & ! block
    'PRECONDITIONER_TYPE', & ! tag name
    'IPCTYPE', & ! fortran variable
    'STRING', & ! type
    '', & ! shape
    'preconditioner type', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_relax = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'LINEAR', & ! block
    'RELAXATION_FACTOR', & ! tag name
    'RELAX', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'relaxation factor used by ILU factorization or AMG multigrid '// &
    'cycle correction scaling', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_level = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'LINEAR', & ! block
    'PRECONDITIONER_LEVELS', & ! tag name
    'LEVEL', & ! fortran variable
    'INTEGER', & ! type
    '', & ! shape
    'level of fill for ILU decomposition', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_droptol = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'LINEAR', & ! block
    'PRECONDITIONER_DROP_TOLERANCE', & ! tag name
    'DROPTOL', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'drop tolerance used to drop preconditioner terms', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_nsmooth = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'LINEAR', & ! block
    'NUMBER_SMOOTHING_ITERATIONS', & ! tag name
    'NSMOOTH', & ! fortran variable
    'INTEGER', & ! type
    '', & ! shape
    'number of AMG smoother iterations per level', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_smoother_type = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'LINEAR', & ! block
    'SMOOTHER_TYPE', & ! tag name
    'SMOOTHER_TYPE', & ! fortran variable
    'STRING', & ! type
    '', & ! shape
    'AMG smoother type', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_strthresh = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'LINEAR', & ! block
    'PRECONDITIONER_STRENGTH_THRESHOLD', & ! tag name
    'STRTHRESH', & ! fortran variable
    'DOUBLE', & ! type
    '', & ! shape
    'AMG strength-of-connection threshold for aggregation '// &
    'coarsening', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_north = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'LINEAR', & ! block
    'NUMBER_ORTHOGONALIZATIONS', & ! tag name
    'NORTH', & ! fortran variable
    'INTEGER', & ! type
    '', & ! shape
    'number of orthogonalizations', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_scaling_method = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'LINEAR', & ! block
    'SCALING_METHOD', & ! tag name
    'SCALING_METHOD', & ! fortran variable
    'STRING', & ! type
    '', & ! shape
    'matrix scaling approach', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    slnims_reorder_method = InputParamDefinitionType &
    ( &
    'SLN', & ! component
    'IMS', & ! subcomponent
    'LINEAR', & ! block
    'REORDERING_METHOD', & ! tag name
    'REORDER_METHOD', & ! fortran variable
    'STRING', & ! type
    '', & ! shape
    'matrix reordering approach', & ! longname
    .false., & ! required
    .false., & ! developmode
    .false., & ! multi-record
    .true., & ! tagged
    .false., & ! preserve case
    .false., & ! layered
    .false. & ! timeseries
    )

  type(InputParamDefinitionType), parameter :: &
    sln_ims_param_definitions(*) = &
    [ &
    slnims_print_option, &
    slnims_complexity, &
    slnims_outcsvfilerec, &
    slnims_csv_outer_output, &
    slnims_fileout, &
    slnims_outer_csvfile, &
    slnims_incsvfilerec, &
    slnims_csv_inner_output, &
    slnims_inner_csvfile, &
    slnims_no_ptcrecord, &
    slnims_no_ptc, &
    slnims_no_ptc_option, &
    slnims_atsfrac, &
    slnims_dev_ptc, &
    slnims_ptcfilerec, &
    slnims_dev_ptc_output, &
    slnims_dev_ptcfile, &
    slnims_dev_ptc_option, &
    slnims_dev_ptc_exponent, &
    slnims_dev_ptc_del0, &
    slnims_outer_dvclose, &
    slnims_outer_maximum, &
    slnims_under_relaxation, &
    slnims_gamma, &
    slnims_theta, &
    slnims_akappa, &
    slnims_amomentum, &
    slnims_numtrack, &
    slnims_btol, &
    slnims_breduc, &
    slnims_res_lim, &
    slnims_inner_maximum, &
    slnims_inner_dvclose, &
    slnims_rcloserecord, &
    slnims_inner_rclose, &
    slnims_rclose_option, &
    slnims_linear_accel, &
    slnims_ipctype, &
    slnims_relax, &
    slnims_level, &
    slnims_droptol, &
    slnims_nsmooth, &
    slnims_smoother_type, &
    slnims_strthresh, &
    slnims_north, &
    slnims_scaling_method, &
    slnims_reorder_method &
    ]

  type(InputParamDefinitionType), parameter :: &
    sln_ims_aggregate_definitions(*) = &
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
    sln_ims_block_definitions(*) = &
    [ &
    InputBlockDefinitionType( &
    'OPTIONS', & ! blockname
    .false., & ! required
    .false., & ! aggregate
    .false. & ! block_variable
    ), &
    InputBlockDefinitionType( &
    'NONLINEAR', & ! blockname
    .false., & ! required
    .false., & ! aggregate
    .false. & ! block_variable
    ), &
    InputBlockDefinitionType( &
    'LINEAR', & ! blockname
    .false., & ! required
    .false., & ! aggregate
    .false. & ! block_variable
    ) &
    ]

end module SlnImsInputModule
