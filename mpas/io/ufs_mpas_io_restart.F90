!> ###########################################################################################
!> \file ufs_mpas_io_restart.F90
!>
!> ###########################################################################################
module ufs_mpas_io_restart
  use ufs_mpas_io_mod, only : var_info_type
  implicit none
  !> #########################################################################################
  !> This list corresponds to the "restart" stream in MPAS registry.
  !> It consists of variables that are members of the "diag", "state" and "mesh" structures.
  !> Only variables that are specific to the "restart" stream are included: the mesh and
  !> other static fields come from the initial-condition/invariant file, the LBCs from the
  !> LBC files.
  !>
  !> Fields from the registry "restart" stream that are not listed, because the restart
  !> recomputes them:
  !>   uReconstructZonal, uReconstructMeridional  - atm_mpas_init_block (mpas_reconstruct)
  !> The physics tendencies (tend_physics) are not needed either: ufs_physics_to_mpas
  !> recomputes them before each dynamics call.
  !> #########################################################################################
  type(var_info_type), parameter :: restart_var_info_list(*) = [ &
       var_info_type('scalars'                         , 'real'      , 3), &
       var_info_type('initial_time'                    , 'character' , 0), &
       var_info_type('xtime'                           , 'character' , 0), &
       var_info_type('Time'                            , 'real'      , 0), &
       ! Reference profiles (mesh pool); constant in time, used by the dynamics
       var_info_type('u_init'                          , 'real'      , 1), &
       var_info_type('v_init'                          , 'real'      , 1), &
       var_info_type('t_init'                          , 'real'      , 2), &
       var_info_type('qv_init'                         , 'real'      , 1), &
       var_info_type('u'                               , 'real'      , 2), &
       var_info_type('w'                               , 'real'      , 2), &
       var_info_type('rho_zz'                          , 'real'      , 2), &
       var_info_type('theta_m'                         , 'real'      , 2), &
       var_info_type('pressure_p'                      , 'real'      , 2), &
       var_info_type('rho'                             , 'real'      , 2), &
       var_info_type('theta'                           , 'real'      , 2), &
       var_info_type('relhum'                          , 'real'      , 2), &
       var_info_type('circulation'                     , 'real'      , 2), &
       var_info_type('exner'                           , 'real'      , 2), &
       var_info_type('exner_base'                      , 'real'      , 2), &
       var_info_type('rtheta_base'                     , 'real'      , 2), &
       var_info_type('pressure_base'                   , 'real'      , 2), &
       var_info_type('rho_base'                        , 'real'      , 2), &
       var_info_type('theta_base'                      , 'real'      , 2), &
       var_info_type('rtheta_p'                        , 'real'      , 2), &
       var_info_type('ru'                              , 'real'      , 2), &
       var_info_type('ru_p'                            , 'real'      , 2), &
       var_info_type('rw'                              , 'real'      , 2), &
       var_info_type('rw_p'                            , 'real'      , 2), &
       var_info_type('rho_p'                           , 'real'      , 2), &
       var_info_type('surface_pressure'                , 'real'      , 1)  &
    ]

contains
  
end module ufs_mpas_io_restart
