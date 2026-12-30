! ###########################################################################################
!> \file MPAS_typedefs.F90
!! Data containers for the MPAS dynamical core fields that are exchanged with the CCPP
!! interstitial schemes in ccpp/interstitials/mpas. All fields are on the physics
!! (column,layer) index order.
!!
!! "In" and "out" are from the point of view of the MPAS dynamical core, the opposite of
!! GFS_statein_type and GFS_stateout_type:
!!
!!   MPAS_statein  - physics -> MPAS. Set by the schemes, read by mpas/atmos_coupling.F90
!!   MPAS_stateout - MPAS -> physics. Set by mpas/atmos_coupling.F90, read by the schemes
!!
!! mpas/atmos_coupling.F90 handles everything that needs the MPAS pools: index reordering,
!! halo exchanges, and the limited-area boundary mask.
! ########################################################################################### 
module MPAS_typedefs
  use mpi_f08
  use ccpp_kinds, only: kind_phys, kind_dyn, kind_dbl_prec, kind_sngl_prec
  implicit none

!> \section arg_table_MPAS_typedefs
!! \htmlinclude MPAS_typedefs.html
!!

  !> #########################################################################################
  !! \section arg_table_MPAS_statein_type
  !! \htmlinclude MPAS_statein_type.html
  !!
  !> Tendencies from the CCPP Physics, input to MPAS. The tracer tendency is always 64-bit, so
  !! that it is only rounded to the MPAS precision once, when applied.
  !> #########################################################################################
  type MPAS_statein_type
     real(kind=kind_dbl_prec), pointer :: dqdt_dry(:,:,:)    => null() !< tracers, per kg of dry air (s-1)
     real(kind=kind_dyn),      pointer :: rtheta_m_tend(:,:) => null() !< rho_zz * d(theta_m)/dt, physics group (kg K m-3 s-1)
     real(kind=kind_dyn),      pointer :: dthetadt_mp(:,:)   => null() !< d(theta)/dt, microphysics group (K s-1)
   contains
     procedure :: create => mpas_statein_create
  end type MPAS_statein_type

  !> #########################################################################################
  !! \section arg_table_MPAS_stateout_type
  !! \htmlinclude MPAS_stateout_type.html
  !!
  !> MPAS state, output to the CCPP Physics. theta_m is updated by the microphysics group.
  !> #########################################################################################
  type MPAS_stateout_type
     real(kind=kind_dyn), pointer :: q_dry(:,:,:) => null() !< tracers, per kg of dry air
     real(kind=kind_dyn), pointer :: theta_m(:,:) => null() !< modified potential temperature (K)
     real(kind=kind_dyn), pointer :: exner(:,:)   => null() !< Exner function
     real(kind=kind_dyn), pointer :: rho_zz(:,:)  => null() !< dry air density divided by d(zeta)/dz (kg m-3)
     real(kind=kind_dyn), pointer :: zz(:,:)      => null() !< d(zeta)/dz, vertical metric
     real(kind=kind_dyn), pointer :: w(:,:)       => null() !< vertical velocity at layer interfaces (m s-1)
   contains
     procedure :: create => mpas_stateout_create
  end type MPAS_stateout_type

  !> Data containers. These are here, not in CCPP_data, because that is shared with FV3.
  type(MPAS_statein_type),  save, target :: MPAS_statein
  type(MPAS_stateout_type), save, target :: MPAS_stateout

  !> Is the tracer per kg of air? (mass or number mixing ratio)
  logical, allocatable, save, target :: is_per_kg_air(:)

  !> MPAS constants and time step
  real(kind=kind_dyn), save, target :: mpas_rvord   = 0._kind_dyn !< Rv/Rd used by MPAS
  real(kind=kind_dyn), save, target :: mpas_gravity = 0._kind_dyn !< gravitational acceleration used by MPAS (m s-2)
  real(kind=kind_dyn), save, target :: mpas_dt      = 0._kind_dyn !< MPAS time step (s)

contains

  subroutine mpas_statein_create(Statein, ncols, levs, ntrac)
    class(MPAS_statein_type), intent(inout) :: Statein
    integer,                  intent(in   ) :: ncols, levs, ntrac

    allocate(Statein%dqdt_dry(ncols,levs,ntrac), source=0._kind_dbl_prec)
    allocate(Statein%rtheta_m_tend(ncols,levs),  source=0._kind_dyn)
    allocate(Statein%dthetadt_mp(ncols,levs),    source=0._kind_dyn)

  end subroutine mpas_statein_create

  subroutine mpas_stateout_create(Stateout, ncols, levs, ntrac)
    class(MPAS_stateout_type), intent(inout) :: Stateout
    integer,                   intent(in   ) :: ncols, levs, ntrac

    allocate(Stateout%q_dry(ncols,levs,ntrac), source=0._kind_dyn)
    allocate(Stateout%theta_m(ncols,levs),     source=0._kind_dyn)
    allocate(Stateout%exner(ncols,levs),       source=0._kind_dyn)
    allocate(Stateout%rho_zz(ncols,levs),      source=0._kind_dyn)
    allocate(Stateout%zz(ncols,levs),          source=0._kind_dyn)
    allocate(Stateout%w(ncols,levs+1),         source=0._kind_dyn)

  end subroutine mpas_stateout_create

end module MPAS_typedefs
