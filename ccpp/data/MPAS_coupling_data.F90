!> \file MPAS_coupling_data.F90
!! MPAS dynamical core fields, on the physics (column,layer) index order, that are exchanged
!! with the MPAS interstitial schemes in ccpp/interstitials/mpas.
!!
!! These are filled and read by mpas/atmos_coupling.F90, which handles everything that needs
!! the MPAS pools: index reordering, halo exchanges, and the limited-area boundary mask.
module MPAS_coupling_data

!! \section arg_table_MPAS_coupling_data Argument Table
!! \htmlinclude MPAS_coupling_data.html
!!
  use ccpp_kinds, only : kind_dyn, kind_dbl_prec

  implicit none
  private

  public :: MPAS_coupling_create

  !> MPAS state
  real(kind=kind_dyn), allocatable, target, save, public :: q_dry(:,:,:)    !< tracers, per kg of dry air
  real(kind=kind_dyn), allocatable, target, save, public :: theta_m(:,:)    !< modified potential temperature (K)
  real(kind=kind_dyn), allocatable, target, save, public :: exner(:,:)      !< Exner function
  real(kind=kind_dyn), allocatable, target, save, public :: rho_zz(:,:)     !< dry air density divided by d(zeta)/dz (kg m-3)

  !> Tendencies returned to MPAS. The tracer tendency is always 64-bit, so that it is only
  !! rounded to the MPAS precision once, when applied.
  real(kind=kind_dbl_prec), allocatable, target, save, public :: dqdt_dry(:,:,:)    !< tracers, per kg of dry air (s-1)
  real(kind=kind_dyn),      allocatable, target, save, public :: rtheta_m_tend(:,:) !< rho_zz * d(theta_m)/dt, physics (kg K m-3 s-1)
  real(kind=kind_dyn),      allocatable, target, save, public :: dthetadt_mp(:,:)   !< d(theta)/dt, microphysics (K s-1)

  !> Is the tracer per kg of air? (mass or number mixing ratio)
  logical, allocatable, target, save, public :: is_per_kg_air(:)

  !> MPAS constants and time step
  real(kind=kind_dyn), target, save, public :: rvord  = 0._kind_dyn !< Rv/Rd used by MPAS
  real(kind=kind_dyn), target, save, public :: dt_mpas = 0._kind_dyn !< MPAS time step (s)

contains

  subroutine MPAS_coupling_create(ncols, levs, ntrac)
    integer, intent(in) :: ncols, levs, ntrac

    allocate(q_dry(ncols,levs,ntrac),    source=0._kind_dyn)
    allocate(theta_m(ncols,levs),        source=0._kind_dyn)
    allocate(exner(ncols,levs),          source=0._kind_dyn)
    allocate(rho_zz(ncols,levs),         source=0._kind_dyn)
    allocate(dqdt_dry(ncols,levs,ntrac), source=0._kind_dbl_prec)
    allocate(rtheta_m_tend(ncols,levs),  source=0._kind_dyn)
    allocate(dthetadt_mp(ncols,levs),    source=0._kind_dyn)
    allocate(is_per_kg_air(ntrac),       source=.true.)

  end subroutine MPAS_coupling_create

end module MPAS_coupling_data
