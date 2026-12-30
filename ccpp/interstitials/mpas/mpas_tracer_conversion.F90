!> \file mpas_tracer_conversion.F90
!! CCPP interstitial schemes that convert tracers, and their tendencies, between the MPAS
!! convention (per kg of dry air) and the CCPP Physics convention (per kg of moist air).
!!
!! With r the dry mixing ratio of a tracer and rv that of water vapor,
!!
!!      q = r / (1 + rv)            r = q / (1 - qv)
!!
!! Tracers that are not "per kg of air" (e.g. TKE) are passed through unscaled. They are
!! identified by the host, in is_per_kg_air.
!!
!! | Scheme                      | Suite group                 | Conversion                    |
!! |-----------------------------|-----------------------------|-------------------------------|
!! | mpas_tracer_to_physics      | time_vary (first)           | dry state -> qgrs             |
!! | mpas_tracer_to_microphysics | microphysics (first)        | dry state -> gq0              |
!! | mpas_tracer_tend_to_dycore  | physics, microphysics (end) | moist dqdt -> dry tendency    |
module mpas_tracer_conversion
  use ccpp_kinds, only : kind_phys, kind_dyn, kind_dbl_prec

  implicit none
  private

  public :: mpas_tracer_to_physics_init, mpas_tracer_to_physics_timestep_init
  public :: mpas_tracer_to_microphysics_run
  public :: mpas_tracer_tend_to_dycore_run
  public :: advance_dry_tracer

contains

!> \section arg_table_mpas_tracer_to_physics_init Argument Table
!! \htmlinclude mpas_tracer_to_physics_init.html
!!
!! The initialization phase of some schemes (e.g. mp_tempo) reads the model state, so the
!! conversion is needed here too. GFS_time_vary_pre, which copies qgrs to gq0, only does so
!! in the timestep_init phase, so also set gq0 here.
  subroutine mpas_tracer_to_physics_init(ntrac, ntqv, is_per_kg_air, q_dry, qgrs, gq0, errmsg, errflg)
    integer,               intent(in   ) :: ntrac, ntqv
    logical,               intent(in   ) :: is_per_kg_air(:)
    real(kind=kind_dyn),   intent(in   ) :: q_dry(:,:,:)
    real(kind=kind_phys),  intent(inout) :: qgrs(:,:,:)
    real(kind=kind_phys),  intent(inout) :: gq0(:,:,:)
    character(len=*),      intent(  out) :: errmsg
    integer,               intent(  out) :: errflg

    errmsg = ''
    errflg = 0

    call dry_to_moist(ntrac, ntqv, is_per_kg_air, q_dry, qgrs)
    gq0(:,:,:) = qgrs(:,:,:)

  end subroutine mpas_tracer_to_physics_init

!> \section arg_table_mpas_tracer_to_physics_timestep_init Argument Table
!! \htmlinclude mpas_tracer_to_physics_timestep_init.html
!!
!! Must come before GFS_time_vary_pre, which copies qgrs to gq0.
  subroutine mpas_tracer_to_physics_timestep_init(ntrac, ntqv, is_per_kg_air, q_dry, qgrs, errmsg, errflg)
    integer,               intent(in   ) :: ntrac, ntqv
    logical,               intent(in   ) :: is_per_kg_air(:)
    real(kind=kind_dyn),   intent(in   ) :: q_dry(:,:,:)
    real(kind=kind_phys),  intent(inout) :: qgrs(:,:,:)
    character(len=*),      intent(  out) :: errmsg
    integer,               intent(  out) :: errflg

    errmsg = ''
    errflg = 0

    call dry_to_moist(ntrac, ntqv, is_per_kg_air, q_dry, qgrs)

  end subroutine mpas_tracer_to_physics_timestep_init

!> \section arg_table_mpas_tracer_to_microphysics_run Argument Table
!! \htmlinclude mpas_tracer_to_microphysics_run.html
!!
  subroutine mpas_tracer_to_microphysics_run(ntrac, ntqv, is_per_kg_air, q_dry, gq0, errmsg, errflg)
    integer,               intent(in   ) :: ntrac, ntqv
    logical,               intent(in   ) :: is_per_kg_air(:)
    real(kind=kind_dyn),   intent(in   ) :: q_dry(:,:,:)
    real(kind=kind_phys),  intent(inout) :: gq0(:,:,:)
    character(len=*),      intent(  out) :: errmsg
    integer,               intent(  out) :: errflg

    errmsg = ''
    errflg = 0

    call dry_to_moist(ntrac, ntqv, is_per_kg_air, q_dry, gq0)

  end subroutine mpas_tracer_to_microphysics_run

!> \section arg_table_mpas_tracer_tend_to_dycore_run Argument Table
!! \htmlinclude mpas_tracer_tend_to_dycore_run.html
!!
!! Convert accumulated tracer tendencies from moist to dry. This is the exact finite
!! difference over dt, not the linearized form, so that the vapor change during the step is
!! accounted for:
!!
!!      dr/dt = (dq/dt (1 - qv0) + q0 dqv/dt) / ((1 - qv1) (1 - qv0)),  qv1 = qv0 + dt dqv/dt
!!
!! q_dry has to be the state that the physics group started from.
  subroutine mpas_tracer_tend_to_dycore_run(im, levs, ntrac, ntqv, is_per_kg_air, dt, q_dry, dqdt, &
       dqdt_dry, errmsg, errflg)
    integer,                  intent(in   ) :: im, levs, ntrac, ntqv
    logical,                  intent(in   ) :: is_per_kg_air(:)
    real(kind=kind_dyn),      intent(in   ) :: dt
    real(kind=kind_dyn),      intent(in   ) :: q_dry(:,:,:)
    real(kind=kind_phys),     intent(in   ) :: dqdt(:,:,:)
    real(kind=kind_dbl_prec), intent(inout) :: dqdt_dry(:,:,:)
    character(len=*),         intent(  out) :: errmsg
    integer,                  intent(  out) :: errflg

    real(kind=kind_dbl_prec) :: rv0, qv0, qv1, dqv, qx0, den
    integer :: i, k, n

    errmsg = ''
    errflg = 0

    do n = 1, ntrac
       if (is_per_kg_air(n)) then
          do k = 1, levs
             do i = 1, im
                rv0 = max(0._kind_dyn, q_dry(i,k,ntqv))
                qv0 = rv0 / (1._kind_dbl_prec + rv0)
                dqv = dqdt(i,k,ntqv)
                qv1 = qv0 + dt*dqv
                den = (1._kind_dbl_prec - qv1) * (1._kind_dbl_prec - qv0)
                qx0 = max(0._kind_dyn, q_dry(i,k,n)) / (1._kind_dbl_prec + rv0)
                dqdt_dry(i,k,n) = (dqdt(i,k,n)*(1._kind_dbl_prec - qv0) + qx0*dqv) / den
             end do
          end do
       else
          do k = 1, levs
             do i = 1, im
                dqdt_dry(i,k,n) = dqdt(i,k,n)
             end do
          end do
       end if
    end do

  end subroutine mpas_tracer_tend_to_dycore_run

!> Dry -> moist conversion. Negative values are clipped.
  subroutine dry_to_moist(ntrac, ntqv, is_per_kg_air, q_dry, q_moist)
    integer,              intent(in   ) :: ntrac, ntqv
    logical,              intent(in   ) :: is_per_kg_air(:)
    real(kind=kind_dyn),  intent(in   ) :: q_dry(:,:,:)
    real(kind=kind_phys), intent(inout) :: q_moist(:,:,:)
    integer :: n

    do n = 1, ntrac
       if (is_per_kg_air(n)) then
          q_moist(:,:,n) = max(0._kind_dyn, q_dry(:,:,n)) / &
                           (1._kind_dyn + max(0._kind_dyn, q_dry(:,:,ntqv)))
       else
          q_moist(:,:,n) = max(0._kind_dyn, q_dry(:,:,n))
       end if
    end do

  end subroutine dry_to_moist

!> Advance a dry tracer over dt. Used by the host to update the MPAS state after the
!! microphysics, and by mpas_theta_m_from_microphysics to get the same updated vapor.
  elemental function advance_dry_tracer(q_dry, dqdt_dry, dt) result(q_new)
    real(kind=kind_dyn),      intent(in) :: q_dry, dt
    real(kind=kind_dbl_prec), intent(in) :: dqdt_dry
    real(kind=kind_dyn) :: q_new

    q_new = max(0._kind_dyn, q_dry + real(dt*dqdt_dry, kind_dyn))

  end function advance_dry_tracer

end module mpas_tracer_conversion
