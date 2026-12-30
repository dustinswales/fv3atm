!> \file mpas_theta_m_conversion.F90
!! CCPP interstitial schemes that convert between the MPAS modified potential temperature
!! (theta_m) and the air temperature used by the CCPP Physics, for the state and tendencies.
!!
!!      theta_m = theta (1 + Rv/Rd rv)            T = theta * exner
!!
!! where rv is the water vapor mixing ratio with respect to dry air.
!!
!! | Scheme                         | Suite group          | Conversion                             |
!! |--------------------------------|----------------------|----------------------------------------|
!! | mpas_theta_m_to_physics        | time_vary (first)    | theta_m -> tgrs, tgri                  |
!! | mpas_theta_m_to_microphysics   | microphysics (first) | theta_m -> gt0                         |
!! | mpas_theta_m_tend_to_dycore    | physics (end)        | dtdt -> rho_zz * d(theta_m)/dt         |
!! | mpas_theta_m_from_microphysics | microphysics (end)   | dtdt -> updated theta_m, d(theta)/dt   |
!!
!! The last two need the dry vapor tendency, so they come after mpas_tracer_tend_to_dycore.
!!
!! rvord comes from the host, because the MPAS gas constants differ from those in physcons.
!!
!! Negative vapor: mpas_theta_m_to_microphysics clips it, the other schemes do not. This is
!! inherited from the MPAS coupling layer (ufs_mpas_to_microphysics vs. the other routines).
module mpas_theta_m_conversion
  use ccpp_kinds,             only : kind_phys, kind_dyn, kind_dbl_prec
  use mpas_tracer_conversion, only : advance_dry_tracer

  implicit none
  private

  public :: mpas_theta_m_to_physics_init, mpas_theta_m_to_physics_timestep_init
  public :: mpas_theta_m_to_microphysics_run
  public :: mpas_theta_m_tend_to_dycore_run
  public :: mpas_theta_m_from_microphysics_run

contains

!> \section arg_table_mpas_theta_m_to_physics_init Argument Table
!! \htmlinclude mpas_theta_m_to_physics_init.html
!!
!! The initialization phase of some schemes (e.g. mp_tempo) reads the model state, so the
!! conversion is needed here too. GFS_time_vary_pre, which copies tgrs to gt0, only does so
!! in the timestep_init phase, so also set gt0 here.
  subroutine mpas_theta_m_to_physics_init(im, levs, rvord, theta_m, exner, qv_dry, zi, tgrs, tgri, &
       gt0, errmsg, errflg)
    integer,              intent(in   ) :: im, levs
    real(kind=kind_dyn),  intent(in   ) :: rvord
    real(kind=kind_dyn),  intent(in   ) :: theta_m(:,:), exner(:,:), qv_dry(:,:)
    real(kind=kind_phys), intent(in   ) :: zi(:,:)
    real(kind=kind_phys), intent(  out) :: tgrs(:,:), tgri(:,:), gt0(:,:)
    character(len=*),     intent(  out) :: errmsg
    integer,              intent(  out) :: errflg

    errmsg = ''
    errflg = 0

    call theta_m_to_temperature(im, levs, rvord, theta_m, exner, qv_dry, zi, tgrs, tgri)
    gt0(:,:) = tgrs(:,:)

  end subroutine mpas_theta_m_to_physics_init

!> \section arg_table_mpas_theta_m_to_physics_timestep_init Argument Table
!! \htmlinclude mpas_theta_m_to_physics_timestep_init.html
!!
!! Must come before GFS_time_vary_pre, which copies tgrs to gt0.
  subroutine mpas_theta_m_to_physics_timestep_init(im, levs, rvord, theta_m, exner, qv_dry, zi, &
       tgrs, tgri, errmsg, errflg)
    integer,              intent(in   ) :: im, levs
    real(kind=kind_dyn),  intent(in   ) :: rvord
    real(kind=kind_dyn),  intent(in   ) :: theta_m(:,:), exner(:,:), qv_dry(:,:)
    real(kind=kind_phys), intent(in   ) :: zi(:,:)
    real(kind=kind_phys), intent(  out) :: tgrs(:,:), tgri(:,:)
    character(len=*),     intent(  out) :: errmsg
    integer,              intent(  out) :: errflg

    errmsg = ''
    errflg = 0

    call theta_m_to_temperature(im, levs, rvord, theta_m, exner, qv_dry, zi, tgrs, tgri)

  end subroutine mpas_theta_m_to_physics_timestep_init

!> \section arg_table_mpas_theta_m_to_microphysics_run Argument Table
!! \htmlinclude mpas_theta_m_to_microphysics_run.html
!!
  subroutine mpas_theta_m_to_microphysics_run(im, levs, rvord, theta_m, exner, qv_dry, gt0, errmsg, errflg)
    integer,              intent(in   ) :: im, levs
    real(kind=kind_dyn),  intent(in   ) :: rvord
    real(kind=kind_dyn),  intent(in   ) :: theta_m(:,:), exner(:,:), qv_dry(:,:)
    real(kind=kind_phys), intent(  out) :: gt0(:,:)
    character(len=*),     intent(  out) :: errmsg
    integer,              intent(  out) :: errflg

    real(kind=kind_dyn) :: theta
    integer :: i, k

    errmsg = ''
    errflg = 0

    do k = 1, levs
       do i = 1, im
          theta    = theta_m(i,k) / (1._kind_dyn + rvord*max(0._kind_dyn, qv_dry(i,k)))
          gt0(i,k) = theta*exner(i,k)
       end do
    end do

  end subroutine mpas_theta_m_to_microphysics_run

!> \section arg_table_mpas_theta_m_tend_to_dycore_run Argument Table
!! \htmlinclude mpas_theta_m_tend_to_dycore_run.html
!!
!! d(theta_m)/dt = (1 + Rv/Rd rv) d(theta)/dt + Rv/Rd theta d(rv)/dt, multiplied by rho_zz.
!! The density factor is applied here, term by term, rather than in the host, to keep
!! results bit-for-bit identical with the original coupling layer code.
  subroutine mpas_theta_m_tend_to_dycore_run(im, levs, rvord, theta_m, exner, rho_zz, qv_dry, &
       dqvdt_dry, dtdt, rtheta_m_tend, errmsg, errflg)
    integer,                  intent(in   ) :: im, levs
    real(kind=kind_dyn),      intent(in   ) :: rvord
    real(kind=kind_dyn),      intent(in   ) :: theta_m(:,:), exner(:,:), rho_zz(:,:), qv_dry(:,:)
    real(kind=kind_dbl_prec), intent(in   ) :: dqvdt_dry(:,:)
    real(kind=kind_phys),     intent(in   ) :: dtdt(:,:)
    real(kind=kind_dyn),      intent(  out) :: rtheta_m_tend(:,:)
    character(len=*),         intent(  out) :: errmsg
    integer,                  intent(  out) :: errflg

    real(kind=kind_dyn) :: coeff, rtheta_tend, rqv_tend
    integer :: i, k

    errmsg = ''
    errflg = 0

    do k = 1, levs
       do i = 1, im
          rqv_tend    = real(dqvdt_dry(i,k), kind_dyn)*rho_zz(i,k)
          rtheta_tend = (dtdt(i,k)/exner(i,k))*rho_zz(i,k)
          coeff       = 1._kind_dyn + rvord*qv_dry(i,k)
          rtheta_m_tend(i,k) = coeff*rtheta_tend + rvord*theta_m(i,k)*rqv_tend/coeff
       end do
    end do

  end subroutine mpas_theta_m_tend_to_dycore_run

!> \section arg_table_mpas_theta_m_from_microphysics_run Argument Table
!! \htmlinclude mpas_theta_m_from_microphysics_run.html
!!
!! The microphysics is time-split from the dynamics, so this updates theta_m rather than
!! returning a tendency.
  subroutine mpas_theta_m_from_microphysics_run(im, levs, rvord, dt, exner, qv_dry, dqvdt_dry, dtdt, &
       theta_m, dthetadt, errmsg, errflg)
    integer,                  intent(in   ) :: im, levs
    real(kind=kind_dyn),      intent(in   ) :: rvord, dt
    real(kind=kind_dyn),      intent(in   ) :: exner(:,:), qv_dry(:,:)
    real(kind=kind_dbl_prec), intent(in   ) :: dqvdt_dry(:,:)
    real(kind=kind_phys),     intent(in   ) :: dtdt(:,:)
    real(kind=kind_dyn),      intent(inout) :: theta_m(:,:)
    real(kind=kind_dyn),      intent(  out) :: dthetadt(:,:)
    character(len=*),         intent(  out) :: errmsg
    integer,                  intent(  out) :: errflg

    real(kind=kind_dyn) :: coeff, theta_old, theta_new, qv_new
    integer :: i, k

    errmsg = ''
    errflg = 0

    do k = 1, levs
       do i = 1, im
          coeff     = 1._kind_dyn + rvord*qv_dry(i,k)
          theta_old = theta_m(i,k)/coeff
          theta_new = theta_old + dt*(dtdt(i,k)/exner(i,k))
          qv_new    = advance_dry_tracer(qv_dry(i,k), dqvdt_dry(i,k), dt)
          coeff     = 1._kind_dyn + rvord*qv_new
          theta_m(i,k)  = theta_new*coeff
          dthetadt(i,k) = (theta_new - theta_old)/dt
       end do
    end do

  end subroutine mpas_theta_m_from_microphysics_run

!> Layer temperature from theta_m, and its interpolation to the layer interfaces.
  subroutine theta_m_to_temperature(im, levs, rvord, theta_m, exner, qv_dry, zi, t, ti)
    integer,              intent(in   ) :: im, levs
    real(kind=kind_dyn),  intent(in   ) :: rvord
    real(kind=kind_dyn),  intent(in   ) :: theta_m(:,:), exner(:,:), qv_dry(:,:)
    real(kind=kind_phys), intent(in   ) :: zi(:,:)
    real(kind=kind_phys), intent(  out) :: t(:,:), ti(:,:)

    real(kind=kind_dyn) :: theta, dzi, z0, z1, z2, w1, w2
    integer :: i, k

    do k = 1, levs
       do i = 1, im
          theta  = theta_m(i,k) / (1._kind_dyn + rvord*qv_dry(i,k))
          t(i,k) = theta*exner(i,k)
       end do
    end do

    ! Interior interfaces.
    do k = 2, levs
       do i = 1, im
          z0  = zi(i,k)
          z1  = zi(i,k-1)
          z2  = zi(i,k+1)
          dzi = 1._kind_dyn/(z2 - z1)
          w1  = (z0 - z1)*dzi
          w2  = (z2 - z0)*dzi
          ti(i,k) = w1*t(i,k) + w2*t(i,k-1)
       end do
    end do

    ! Extrapolate from the two closest layers to the surface and the model top.
    do i = 1, im
       z0 = zi(i,1)
       z1 = 0.5_kind_dyn*(real(zi(i,1), kind_dyn) + real(zi(i,2), kind_dyn))
       z2 = 0.5_kind_dyn*(real(zi(i,2), kind_dyn) + real(zi(i,3), kind_dyn))
       w1 = (z0 - z2)/(z1 - z2)
       w2 = 1._kind_dyn - w1
       ti(i,1) = w1*t(i,1) + w2*t(i,2)

       z0 = zi(i,levs+1)
       z1 = 0.5_kind_dyn*(real(zi(i,levs+1), kind_dyn) + real(zi(i,levs),   kind_dyn))
       z2 = 0.5_kind_dyn*(real(zi(i,levs),   kind_dyn) + real(zi(i,levs-1), kind_dyn))
       w1 = (z0 - z2)/(z1 - z2)
       w2 = 1._kind_dyn - w1
       ti(i,levs+1) = w1*t(i,levs) + w2*t(i,levs-1)
    end do

  end subroutine theta_m_to_temperature

end module mpas_theta_m_conversion
