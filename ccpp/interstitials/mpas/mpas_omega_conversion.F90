!> \file mpas_omega_conversion.F90
!! CCPP interstitial schemes that convert the MPAS vertical velocity (w, at layer interfaces)
!! to the layer-mean pressure velocity (omega) used by the CCPP Physics.
!!
!!      omega = -rho g w,   rho = zz * rho_zz (dry air density)
!!
!! | Scheme                     | Suite group          | Conversion |
!! |----------------------------|----------------------|------------|
!! | mpas_omega_to_physics      | time_vary (first)    | w -> vvl   |
!! | mpas_omega_to_microphysics | microphysics (first) | w -> vvl   |
!!
!! gravity comes from the host, because the MPAS value differs from that in physcons.
module mpas_omega_conversion
  use ccpp_kinds, only : kind_phys, kind_dyn

  implicit none
  private

  public :: mpas_omega_to_physics_init, mpas_omega_to_physics_timestep_init
  public :: mpas_omega_to_microphysics_run

contains

!> \section arg_table_mpas_omega_to_physics_init Argument Table
!! \htmlinclude mpas_omega_to_physics_init.html
!!
  subroutine mpas_omega_to_physics_init(im, levs, gravity, w, zz, rho_zz, vvl, errmsg, errflg)
    integer,              intent(in   ) :: im, levs
    real(kind=kind_dyn),  intent(in   ) :: gravity
    real(kind=kind_dyn),  intent(in   ) :: w(:,:), zz(:,:), rho_zz(:,:)
    real(kind=kind_phys), intent(  out) :: vvl(:,:)
    character(len=*),     intent(  out) :: errmsg
    integer,              intent(  out) :: errflg

    errmsg = ''
    errflg = 0

    call w_to_omega(im, levs, gravity, w, zz, rho_zz, vvl)

  end subroutine mpas_omega_to_physics_init

!> \section arg_table_mpas_omega_to_physics_timestep_init Argument Table
!! \htmlinclude mpas_omega_to_physics_timestep_init.html
!!
  subroutine mpas_omega_to_physics_timestep_init(im, levs, gravity, w, zz, rho_zz, vvl, errmsg, errflg)
    integer,              intent(in   ) :: im, levs
    real(kind=kind_dyn),  intent(in   ) :: gravity
    real(kind=kind_dyn),  intent(in   ) :: w(:,:), zz(:,:), rho_zz(:,:)
    real(kind=kind_phys), intent(  out) :: vvl(:,:)
    character(len=*),     intent(  out) :: errmsg
    integer,              intent(  out) :: errflg

    errmsg = ''
    errflg = 0

    call w_to_omega(im, levs, gravity, w, zz, rho_zz, vvl)

  end subroutine mpas_omega_to_physics_timestep_init

!> \section arg_table_mpas_omega_to_microphysics_run Argument Table
!! \htmlinclude mpas_omega_to_microphysics_run.html
!!
!! The dynamics updates w and rho_zz between the physics and microphysics groups.
  subroutine mpas_omega_to_microphysics_run(im, levs, gravity, w, zz, rho_zz, vvl, errmsg, errflg)
    integer,              intent(in   ) :: im, levs
    real(kind=kind_dyn),  intent(in   ) :: gravity
    real(kind=kind_dyn),  intent(in   ) :: w(:,:), zz(:,:), rho_zz(:,:)
    real(kind=kind_phys), intent(  out) :: vvl(:,:)
    character(len=*),     intent(  out) :: errmsg
    integer,              intent(  out) :: errflg

    errmsg = ''
    errflg = 0

    call w_to_omega(im, levs, gravity, w, zz, rho_zz, vvl)

  end subroutine mpas_omega_to_microphysics_run

!> Layer-mean omega. Evaluated in the MPAS precision, as in the original coupling layer code.
  subroutine w_to_omega(im, levs, gravity, w, zz, rho_zz, omega)
    integer,              intent(in   ) :: im, levs
    real(kind=kind_dyn),  intent(in   ) :: gravity
    real(kind=kind_dyn),  intent(in   ) :: w(:,:), zz(:,:), rho_zz(:,:)
    real(kind=kind_phys), intent(  out) :: omega(:,:)

    real(kind=kind_dyn) :: rho
    integer :: i, k

    do k = 1, levs
       do i = 1, im
          rho = zz(i,k)*rho_zz(i,k)
          omega(i,k) = -0.5_kind_dyn*(w(i,k) + w(i,k+1))*rho*gravity
       end do
    end do

  end subroutine w_to_omega

end module mpas_omega_conversion
