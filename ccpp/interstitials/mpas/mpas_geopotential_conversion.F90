!> \file mpas_geopotential_conversion.F90
!! CCPP interstitial scheme that converts the MPAS layer interface heights to the geopotential
!! used by the CCPP Physics, which is relative to the model surface.
!!
!! | Scheme                       | Suite group       | Conversion       |
!! |------------------------------|-------------------|------------------|
!! | mpas_geopotential_to_physics | time_vary (first) | zi -> phil, phii |
!!
!! The MPAS heights do not change in time, so there is no microphysics counterpart.
!!
!! gravity comes from the host, because the MPAS value differs from that in physcons.
module mpas_geopotential_conversion
  use ccpp_kinds, only : kind_phys, kind_dyn

  implicit none
  private

  public :: mpas_geopotential_to_physics_init, mpas_geopotential_to_physics_timestep_init

contains

!> \section arg_table_mpas_geopotential_to_physics_init Argument Table
!! \htmlinclude mpas_geopotential_to_physics_init.html
!!
!! The initialization phase of some schemes (e.g. mp_tempo) reads the geopotential.
  subroutine mpas_geopotential_to_physics_init(im, levs, gravity, zi, phil, phii, errmsg, errflg)
    integer,              intent(in   ) :: im, levs
    real(kind=kind_dyn),  intent(in   ) :: gravity
    real(kind=kind_phys), intent(in   ) :: zi(:,:)
    real(kind=kind_phys), intent(  out) :: phil(:,:), phii(:,:)
    character(len=*),     intent(  out) :: errmsg
    integer,              intent(  out) :: errflg

    errmsg = ''
    errflg = 0

    call height_to_geopotential(im, levs, gravity, zi, phil, phii)

  end subroutine mpas_geopotential_to_physics_init

!> \section arg_table_mpas_geopotential_to_physics_timestep_init Argument Table
!! \htmlinclude mpas_geopotential_to_physics_timestep_init.html
!!
  subroutine mpas_geopotential_to_physics_timestep_init(im, levs, gravity, zi, phil, phii, errmsg, errflg)
    integer,              intent(in   ) :: im, levs
    real(kind=kind_dyn),  intent(in   ) :: gravity
    real(kind=kind_phys), intent(in   ) :: zi(:,:)
    real(kind=kind_phys), intent(  out) :: phil(:,:), phii(:,:)
    character(len=*),     intent(  out) :: errmsg
    integer,              intent(  out) :: errflg

    errmsg = ''
    errflg = 0

    call height_to_geopotential(im, levs, gravity, zi, phil, phii)

  end subroutine mpas_geopotential_to_physics_timestep_init

!> Geopotential at layer centers and interfaces, relative to the lowest interface.
!! Evaluated in the MPAS precision, as in the original coupling layer code.
  subroutine height_to_geopotential(im, levs, gravity, zi, phil, phii)
    integer,              intent(in   ) :: im, levs
    real(kind=kind_dyn),  intent(in   ) :: gravity
    real(kind=kind_phys), intent(in   ) :: zi(:,:)
    real(kind=kind_phys), intent(  out) :: phil(:,:), phii(:,:)

    real(kind=kind_dyn) :: zsfc, zlo, zhi
    integer :: i, k

    do k = 1, levs
       do i = 1, im
          zsfc = zi(i,1)
          zlo  = zi(i,k)
          zhi  = zi(i,k+1)
          phil(i,k) = (0.5_kind_dyn*(zhi + zlo) - zsfc)*gravity
          phii(i,k) = (zlo - zsfc)*gravity
       end do
    end do

    do i = 1, im
       zsfc = zi(i,1)
       zhi  = zi(i,levs+1)
       phii(i,levs+1) = (zhi - zsfc)*gravity
    end do

  end subroutine height_to_geopotential

end module mpas_geopotential_conversion
