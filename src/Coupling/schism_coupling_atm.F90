!> SCHISM's coupling layer, partner-specific module: the atmosphere
!!
!! Everything SCHISM exchanges with an atmosphere model (ICON-CLM in the
!! setup this was written for), and nothing about which model that is: the
!! coupling configuration connects the fields to whoever provides them.
!!
!! SCHISM receives the state of the atmosphere at the sea surface and computes
!! the turbulent fluxes, the wind stress and the heat budget itself with its
!! bulk formulae (misc_subs / sflux_9c, the externally forced mode nws=4,
!! ihconsv=1) from its own sea surface temperature. It sends back that
!! temperature.
!!
!!   received (collection size 1, on the nodes)
!!     eastward_wind_10m                      m s-1    -> windx2
!!     northward_wind_10m                     m s-1    -> windy2
!!     air_pressure_at_sea_level              Pa       -> pr2
!!     air_temperature_2m                     K        -> airt2
!!     specific_humidity_2m                   kg kg-1  -> shum2
!!     surface_downwelling_shortwave_flux     W m-2    -> srad   (before albedo)
!!     surface_downwelling_longwave_flux      W m-2    -> hradd
!!     precipitation_flux                     kg m-2 s-1 -> fluxprc  (PREC_EVAP)
!!     snowfall_flux                          kg m-2 s-1 -> prec_snow (PREC_EVAP)
!!   sent
!!     sea_surface_temperature                K        <- tr_nd(1,nvrt,:)
!!
!! The wind is the true eastward/northward wind (SCHISM's ics=2 convention).
!!
!! Why a buffer and `atm_apply`: the coupler delivers data only on coupling
!! steps, and SCHISM's heat budget changes the shortwave flux in place
!! (albedo) each time it runs. The layer therefore keeps the last received
!! values in its own arrays and hands them to SCHISM before every step.
!!
!! Compiled only with USE_YAC.
module schism_coupling_atm

  use schism_glbl, only : rkind, np, npa, nvrt, tr_nd, windx2, windy2, pr2, &
                          airt2, shum2, srad, hradd, iplg, pi
#ifdef PREC_EVAP
  use schism_glbl, only : fluxprc, prec_snow
#endif
  use schism_msgp, only : parallel_abort
  use schism_coupler_yac

  implicit none

  private

  public :: atm_define, atm_check, atm_exchange, atm_apply, atm_set_coordinates

#ifdef PREC_EVAP
  integer, parameter :: n_rcv = 9
#else
  integer, parameter :: n_rcv = 7
#endif

  !> A fill value in the configuration (interpolation `fixed`) marks target
  !! nodes that no source point covers
  real(rkind), parameter :: fill_value = -9999.0_rkind

  integer, parameter :: i_u = 1, i_v = 2, i_p = 3, i_t = 4, i_q = 5, &
                        i_sw = 6, i_lw = 7, i_prc = 8, i_snw = 9

  character(len=40), parameter :: rcv_name(9) = [character(len=40) :: &
    'eastward_wind_10m', 'northward_wind_10m', 'air_pressure_at_sea_level', &
    'air_temperature_2m', 'specific_humidity_2m', &
    'surface_downwelling_shortwave_flux', 'surface_downwelling_longwave_flux', &
    'precipitation_flux', 'snowfall_flux']
  character(len=60), parameter :: rcv_units(9) = [character(len=60) :: &
    'm s-1', 'm s-1', 'Pa', 'K', 'kg kg-1', 'W m-2', 'W m-2', &
    'kg m-2 s-1', 'kg m-2 s-1']
  !> What SCHISM assumes before the first exchange (the defaults of its
  !! externally forced mode)
  real(rkind), parameter :: rcv_default(9) = [0.0_rkind, 0.0_rkind, 1.0e5_rkind, &
    293.15_rkind, 0.0_rkind, 0.0_rkind, 0.0_rkind, 0.0_rkind, 0.0_rkind]

  character(len=*), parameter :: sst_name = 'sea_surface_temperature'
  real(rkind), parameter :: kelvin = 273.15_rkind

  integer, save :: rcv_id(9) = -1
  integer, save :: sst_id = -1
  logical, save :: rcv_on(9) = .false.
  logical, save :: sst_on = .false.
  logical, save :: have_data(9) = .false.

  !> Last received values on the local nodes
  real(rkind), allocatable, save :: rcv(:,:)
  real(rkind), allocatable, save :: sst(:,:)
  !> Node coordinates in degrees, for messages
  real(rkind), allocatable, save :: lon_deg(:), lat_deg(:)

contains

  !> The coordinates of the local nodes (radians), kept for diagnostics
  subroutine atm_set_coordinates(lon, lat)

    real(rkind), intent(in) :: lon(:), lat(:)

    lon_deg = lon * 180.0_rkind / pi
    lat_deg = lat * 180.0_rkind / pi

  end subroutine atm_set_coordinates

  !> Declare the fields; `timestep` is SCHISM's time step in seconds
  subroutine atm_define(timestep)

    integer, intent(in) :: timestep
    integer :: k

    allocate(rcv(npa, n_rcv), sst(npa, 1))
    do k = 1, n_rcv
      rcv(:, k) = rcv_default(k)
    end do
    sst = 0.0_rkind

    do k = 1, n_rcv
      call cplr_def_field(rcv_id(k), trim(rcv_name(k)), 1, timestep, &
        'units: ' // trim(rcv_units(k)) // new_line('a') // &
        'comment: received by SCHISM on its nodes')
    end do
    call cplr_def_field(sst_id, sst_name, 1, timestep, &
      'standard_name: sea_surface_temperature' // new_line('a') // &
      'units: K' // new_line('a') // &
      'comment: temperature of the uppermost SCHISM layer, on the nodes')

  end subroutine atm_define

  !> After the definition phase: which of the fields are coupled?
  !!
  !! SCHISM cannot run its heat budget without the atmosphere, so a missing
  !! source is an error; sending the temperature is optional (one-way coupling).
  subroutine atm_check()

    integer :: k
    character(len=:), allocatable :: src_comp, src_grid, src_field
    character(len=512) :: missing

    missing = ''
    do k = 1, n_rcv
      rcv_on(k) = cplr_field_is_target(rcv_id(k))
      if (rcv_on(k)) then
        call cplr_field_source(rcv_id(k), src_comp, src_grid, src_field)
        call cplr_log(trim(rcv_name(k)) // ' <- ' // src_comp // '/' // &
                      src_grid // '/' // src_field)
      else
        missing = trim(missing) // ' ' // trim(rcv_name(k))
      end if
    end do
    if (len_trim(missing) > 0) &
      call cplr_error('SCHISM needs these fields from the atmosphere, but ' // &
        'no couple of the coupling configuration provides them:' // trim(missing))

    sst_on = cplr_field_is_source(sst_id)
    if (sst_on) then
      call cplr_log(sst_name // ' -> two-way coupling')
    else
      call cplr_log(sst_name // ' is sent to nobody: one-way coupling')
    end if

  end subroutine atm_check

  !> End of a step: send the sea surface temperature, then receive
  subroutine atm_exchange(it)

    integer, intent(in) :: it

    logical :: done
    integer :: k, i

    if (sst_on) then
      do i = 1, npa
        sst(i, 1) = tr_nd(1, nvrt, i) + kelvin
      end do
      call cplr_put(sst_id, sst, done)
    end if

    do k = 1, n_rcv
      if (.not. rcv_on(k)) cycle
      call cplr_get(rcv_id(k), rcv(:, k:k), done)
      if (done) then
        have_data(k) = .true.
        call check_coverage(k, it)
      end if
    end do

  end subroutine atm_exchange

  !> Nodes that no point of the atmosphere grid covers carry the fill value
  !! of the configuration: refuse them instead of running on nonsense
  subroutine check_coverage(k, it)

    integer, intent(in) :: k, it
    integer :: i, count_bad, first_bad
    character(len=512) :: message

    count_bad = 0
    first_bad = 0
    do i = 1, np
      if (abs(rcv(i, k) - fill_value) < 1.0_rkind) then
        count_bad = count_bad + 1
        if (first_bad == 0) first_bad = i
      end if
    end do
    if (count_bad == 0) return

    write(message, '(a,i0,a,i0,a,i0,a,i0,a,f8.3,a,f8.3,a)') 'step ', it, ': the field ' // &
      trim(rcv_name(k)) // ' has no value on ', count_bad, ' of ', np, &
      ' nodes of this process (first: global node ', iplg(first_bad), ' at lon ', &
      lon_deg(first_bad), ' lat ', lat_deg(first_bad), &
      '); the atmosphere grid does not cover SCHISM''s domain (or the ' // &
      'interpolation of the coupling configuration has no fallback)'
    call parallel_abort(trim(message))

  end subroutine check_coverage

  !> Hand the last received atmosphere to SCHISM, on the resident nodes
  !! (SCHISM extends it to the halo itself)
  subroutine atm_apply()

    if (.not. allocated(rcv)) return

    windx2(1:np) = rcv(1:np, i_u)
    windy2(1:np) = rcv(1:np, i_v)
    pr2(1:np) = rcv(1:np, i_p)
    airt2(1:np) = rcv(1:np, i_t)   ! SCHISM converts K to degC itself
    shum2(1:np) = rcv(1:np, i_q)
    srad(1:np) = rcv(1:np, i_sw)   ! the albedo is applied by SCHISM, in place
    hradd(1:np) = rcv(1:np, i_lw)
#ifdef PREC_EVAP
    fluxprc(1:np) = rcv(1:np, i_prc)
    prec_snow(1:np) = rcv(1:np, i_snw)
#endif

  end subroutine atm_apply

end module schism_coupling_atm
