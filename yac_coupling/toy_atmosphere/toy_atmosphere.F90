!> Toy atmosphere: stands in for ICON(-CLM) + the ComIn plugin in tests of the
!! SCHISM-YAC coupling that need no ICON.
!!
!! It plays the part of the plugin exactly: YAC component `icon_atm`, grid
!! `icon_atmos_grid` (here a regular longitude-latitude grid, fields on the
!! cell centres), the same field names, units and exchange pattern (compute a
!! step, put all fields, then get the sea surface temperature, YAC lag 1).
!! The fields are analytic functions of position and time, so what SCHISM
!! receives can be checked against them. It reports the temperature it
!! receives from SCHISM.
!!
!! Usage:
!!   toy_atmosphere --start 2019-07-01T00:00:00 --seconds 3600 [--dt 400]
!!                  [--box lon0 lon1 lat0 lat1] [--res 0.5] [--config file]
!!
!! Run it as the second program of an MPMD launch together with SCHISM:
!!   mpirun -np 4 pschism... 1 : -np 2 toy_atmosphere ...
program toy_atmosphere

  use mpi
  use yac

  implicit none

  integer, parameter :: dp = kind(1.0d0)
  real(dp), parameter :: pi = 3.14159265358979323846_dp
  real(dp), parameter :: rad = pi / 180.0_dp
  integer, parameter :: n_send = 9

  character(len=*), parameter :: comp_name = 'icon_atm'
  character(len=*), parameter :: grid_name = 'icon_atmos_grid'
  character(len=*), parameter :: sst_name = 'sea_surface_temperature'
  character(len=40), parameter :: send_name(n_send) = [character(len=40) :: &
    'eastward_wind_10m', 'northward_wind_10m', 'air_pressure_at_sea_level', &
    'air_temperature_2m', 'specific_humidity_2m', &
    'surface_downwelling_shortwave_flux', 'surface_downwelling_longwave_flux', &
    'precipitation_flux', 'snowfall_flux']

  character(len=256) :: start = '2019-07-01T00:00:00', config = 'coupling.yaml'
  integer :: seconds = 3600, dt = 400, nx, ny, nyl, j0, j1
  real(dp) :: lon0 = -6.0_dp, lon1 = 12.0_dp, lat0 = 49.0_dp, lat1 = 61.0_dp
  real(dp) :: res = 0.5_dp

  integer :: ierr, rank, nranks, comp_id, grid_id, point_id, comm_comp
  integer :: field_id(n_send), sst_id, i, j, k, step, nsteps, info, n
  real(dp), allocatable :: lon_v(:), lat_v(:), lon_c(:), lat_c(:)
  real(dp), allocatable :: buf(:,:), sst(:,:)
  character(len=32) :: text
  logical :: sst_wanted
  real(dp) :: hour0, t, lon, lat, tmin, tmax, gmin, gmax

  call mpi_init(ierr)
  call parse_arguments()

  call yac_finit()
  call yac_fread_config_yaml(trim(config))
  call yac_fdef_comp(comp_name, comp_id)
  call yac_fget_comp_comm(comp_id, comm_comp)
  call mpi_comm_rank(comm_comp, rank, ierr)
  call mpi_comm_size(comm_comp, nranks, ierr)

  ! Regular grid of cells; every process owns a band of latitude rows
  nx = nint((lon1 - lon0) / res)
  ny = nint((lat1 - lat0) / res)
  if (ny < nranks) stop 'toy_atmosphere: more processes than latitude rows'
  j0 = rank * ny / nranks + 1
  j1 = (rank + 1) * ny / nranks
  nyl = j1 - j0 + 1

  allocate(lon_v(nx + 1), lat_v(nyl + 1), lon_c(nx), lat_c(nyl))
  do i = 1, nx + 1
    lon_v(i) = (lon0 + (i - 1) * res) * rad
  end do
  do j = 1, nyl + 1
    lat_v(j) = (lat0 + (j0 - 1 + j - 1) * res) * rad
  end do
  do i = 1, nx
    lon_c(i) = 0.5_dp * (lon_v(i) + lon_v(i + 1))
  end do
  do j = 1, nyl
    lat_c(j) = 0.5_dp * (lat_v(j) + lat_v(j + 1))
  end do

  call yac_fdef_grid(grid_name, [nx + 1, nyl + 1], [0, 0], lon_v, lat_v, grid_id)
  call yac_fdef_points(grid_id, [nx, nyl], yac_location_cell, lon_c, lat_c, point_id)

  write(text, '(i0)') dt
  do k = 1, n_send
    call yac_fdef_field(trim(send_name(k)), comp_id, [point_id], 1, 1, trim(text), &
                        yac_time_unit_second, field_id(k))
  end do
  call yac_fdef_field(sst_name, comp_id, [point_id], 1, 1, trim(text), &
                      yac_time_unit_second, sst_id)

  call yac_fenddef()

  sst_wanted = yac_fget_field_role(sst_id) == yac_exchange_type_target
  if (rank == 0) then
    write(6, '(a,i0,a,i0,a,i0,a)') ' [toy_atmosphere] grid ', nx, ' x ', ny, &
      ' cells on ', nranks, ' process(es)'
    write(6, '(a,l1)') ' [toy_atmosphere] receives sea_surface_temperature: ', sst_wanted
  end if

  n = nx * nyl
  allocate(buf(n, 1), sst(n, 1))
  read(start(12:13), *) hour0
  nsteps = seconds / dt

  do step = 1, nsteps
    t = real(step, dp) * dt           ! s since start: end of the step

    ! compute: here the fields are analytic
    do k = 1, n_send
      do j = 1, nyl
        do i = 1, nx
          lon = lon_c(i) / rad
          lat = lat_c(j) / rad
          buf(i + (j - 1) * nx, 1) = analytic(k, lon, lat, hour0 + t / 3600.0_dp)
        end do
      end do
      call yac_fput(field_id(k), n, 1, buf, info, ierr)
      call check(info)
    end do

    ! then exchange: the temperature of SCHISM comes back
    if (sst_wanted) then
      sst = -9999.0_dp
      call yac_fget(sst_id, n, 1, sst, info, ierr)
      call check(info)
      if (info == yac_action_coupling .or. info == yac_action_get_for_restart) then
        tmin = minval(pack(sst(:, 1), sst(:, 1) > -9990.0_dp))
        tmax = maxval(sst(:, 1))
        call mpi_reduce(tmin, gmin, 1, mpi_double_precision, mpi_min, 0, comm_comp, ierr)
        call mpi_reduce(tmax, gmax, 1, mpi_double_precision, mpi_max, 0, comm_comp, ierr)
        if (rank == 0) write(6, '(a,i0,a,f8.2,a,f8.2,a,i0,a)') &
          ' [toy_atmosphere] step ', step, ': SST received from SCHISM min/max ', &
          gmin, ' / ', gmax, ' K (', count(sst(:, 1) > -9990.0_dp), ' cells on rank 0 covered)'
      end if
    end if
  end do

  call yac_ffinalize()
  call mpi_finalize(ierr)

contains

  !> The analytic atmosphere. k selects the field; hour is the UTC hour of day
  !! (may exceed 24)
  real(dp) function analytic(k, lon, lat, hour)

    integer, intent(in) :: k
    real(dp), intent(in) :: lon, lat, hour
    real(dp) :: day_phase

    day_phase = 2.0_dp * pi * (hour - 6.0_dp) / 24.0_dp
    select case (k)
    case (1)  ! eastward wind: increases eastwards
      analytic = 8.0_dp + 0.5_dp * (lon - 3.0_dp)
    case (2)  ! northward wind
      analytic = -3.0_dp + 0.5_dp * (lat - 55.0_dp)
    case (3)  ! pressure
      analytic = 101325.0_dp - 50.0_dp * (lat - 55.0_dp)
    case (4)  ! 2 m temperature: warmer to the south, diurnal cycle
      analytic = 288.15_dp - 0.8_dp * (lat - 55.0_dp) + 2.0_dp * sin(day_phase)
    case (5)  ! specific humidity
      analytic = 0.006_dp
    case (6)  ! downward shortwave
      analytic = 600.0_dp * max(0.0_dp, sin(day_phase))
    case (7)  ! downward longwave
      analytic = 320.0_dp
    case (8)  ! precipitation
      analytic = 2.0e-5_dp
    case default  ! snowfall
      analytic = 0.0_dp
    end select

  end function analytic

  subroutine check(info)

    integer, intent(in) :: info

    if (info == yac_action_out_of_bound) then
      write(0, '(a)') ' [toy_atmosphere] exchange past the end of the run'
      call mpi_abort(mpi_comm_world, 1, ierr)
    end if

  end subroutine check

  subroutine parse_arguments()

    integer :: i
    character(len=256) :: arg, value

    i = 1
    do while (i <= command_argument_count())
      call get_command_argument(i, arg)
      select case (trim(arg))
      case ('--start')
        call get_command_argument(i + 1, start); i = i + 2
      case ('--seconds')
        call get_command_argument(i + 1, value); read(value, *) seconds; i = i + 2
      case ('--dt')
        call get_command_argument(i + 1, value); read(value, *) dt; i = i + 2
      case ('--res')
        call get_command_argument(i + 1, value); read(value, *) res; i = i + 2
      case ('--config')
        call get_command_argument(i + 1, config); i = i + 2
      case ('--box')
        call get_command_argument(i + 1, value); read(value, *) lon0
        call get_command_argument(i + 2, value); read(value, *) lon1
        call get_command_argument(i + 3, value); read(value, *) lat0
        call get_command_argument(i + 4, value); read(value, *) lat1
        i = i + 5
      case default
        write(0, '(a)') 'toy_atmosphere: unknown argument ' // trim(arg)
        call mpi_abort(mpi_comm_world, 1, ierr)
      end select
    end do

  end subroutine parse_arguments

end program toy_atmosphere
