!> SCHISM's coupling layer, basic module (YAC)
!!
!! Component, grid, decomposition, time and the order of the definition phase.
!! Contains no field name and no partner name: those are in the partner
!! modules (schism_coupling_atm). Contains no symbol of the coupling library:
!! those are in schism_coupler_yac.
!!
!! What SCHISM's own code knows about being coupled is a handful of calls:
!!
!!   Driver:      cpl_world_init -> parallel_init(comm) -> cpl_init
!!                -> (schism_init0) -> cpl_setup
!!                -> [ schism_step0 -> cpl_exchange ] x steps
!!                -> (schism_finalize0) -> cpl_finalise
!!   schism_step: cpl_apply_atm (inside the nws=4 block)
!!
!! A run is coupled when the coupling configuration file exists (default
!! `coupling.yaml` in the working directory, or the file named by the
!! environment variable SCHISM_COUPLING_CONFIG). Without it, an executable
!! built with USE_YAC runs like an uncoupled one, with the atmosphere at the
!! defaults of the externally forced mode (nws=4).
!!
!! Exchange pattern: SCHISM computes a step, then exchanges (YAC lag 1 on both
!! sides of every couple involving SCHISM).
!!
!! Compiled only with USE_YAC.
module schism_coupling

  use schism_glbl, only : rkind, np, npa, ne, nea, np_global, i34, elnode, &
                          iplg, ielg, xlon, ylat, lreadll, in_dir, len_in_dir, &
                          dt, start_year, start_month, start_day, start_hour, &
                          utc_start, pi
  use schism_msgp, only : task_id, myrank, comm, parallel_abort
  use schism_coupler_yac
  use schism_coupling_atm, only : atm_define, atm_check, atm_exchange, atm_apply, &
                                  atm_set_coordinates

  implicit none
  include 'mpif.h'

  private

  public :: cpl_world_init, cpl_init, cpl_setup, cpl_exchange, cpl_finalise
  public :: cpl_world_finalise
  public :: cpl_apply_atm, cpl_is_active

  !> Name of this component in the coupling configuration
  character(len=*), parameter :: component_name = 'schism'
  !> Name of the grid in the coupling configuration
  character(len=*), parameter :: grid_name = 'schism_grid'
  !> Name of this executable in the MPI handshake
  character(len=*), parameter :: group_name = 'schism'

  logical, save :: active = .false.
  integer, save :: comm_yac = MPI_COMM_NULL
  character(len=1024), save :: config_file = 'coupling.yaml'

contains

  logical function cpl_is_active()

    cpl_is_active = active

  end function cpl_is_active

  !> Start MPI, decide whether the run is coupled and, if so, build the
  !! communicators of the coupled system with one collective call
  !!
  !! Every process of MPI_COMM_WORLD takes part, SCHISM's and the partners'.
  !! `comm_schism` is what SCHISM's `parallel_init` is to use: the processes of
  !! this executable only (compute ranks and I/O scribes).
  subroutine cpl_world_init(comm_schism)

    integer, intent(out) :: comm_schism

    integer :: ierr, world_rank, flag, length
    logical :: exists
    character(len=1024) :: env

    call mpi_initialized(flag, ierr)
    if (flag == 0) call mpi_init(ierr)
    call mpi_comm_rank(MPI_COMM_WORLD, world_rank, ierr)

    call get_environment_variable('SCHISM_COUPLING_CONFIG', env, length)
    if (length > 0) config_file = env(1:length)

    ! Every process looks for the file itself: the partners do not take part
    ! in any collective call of SCHISM on MPI_COMM_WORLD except the handshake.
    inquire(file=trim(config_file), exist=exists)
    active = exists

    if (active) then
      call cplr_handshake(MPI_COMM_WORLD, group_name, comm_schism, comm_yac)
    else
      comm_schism = MPI_COMM_WORLD
      if (world_rank == 0) &
        write(6, '(a)') ' [schism-yac] ' // trim(config_file) // &
                        ' not found: running uncoupled'
    end if

  end subroutine cpl_world_init

  !> Initialise the library and register the component
  !!
  !! After `parallel_init`, which tells compute ranks from I/O scribes.
  subroutine cpl_init()

    integer :: comm_comp, ierr

    if (.not. active) return

    call cplr_init(comm_yac, trim(config_file))
    call cplr_set_root(task_id == 1 .and. myrank == 0)

    if (task_id == 1) then
      call cplr_def_comp(component_name, comm_comp)
      call mpi_comm_free(comm_comp, ierr)
      call cplr_log('YAC ' // cplr_version() // ', component ' // component_name)
    else
      call cplr_def_comp_dummy()
    end if

  end subroutine cpl_init

  !> The definition phase: time, grid and fields, then the end of it
  !!
  !! After SCHISM's initialisation (the grid and its decomposition exist),
  !! before the first step. `iths`, `ntime`: the step counters of the run
  !! (the first step is iths+1, the last ntime).
  subroutine cpl_setup(iths, ntime)

    integer, intent(in) :: iths, ntime

    if (.not. active) return

    if (task_id == 1) then
      call define_time(iths, ntime)
      call define_grid()
      call atm_define(nint(dt))
    end if

    ! collective over the whole coupled run, I/O scribes included
    call cplr_enddef()

    if (task_id == 1) call atm_check()

  end subroutine cpl_setup

  !> Exchange with the partners at the end of a step: send, then receive
  subroutine cpl_exchange(it)

    integer, intent(in) :: it

    if (.not. active .or. task_id /= 1) return

    call atm_exchange(it)

  end subroutine cpl_exchange

  !> Hand the atmosphere received last to SCHISM's own arrays
  subroutine cpl_apply_atm()

    if (.not. active) return

    call atm_apply()

  end subroutine cpl_apply_atm

  subroutine cpl_finalise()

    if (.not. active) return

    call cplr_finalise()

  end subroutine cpl_finalise

  !> End MPI. SCHISM's parallel_finalize leaves it to the caller when the
  !! communicator came from outside, which is how a coupled run starts it.
  subroutine cpl_world_finalise()

    integer :: flag, ierr

    call mpi_finalized(flag, ierr)
    if (flag == 0) call mpi_finalize(ierr)

  end subroutine cpl_world_finalise

  !------------------------------------------------------------------------

  !> Simulated period of the run for the library
  !!
  !! Start: the start date of param.nml plus the steps already done (a hot
  !! start), in UTC. End: the end of the last step.
  subroutine define_time(iths, ntime)

    integer, intent(in) :: iths, ntime

    character(len=19) :: start_dt, end_dt
    integer :: idt
    character(len=256) :: message

    idt = nint(dt)
    if (abs(dt - real(idt, rkind)) > 1.0d-6 .or. idt < 1) then
      write(message, '(a,g0)') 'the time step must be a whole number of ' // &
                               'seconds for the coupling, dt = ', dt
      call parallel_abort(trim(message))
    end if

    start_dt = iso_datetime(start_year, start_month, start_day, &
                            real(start_hour, 8) + real(utc_start, 8), &
                            int(iths, 8) * idt)
    end_dt = iso_datetime(start_year, start_month, start_day, &
                          real(start_hour, 8) + real(utc_start, 8), &
                          int(ntime, 8) * idt)
    call cplr_def_time(start_dt, end_dt)
    call cplr_log('simulated period ' // start_dt // ' to ' // end_dt // &
                  ' (UTC), time step ' // int2str(idt) // ' s')

  end subroutine define_time

  !> SCHISM's unstructured mesh as the grid of the component
  !!
  !! Vertices are the nodes, cells the elements (triangles and quadrilaterals),
  !! both with the halo copies SCHISM keeps; the resident entities
  !! (1:np, 1:ne) are the core ones. Field points sit on the nodes.
  subroutine define_grid()

    real(rkind), allocatable :: lon(:), lat(:)
    logical, allocatable :: vert_is_core(:), cell_is_core(:)
    integer :: i

    allocate(lon(npa), lat(npa), vert_is_core(npa), cell_is_core(nea))

    call node_coordinates(lon, lat)
    call atm_set_coordinates(lon, lat)

    vert_is_core = .false.
    vert_is_core(1:np) = .true.
    cell_is_core = .false.
    cell_is_core(1:ne) = .true.

    ! cell_verts has to be (4, nea); elnode is (4, nea) in SCHISM
    do i = 1, nea
      if (i34(i) /= 3 .and. i34(i) /= 4) &
        call parallel_abort('coupling: an element is neither triangle nor quadrilateral')
    end do

    call cplr_def_grid(grid_name, npa, nea, lon, lat, i34(1:nea), &
                       elnode(:, 1:nea), iplg(1:npa), ielg(1:nea), &
                       vert_is_core, cell_is_core)

    deallocate(lon, lat, vert_is_core, cell_is_core)

  end subroutine define_grid

  !> Longitudes and latitudes of the local nodes in radians
  !!
  !! SCHISM's own arrays if it has read them (always with ics=2); otherwise
  !! the file hgrid.ll, which every setup with a projected grid has.
  subroutine node_coordinates(lon, lat)

    real(rkind), intent(out) :: lon(npa), lat(npa)

    real(rkind), allocatable :: lon_g(:), lat_g(:)
    integer :: i, j, ierr
    real(rkind) :: x, y

    if (lreadll) then
      lon = xlon(1:npa)
      lat = ylat(1:npa)
      return
    end if

    allocate(lon_g(np_global), lat_g(np_global))
    if (myrank == 0) then
      open(32, file=in_dir(1:len_in_dir) // 'hgrid.ll', status='old')
      read(32, *)
      read(32, *)
      do i = 1, np_global
        read(32, *) j, x, y
        lon_g(i) = x
        lat_g(i) = y
      end do
      close(32)
    end if
    call mpi_bcast(lon_g, np_global, MPI_REAL8, 0, comm, ierr)
    call mpi_bcast(lat_g, np_global, MPI_REAL8, 0, comm, ierr)

    do i = 1, npa
      lon(i) = lon_g(iplg(i)) * pi / 180.0_rkind
      lat(i) = lat_g(iplg(i)) * pi / 180.0_rkind
    end do
    deallocate(lon_g, lat_g)

  end subroutine node_coordinates

  !------------------------------------------------------------------------
  ! Calendar helpers (proleptic Gregorian), so that no date library is needed

  !> Days since 1970-01-01 of a calendar date
  integer(8) function days_from_civil(y, m, d)

    integer, intent(in) :: y, m, d
    integer(8) :: yy, era, yoe, doy, doe

    yy = y
    if (m <= 2) yy = yy - 1
    era = floor(real(yy, 8) / 400.0d0)
    yoe = yy - era * 400
    if (m > 2) then
      doy = (153 * (m - 3) + 2) / 5 + d - 1
    else
      doy = (153 * (m + 9) + 2) / 5 + d - 1
    end if
    doe = yoe * 365 + yoe / 4 - yoe / 100 + doy
    days_from_civil = era * 146097 + doe - 719468

  end function days_from_civil

  !> Calendar date of a day number since 1970-01-01
  subroutine civil_from_days(z, y, m, d)

    integer(8), intent(in) :: z
    integer, intent(out) :: y, m, d
    integer(8) :: zz, era, doe, yoe, yy, doy, mp

    zz = z + 719468
    era = floor(real(zz, 8) / 146097.0d0)
    doe = zz - era * 146097
    yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365
    yy = yoe + era * 400
    doy = doe - (365 * yoe + yoe / 4 - yoe / 100)
    mp = (5 * doy + 2) / 153
    d = int(doy - (153 * mp + 2) / 5 + 1)
    if (mp < 10) then
      m = int(mp + 3)
    else
      m = int(mp - 9)
    end if
    if (m <= 2) yy = yy + 1
    y = int(yy)

  end subroutine civil_from_days

  !> ISO 8601 date-time `YYYY-MM-DDThh:mm:ss` of a start date, a time of day
  !! in hours (may exceed 24) and an offset in seconds
  function iso_datetime(y, m, d, hours, offset_seconds) result(text)

    integer, intent(in) :: y, m, d
    real(8), intent(in) :: hours
    integer(8), intent(in) :: offset_seconds
    character(len=19) :: text

    integer(8) :: total, days, rest
    integer :: yy, mm, dd, hh, mi, ss

    total = days_from_civil(y, m, d) * 86400_8 + nint(hours * 3600.0d0, 8) &
            + offset_seconds
    days = floor(real(total, 8) / 86400.0d0)
    rest = total - days * 86400_8
    call civil_from_days(days, yy, mm, dd)
    hh = int(rest / 3600)
    mi = int(mod(rest, 3600_8) / 60)
    ss = int(mod(rest, 60_8))
    write(text, '(i4.4,"-",i2.2,"-",i2.2,"T",i2.2,":",i2.2,":",i2.2)') &
      yy, mm, dd, hh, mi, ss

  end function iso_datetime

  function int2str(i) result(text)

    integer, intent(in) :: i
    character(len=:), allocatable :: text
    character(len=16) :: buffer

    write(buffer, '(i0)') i
    text = trim(buffer)

  end function int2str

end module schism_coupling
