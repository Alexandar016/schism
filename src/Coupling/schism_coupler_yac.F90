!> YAC implementation of SCHISM's coupler module
!!
!! The only file of SCHISM that names a symbol of YAC. Everything above it
!! (schism_coupling, schism_coupling_atm) talks to the coupling library through
!! the routines of this module, which use SCHISM's own vocabulary (ranks,
!! nodes, elements) and plain Fortran arrays. A second coupling library would
!! be a second module with the same public interface.
!!
!! Layout follows YAC's "Coupling Interface Design" guide and its worked
!! example `examples/coupling_layer/ocean/coupling/coupler_yac_mod.F90`.
!! Written against the Fortran interface of YAC 3.20 (the version bundled with
!! ICON), which is a subset of the interface of later versions.
!!
!! Compiled only with USE_YAC.
module schism_coupler_yac

  use, intrinsic :: iso_c_binding, only : c_null_char
  use yac

  implicit none
  include 'mpif.h'

  private

  public :: cplr_handshake, cplr_init, cplr_def_comp, cplr_def_comp_dummy
  public :: cplr_def_time, cplr_def_grid, cplr_def_field, cplr_enddef
  public :: cplr_field_is_source, cplr_field_is_target, cplr_field_name
  public :: cplr_field_source, cplr_put, cplr_get, cplr_finalise
  public :: cplr_log, cplr_error, cplr_version
  public :: cplr_set_root

  integer, parameter :: dp = kind(1.0d0)

  integer, save :: comp_id = -1
  integer, save :: grid_id = -1
  integer, save :: point_id = -1
  character(len=:), allocatable, save :: comp_name, grid_name
  logical, save :: is_root = .false.

contains

  !> One collective call that creates the communicator of this executable
  !! (all its ranks, compute and I/O) and the communicator of YAC
  !!
  !! `group_name` identifies this executable in the coupled run. Must be called
  !! by every process of MPI_COMM_WORLD, i.e. also by the partner models, which
  !! ask for YAC's group name when they initialise YAC.
  subroutine cplr_handshake(world, group_name, comm_group, comm_yac)

    integer, intent(in) :: world
    character(len=*), intent(in) :: group_name
    integer, intent(out) :: comm_group, comm_yac

    character(len=yac_max_charlen) :: names(2)
    integer :: comms(2)

    names(1) = group_name
    names(2) = yac_fget_mpi_handshake_group_name()
    call yac_fmpi_handshake(world, names, comms)
    comm_group = comms(1)
    comm_yac = comms(2)

  end subroutine cplr_handshake

  !> Bring the library up with the communicator the handshake produced and
  !! read the coupling configuration
  subroutine cplr_init(comm_yac, config_file)

    integer, intent(in) :: comm_yac
    character(len=*), intent(in) :: config_file

    call yac_finit_comm(comm_yac)
    call yac_fread_config_yaml(config_file)

  end subroutine cplr_init

  !> Tell the library which process reports log messages
  subroutine cplr_set_root(root)

    logical, intent(in) :: root

    is_root = root

  end subroutine cplr_set_root

  !> Register the component of a process that takes part in the coupling
  subroutine cplr_def_comp(name, comm_comp)

    character(len=*), intent(in) :: name
    integer, intent(out) :: comm_comp

    comp_name = name
    call yac_fdef_comp(comp_name, comp_id)
    call yac_fget_comp_comm(comp_id, comm_comp)

  end subroutine cplr_def_comp

  !> A process that is in the coupled run but takes no part in the coupling
  !! (SCHISM's I/O ranks)
  subroutine cplr_def_comp_dummy()

    call yac_fdef_comp_dummy()

  end subroutine cplr_def_comp_dummy

  !> State the calendar and the simulated period of the run
  subroutine cplr_def_time(start_datetime, end_datetime)

    character(len=*), intent(in) :: start_datetime, end_datetime

    call yac_fdef_calendar(yac_proleptic_gregorian)
    call yac_fdef_datetime(start_datetime, end_datetime)

  end subroutine cplr_def_time

  !> Define the unstructured grid of this process, with its decomposition, and
  !! the points on its vertices
  !!
  !! `lon`, `lat` in radians. `cell_nverts(i)` is 3 or 4 and
  !! `cell_verts(1:cell_nverts(i), i)` the local vertex numbers (1-based) of
  !! cell i. `vert_global`, `cell_global` are global indices, `vert_is_core`,
  !! `cell_is_core` mark the entities this process owns (halo copies are not
  !! core). The field points sit on the vertices.
  subroutine cplr_def_grid(name, nverts, ncells, lon, lat, cell_nverts, &
                           cell_verts, vert_global, cell_global, &
                           vert_is_core, cell_is_core)

    character(len=*), intent(in) :: name
    integer, intent(in) :: nverts, ncells
    real(dp), intent(in) :: lon(nverts), lat(nverts)
    integer, intent(in) :: cell_nverts(ncells)
    integer, intent(in) :: cell_verts(:,:)
    integer, intent(in) :: vert_global(nverts), cell_global(ncells)
    logical, intent(in) :: vert_is_core(nverts), cell_is_core(ncells)

    integer, allocatable :: connectivity(:)
    integer :: i, k, n

    allocate(connectivity(sum(cell_nverts)))
    n = 0
    do i = 1, ncells
      do k = 1, cell_nverts(i)
        n = n + 1
        connectivity(n) = cell_verts(k, i)
      end do
    end do

    grid_name = name
    call yac_fdef_grid(grid_name, nverts, ncells, n, cell_nverts, lon, lat, &
                       connectivity, grid_id)
    deallocate(connectivity)

    call yac_fset_global_index(vert_global, yac_location_corner, grid_id)
    call yac_fset_global_index(cell_global, yac_location_cell, grid_id)
    call yac_fset_core_mask(vert_is_core, yac_location_corner, grid_id)
    call yac_fset_core_mask(cell_is_core, yac_location_cell, grid_id)

    call yac_fdef_points(grid_id, nverts, yac_location_corner, lon, lat, &
                         point_id)

  end subroutine cplr_def_grid

  !> Declare a field on the vertex points of the grid
  !!
  !! `timestep` in seconds (a whole number). `metadata` is a free-form
  !! `key: value`-per-line string that travels with the definition.
  subroutine cplr_def_field(field_id, field_name, collection_size, timestep, &
                            metadata)

    integer, intent(out) :: field_id
    character(len=*), intent(in) :: field_name
    integer, intent(in) :: collection_size
    integer, intent(in) :: timestep
    character(len=*), intent(in) :: metadata

    character(len=32) :: step

    write(step, '(i0)') timestep
    call yac_fdef_field(field_name, comp_id, [point_id], 1, collection_size, &
                        trim(step), yac_time_unit_second, field_id)
    if (len_trim(metadata) > 0) &
      call yac_fdef_field_metadata(comp_name, grid_name, field_name, metadata)

  end subroutine cplr_def_field

  !> End of the definition phase; computes the interpolation weights
  !!
  !! Collective over every process of the coupled run, also the dummies.
  subroutine cplr_enddef()

    call yac_fenddef()

  end subroutine cplr_enddef

  function cplr_field_name(field_id) result(name)

    integer, intent(in) :: field_id
    character(len=:), allocatable :: name

    name = yac_fget_field_name_from_field_id(field_id)

  end function cplr_field_name

  !> Does a couple of the configuration take this field as its source?
  logical function cplr_field_is_source(field_id)

    integer, intent(in) :: field_id

    cplr_field_is_source = yac_fget_field_role(field_id) == yac_exchange_type_source

  end function cplr_field_is_source

  !> Does a couple of the configuration provide this field?
  logical function cplr_field_is_target(field_id)

    integer, intent(in) :: field_id

    cplr_field_is_target = yac_fget_field_role(field_id) == yac_exchange_type_target

  end function cplr_field_is_target

  !> Which component and field provide the field (only if it is a target)
  subroutine cplr_field_source(field_id, src_comp, src_grid, src_field)

    integer, intent(in) :: field_id
    character(len=:), allocatable, intent(out) :: src_comp, src_grid, src_field

    call yac_fget_field_source(comp_name, grid_name, &
                               yac_fget_field_name_from_field_id(field_id), &
                               src_comp, src_grid, src_field)

  end subroutine cplr_field_source

  !> Send one field. `sent` tells whether the data left the process now (an
  !! exchange step) or was only collected for the time reduction.
  subroutine cplr_put(field_id, values, sent)

    integer, intent(in) :: field_id
    real(dp), intent(in) :: values(:,:)
    logical, intent(out) :: sent

    integer :: info, ierror

    call yac_fput(field_id, size(values, 1), size(values, 2), values, info, ierror)
    call check_action(field_id, info)
    sent = info == yac_action_coupling .or. info == yac_action_put_for_restart

  end subroutine cplr_put

  !> Receive one field. `received` tells whether `values` was updated.
  subroutine cplr_get(field_id, values, received)

    integer, intent(in) :: field_id
    real(dp), intent(inout) :: values(:,:)
    logical, intent(out) :: received

    integer :: info, ierror

    call yac_fget(field_id, size(values, 1), size(values, 2), values, info, ierror)
    call check_action(field_id, info)
    received = info == yac_action_coupling .or. info == yac_action_get_for_restart

  end subroutine cplr_get

  !> A put or get past the end of the run only warns in the library; here it
  !! is an error, because it means the time loop and the end date disagree
  subroutine check_action(field_id, info)

    integer, intent(in) :: field_id, info

    if (info == yac_action_out_of_bound) &
      call cplr_error('field ' // cplr_field_name(field_id) // &
                      ' was exchanged past the end of the run: the time loop ' // &
                      'and the configured end date disagree')

  end subroutine check_action

  subroutine cplr_finalise()

    call yac_ffinalize()

  end subroutine cplr_finalise

  !> Report from the root process of the component
  subroutine cplr_log(message)

    character(len=*), intent(in) :: message

    if (is_root) write(6, '(a)') ' [schism-yac] ' // message

  end subroutine cplr_log

  !> End the whole coupled run (not only this process)
  subroutine cplr_error(message)

    character(len=*), intent(in) :: message

    call yac_abort_message('[schism-yac] ' // message // c_null_char, &
                           __FILE__ // c_null_char, __LINE__)

  end subroutine cplr_error

  function cplr_version() result(version)

    character(len=:), allocatable :: version

    version = trim(yac_fget_version())

  end function cplr_version

end module schism_coupler_yac
