# -------------------------------------------------------------------------
# Name:        schism_comin_plugin
# Purpose:     ICON side of the online coupling between ICON(-CLM) and SCHISM:
#              a ComIn plugin (Python, via ComIn's python_adapter)
# -------------------------------------------------------------------------
"""ComIn plugin coupling ICON(-CLM) to the ocean model SCHISM through YAC.

ICON itself is not modified. The plugin registers a YAC component of its own
(default name ``icon_atm``) in ICON's YAC instance and defines its fields on
ICON's grid ``icon_atmos_grid`` (points ``cell_centers``). SCHISM is a second
executable of the same MPI job (MPMD) that joins through YAC's MPI handshake.

Sent to SCHISM at the end of every ICON time step (YAC averages them over the
coupling period set in the YAML file)
=====================================  =====================================
field                                  ICON variable (options, see --help)
=====================================  =====================================
eastward_wind_10m                      u_10m                            m s-1
northward_wind_10m                     v_10m                            m s-1
air_pressure_at_sea_level              pres_msl                            Pa
air_temperature_2m                     t_2m                                 K
specific_humidity_2m                   qv_2m                           kg kg-1
surface_downwelling_shortwave_flux     sob_s + sou_s                     W m-2
surface_downwelling_longwave_flux      thb_s + thu_s                     W m-2
precipitation_flux                     rain_gsp_rate, rain_con_rate_corr,
                                       snow_gsp_rate, snow_con_rate_corr
                                       (+ ice/graupel/hail rates)  kg m-2 s-1
snowfall_flux                          the snow rates                kg m-2 s-1
=====================================  =====================================

``sob_s``/``thb_s`` are the *net* fluxes at the surface, ``sou_s``/``thu_s``
the upward ones; the downward flux is their sum. SCHISM wants the downward
fluxes: it applies its own albedo and emits its own longwave. Each sum is
configurable (comma-separated variable lists, see --help) because the
available variables depend on ICON's physics settings; ``--list-variables``
prints what ComIn offers.

Received from SCHISM: ``sea_surface_temperature`` (K) on the SCHISM nodes,
interpolated by YAC to ICON's cells. ICON cells outside the SCHISM mesh get
the fixed value of the YAML file (<= 0 K here) and are left alone.

Exchange pattern: ICON computes a step, then exchanges (lag 1 on both sides in
the YAML file). At TIMELOOP_END of every step the fields are put, then the
SST is received.

SST write-back: how a new SST reaches ICON's surface scheme depends on ICON's
sea-surface settings (``sstice_mode``, tiles, sea-ice), see
``docs/coupling_design.md``. The plugin writes the received SST into the
variables named by ``--sst-targets`` (default ``t_seasfc``) at the entry point
given by ``--sst-entry-point``. This is the part that has to be validated
against the ICON build in use (see ``--sst-diagnostics``).

ICON must run with YAC initialised and its coupling entry points active,
e.g. ``coupling_mode_nml: coupled_to_output = .TRUE.`` and with a
``coupling.yaml`` in the run directory.

Usage in the ICON namelist (NAMELIST_atm)::

    &comin_plugin_nml
      name           = "schism"
      plugin_library = "libpython_adapter.so"
      options        = "/path/to/schism_comin_plugin.py --sst-targets t_seasfc"
    /
"""

import argparse
import sys

import numpy as np

import comin
from yac import YAC, Action, Field, Location, TimeUnit

ICON_GRID = "icon_atmos_grid"
ICON_POINTS = "cell_centers"
JG = 1
FILL_LIMIT = 100.0  # K: received SST at or below this is "no data" (fill -9999)
KELVIN = 273.15

# YAC field name -> (option name, default ICON variables, metadata)
#   "a+b" sums variables; a leading "-" subtracts one.
EXPORTS = {
    "eastward_wind_10m": ("u10", "u_10m", "units: m s-1"),
    "northward_wind_10m": ("v10", "v_10m", "units: m s-1"),
    "air_pressure_at_sea_level": ("pmsl", "pres_msl", "units: Pa"),
    "air_temperature_2m": ("t2m", "t_2m", "units: K"),
    "specific_humidity_2m": ("q2m", "qv_2m", "units: kg kg-1"),
    "surface_downwelling_shortwave_flux": (
        "sw-down", "sob_s+sou_s",
        "units: W m-2\ncomment: net + upward shortwave at the surface"),
    "surface_downwelling_longwave_flux": (
        "lw-down", "thb_s+thu_s",
        "units: W m-2\ncomment: net + upward longwave at the surface"),
    "precipitation_flux": (
        "precip",
        "rain_gsp_rate+rain_con_rate_corr+snow_gsp_rate+snow_con_rate_corr",
        "units: kg m-2 s-1\ncomment: rain and snow, all rates"),
    "snowfall_flux": (
        "snow", "snow_gsp_rate+snow_con_rate_corr",
        "units: kg m-2 s-1"),
}
SST_FIELD = "sea_surface_temperature"
SST_ENTRY_POINTS = ("EP_ATM_TIMELOOP_START", "EP_ATM_PHYSICS_BEFORE",
                    "EP_ATM_OCEAN_BEFORE", "EP_ATM_TIMELOOP_END")


def parse_args(argv):
    parser = argparse.ArgumentParser(
        prog="schism_comin_plugin",
        description="Couples ICON(-CLM) to SCHISM via YAC")
    parser.add_argument("--component", default="icon_atm",
                        help="YAC component name of the plugin")
    parser.add_argument("--land-fraction", default="fr_land",
                        help="ICON variable with the land area fraction; "
                             "cells that are entirely land are masked out")
    parser.add_argument("--no-sea-mask", action="store_true",
                        help="do not mask land cells (send and receive on "
                             "all cells)")
    for field, (option, default, _) in EXPORTS.items():
        parser.add_argument(f"--{option}", default=default,
                            help=f"ICON variable(s) sent as {field}; sums "
                                 "with '+', e.g. a+b")
    parser.add_argument("--no-receive", action="store_true",
                        help="one-way coupling: do not receive SST")
    parser.add_argument("--sst-targets", default="t_seasfc",
                        help="comma-separated ICON variables that get the "
                             "received SST (K)")
    parser.add_argument("--sst-entry-point", default="EP_ATM_PHYSICS_BEFORE",
                        choices=SST_ENTRY_POINTS,
                        help="where the received SST is written into ICON")
    parser.add_argument("--sst-test-constant", type=float, default=None,
                        metavar="K",
                        help="test of the SST write-back without SCHISM: write "
                             "this constant SST (K) on all sea cells instead of "
                             "receiving one (implies --no-receive)")
    parser.add_argument("--sst-diagnostics", action="store_true",
                        help="log the mean SST of ICON and the received SST "
                             "on the covered cells at every exchange")
    parser.add_argument("--list-variables", action="store_true",
                        help="print the variables ComIn exposes and stop")
    return parser.parse_args(argv)


ARGS = parse_args(comin.current_get_plugin_info().args)
if ARGS.sst_test_constant is not None:
    ARGS.no_receive = True
WRITE_SST = (not ARGS.no_receive) or ARGS.sst_test_constant is not None
RANK = comin.parallel_get_host_mpi_rank()


def log(message):
    if RANK == 0:
        print(f"[schism_comin_plugin] {message}", flush=True)


class PluginError(RuntimeError):
    """The coupling cannot run as configured; python_adapter ends ICON."""


def fail(message):
    raise PluginError(f"schism_comin_plugin: {message}")


def as_2d(variable):
    """A (nproma, nblks) view of a 2-D ICON variable, or of the (single)
    level of a 3-D one such as t_2m."""
    array = variable.to_3d
    if comin.COMIN_DIM_SEMANTICS_LEVEL in variable.dim_semantics:
        if array.shape[1] != 1:
            fail(f"{variable.descriptor[0]} has {array.shape[1]} levels, "
                 "a single one is expected")
        return array[:, 0, :]
    while array.ndim > 2:
        array = array[..., 0]
    return array


def to_cells(variable, num_cells):
    """The values of a 2-D variable in ICON's local cell order."""
    return np.ravel(as_2d(variable), order="F")[:num_cells]


def parse_sum(spec):
    """'a+b-c' -> [(1, 'a'), (1, 'b'), (-1, 'c')]"""
    terms, sign, name = [], 1, ""
    for char in spec.replace(" ", ""):
        if char in "+-":
            if name:
                terms.append((sign, name))
            sign, name = (1 if char == "+" else -1), ""
        else:
            name += char
    if name:
        terms.append((sign, name))
    if not terms:
        fail(f"empty variable specification '{spec}'")
    return terms


if ARGS.list_variables:
    if RANK == 0:
        for name, jg in sorted(comin.var_list()):
            print(f"[schism_comin_plugin] variable {name} (domain {jg})")
    fail("--list-variables given: stopping after listing the variables")

GLOBAL = comin.descrdata_get_global()
if GLOBAL.yac_instance_id == -1:
    fail("ICON runs without YAC; enable coupling, e.g. "
         "coupling_mode_nml: coupled_to_output = .TRUE.")
DOMAIN = comin.descrdata_get_domain(JG)
NUM_CELLS = DOMAIN.cells.ncells

# Registered now: the plugin's primary constructor runs after ICON has
# initialised YAC and before ICON defines its components.
YAC_INSTANCE = YAC.from_id(GLOBAL.yac_instance_id)
COMPONENT = YAC_INSTANCE.predef_comp(ARGS.component)


class State:
    """What the plugin keeps between entry points."""

    sources = {}        # YAC field -> [(sign, comin variable handle)]
    land_fraction = None
    sea = None          # bool per local cell
    fields = {}
    sst_field = None
    sst_buffer = None
    sst_valid = None    # cells with a received SST
    sst = None          # last received SST, K
    sst_targets = []    # comin variable handles written with the SST
    sst_reference = None


def entry_point(name):
    return getattr(comin, name)


@comin.EP_SECONDARY_CONSTRUCTOR
def secondary_constructor():
    names = [n for n, _ in comin.var_list()]

    def get(name, entry_points, flag):
        if name not in names:
            close = sorted(n for n in names if n[:3] == name[:3])[:40]
            fail(f"ICON exposes no variable '{name}'; similar: {close}")
        return comin.var_get(entry_points, (name, JG), flag)

    for field, (option, _, _) in EXPORTS.items():
        spec = getattr(ARGS, option.replace("-", "_"))
        State.sources[field] = [
            (sign, get(name, [comin.EP_ATM_TIMELOOP_END],
                       comin.COMIN_FLAG_READ))
            for sign, name in parse_sum(spec)]
    if not ARGS.no_sea_mask:
        State.land_fraction = get(
            ARGS.land_fraction,
            [comin.EP_ATM_CPL_DEFCOMP_AFTER, comin.EP_ATM_TIMELOOP_END],
            comin.COMIN_FLAG_READ)
    if WRITE_SST:
        ep = entry_point(ARGS.sst_entry_point)
        State.sst_targets = [
            get(name.strip(), [ep], comin.COMIN_FLAG_READ | comin.COMIN_FLAG_WRITE)
            for name in ARGS.sst_targets.split(",") if name.strip()]
    log("sending " + ", ".join(
        f"{f} <- {getattr(ARGS, o.replace('-', '_'))}"
        for f, (o, _, _) in EXPORTS.items()))
    if WRITE_SST:
        log(f"SST -> {ARGS.sst_targets} at {ARGS.sst_entry_point}"
            + (f" (test: constant {ARGS.sst_test_constant} K)"
               if ARGS.sst_test_constant is not None else ""))


@comin.EP_ATM_CPL_DEFCOMP_AFTER
def define_fields():
    timestep = comin.descrdata_get_timesteplength(JG)
    if timestep != int(timestep):
        fail(f"time step {timestep} s is not a whole number of seconds")
    timestep = str(int(timestep))

    grid = YAC_INSTANCE.get_grid(ICON_GRID)
    points = grid.get_points(Location.CELL, ICON_POINTS)
    if points.size != NUM_CELLS:
        fail(f"{ICON_GRID} has {points.size} cells, domain 1 {NUM_CELLS}; "
             "only a single domain is supported")

    masks = None
    State.sea = np.ones(NUM_CELLS, dtype=bool)
    if State.land_fraction is not None:
        State.sea = to_cells(State.land_fraction, NUM_CELLS) < 1.0 - 1.0e-6
        masks = grid.def_mask(Location.CELL, State.sea.astype(np.int32),
                              name=f"{ARGS.component}_sea")

    for field, (_, _, metadata) in EXPORTS.items():
        State.fields[field] = Field.create(
            field, COMPONENT, points, 1, timestep, TimeUnit.SECOND,
            masks=masks)
        YAC_INSTANCE.def_field_metadata(
            ARGS.component, ICON_GRID, field, metadata.encode())

    if not ARGS.no_receive:
        State.sst_field = Field.create(
            SST_FIELD, COMPONENT, points, 1, timestep, TimeUnit.SECOND,
            masks=masks)
        YAC_INSTANCE.def_field_metadata(
            ARGS.component, ICON_GRID, SST_FIELD,
            b"standard_name: sea_surface_temperature\nunits: K")
        State.sst_buffer = np.zeros((1, NUM_CELLS))
        State.sst_valid = np.zeros(NUM_CELLS, dtype=bool)
        State.sst = np.zeros(NUM_CELLS)
    elif ARGS.sst_test_constant is not None:
        State.sst_valid = State.sea.copy()
        State.sst = np.full(NUM_CELLS, ARGS.sst_test_constant)

    log(f"component {ARGS.component}: fields on {ICON_GRID} "
        f"({int(State.sea.sum())} sea cells on rank 0), time step {timestep} s")


def summed(field):
    total = np.zeros(NUM_CELLS)
    for sign, variable in State.sources[field]:
        total += sign * to_cells(variable, NUM_CELLS)
    return total


@comin.EP_ATM_TIMELOOP_END
def exchange():
    """Compute is done: put the atmosphere, then get the SST."""
    for field in EXPORTS:
        values = summed(field)
        # masked-out cells are ignored by YAC, but keep NaN/garbage away
        values = np.where(State.sea, values, 0.0)
        action = State.fields[field].put(values.reshape(1, -1))
        if action == Action.OUT_OF_BOUND:
            fail(f"{field} put past the end of the coupled run")

    if State.sst_field is None:
        return
    State.sst_buffer[:] = -9999.0
    data, action = State.sst_field.get(State.sst_buffer)
    if action in (Action.COUPLING, Action.GET_FOR_RESTART):
        received = np.asarray(data).reshape(-1)[:NUM_CELLS]
        State.sst_valid = State.sea & (received > FILL_LIMIT)
        State.sst = np.where(State.sst_valid, received, 0.0)
        log(f"{comin.current_get_datetime()}: SST received on "
            f"{int(State.sst_valid.sum())} cells of rank {RANK}"
            + (f", {State.sst[State.sst_valid].min():.2f} to "
               f"{State.sst[State.sst_valid].max():.2f} K"
               if State.sst_valid.any() else ""))
    elif action == Action.OUT_OF_BOUND:
        fail("SST get past the end of the coupled run")


def write_sst():
    """Write the last received SST into ICON on the cells SCHISM covers."""
    if State.sst_valid is None or not State.sst_valid.any():
        return
    for variable in State.sst_targets:
        array = as_2d(variable)
        flat = np.ravel(array, order="F").copy()
        flat[:NUM_CELLS] = np.where(State.sst_valid, State.sst, flat[:NUM_CELLS])
        array[...] = flat.reshape(array.shape, order="F")
    if ARGS.sst_diagnostics and State.sst_targets:
        current = to_cells(State.sst_targets[0], NUM_CELLS)[State.sst_valid]
        log(f"{comin.current_get_datetime()}: SST written, ICON "
            f"{ARGS.sst_targets.split(',')[0]} mean on covered cells "
            f"{current.mean():.3f} K")


def _register_sst_writer():
    """The entry point of the SST write is an option: register accordingly."""
    if not WRITE_SST:
        return
    # An entry point object is the registration decorator: EP(fun) registers.
    # With TIMELOOP_END the SST is written after this step's get (callbacks of
    # an entry point run in registration order); at an earlier entry point it
    # acts at the next step, on the SST received at the end of this one.
    entry_point(ARGS.sst_entry_point)(write_sst)


_register_sst_writer()
