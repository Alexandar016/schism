#!/usr/bin/env python3
"""Mock ICON: runs schism_comin_plugin.py against SCHISM without ICON.

What is real: the plugin, the YAC Python bindings (YAC 3.20), YAC's MPI
handshake and the coupling with SCHISM. What is mocked: ICON (the host: a
regular lon-lat grid decomposed in latitude bands, analytic variables with
ICON's names and block layout) and ComIn's Python module (comin.py next to
this file). The entry points are called in the order ICON calls them.

Usage (MPMD with SCHISM):
  mpirun -np 9 pschism 5 : -np 2 python mock_icon.py --start 2019-07-01T00:00:00 \
         --seconds 10800 --dt 400
"""
import argparse
import os
import sys

import numpy as np
from mpi4py import MPI

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import comin  # noqa: E402  (the mock)

from yac import YAC, Location, Reg2dGrid  # noqa: E402

PLUGIN = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                      "..", "..", "comin_plugin", "schism_comin_plugin.py")
NPROMA = 64
RAD = np.pi / 180.0


def parse():
    p = argparse.ArgumentParser()
    p.add_argument("--start", default="2019-07-01T00:00:00")
    p.add_argument("--seconds", type=int, default=3600)
    p.add_argument("--dt", type=int, default=400)
    p.add_argument("--box", type=float, nargs=4, default=[-6.0, 12.0, 49.0, 61.0])
    p.add_argument("--res", type=float, default=0.5)
    p.add_argument("--config", default="coupling.yaml")
    p.add_argument("--nranks", type=int, default=2, help="ranks of the mock ICON (the last ones of the job)")
    p.add_argument("--plugin-options", default="")
    return p.parse_args()


def analytic(name, lon, lat, hour):
    phase = 2 * np.pi * (hour - 6.0) / 24.0
    if name == "u_10m":
        return 8.0 + 0.5 * (lon - 3.0)
    if name == "v_10m":
        return -3.0 + 0.5 * (lat - 55.0)
    if name == "pres_msl":
        return 101325.0 - 50.0 * (lat - 55.0)
    if name == "t_2m":
        return 288.15 - 0.8 * (lat - 55.0) + 2.0 * np.sin(phase)
    if name == "qv_2m":
        return 0.006 + 0 * lon
    if name == "sob_s":       # net shortwave = 0.94 * down
        return 0.94 * 600.0 * max(0.0, np.sin(phase)) + 0 * lon
    if name == "sou_s":       # upward = 0.06 * down
        return 0.06 * 600.0 * max(0.0, np.sin(phase)) + 0 * lon
    if name == "thb_s":       # net longwave = down - up
        return 320.0 - 380.0 + 0 * lon
    if name == "thu_s":
        return 380.0 + 0 * lon
    if name in ("rain_gsp_rate", "rain_con_rate_corr"):
        return 1.0e-5 + 0 * lon
    return 0.0 * lon          # snow rates


def main():
    args = parse()
    comm = MPI.COMM_WORLD
    yac = YAC(default_instance=True)           # ICON: yac_finit_comm
    # ICON's own ranks: the last --nranks of the MPMD job (no collective call
    # on MPI_COMM_WORLD: SCHISM does not take part in any)
    rank_icon = comm.Get_rank() - (comm.Get_size() - args.nranks)
    comin._options = f"plugin.py {args.plugin_options}"
    comin._rank = rank_icon
    comin._global.yac_instance_id = yac.instance_id
    comin._timestep = float(args.dt)

    # ICON domain: latitude bands, cells ordered x fastest, blocked by NPROMA
    lon0, lon1, lat0, lat1 = args.box
    nx = round((lon1 - lon0) / args.res)
    ny = round((lat1 - lat0) / args.res)
    size = args.nranks
    j0, j1 = rank_icon * ny // size, (rank_icon + 1) * ny // size
    nyl = j1 - j0
    ncells = nx * nyl
    nblks = -(-ncells // NPROMA)
    comin._domain.cells.ncells = ncells

    lon_v = (lon0 + args.res * np.arange(nx + 1)) * RAD
    lat_v = (lat0 + args.res * np.arange(j0, j1 + 1)) * RAD
    lon_c = 0.5 * (lon_v[:-1] + lon_v[1:])
    lat_c = 0.5 * (lat_v[:-1] + lat_v[1:])
    lon_cell = np.tile(lon_c / RAD, nyl)
    lat_cell = np.repeat(lat_c / RAD, nx)

    def blocked(values, levels=False):
        flat = np.zeros(nproma_total := NPROMA * nblks)
        flat[:ncells] = values
        arr = flat.reshape((NPROMA, nblks), order="F")
        return arr[:, None, :].copy() if levels else arr

    names = ["u_10m", "v_10m", "pres_msl", "t_2m", "qv_2m", "sob_s", "sou_s",
             "thb_s", "thu_s", "rain_gsp_rate", "rain_con_rate_corr",
             "snow_gsp_rate", "snow_con_rate_corr"]
    land = (lon_cell > 9.0).astype(float)      # land east of 9 degE
    comin._variables["fr_land"] = blocked(land)
    t_seasfc0 = 285.0 + 0 * lon_cell
    comin._variables["t_seasfc"] = blocked(t_seasfc0)
    for name in names:
        comin._variables[name] = blocked(np.zeros(ncells), levels=(name == "t_2m"))

    # -- the plugin is loaded (ICON: at plugin load, before its own YAC components)
    with open(PLUGIN) as f:
        source = f.read()
    plugin_globals = {"__name__": "schism_comin_plugin", "__file__": PLUGIN}
    exec(compile(source, PLUGIN, "exec"), plugin_globals)

    # -- ICON: secondary constructor, then its YAC definition phase
    comin._run("EP_SECONDARY_CONSTRUCTOR")
    comin._run("EP_ATM_CPL_DEFCOMP_BEFORE")
    yac.read_config_yaml(args.config)
    yac.def_comps(["mock_icon"])               # plus the predefined icon_atm
    grid = Reg2dGrid("icon_atmos_grid", lon_v, lat_v)
    grid.def_points(Location.CELL, lon_c, lat_c, name="cell_centers")
    grid.set_global_index(
        (np.arange(nyl)[:, None] * nx + j0 * nx + np.arange(nx)[None, :]).ravel(),
        Location.CELL)
    comin._run("EP_ATM_CPL_DEFCOMP_AFTER")
    comin._run("EP_ATM_CPL_SYNCDEF_BEFORE")
    yac.enddef()

    # -- time loop in ICON's order
    nsteps = args.seconds // args.dt
    hour0 = float(args.start[11:13])
    for step in range(1, nsteps + 1):
        t = step * args.dt
        comin._datetime = f"{args.start}+{t}s"
        comin._run("EP_ATM_TIMELOOP_START")
        comin._run("EP_ATM_PHYSICS_BEFORE")
        for name in names:                     # "physics"
            vals = np.array([analytic(name, lo, la, hour0 + t / 3600.0)
                             for lo, la in zip(lon_cell, lat_cell)])
            comin._variables[name][...] = blocked(vals, levels=(name == "t_2m"))
        comin._run("EP_ATM_TIMELOOP_END")

    sst = np.ravel(comin._variables["t_seasfc"], order="F")[:ncells]
    changed = sst != t_seasfc0
    print(f"[mock_icon] rank {rank_icon}: t_seasfc changed on {changed.sum()} of "
          f"{ncells} cells ({int((land > 0).sum())} land); "
          f"range {sst[changed].min() if changed.any() else float('nan'):.2f} to "
          f"{sst[changed].max() if changed.any() else float('nan'):.2f} K; "
          f"land cells touched: {int((changed & (land > 0)).sum())}", flush=True)
    del yac


if __name__ == "__main__":
    main()
