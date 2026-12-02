#!/usr/bin/env python3
"""Generate a small, self-contained SCHISM test case for the YAC coupling.

The case is a closed basin on the sphere (no open boundary, no tides): a
North-Sea-sized box with a mixed mesh (quadrilaterals in the western part,
triangles in the eastern part, so that both element types of SCHISM are
exercised by the coupling layer), a sloping bottom, and a baroclinic water
column initialised with a uniform temperature. The atmosphere is not part of
the case: it is what the coupling provides (``nws = 4``).

Usage::

    make_dummy_case.py OUTDIR [--nws 4] [--rnday 0.5] [--dt 100] ...

The directory can be copied to another machine as it is. Needed there: a
SCHISM executable and, for coupled runs, the coupling configuration.

Only numpy is used.
"""

import argparse
import os
import re
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SAMPLE_PARAM = HERE.parents[1] / "sample_inputs" / "param.nml"


def build_mesh(lon0, lon1, lat0, lat1, dlon, dlat, quad_fraction):
    """Structured node lattice; cells west of ``quad_fraction`` stay quads,
    the others are split into two triangles. Returns nodes and elements."""
    lons = np.arange(lon0, lon1 + 0.5 * dlon, dlon)
    lats = np.arange(lat0, lat1 + 0.5 * dlat, dlat)
    nx, ny = len(lons), len(lats)

    lon2d, lat2d = np.meshgrid(lons, lats)  # (ny, nx)
    lon = lon2d.ravel()
    lat = lat2d.ravel()

    def nid(i, j):  # 1-based node number of lattice point (i: lon, j: lat)
        return j * nx + i + 1

    n_quad_cols = int(quad_fraction * (nx - 1))
    elements = []  # tuples of node numbers, counter-clockwise
    for j in range(ny - 1):
        for i in range(nx - 1):
            a, b = nid(i, j), nid(i + 1, j)
            c, d = nid(i + 1, j + 1), nid(i, j + 1)
            if i < n_quad_cols:
                elements.append((a, b, c, d))
            elif (i + j) % 2 == 0:
                elements.append((a, b, c))
                elements.append((a, c, d))
            else:
                elements.append((a, b, d))
                elements.append((b, c, d))

    # Counter-clockwise perimeter (the only boundary: closed basin).
    perim = [nid(i, 0) for i in range(nx)]
    perim += [nid(nx - 1, j) for j in range(1, ny)]
    perim += [nid(i, ny - 1) for i in range(nx - 2, -1, -1)]
    perim += [nid(0, j) for j in range(ny - 2, 0, -1)]
    return lon, lat, elements, perim


def bathymetry(lon, lat, lon0, lon1, lat0, lat1):
    """Smooth depth in m: 25 m near the west coast, 120 m in the east,
    plus a mild north-south gradient."""
    xs = (lon - lon0) / (lon1 - lon0)
    ys = (lat - lat0) / (lat1 - lat0)
    return 25.0 + 95.0 * xs ** 1.5 + 20.0 * ys


def write_gr3(path, name, lon, lat, values, elements, perim, with_boundary):
    ne, np_ = len(elements), len(lon)
    with open(path, "w") as f:
        f.write(f"{name}\n{ne} {np_}\n")
        for i in range(np_):
            f.write(f"{i + 1} {lon[i]:.8f} {lat[i]:.8f} {values[i]:.6f}\n")
        for k, el in enumerate(elements, start=1):
            f.write(f"{k} {len(el)} " + " ".join(map(str, el)) + "\n")
        if with_boundary:
            f.write("0 ! number of open boundaries\n")
            f.write("0 ! total number of open boundary nodes\n")
            f.write("1 ! number of land boundaries\n")
            f.write(f"{len(perim)} ! total number of land boundary nodes\n")
            f.write(f"{len(perim)} 0 ! nodes of land boundary 1, exterior\n")
            for n in perim:
                f.write(f"{n}\n")


def write_gr3_like(path, name, lon, lat, values, elements):
    """A ``.gr3`` file with a constant or per-node value and no boundary part."""
    write_gr3(path, name, lon, lat, values, elements, [], with_boundary=False)


def write_vgrid(path, nvrt, h_c, theta_b, theta_f):
    """S-coordinate (ivcor=2) with a single pseudo Z-level, as in SCHISM's
    sample vgrid.in.S."""
    sig = np.linspace(-1.0, 0.0, nvrt)
    with open(path, "w") as f:
        f.write("2 !ivcor\n")
        f.write(f"{nvrt} 1 1.e6 !nvrt, kz, h_s\n")
        f.write("Z levels\n1  -1.e6\n")
        f.write("S levels\n")
        f.write(f"{h_c} {theta_b} {theta_f} !h_c, theta_b, theta_f\n")
        for k, s in enumerate(sig, start=1):
            f.write(f"{k} {s:.6f}\n")


def make_param(text, settings):
    """Replace ``key = value`` entries of SCHISM's sample param.nml."""
    for key, value in settings.items():
        pattern = re.compile(r"^(\s*" + re.escape(key) + r"\s*=\s*)([^!\n]*)(.*)$",
                             re.MULTILINE)
        if not pattern.search(text):
            sys.exit(f"param.nml has no entry '{key}'")
        text = pattern.sub(lambda m: f"{m.group(1)}{value} {m.group(3)}", text, count=1)
    return text


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("outdir", type=Path)
    ap.add_argument("--nws", type=int, default=4, choices=[0, 4],
                    help="0: no atmosphere (standalone smoke test); "
                         "4: atmosphere from the coupler (default)")
    ap.add_argument("--rnday", type=float, default=0.5, help="run length in days")
    ap.add_argument("--dt", type=float, default=100.0, help="SCHISM time step in s")
    ap.add_argument("--start", default="2019-07-01T00:00:00",
                    help="start of the run, ISO format; must match ICON")
    ap.add_argument("--box", type=float, nargs=4, default=[-2.0, 8.0, 52.0, 58.0],
                    metavar=("LON0", "LON1", "LAT0", "LAT1"))
    ap.add_argument("--res", type=float, default=0.25, help="lattice spacing in degrees")
    ap.add_argument("--nvrt", type=int, default=10, help="number of vertical levels")
    ap.add_argument("--temp", type=float, default=12.0, help="initial temperature in degC")
    ap.add_argument("--salt", type=float, default=34.0, help="initial salinity")
    args = ap.parse_args()

    lon0, lon1, lat0, lat1 = args.box
    out = args.outdir
    (out / "outputs").mkdir(parents=True, exist_ok=True)

    lon, lat, elements, perim = build_mesh(lon0, lon1, lat0, lat1, args.res, args.res, 0.4)
    depth = bathymetry(lon, lat, lon0, lon1, lat0, lat1)
    n_quad = sum(1 for e in elements if len(e) == 4)
    print(f"{len(lon)} nodes, {len(elements)} elements ({n_quad} quads, "
          f"{len(elements) - n_quad} triangles), depth {depth.min():.0f}-{depth.max():.0f} m")

    # ics=2: hgrid.gr3 holds lon/lat in degrees; hgrid.ll is the same
    write_gr3(out / "hgrid.gr3", "dummy_northsea", lon, lat, depth, elements, perim, True)
    write_gr3(out / "hgrid.ll", "dummy_northsea", lon, lat, depth, elements, perim, True)
    write_vgrid(out / "vgrid.in", args.nvrt, h_c=10.0, theta_b=0.7, theta_f=3.0)

    for name, value in [("albedo.gr3", 0.06), ("watertype.gr3", 4.0),
                        ("drag.gr3", 2.5e-3), ("diffmin.gr3", 1.0e-6),
                        ("diffmax.gr3", 1.0e-2), ("shapiro.gr3", 0.5),
                        ("windrot_geo2proj.gr3", 0.0)]:
        write_gr3_like(out / name, name, lon, lat, np.full(len(lon), value), elements)
    write_gr3_like(out / "temp.ic", "temp.ic", lon, lat, np.full(len(lon), args.temp), elements)
    write_gr3_like(out / "salt.ic", "salt.ic", lon, lat, np.full(len(lon), args.salt), elements)

    with open(out / "tvd.prop", "w") as f:
        for k in range(1, len(elements) + 1):
            f.write(f"{k} 1\n")

    # closed basin: no tides, no open boundary
    (out / "bctides.in").write_text("0 !nodal factors\n0 40. !no tidal potential\n0 !no tidal b.c. frequencies\n0 !no open boundaries\n")

    start = args.start
    year, month, day = int(start[0:4]), int(start[5:7]), int(start[8:10])
    hour = int(start[11:13]) + int(start[14:16]) / 60.0

    steps_per_day = 86400.0 / args.dt
    nspool = max(int(round(3600.0 / args.dt)), 1)  # hourly output
    ihfskip = int(round(args.rnday * steps_per_day))  # one stack for the whole run
    ihfskip = max((ihfskip // nspool) * nspool, nspool)

    use_atm = args.nws == 4
    settings = {
        "rnday": args.rnday, "dt": args.dt,
        "nspool": nspool, "ihfskip": ihfskip,
        "start_year": year, "start_month": month, "start_day": day,
        "start_hour": hour, "utc_start": 0,
        "ics": 2, "ncor": 1, "ibc": 0, "ibtp": 1,
        "nws": args.nws, "wtiminc": args.dt,
        "ihconsv": 1 if use_atm else 0,
        "iwind_form": 0 if use_atm else 1,
        "iof_hydro(2)": 1, "iof_hydro(3)": 1, "iof_hydro(4)": 1,
        "iof_hydro(5)": 1, "iof_hydro(6)": 1, "iof_hydro(7)": 1,
        "iof_hydro(8)": 1, "iof_hydro(9)": 1, "iof_hydro(10)": 1,
        "iof_hydro(14)": 1, "iof_hydro(15)": 1, "iof_hydro(18)": 1,
    }
    text = make_param(SAMPLE_PARAM.read_text(), settings)
    (out / "param.nml").write_text(text)

    meta = out / "case_info.txt"
    meta.write_text(
        f"start      {start}\nrnday      {args.rnday}\ndt         {args.dt}\n"
        f"box        lon {lon0}..{lon1}, lat {lat0}..{lat1}\nnws        {args.nws}\n"
        f"nodes      {len(lon)}\nelements   {len(elements)} ({n_quad} quadrilaterals)\n")
    print(f"case written to {out}")


if __name__ == "__main__":
    main()
