#!/usr/bin/env python3
"""Check what SCHISM received from the (toy or mock-ICON) atmosphere.

The test atmosphere is analytic (toy_atmosphere.F90, tests/mock_icon/mock_icon.py),
so the forcing fields SCHISM writes to out2d_1.nc can be compared with the
exact fields. The coupling is exchange-after-step with lag 1: the output at
time t holds the mean of the atmosphere over the coupling period that ended
at the last exchange before t.

Usage: check_fields.py CASE_DIR [--start 2019-07-01T00:00:00] [--period 3600]
Exit code 0: all checks passed.
"""
import argparse
import sys

import netCDF4 as nc
import numpy as np


def phase(hour):
    return 2 * np.pi * (hour - 6.0) / 24.0


def period_mean(f, h0, h1, atm_dt):
    """Mean of f over the puts of one coupling period: one per atmosphere
    step, at the end of the step (YAC averages every put since the previous
    exchange, including the one that triggers this exchange)."""
    n = int(round((h1 - h0) * 3600.0 / atm_dt))
    h = h0 + (np.arange(1, n + 1) * atm_dt) / 3600.0
    return np.mean(f(h), axis=0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("case")
    ap.add_argument("--start", default="2019-07-01T00:00:00")
    ap.add_argument("--period", type=float, default=3600.0, help="coupling period, s")
    ap.add_argument("--atm-dt", type=float, default=400.0, help="atmosphere time step, s")
    ap.add_argument("--albedo", type=float, default=0.06)
    args = ap.parse_args()

    hour0 = float(args.start[11:13])
    d = nc.Dataset(f"{args.case}/outputs/out2d_1.nc")
    lon = d["SCHISM_hgrid_node_x"][:]
    lat = d["SCHISM_hgrid_node_y"][:]
    times = d["time"][:]

    failures = []

    def check(name, got, expected, tol):
        err = float(np.max(np.abs(np.asarray(got) - expected)))
        ok = err <= tol
        print(f"  {'ok  ' if ok else 'FAIL'} {name:18s} max|diff| {err:10.4g} (tol {tol:g})")
        if not ok:
            failures.append(name)

    for k, t in enumerate(times):
        # last exchange before the output time; the first period still has the defaults
        n_exchange = int((t - 1e-6) // args.period)
        print(f"output at t = {t:.0f} s: {n_exchange} coupling period(s) received")
        if n_exchange == 0:
            continue
        h1 = hour0 + (n_exchange * args.period) / 3600.0
        h0 = h1 - args.period / 3600.0
        mean_t = lambda h: 288.15 - 0.8 * (lat[None, :] - 55.0) + 2.0 * np.sin(phase(h))[:, None]
        mean_sw = lambda h: 600.0 * np.maximum(0.0, np.sin(phase(h)))[:, None] * np.ones_like(lat)[None, :]
        check("windSpeedX", d["windSpeedX"][k], 8.0 + 0.5 * (lon - 3.0), 0.05)
        check("windSpeedY", d["windSpeedY"][k], -3.0 + 0.5 * (lat - 55.0), 0.15)
        check("airPressure", d["airPressure"][k], 101325.0 - 50.0 * (lat - 55.0), 10.0)
        check("specificHumidity", d["specificHumidity"][k], 0.006, 1e-9)
        check("downwardLongwave", d["downwardLongwave"][k], 320.0, 1e-6)
        check("airTemperature", d["airTemperature"][k],
              period_mean(mean_t, h0, h1, args.atm_dt) - 273.15,
              0.15)  # time exact; the rest is the 4-nearest-neighbour interpolation error
        check("solarRadiation", d["solarRadiation"][k],
              (1.0 - args.albedo) * period_mean(mean_sw, h0, h1, args.atm_dt), 0.01)

    print("PASS" if not failures else f"FAILED: {sorted(set(failures))}")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
