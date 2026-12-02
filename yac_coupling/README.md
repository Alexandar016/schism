# Online coupling of SCHISM to ICON(-CLM) through YAC

SCHISM receives the surface atmosphere from ICON(-CLM) and returns its sea surface
temperature. ICON is **not modified**: its side is a Python ComIn plugin. SCHISM gets a
small YAC coupling layer, compiled in with one switch, `USE_YAC`.

```
ICON-CLM  (MPI ranks)                         SCHISM  (compute ranks + I/O scribes)
  └ ComIn python_adapter                        └ Coupling/ (USE_YAC)
      └ schism_comin_plugin.py   ── YAC ──►        schism_coupling_atm  fields -> nws=4 arrays
        component icon_atm        (MPMD,           schism_coupling      grid, time, world
        grid icon_atmos_grid       one MPI job)    schism_coupler_yac   the only file naming YAC
```

Contents

| path | what |
|---|---|
| `../src/Coupling/` | the coupling layer of SCHISM (3 modules, Fortran) |
| `../src/Hydro`, `../src/Driver` | small `#ifdef USE_YAC` hooks (see "Changes to SCHISM") |
| `comin_plugin/schism_comin_plugin.py` | ICON side: ComIn plugin (Python) |
| `config/coupling_schism_icon.yaml` | YAC coupling configuration (fields, lag, interpolation); `…_oneway.yaml` without the SST couple |
| `toy_atmosphere/` | a stand-in for ICON + plugin (Fortran, YAC) for tests without ICON |
| `tests/` | local tests: `run_local_tests.sh`, `check_fields.py`, `mock_icon/` (the plugin without ICON) |
| `testcase/make_dummy_case.py` | generates a small SCHISM test case (closed basin, mixed quads and triangles) |
| `scripts/`, `cmake/` | environments, builds and run templates for the workstation and Levante |
| `docs/coupling_design.md` | design, exchange pattern, field table, open questions |
| `docs/icon_clm_levante.md` | ICON-CLM side: build, namelists, launch, first tests on Levante |

## Status

| verified on the workstation (gfortran 13, OpenMPI 4.1.6, YAC 3.20) | not yet verified |
|---|---|
| SCHISM with `USE_YAC` builds, runs uncoupled (no `coupling.yaml`) and coupled | anything on Levante (scripts are written from documentation) |
| MPMD with a toy atmosphere; 1, 4, 7 compute ranks; scribes (new I/O) and `OLDIO` | the plugin inside a real ICON (it is tested with a mock of ComIn) |
| received forcing equals the analytic atmosphere; bit-identical for any rank count | SST write-back into ICON's surface scheme (see design doc, section 7) |
| Python plugin (YAC 3.20 Python) ↔ SCHISM, bit-identical to the toy atmosphere | ICON-CLM limited-area run, real grids, hindcast |
| non-YAC build unchanged (bit-identical output) | GPU ICON, nested ICON, restarts, sea ice |

## Quick start (workstation)

```bash
source yac_coupling/scripts/env_workstation.sh          # YAC 3.20, YAXT, paths
# 1. SCHISM with the coupling layer (USE_YAC, PREC_EVAP)
yac_coupling/scripts/build_schism_yac.sh $SCHISM_BUILD_ROOT/yac \
        yac_coupling/cmake/SCHISM.local.workstation.gcc
# 2. toy atmosphere
yac_coupling/scripts/build_toy.sh $SCHISM_BUILD_ROOT/toy
# 3. all local tests (30 s)
PSCHISM=$SCHISM_BUILD_ROOT/yac/bin/pschism_*YAC* TOY=$SCHISM_BUILD_ROOT/toy/toy_atmosphere \
YAC_PY=<dir with the YAC 3.20 python bindings> PYTHON=<python with numpy mpi4py netCDF4> \
        yac_coupling/tests/run_local_tests.sh
```

Making the local YAC 3.20 (as done here): configure `icon/externals/yac` out of tree with
`--with-yaxt-root … --with-fyaml-root … --with-netcdf-root … --enable-python-bindings`; YAXT 0.11.5.

## What a SCHISM case needs

* `nws = 4`, `ihconsv = 1` (heat budget), `iwind_form = 0` (stress from the bulk formulae);
  `wtiminc` can stay at `dt`. With `PREC_EVAP` (the default of `build_schism_yac.sh`) also
  precipitation/evaporation (`isconsv` is then switched on by SCHISM). **No** `atmos.nc`/`sflux`.
* `ics = 2` or an `hgrid.ll` next to `hgrid.gr3` (the coupling needs longitude/latitude).
* `dt` a whole number of seconds; the coupling period (YAML) a multiple of the time steps of
  *both* models.
* `albedo.gr3`, `watertype.gr3` as for any `ihconsv=1` run. SCHISM applies its own albedo to the
  downward shortwave flux it receives.
* The number of scribes (`pschism N`) must be ≥ the number of output groups, as always with the
  new I/O. An `OLDIO` build needs none.

`testcase/make_dummy_case.py OUTDIR` writes such a case (1025 nodes, 1536 elements of which 384
quadrilaterals, North-Sea-sized box, closed basin) that can be copied to any machine.

## Running coupled

A run is coupled if `coupling.yaml` is in the working directory (or `SCHISM_COUPLING_CONFIG`
names the file). Both executables are started in **one** MPI job (MPMD):

```bash
mpirun -np 9 pschism_…YAC… 5 : -np 2 toy_atmosphere --start 2019-07-01T09:00:00 --seconds 10800
# Levante: srun --multi-prog (see scripts/run_levante_toy.sbatch)
```

SCHISM and its partner have to agree on the simulated period: SCHISM defines start (from
`param.nml`, UTC) and end; ICON's `ini_datetime`/`end_datetime` must match.

## Changes to SCHISM (all behind `USE_YAC`)

* `src/CMakeLists.txt`, `src/Hydro/CMakeLists.txt`: option `USE_YAC`, YAC through pkg-config
  (`yac-mci`; `PKG_CONFIG_PATH` or `-DYAC_ROOT=`), the three new sources.
* `src/Coupling/`: the layer.
* `src/Driver/schism_driver.F90`: split of the MPI world and `parallel_init(comm)`, `cpl_init`,
  `cpl_setup` after the init, `cpl_exchange` after every step, finalisation incl. `MPI_Finalize`.
* `src/Hydro/schism_step.F90`: `cpl_apply_atm` in the externally forced (`nws=4`) block.
* `src/Hydro/{schism_init,schism_step,misc_subs}.F90`: `USE_YAC` takes the code paths of
  `UFS_ATMOS` (`#if defined(UFS_ATMOS) || defined(USE_YAC)`), without needing ESMF.

Without `USE_YAC` nothing changes (checked: bit-identical output).

## Limitations and open points

See `docs/coupling_design.md`, section 8. The important ones: the first coupling period runs on
SCHISM's default atmosphere (lag 1); the SST write-back into ICON has to be validated against
the ICON build (section 7); sea ice, hot-start of the coupling, nests, GPU ICON are not covered.
