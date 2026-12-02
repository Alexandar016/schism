# ICON-CLM side and first steps on Levante

Nothing here has been run on Levante yet; it is derived from the ICON/ComIn/YAC sources in this
workspace and from the NatESM C-CWatM coupling (`natesm_sprint_ccwatm`, `c-cwatm`), which uses the
same mechanism (Python ComIn plugin + a partner executable in the same MPI job) and is the
reference for build details.

## 1. What ICON needs (no source change)

1. **ICON built with ComIn's Python adapter and YAC's Python bindings** (`--enable-bundled-python=
   mtime,yac,comin`), and YAC symbols exported from the `icon` binary, plus the "host" variant of
   the YAC Python bindings that uses ICON's own YAC instance. The inside-ICON plugin fails with
   `invalid yac_instance_id` otherwise. Recipe and scripts: `natesm_sprint_ccwatm/setup/`
   (`build_icon.sbatch`, `build_yac_python_host.sh`, `yac_dynamic_list.txt`). A ComIn plugin in C
   (like `externals/comin/plugins/yac_input`) would avoid this build detail; the Python one is
   used here because the colleague's workflow is proven.
2. **YAC initialised in ICON** without an ocean: `coupling_mode_nml: coupled_to_output = .true.`
   (this makes ICON create the YAC instance and call ComIn's `EP_ATM_CPL_*` entry points; the
   ICON-CLM test `run/checksuite.clm/clmexp.ICON_CLM_output_coupling` already runs this way).
3. The **same YAC version in both executables**: SCHISM's YAC is built from `ICON_ROOT/externals/yac`
   (`scripts/build_yac_levante.sh`), so it is ICON's version (3.20).
4. The same **MPI** (OpenMPI 4.1.2, gcc 11.2.0) for both.

## 2. Namelists (ICON)

```fortran
&coupling_mode_nml
  coupled_to_output = .true.      ! YAC instance + coupling entry points, no partner built into ICON
/
&comin_plugin_nml
  name           = "schism"
  plugin_library = "<ICON_BUILD>/externals/comin/build/_icon/plugins/python_adapter/libpython_adapter.so"
  options        = "<schism>/yac_coupling/comin_plugin/schism_comin_plugin.py --sst-diagnostics"
/
```

* `PYTHONPATH` in ICON's environment: the *host* YAC bindings
  (`<ICON_BUILD>/externals/yac/python_host`) and the site-packages of the Python with numpy.
* `coupling.yaml` in the run directory (`config/coupling_schism_icon.yaml`; the same file SCHISM reads).
* `ini_datetime_string`/`end_date` of ICON = start and end of SCHISM's run (SCHISM defines the
  YAC period from `param.nml`; mismatches stop the run). ICON `dtime` and SCHISM `dt` must both divide
  the YAML `coupling_period` (e.g. 400 s and 100 s with PT1H).
* ICON-CLM: `sstice_mode` and the SST write-back: read section 7 of `coupling_design.md` first.

## 3. Launch (MPMD)

One job, ICON and SCHISM as two programs. On Levante with `srun --multi-prog` (see
`scripts/run_levante_toy.sbatch` for a working layout of the config file); the handshake pairs
the programs by name, the order is free. Use `--kill-on-bad-exit=1`: a process that dies before
YAC is initialised would otherwise leave the partner waiting forever.

SCHISM ranks = compute ranks + scribes (`pschism N`, N ≥ number of output groups).

Both models must run the **same simulated period** (SCHISM's `rnday` and ICON's start/end): the
side that stops earlier leaves the other waiting in an exchange until the job times out.

## 4. Order of first tests (each step isolates one risk)

1. **SCHISM + toy atmosphere on Levante** (`scripts/run_levante_toy.sbatch`): tests the YAC build,
   the SCHISM build and `srun --multi-prog` without ICON. `check_fields.py` must print PASS.
2. **ICON-CLM + plugin, one-way**: plugin option `--no-receive` and the one-way YAML
   (`config/coupling_schism_icon_oneway.yaml` as `coupling.yaml`: a couple declared in the YAML
   must be defined on both sides). First run `--list-variables` once: the plugin stops after
   printing what ComIn offers; fix the variable options (`--u10`, `--sw-down`, …) to what exists.
   Compare SCHISM's output (`out2d_1.nc`: winds, `airTemperature`, `solarRadiation`, heat fluxes)
   with ICON's output at the same points — SCHISM's forcing is what ICON had.
3. **SST write-back test** (before trusting two-way): `--sst-test-constant 290` (one-way YAML)
   writes a constant SST on all sea cells without SCHISM; with `--sst-diagnostics` and ICON's output
   check that `t_g`/`t_2m` over the sea react. If they do not, follow `coupling_design.md` section 7
   (`--sst-targets`, `--sst-entry-point`, `sstice_mode`).
4. **Two-way, a few hours, then days**: budgets, SST continuity at the edge of the SCHISM mesh,
   sensitivity to the coupling period.
5. **Hindcast** of the target domains (North-West European Shelf, US East Coast).

## 5. Checklist of things only Levante can tell

* Module names in `scripts/env_levante.sh` (netcdf-fortran version), `srun` options for MPMD.
* Whether ICON's variables `sob_s`, `sou_s`, `thb_s`, `thu_s`, `fr_land`, `qv_2m` are available in
  ComIn for the ICON-CLM configuration and are instantaneous (not accumulated) at `TIMELOOP_END`.
* ICON's `dtime`, the coupling period and SCHISM's `dt` of the real cases.
* The SCHISM cases of Hereon (NW European Shelf, US East Coast): `hgrid.ll` (or `ics=2`),
  `albedo.gr3`, `watertype.gr3`; `nws=4`, `ihconsv=1`, number of scribes.
