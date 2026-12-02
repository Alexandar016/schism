# Design of the SCHISM–ICON coupling

## 1. The coupled system

Two executables, one MPI job (MPMD). YAC couples them; its MPI handshake builds the
communicators, so neither executable needs to know the other's rank layout.

```
ICON-CLM ──ComIn plugin──►  icon_atm / icon_atmos_grid   ┐
                                                         ├─ YAC (coupling.yaml)
SCHISM   ──Coupling/─────►  schism   / schism_grid       ┘
```

## 2. SCHISM side: three modules (YAC's "Coupling Interface Design")

| module (`src/Coupling/`) | role | knows |
|---|---|---|
| `schism_coupler_yac` | the *coupler module*: the only file with YAC symbols | YAC |
| `schism_coupling` | the *basic coupling module*: world split, component, time, grid and decomposition, order of the definition phase | SCHISM's mesh, no field names |
| `schism_coupling_atm` | the *partner-specific module*: the atmosphere's fields, units, the exchange and the hand-over to SCHISM's arrays | SCHISM's `nws=4` arrays |

SCHISM's own code contains no YAC symbol, only these calls: `cpl_world_init`, `cpl_init`,
`cpl_setup`, `cpl_exchange`, `cpl_finalise`, `cpl_world_finalise` (driver) and `cpl_apply_atm`
(in `schism_step`). The templates are `examples/coupling_layer/ocean/coupling/*` of YAC; the
Fortran interface used is that of YAC 3.20 (ICON's bundled version).

### Start-up order (driver)

```
MPI_Init (cpl_world_init)
  └ yac_fmpi_handshake(WORLD, ["schism", yac-group])  -> comm of SCHISM (compute + scribes), comm of YAC
parallel_init(comm of SCHISM)         ! SCHISM's own: splits compute ranks and I/O scribes
cpl_init:  yac_finit_comm, read coupling.yaml,
           compute ranks: component "schism";  scribes: yac_fdef_comp_dummy
schism_init0                           ! mesh read, partitioned
cpl_setup: compute: calendar/datetime, grid, points, fields;   all: yac_fenddef
[ schism_step0(it); cpl_exchange(it) ] x steps
schism_finalize0; yac_ffinalize; parallel_finalize; MPI_Finalize
```

Decision *coupled or not*: the file `coupling.yaml` (or `$SCHISM_COUPLING_CONFIG`) exists. Each
process looks for it itself; the only collective call on `MPI_COMM_WORLD` is the handshake
(the partner does not take part in any other). Without the file a `USE_YAC` executable runs
like an uncoupled one in the externally forced mode (`nws=4`, default atmosphere).

The I/O scribes are in YAC's communicator (they must call the collective `yac_fenddef`) but
define no component.

## 3. Time

* Exchange pattern: **compute a step, then exchange** — SCHISM: send SST, then receive the
  atmosphere; the ICON plugin: put the atmosphere, then get the SST, at `EP_ATM_TIMELOOP_END`.
  Lag 1 on both sides of every couple (`coupling_schism_icon.yaml`); with that the number of
  exchange calls per side is the number of steps and both sides always agree.
* The data received at the end of step *n* is used in step *n+1*. The first coupling period of
  SCHISM therefore runs on SCHISM's default atmosphere (wind 0, 1000 hPa, 20 °C, no radiation)
  — see section 8.
* Coupling period (YAML): a multiple of the time steps of both models; fields are time-averaged
  over it (`time_reduction: average`: YAC averages every put since the last exchange, including
  the one that triggers it). SCHISM `dt` must be a whole number of seconds.
* YAC's calendar is proleptic Gregorian, UTC. SCHISM defines start = `start_year/month/day/hour`
  of `param.nml` (+ `utc_start`, + steps already done after a hot start) and end = end of the
  last step; ICON's `ini_datetime`/`end_datetime` have to agree, otherwise YAC stops.

## 4. Grid and decomposition

* Vertices = SCHISM nodes, cells = elements (triangles and quadrilaterals, mixed grids use YAC's
  non-uniform cell definition), including the halo copies SCHISM keeps (`npa`, `nea`).
* Global indices: `iplg`, `ielg`. Core masks: resident nodes `1:np` and resident elements `1:ne`;
  halo copies are not core. Fields live on the **vertex points** (nodes).
* Longitudes/latitudes in radians from `xlon/ylat` (if SCHISM read them) or from `hgrid.ll`.

## 5. Fields

Received by SCHISM (atmosphere → ocean), all on the nodes, collection size 1:

| YAC field | unit | SCHISM array | ICON variable(s) used by the plugin |
|---|---|---|---|
| `eastward_wind_10m` | m s⁻¹ | `windx2` | `u_10m` |
| `northward_wind_10m` | m s⁻¹ | `windy2` | `v_10m` |
| `air_pressure_at_sea_level` | Pa | `pr2` | `pres_msl` |
| `air_temperature_2m` | K | `airt2` (SCHISM converts to °C) | `t_2m` |
| `specific_humidity_2m` | kg kg⁻¹ | `shum2` | `qv_2m` |
| `surface_downwelling_shortwave_flux` | W m⁻² | `srad` (SCHISM applies its albedo) | `sob_s + sou_s` |
| `surface_downwelling_longwave_flux` | W m⁻² | `hradd` | `thb_s + thu_s` |
| `precipitation_flux` (PREC_EVAP) | kg m⁻² s⁻¹ | `fluxprc` | rain and snow rates |
| `snowfall_flux` (PREC_EVAP) | kg m⁻² s⁻¹ | `prec_snow` | snow rates |

Sent: `sea_surface_temperature` (K) = `tr_nd(1,nvrt,:)` + 273.15 (uppermost layer).

SCHISM computes the turbulent fluxes, the wind stress and the heat budget itself from its own
SST with its bulk formulae (`surf_fluxes2`, Zeng et al. 1998 or Fairall with `USE_BULK_FAIRALL`),
i.e. the atmosphere's fluxes at the surface are **not** used. This is the reason for exchanging
the atmospheric *state*: the fluxes stay consistent with SCHISM's SST.
`sob_s`, `thb_s` are ICON's net fluxes and `sou_s`, `thu_s` the upward ones: the plugin forms
the downward fluxes (`--sw-down`, `--lw-down`, `--precip`, `--snow` change the variables; a
sum is written `a+b`). Use `--list-variables` on the ICON build to see what exists.

### Why a buffer (`atm_apply`)

YAC delivers data on exchange steps only, and `surf_fluxes2` modifies the shortwave flux in
place (albedo). The layer keeps the last received values in its own arrays and copies them into
SCHISM's arrays before *every* step (inside the `nws=4` block of `schism_step`, followed by
SCHISM's own halo exchange). Without it, the albedo would be applied again at every step.

### Coverage check

The YAML's last interpolation (`fixed`) gives -9999 to nodes no ICON cell reaches. SCHISM stops
with the number and the first position of such nodes (it refuses to run on nonsense): ICON's
domain must cover SCHISM's, or `max_search_distance` must be raised.

## 6. Interpolation (`coupling_schism_icon.yaml`)

* ICON → SCHISM: `nnn`, 4 nearest ICON cell centres, distance weighted, `max_search_distance`
  2° (≥ a few ICON cells). Not exact on linear gradients (≈0.05 K in the toy atmosphere).
* SCHISM → ICON: `average` with `barycentric_coordinate`: linear interpolation in the SCHISM
  element containing the ICON cell centre; cells outside the SCHISM mesh get the fixed value
  (the plugin leaves them alone). Both can be tuned in the YAML without recompiling.
* Land: the plugin masks ICON cells that are entirely land (`fr_land`), so over the sea the
  4 nearest neighbours are sea cells. `--no-sea-mask` switches it off.

## 7. The SST write-back into ICON — to be validated on ICON

The plugin receives the SST at `TIMELOOP_END` and writes it into the ICON variables of
`--sst-targets` (default `t_seasfc`) at `--sst-entry-point` (default `EP_ATM_PHYSICS_BEFORE`)
on the cells SCHISM covers. Whether this *acts* depends on ICON's sea-surface handling
(`mo_nh_stepping.f90`, `mo_nwp_sfc_utils.f90`, from the ICON source in this workspace):

* With `sstice_mode = 6` (SSTICE_INST, used by the ICON-CLM test setups
  `clmexp.ICON_CLM*`), every step before the physics ICON re-reads SST and sea ice from the
  LOWBC file into `t_seasfc` (where the file value is > 0) and then calls
  `process_sst_and_seaice`, which copies `t_seasfc` into the water-tile temperatures
  (`t_s_t`, `t_g_t`, `t_sk_t` of the water tile). A value written into `t_seasfc` by the plugin
  is overwritten there every step.
* With `sstice_mode = 1` (SSTICE_ANA) ICON does not re-read the SST, but `process_sst_and_seaice`
  is then only called by ICON's own ocean coupling (`coupled_to_ocean`), not every step; the
  water-tile temperatures keep their initial values unless the plugin writes them too.

So to make the coupled SST act, one of these has to be established on the real ICON build, in
this order of preference, using `--sst-diagnostics` and a test with a perturbed SST:

1. `sstice_mode = 1`, plugin writes `t_seasfc` **and** the water-tile temperatures (variables
   found with `--list-variables`, passed in `--sst-targets`).
2. Keep `sstice_mode = 6` with a LOWBC file whose SST is ≤ 0 over the SCHISM domain (ICON then
   keeps `t_seasfc`) — fragile.
3. `coupled_to_ocean` with ICON's native NWP–ocean fields (then SCHISM would be an "ICON-O");
   not what this layer does, since SCHISM needs the atmospheric state, not fluxes.

The *received* SST (what SCHISM sends and YAC interpolates) is verified; this section is only
about what ICON does with it. The entry point matters too: `EP_ATM_OCEAN_BEFORE/AFTER` bracket
ICON's own ocean coupling inside the NWP interface.

## 8. Limitations

* **Start-up transient.** Lag 1: during the first coupling period SCHISM has no atmosphere. For
  a hindcast, start SCHISM earlier than the period of interest, or initialise `windx2…` from a
  file before the first exchange (not implemented).
* **Hot start.** The datetime of the coupling follows `iths`; restart files of the coupling
  itself (YAC restart) are not used.
* **Sea ice.** Not coupled (`USE_MICE` fields are not exchanged).
* **Surface currents** are not sent to ICON (they are not used by ICON's standard turbulence).
* **One ICON domain**, no nests. **CPU ICON**; with GPU ICON the plugin would need device
  pointers.
* Dry nodes: SST is sent as is; SCHISM's wetting/drying is not masked in the coupling.
* The plugin's variable names are those of ICON-NWP (`u_10m`, `sob_s`, …); other physics
  packages need other `--...` options.
* Moving from the toy/mock to ICON can expose differences the tests cannot: ICON's halo/block
  layout for `fr_land`, the accumulated vs instantaneous character of the radiation variables
  at `TIMELOOP_END` (the plugin assumes instantaneous values), and the YAC version of the ICON
  executable vs the one SCHISM is built with (both must be 3.20).
