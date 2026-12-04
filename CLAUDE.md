# CLAUDE.md: pbl-analysis

Standing instructions for Claude Code. Read this first, every session.

## Project in one paragraph

Estimate Planetary Boundary Layer height (PBLH) from eddy-covariance (EC) data at ICOS ecosystem stations
(PBLHmod: Kljun et al. 2015 App. B diagnostics + Batchvarova & Gryning 1991 slab model), evaluate it against
ERA5 and measured PBLH (lidar, ceilometer, radiosonde...), explain when/why they disagree, and quantify the
impact of PBLH errors on FFP footprint estimates (Kljun et al. 2015). The work will become a peer-reviewed paper,
so code must be reproducible, documented and traceable to references.

- Current status and next steps: `docs/STATUS.md`. **Analysis on stand-by from 2026-11-19**: what would reopen it
  and the steps each needs are in its stand-by section; do not start new work without G.
- Full design: `docs/project_plan.md` (source of truth for scientific choices)
- Legacy code issues: `docs/legacy_review.md`
- L2 data issues for the ETC QC report: `docs/local/etc_qc_report.md` (local working file, not tracked)
- Task specs: `docs/specs/NN_*.md`. **Implement only what the current spec asks.**
- Literature: `docs/references/` (`pblh_collection.bib`, `pblh_literature_2026-10.bib`, annotated notes in
  `literature_review_pblh.md`). Cite by BibTeX key in code comments where a formula comes from a paper.

## Golden rules

1. **Never change scientific content silently.** Formulas, constants, thresholds, defaults: if a spec is ambiguous
   or you think something is physically wrong, stop and ask, or implement as specified and flag it clearly in your summary.
2. **Units everywhere.** Every function argument and returned column documents its unit in roxygen (`@param H Sensible heat flux [W m-2]`).
   Internally use SI: K for temperature, Pa for pressure, m, s. Convert at the reader boundary only.
3. **References in code.** Every formula carries a comment with its source (author, year, equation number when known).
4. **No hardcoded paths.** All paths come from `config.yml` (+ untracked `config.local.yml`) via `get_cfg()` (see Environment).
5. `legacy/` is read-only reference. Never edit, source, or import from it in new code. Exception (spec 03): only
   `scripts/03_legacy_regression.R` and `tests/testthat/test-legacy_port.R` may source `calc_PBL_height_operational.R`,
   `calc_PBL_height_developing.R` and `proc_PBL_height.R`, into dedicated environments. Kljun's FFP code in `legacy/`
   is local only (gitignored).
6. Never commit data, credentials or outputs (see `.gitignore`). Never print secrets.

## Environment

- R 4.4.1, both locally (Windows) and on the cluster (Linux, SLURM). Packages managed by `renv`:
  after adding a dependency run `renv::snapshot()`. Do not call `install.packages()` or `library()` inside functions.
  EBImage (Bioconductor) is optional, used only by `scripts/08v_ffp_verify.R` (comparison with the FFP code's
  smoothing; skipped if not installed), and ignored by renv (`ignored.packages` in `renv/settings.json`, G
  2026-10-28): run that check on the cluster.
- Paths: `config.yml` with profiles `default` (local PC) and `cluster`. Select with env var `R_CONFIG_ACTIVE=cluster`.
  Access with `cfg <- get_cfg()` (`R/utils_config.R`).
- **The repository is public: no absolute machine paths or user names in tracked files.** Machine-specific values
  are `"LOCAL"` in `config.yml` and are set in the untracked `config.local.yml` (gitignored; template
  `config.local.yml.example`), which `get_cfg()` merges over `config.yml` (its `default:` section, then the active
  profile). `resolve_path()` aborts on `"LOCAL"` and `"TODO"`. The same rule covers `slurm/`: machine data
  (partition, mail address, R setup, project and log folders) only in the untracked `slurm/local.env` (template
  `slurm/local.env.example`).
- Development and testing happen locally on ONE site (BE-Bra); production loops over all ICOS stations on the cluster
  as a SLURM array job (one task per station). Code must run identically in both places. Workflow: "Cluster runs"
  below.
- Other config keys (spec 09): `oneflux_bif_dir` (`{icos_l2_dir}` placeholder, glob allowed), `pblh_gamma_default`
  (EC-only constant γ), `chunk_target_min`, `sec_per_ffp_halfhour`, `footprint_extra_sites_file`,
  `reference_years_file`, `sites_not_run_file` (stations kept in `sites.csv` but not run, with the reason; spec 09
  amendment 1: IT-SR2, no L2 data; `09_collect.R` lists them as "not run"), `reference_year_exceptions_file`
  (spec 09 amendment 2: stations whose reference year may follow the `coverage` rule when the standard rule finds no
  year; GL-ZaF, G 2026-11-03), `etc_z0_multiplier_file` (spec 08 amendment 2: per-site override of the ETC z0
  multiplier; DE-Tha 4.1, G 2026-11-10). Spec 17: `gamma_ec_end_offset_h`, `gamma_ec_min_n`, `gamma_ec_clear_min`,
  `gamma_ec_rise_min`, `gamma_ec_r2_min`, `gamma_ec_min_days`, `gamma_ec_start_offset_h` (D1 pre-test, default 0) (EC-derived γ, `gamma_ec_options_cfg()`).

## Input data (facts; do not guess beyond these)

- ICOS L2, per station `XX-Yyy`, in `<icos_l2_dir>/XX-Yyy_output_L2I_2026/`:
  - `ICOSETC_XX-Yyy_FLUXES_INTERIM_L2.zip`: H, USTAR, MO_LENGTH, ZL, T_SONIC, WS, WD, V_SIGMA, PBLH (legacy operational output), FETCH_*, FOOTPRINT_*, QC flags
  - **Reference period (G, 2026-10-22): the site-specific time range of the FLUXES file** (first to last row). Stations
    were labelled at different times, so the range differs by site; never hard-code years. FLUXNET and METEO files
    may cover a different range (e.g. FI-Hyy FLUXNET 2018–2026, BE-Bra 2020–2026): rows outside the FLUXES range are
    dropped. Inside it, the forcing takes `TA_F`/`PA_F`/`H_F_MDS` from FLUXNET where FLUXNET covers the row, and
    METEO `TA`/`PA` after the end of FLUXNET (at BE-Bra: from 2026-08-22 23:00 UTC). Comparisons with other sources
    use the overlap with this period (ERA5 starts 2020-01-01). The FLUXES rows start on 1 January (local), but the EC
    values can start months later (BE-Bra 2020-10-26, FI-Hyy 2018-11-06, FI-Lom 2024-11-05, local time): overlaps
    with other sources come from valid values (`comparison_period()`), never from the row range.
  - **BE-Bra FLUXNET (G, 2026-10-26)**: `ICOSETC_BE-Bra_FLUXNET_FLUXMET_HH_2020-2026_v1.3_r1.zip`, a new ONEFlux run
    matching the BIF file. It replaced `..._HH_2020-2025_v1.3_r1.zip` (kept in `data/archive/`, outside `data/raw/`,
    not read by the pipeline): 2026 now comes from FLUXNET, not METEO; 2020–2025 differs only on gap-filled values.
    Pre-replacement outputs in `data/derived/pre_bebra_fluxnet2026/` and `output/pre_bebra_fluxnet2026/`.
  - `ICOSETC_XX-Yyy_FLUXNET_BIF_<years>_v1.3_r1.csv` (ONEFlux BIF, replaces AUXNEE; next to the L2 zips): long format
    (`SITE_ID, GROUP_ID, VARIABLE_GROUP, VARIABLE, DATAVALUE`); u* thresholds of `NEE_VUT_REF` in `GRP_FLUX_REF`, one
    per `REF_YEAR`. Its `PRODUCT_NAME` years must match the HH file (`read_oneflux_bif()` aborts otherwise).
  - **L2 `ZL` is not (EC height − 2/3 hc) / `MO_LENGTH`** (spec 08 step 0; G, 2026-10-26): the implied z − d is
    17–18 m at BE-Bra 2020–2025 (ours 24.1 m) and steps between periods at both sites (probably a constant hc in the
    EddyPro metadata; `docs/local/etc_qc_report.md` item 11). Stability for footprints is always zm/L with
    zm = EC height − 2/3 hc, never L2 `ZL`.
  - `ICOSETC_XX-Yyy_FLUXNET_FLUXMET_HH_<years>_v*.zip`: TA_F, PA_F, H_F_MDS, H_CORR, NIGHT, SW_IN_POT, WS_F, P_F
  - `ICOSETC_XX-Yyy_METEO_INTERIM_L2.zip`: TA, TA_<n> profile (number of levels differs by station, G 2026-10-23:
    detect from the file header, never a fixed list), P, SW_IN
  - Files are zipped CSVs. Read directly from the zip (no permanent unzipping). Use only needed columns.
  - Missing value: `-9999`. Timestamps: `TIMESTAMP_START`, `TIMESTAMP_END` as `YYYYMMDDHHMM`, **local standard time (no DST)**.
    Convert to UTC with the site UTC offset from site metadata. Store both start and end.
  - Units: `TA*` in °C (convert to K); **`T_SONIC` already in K** (verified on BE-Bra, spec 01; rename only);
    `PA_F`, `PA` in kPa (convert to Pa); H in W m-2; USTAR in m s-1; MO_LENGTH in m.
    Readers check the median of each declared-unit column and abort if implausible.
  - `H2O` (FLUXES) is a water vapour mole fraction in mmol mol-1 (median 9.75 at BE-Bra; spec 03).
  - The QC of the FLUXNET files differs from that of the FLUXES file: FLUXNET additionally applies u* filtering, to
    NEE only (G, 2026-10-22); H and LE, and so H_F_MDS used by PBLHmod, are not affected.
  - ETC cleanset (G, 2026-10-22): EddyPro −9999 values in `air_density` / `air_heat_capacity` / `air_temperature`
    are converted to NA before `calc_PBL_height()` is called; the operational `PBLH` was computed from the same
    cleanset that became the published L2.
- **ERA5 (current delivery, C. Trotta, Oct 2026; verified on BE-Bra 2026-10-15).** 0.25° grid. For every variable,
  9 files per station: the cell containing the tower plus its 8 neighbours. All times UTC.
  - Hourly single levels, 2020-01-01 00:00 → 2026-10-07 23:00, one file per variable × cell (all years in one file):
    `XX-Yyy__reanalysis_era5_single_level__<var>__20200101T0000__20261007T2300__north_<n>__south_<s>__east_<e>__west_<w>.csv`
    with `<var>` = `boundary_layer_height`, `cloud_base_height`, `surface_sensible_heat_flux`.
    Local: `data/raw/era5/XX-Yyy/`; cluster path: set in `config.local.yml` (see `config.local.yml.example`).
  - Pressure levels, **6-hourly** (00/06/12/18 UTC), 2020-01-01 00:00 → 2026-10-07 18:00, 13 levels
    (50, 100, 150, 200, 250, 300, 400, 500, 600, 700, 850, 925, 1000 hPa), wide format, one column per level
    (`temperature_<p>hPa` [K], `geopotential_<p>hPa` [m2 s-2]):
    `XX-Yyy__reanalysis_era5_pressure_levels-pl__<temperature|geopotential>__20200101T0000__20261007T1800__north_..._west_<w>.csv`.
    Local: `data/raw/era5_pressure_levels/XX-Yyy/`; cluster path: set in `config.local.yml` (see
    `config.local.yml.example`).
    **No 775 hPa**: in the gamma fit layer 500–3500 m above the site (spec 11 A, `gamma_options()`; G 2026-10-30)
    there are only 2–3 levels (lowland: 925/850/700; 700 hPa lies at ≈ 2800–3200 m agl). At high sites low levels
    are below the ground (CH-Dav, 1637 m: 850 hPa at ≈ −120 m agl; fit uses 700/600 only): never use them.
  - Static fields, one row each (valid time 1979-01-20 12:00): `z` (surface geopotential [m2 s-2]; height = z / 9.80665),
    `lsm` (land–sea mask [0–1]), `sdor` (std of sub-grid orography [m]):
    `XX-Yyy__single-levels__<z|lsm|sdor>__197901201200__197901201200__north_<r>__south_+0__east_<c>__west_+0.csv`.
    Local: `data/raw/era5_single_levels/` (all stations in one folder); cluster: one folder per variable
    (`.../<z|lsm|sdor>/`), path set in `config.local.yml` (see `config.local.yml.example`).
  - **File format**: a `#`-commented metadata header (`# ==== METADATA ... ====` … `# ==== FINE METADATA (dati sotto) ====`),
    then a CSV with header. Time column: `time` (hourly and pressure-level files) or `valid_time_utc` (static files).
    Header keys used by readers: `point_id`, `variable`, `latitude_requested`, `longitude_requested` (tower),
    `latitude_grid`, `longitude_grid` (cell centre), `n_rows`, `first_time`, `last_time`, `levels`. Static files also
    carry `units` and `distance_km`; **hourly and pressure-level files carry no units** (units are stated here).
  - **Neighbour naming differs between file families. Never infer the cell position from the file name: read
    `latitude_grid` / `longitude_grid` from the header.** Hourly and pressure-level files use direction flags
    (`north_+1__south_+0__east_+0__west_+1` = NW cell); static files use signed offsets in `north_` (row) and `east_`
    (column), with `south_+0__west_+0` always (`north_-1__..__east_+1` = SE cell). In both families the tower cell is
    `north_+0__south_+0__east_+0__west_+0`.
  - **Longitudes may be 0-360 in the header** (static files at FR-Bil, FR-Lus, UK-AMo, GL-ZaF: e.g. 359.75 = −0.25 E;
    spec 09 amendment 1, network run 2026-11-02): `find_era5_files()` converts them to −180..180 (`era5_lon_180()`)
    and wraps column offsets across 0°. Never compare raw header longitudes.
  - Variables and conventions:
    - `boundary_layer_height` [m above model surface]: instantaneous at the timestamp. ERA5 diagnostic = lowest level
      where the bulk Richardson number (from the lowest model level, virtual dry static energy, 2 m wind = 0, no
      surface friction term, no parcel excess) reaches 0.25 (`ECMWF2016`, IFS Cy41r2 Part IV, Sect. 3.10.1, Eq. 3.90;
      after Seidel et al. 2012).
    - `surface_sensible_heat_flux`: **hourly accumulation [J m-2] over the hour ending at the timestamp, ECMWF sign
      (positive downward)**, not a mean. Convert at the reader: `H [W m-2, positive upward] = -sshf / 3600`, assigned to
      the interval (timestamp − 1 h, timestamp]. Verified on BE-Bra: the June–July midday maximum of upward H
      (≈ 130 W m-2) falls in the hours ending 11–12 UTC.
    - `cloud_base_height` [m above surface]: NaN when there is no cloud (≈ 13 % of hours at BE-Bra). Not an error.
  - Expected completeness: 59,328 hourly rows and 9,888 pressure-level rows per cell (no gaps at BE-Bra).
  - **Superseded format**: the earlier yearly files
    (`BE-Bra__ERA5__reanalysis-era5-single-levels__boundary_layer_height__2025__lon+0__lat+0.csv`) are no longer the
    source. Spec 04 replaced the reader (`R/read_era5.R`) and `config.yml` (`era5_sl_dir`, `era5_pl_dir`,
    `era5_static_dir`; `{var}` placeholder for the cluster static folders).
- **ACTRIS/Cloudnet (spec 07; checked on all FI-Hyy files 2026-10-22/23).** Licence CC BY 4.0. API
  `https://cloudnet.fmi.fi/api` (`/files?site=&product=&dateFrom=&dateTo=&showLegacy=true`, no paging documented,
  queried one year at a time; `/sites`; `/files` also filters by `instrumentPid=` (full handle URL), and
  `/instrument-pids` maps instrument `uuid` → `pid`, checked 2026-10-29); file metadata: `uuid`, `checksum` (SHA-256), `size`, `downloadUrl`,
  `instrument` (`name`, `pid`), `volatile` (no file PID/version yet), `legacy`. No citation endpoint. Pairs ICOS site ×
  Cloudnet site: `config/measured_sites.csv` (`distance_km` from the API coordinates; optional `z_min_agl_m`; spec 13
  columns `station_code`, `wigos_id`, `provider_alt_m`, `elevation_diff_m`, `distance_class` (checked on read),
  `status` used / inventory / pending / secondary (spec 14), one primary source per site on a `used` row; `borderline` (G 2026-11-06:
  DE-HoH, FR-Lus, class kept), carried into every 07 / 10 comparison table by `tag_measured_pairing()`).
  Files under `cloudnet_dir` (`data/raw/cloudnet/{site}`; cluster `"LOCAL"`), with a provenance table
  `cloudnet_files_provenance_<product>.csv` written by `scripts/07b_cloudnet_download.R`.
  - `epsilon-lidar` (daily NetCDF4, one file per instrument): `epsilon` [m2 s-3] (height × time; missing where the
    signal is too low; no QC/SNR/precipitation field), `height` = gate centre [m **above mean sea level**], `altitude`
    [m a.s.l.] (Hyytiälä 150 m = API value; ICOS 181 m), `time` [hours since the UTC day], `rolling_window_period`
    180 s, `ray_accumulation_time` 6 s; global attributes `file_uuid`, `instrument_pid`, `references` (O'Connor et al.
    2010). Heights above ground = height − file `altitude`; gate top = centre + half the gate (30 m gates at
    Hyytiälä). Hyytiälä HALO 46: profiles every 14.23 s in vertical stares of ≈ 14–15 min every 30 min (≈ 63 profiles
    per half-hour, stare phase drifts between days); lowest valid gate 105 m agl.
  - `classification` (daily, 30 s): `target_classification` (0 clear … 2 drizzle/rain, 3 drizzle/rain + droplets …
    10), `cloud_base_height_amsl`/`_agl` [m], `rain_detected` (0/1), `altitude` [time]; height a.s.l., irregular gates
    (Hyytiälä lowest 102 m agl).
- **SIRTA ReOBS (spec 10; checked 2026-10-29).** `<measured_dir>/Palaiseau_SIRTA/MLH4CK.zip` (FR-Gri, via the PI;
  `measured_dir` in `config.yml`) holds `reobs_sirta_1D_request_2026_08_1_20101214_000000_15y.nc` and four PNGs;
  `read_reobs()` extracts the NetCDF to a temporary directory at read time. SIRTA 1D ReOBS (AERIS, `Chiriaco2018`),
  product 2026.08.1, ReOBS 4.0.0, uuid in the global attributes; licence "Inspired by CC-BY", acknowledgement in the
  global attribute `acknowledgement`. Station 48.718° N, 2.207° E, 156 m (23.37 km from FR-Gri: daytime convective only).
  - Hourly, 2010-12-14 00:00 → 2026-06-30 23:00 (136,272 rows). `time` = minutes since 1970-01-01 (UTC; the units
    carry no time zone), start of the hour; `time_bnds` = [t, t + 60 min). Values float with `NaN` fill, counts int
    with −999 fill; heights m above ground; `cell_methods` time: mean.
  - `mlh_chm15k` (+ `_std`, `_nb` ≤ 60): Lufft CHM15k, STRATfinder (`Kotthaus2020`), 2015-03-26 →; overlap of a few
    hundred metres (file comment), so it does not resolve shallow layers. ReOBS itself leaves the value `NaN` on 2,197
    hours with nb 1–29.
  - `mlh_cl31` (+ `_std`, `_nb` ∈ {2, 3, 4}): Vaisala CL31, CABAM v2019.3 (`Kotthaus2018`, `Kotthaus2020`), 2010-12 →.
  - `ablh_chm15k` = aerosol-layer top (residual layer at night): not a mixing height, kept only as `x_ablh_m`.
  - Standard sources `sirta_mlh_chm15k` (primary) and `sirta_mlh_cl31` (`scripts/10a_sirta_reobs.R`): hourly
    `interval_mean`, `method_class = aerosol`; qc 0 if nb ≥ 75 % of nominal (60 / 4), 1 if ≥ 50 %, else `pblh_m` NA.
- **MeteoSwiss STRATfinder, Davos (spec 11 C; checked 2026-10-30).**
  `<measured_dir>/MeteoSwiss_STRATfinder_MLH_ABLH_DAV_20210701_20261027.nc` (CH-Dav, via the PI; three PNGs not
  used). CF-1.8, product 1.0 (2026-10-29); licence **CC BY-NC 4.0**; acknowledgement attribute: cite MeteoSwiss as data
  provider and `Kotthaus2020`. Lufft CHM15k Nimbus, station DAV 46.81297 N, 9.84355 E, **1590 m** (CH-Dav tower 0.977
  km away, 1637 m: 47 m offset; heights used as is, G 2026-10-30).
  - `time` seconds since 1970-01-01 UTC, first profile 2021-07-01 08:20, last 2026-10-27 23:59 (2,731,834 profiles);
    steps 59–61 s (median 60, only 31 % exactly 60, second offsets drift): aggregate by **distinct minutes**. 37
    gaps > 1 h (longest 11.9 d, 2023-04/05).
  - `mlh`, `ablh` m above ground at the ceilometer (sensor at ground), `NaN` fill; `mlh_asl` = + 1590 m.
    `quality_level_mlh` 0 good (79 %), 1 suspect, 2 bad, 9 missing: **use 0 only** (provider). `qc_flag_mlh` bits:
    4 maintenance / window contamination (2025-06-14 → 11-27 and shorter spells 2023-07, 2023-11/12, 2024-01,
    2024-06/07, 2026-01, 2026-02; makes quality 1), 8 at lowest detectable height ≤ 30 m (informational), 16 at the
    4000 m search ceiling. `homogeneous_segment` 0/1/2 (optical unit 2022-06-27, firmware 2023-03-29). Night MLH on
    a floor (median 262 m all seasons; night search 0–700 m): not a stable-layer depth.
  - Standard source `meteoswiss_stratfinder_mlh` (`scripts/11b_meteoswiss_mlh.R`): half-hourly median of the
    quality-0 values, `n_samples` = distinct minutes, qc 0 if ≥ 75 % of 30 min, 1 if ≥ 50 %, else NA; `x_ablh_m`,
    `x_share_lowest`, `x_segment`. Primary comparison set: daytime window, PBLHmod convective (G 2026-10-30).
- **MeteoSwiss E-PROFILE files (spec 13; checked 2026-11-06).** `<measured_dir>` folders DE-RuS (Jülich JUE,
  STRATfinder CHM15k), DE-HoH (Magdeburg MAG, STRATfinder), FI-Lom (Kenttärova KEN, CABAM CL31), FR-Fon (Melun MEL,
  CABAM), FR-Lus (Poitiers POI, CABAM); `_shared/meteoswiss_eprofile_2026-11-05/` (README, `qc_events_stratfinder.csv`,
  `qc_summary.json`). Product 1.0 (2026-11-05), Davos layout. **Licence to be confirmed: internal use only; contact the
  provider before sharing any result from them** (MeteoSwiss condition, 2026-11-06). Owners in the attribute
  `data_owner` (Univ. Cologne, DWD, FMI, Météo-France); processor MeteoSwiss (sidecar fields `data_owner`, `processor`).
  - STRATfinder files: as Davos, plus bit 8192 `no_temperature_overlap_model` (informational; JUE 2021-03 → 2026-01)
    and no maintenance log (bit 4 = window transmission < 60 %, daily median; days listed in `instrument_events` and
    `qc_events_stratfinder.csv`). JUE no data 2025-11-19 → 2026-06-17.
  - CABAM files: 15-min steps, `time` = interval centre, `time_bnds` = [start, end) on the quarter hour (checked by the
    reader); heights tilt-corrected, agl; no ABLH (`dlh` kept as `x_dlh_m`, `alh` not read); bit 2 dirty window (value
    removed), 16384 incomplete interval (quality 1). Standard source `meteoswiss_cabam_mlh`: mean of the quality-0 steps
    of the half-hour, qc 0 both, 1 one, else NA. KEN: no polar night, record ends 2024-05-16: **no overlap with the
    FI-Lom EC record (labelling date 2024-11-05); KEN row `inventory`, no primary source at FI-Lom (G 2026-11-12)**.
  - Every qc bit must be in `meteoswiss_qc_bits()`: a new bit aborts the reader (review it first).
- **Secondary measured sources (spec 14; G 2026-11-11)**: manufacturer algorithms, `status = secondary` in
  `config/measured_sites.csv`: shown and tabulated, never a primary source, never pooled with the E-PROFILE sites;
  internal use only. Diagnostics `scripts/14c_secondary_diagnostics.R` (outputs under `tables/internal/14_*`,
  `figures/internal/14_*`).
  - **DE-Tha SkyVUE PRO (TU Dresden)**: 113 m from the tower at 275°, base 0.5 m, profiles from 2025-02-06, MLH from
    2025-06-25; UTC, stamp = end of the ~8.6 s record. Daily `E1227_<ddmmyy>_Midnight.{csv,txt}` (`.nc` empty,
    ignored): CSV with decimal commas and `/////` (time, layers, confidences; **never parse its profile field**, a
    zero gate makes it ambiguous); TXT = message 006, 7 lines per record, no time, paired by order. Field meanings,
    profile decode (20-bit two's complement × 1e-8 m-1 sr-1) and CRC-16 (0x1021, init / xorout 0xFFFF, after SOH
    through ETX): `CampbellSkyVUEPRO2026` Sect. 6.3.6, 2.1.3, 6.2; quality 1–3, 3 = highest confidence (Sect. 2.1.4).
    `read_skyvue_day()` checks counts, layers, confidences, cloud base, profile vs CSV and CRC. Before the MLH option
    (until about 2025-06-24) the CSV has 7 columns (time, cloud bases 1-4, vertical visibility, highest signal): layout
    detected from the header, cloud base and VV checked, no MLH, no profile check; a day with only a CSV or only a TXT
    (2025-06-25) is skipped and listed (fix-14c item 9); a day with different CSV / TXT record counts (June 2025, around the MLH
    option) is skipped too, `skip_reason` "record count mismatch", no alignment (fix-14a item 10). Close-out (G 2026-11-19, spec 14 amendment
    2): message 004 days (2025-02-07 → 03-11, no MLH line) read with layers NA, `mlh_note` "no MLH option"; a
    TXT fragments (truncated last or incomplete mid-file message) dropped, the CSV row of each found by matching when the
    CSV has one more row (amendment 3, G 2026-11-20); up to 5 records and 0.1 % of a day failing a pairing check
    dropped and logged, above that the day fails; a CSV without a header read with the
    header of the day's message type; each logged in the day table. Standard source
    `tud_skyvue_mlh` (`scripts/14a_skyvue_mlh.R`): half-hourly medians of layers 1–3 as `x_layer<k>_*`, `pblh_m`
    `NA`. **Built-in MLH set to `inventory` (G 2026-11-12)**: no daytime growth in any layer (July 2026), confidence 1
    almost always; reader, standard source and profile decoder kept, the raw profiles are the DE-Tha asset for a
    later retrieval.
  - **CZ-Lnz BL-View L3 (CzechGlobe CL61)**: versions detected from the variables (`blview_version()`): 3.1.1
    (`time`, `Mean_Layer_Height`, `Mean_Layer_QualityIndex`), 3.1.2 (+ `location_utc_offset`,
    `Mean_Layer_Calculation_Time`), 3.2.2 (`time_aerosol`, `mean_mixing_layer_height`, `mean_mixing_layer_quality`,
    fill −999; full files also `time_zone` = 2). Hourly value repeated on ~1-min profiles, changing at hh:00:xx: one
    row per hour, profiles hh:00–hh:59 = the hour ending at hh:00; a changing value gives `NA` and
    `x_consistent = FALSE`. Quality meaning not documented (indicative 3 = best, `Muenkel2012`). Stored time read as
    UTC (`time_offset_h` explicit). Lag test (cluster, G 2026-11-12): +1 h for 3.1.1 / 3.1.2 in every season, 3.2.2
    +2 h (DJF) / +3 h (other seasons); the +1 h is in the stamps, not in the matching (spec 14 amendment 1);
    with 3.2.2 re-read as Europe/Prague local time (14c `--blview-322-tz`), 3.2.2 at +1 h like 3.1.x (SON +3 h, 68
    days, flat). **Time correction in the standard file by default (G 2026-11-12, fix-14a item 11)**: 3.2.2
    Europe/Prague local time (summer time) → UTC, then all versions −1 h (empirical alignment, mechanism unknown);
    `x_time_shift_h` per row, evidence and DST hours in the sidecar; expected lag after the rerun 0 h (a check, not a
    target). **Main set quality ≥ 2 (G 2026-11-12, fix-15)**: column `quality_min` of `measured_sites.csv`; `all`
    and `q3` only as sensitivity rows wherever CZ-Lnz appears; the standard file keeps every class. Standard source
    `vaisala_blview_mlh`
    (`scripts/14b_blview_mlh.R`): hourly, all quality kept (`x_quality`), overlaps across files (after the time
    correction): newest version kept.
- **Standard-file column types (spec 14)**: `read_standard_pblh()` never guesses: documented non-numeric `x_` columns
  in `standard_x_col_types()` (add a row there and in `docs/specs/standard_format.md` for a new one); every other `x_`
  column is double when all values parse, else character.
- Site metadata: `config/sites.csv` (lat, lon, altitude, UTC offset, zm, canopy height, d, z0...).
  Missing values allowed; functions must fail with an informative error only when a *required* value is missing.
  Time-varying zm / canopy height: `config/sites_timevarying.csv` (derived from `config/sites_H_EC_canopy_formBIF.csv`).
- **Exclusions**: `config/exclusion_periods.csv` lists periods that must be removed for a site (e.g. SE-Nor clearcut).
  Every pipeline step must apply them and report how many records were excluded. Never skip this silently.
  Periods of one measured source only (the ICOS records stay): `config/measured_exclusions.csv` (spec 13, G
  2026-11-06; `site_id, source_id, date_start, date_end, reason`, UTC dates, end inclusive), applied and counted by the
  measured standard-file builders (`apply_measured_exclusions()`); FR-Fon Melun dirty-window months, FR-Lus 2021-02 → 10.

## PBLHmod variants and γ (spec 11; G 2026-10-30)

- **PBLHmod** (`pblhmod_default`, case `default`): the code default, EC data only, constant γ (`gamma_source =
  "constant"`, γ = `pblh_gamma_default` in `config.yml` = 0.01 K m-1, kept by spec 09 decision 3b (G 2026-11-11;
  named "PBLHmod (literature γ)"); scripts build options with `pblh_options_cfg(cfg, ...)`, every case except the reference γ values). Never
  make the default depend on external data.
- **PBLHmod-clim** (`pblhmod_clim`, case `clim`): `gamma_source = "era5_clim"`, site × month ERA5 γ climatology from
  `scripts/11a_gamma_era5.R` (`<derived_dir>/gamma/`); a month without a value uses the constant (flagged in
  `gamma_source_used = "constant_fallback"`). Written by scripts 02/04 at every site.
- **PBLHmod-γEC** (`pblhmod_gamma_ec`, case `gamma_ec`; spec 17, spec 02 amendment 15, G 2026-11-25; decision D1
  rejected 2026-11-26 after the start-offset pre-test, no cluster run, `docs/STATUS.md`): `gamma_source = "ec_clim"`, site × month climatology of γ fitted from the station's own H and tower θ
  (`scripts/17a_gamma_ec.R`, `R/gamma_ec.R`, `<derived_dir>/gamma_ec/`; Method A = B&G integration as
  `run_pblh_model()`, Method B = closed-form encroachment; no ERA5; parameters `gamma_ec_*` in `config.yml`);
  `gamma_ec_daily` (`ec_daily`, tables only); constant grid `gamma_g002` … `gamma_g012` (spec 17 B) only when named in
  `--cases`. Order: step 02 → `17a` → step 02 (02 skips the γEC cases while the tables are missing; 17a rewrites its
  tables only when their content changes). Step 04: standard file and pair `9_pblhmod_gamma_ec_vs_era5_center`.
  Evaluation: `11_gamma_evaluation.R --prefix=17` (parts A, B), `17b_gamma_ec_collect.R` (C, D, E). The γ fitted with
  the model's H also absorbs an H bias (no correction, G 2026-11-12). Since D1 (G 2026-11-26): step 02 runs
  `gamma_ec`, `gamma_ec_daily` only when named in `--cases`; supplement network run = 17a (offsets 0 and +2 h, the
  latter in `<derived_dir>/gamma_ec_off2h/`, `gamma_ec_dir_name()`) + `17b --parts=C,D [--offset-h=2]`, scripts
  called directly (no `run_site.R`), height table `17_gamma_ratio_vs_height`.
- **Reference γ values** (supplement only): `pblhmod_gamma001` (0.01, Batchvarova & Gryning 1991 as cited by Kljun
  et al. 2015; equal to the default, keep both names) and `pblhmod_gamma0025` (0.0025, legacy ETC code).
- **Side-result constants** (spec 09 amendment 3, G 2026-11-04; step 02 only, **no footprints**, no standard files):
  `gamma_med` = one constant for all stations, median of the site medians of the daily ERA5 γ (pooled median kept
  for reference; `<derived_dir>/gamma/network_gamma.csv`, written by `09_collect.R` once every site has its 11a
  table; step 02 skips the case while it is missing); `gamma_site` = the site's median daily ERA5 γ. Step 04 pairs 7 and 8 vs ERA5;
  supplementary figure `09_network_logratio_supp`. Paper: recommended constant and/or γ tables as a side result.
- **Evaluation for decision 3b** (spec 11 amendment 1, G 2026-11-11; evidence only): `scripts/11_gamma_evaluation.R`
  (one cluster job) at BE-Bra (ERA5 only) and the sites of `config/measured_run_sites.txt`, reference = the site's
  primary source (`measured_reference()`), cases `default`, `clim`, `gamma_med`, `gamma_site`, `gamma0025`;
  `11_gamma_decision.csv` (one row per site), `11_gamma_cases_season.csv`, figure `11_gamma_decision`. `low_n` =
  fewer than 10 days in the bootstrap (no earlier minimum; flagged). **Decided (G 2026-11-11)**: default stays 0.01
  (no rerun); PBLHmod-clim = realistic-γ variant in the main figures; `gamma_med` = 0.004572 K m-1 = recommended
  operational EC-only value (paper and ETC), side result (cluster job 18120; spec 09 Part B 3b).
- **Figures**: main figures show PBLHmod, PBLHmod-clim, ERA5 and the measurement; reference γ values in
  supplementary figures with the same layout, labelled "reference γ values"; other γ cases in tables only.

## Footprints (phase 5, spec 08)

- **FFP code**: Kljun's `calc_footprint_FFP.R` (v1.3) and `calc_footprint_FFP_climatology.R` (v1.31), © N. Kljun,
  in `ffp_code_dir` (`config.yml`; default `legacy`, cluster `"LOCAL"`). Local only and gitignored: source it with
  `load_ffp_code()` into a dedicated environment; never copy, modify, commit or publish it; cite `Kljun2015`.
  Acceptance check: `git grep -n "calc_footprint_FFP <-" -- ':!docs' ':!CLAUDE.md'` returns nothing. All calls pass umean only
  (z0 = NaN; deviation from ETC, which passes both). Known code issues: `docs/local/ffp_code_notes.md`.
- **Heights**: d = 2/3 hc, z0 = 0.15 hc, zm = EC height − d (ETC convention). **Stability always from zm/L with this
  zm** and L2 `MO_LENGTH`, never from L2 `ZL` (see Input data).
- **Validity sets** (`footprint_validity()`; thresholds in `docs/project_plan.md`, phase 5): `kljun` (Kljun et al.
  2015, Eq. 27), `kljun_norsl` (Eq. 27 without 20 z0 < zm), `etc` (ETC operational), `none`; each also includes the
  FFP code's own checks and zm < h. `kljun` keeps no row at forest sites (BE-Bra, FI-Hyy): a result, not a bug.
  ETC multiplier m (`etc` roughness test zm ≥ m z0): the loop of `etc_z0_multiplier()` once per site, unless the site
  has a row in `config/etc_z0_multiplier.csv` (spec 08 amendment 2: DE-Tha 4.1, loop 4.6); 08a reports `m_loop`,
  `m_used`, `m_source`; the 08a hash includes only the site's own row (`site_config_row()`).
- **Subsets** (`footprint_subsets()`): `valid`; `valid_qc` (FLUXES `NEE_DATA_FLAG == 0`); `valid_qc_used` (and FLUXNET
  `NEE_VUT_REF_QC == 0`: removes the u*-filtered rows, ONEFlux VUT thresholds from the BIF file, and the other FLUXNET
  NEE removals; **if `NEE_VUT_REF_QC` is entirely missing at a site, `NEE_CUT_REF_QC == 0` instead**, `nee_ref_qc()`,
  spec 09 amendment 2, G 2026-11-03: GL-ZaF; source per site `nee_qc_source` = VUT / CUT / none in `08_nee_qc_<site>.csv`
  and `09_network_nee_qc.csv`, CUT sites flagged `nee_qc_cut`); `valid_qc_h` (valid and H measured and QC-good:
  `H_F_MDS_QC == 0`, or L2 `H` present where FLUXNET has no QC value; keeps the stable nights that the NEE u* filter
  removes).
- **Target-area mask** (G 2026-11-05): from every layer of `<site>_TA.kml`, polygons only, union
  (`target_area_mask()`); never only the first layer or an attribute column (KML layers differ between GDAL builds:
  CZ-Lnz nested folders, IT-Cp2 label point). Cached per site, written atomically; rebuild with
  `scripts/08t_target_area_masks.R`.
- **Target-area fraction** = integral of the footprint over the ICOS target area relative to the full footprint (the
  FFP function integrates to 1 over the plane); `f_domain` = part inside the ±1000 m domain.
- **Cases (spec 09 A5)**: `pblhmod`, `pblhmod_clim`, `era5` at every site; at the extra sites
  (`config/footprint_extra_sites.txt`) also `era5_bilinear`, `pblhmod_x0.8` / `x1.2`, `pblhmod_gamma001`,
  `pblhmod_gamma0025` and `oper` (supplement); elsewhere `oper` only with `--with-oper` (internal). `measured` = the
  site's primary source (`primary_source_id` in `config/measured_sites.csv`): aerosol sources only on their comparable
  set (daytime window, PBLHmod convective), Cloudnet exact values plus `bound`.
- **Storage (spec 09 A5, `c5`)**: summed fields as 5 m × 5 m block sums (`ffp_block_sums()`, tower cell at a block
  centre), float32; climatologies (monthly, half-months joined, annual) all from the block sums (sum, upsample,
  smooth, normalise); per-half-hour metrics at 1 m; 80 % regions packed as bitmasks. Old spec-08 chunks stay readable.

## Footprint uncertainty (phase 5b, spec 16; G 2026-11-17)

- Six sites (`config/footprint_mc_sites.txt`: FR-Gri, FR-Fon, FI-Hyy, BE-Bra, CH-Dav, IT-Ren), reference year, rows
  valid under `etc` for pblhmod, pblhmod_clim and era5 (`common_pe`), subset `valid`; strata zm/L class × day/night,
  170 rows each, seed per site (`mc_site_seed()`); stratum weights for every site / network statistic.
- `scripts/16a_mc_sample.R` (sample, design-B deviates, `h_empirical` σ_ln from the aerosol sources, chunk list;
  no FFP), `16b_mc_run.R` (chunks site × design × part, restartable by hash; `slurm_submit.R --what=mc`,
  `slurm/footprint_mc.sbatch`), `16c_mc_collect.R` (tables `16_*`, figures `16_input_ranking*`, `16s_*`).
- FFP through the 08b computation (`ffp_halfhour_run()`, shared with `ffp_chunk_block()`; `ffp_ci_paper()` for x_r):
  the base run must equal the spec-15 value (0.01 pp). Inputs perturbed relative to L2 (σv 15 %, u* 10 %, L 20 % via
  1/L, umean 5 %, hc 10 % truncated ±3σ, z0 factor 50 %, WD 7.5°, h 30 % or `h_empirical`); lognormal factors with
  median 1 and that CV (σ_ln = sqrt(ln(1 + CV²))). Validity recomputed per run under `etc` (08a ETC multiplier
  kept); invalid runs are not computed and are counted as validity flips. Amendment 1 (G 2026-11-18): hc and z0 also
  run in A with the e_rsl test off (validity `rsl_off`, other conditions kept); `16_input_ranking` takes hc and z0
  from `rsl_off`; the share of rsl-flipped runs is shown per site in `16s_validity_flips` and named in the ranking
  caption (a flip never reads as a zero effect; close-out G 2026-11-19: no network median).
- With umean (z0 = NaN), x_r depends on zm, h, umean and u* only; L acts on the 2D field only through the sign of zm/L
  (σy scale constant), so σv, L and WD change x80 only through validity.

## PBLH source and EC fluxes (spec 18; G 2026-11-27)

- `scripts/18a_pblh_ec_site.R` (per site, restartable; `--site-index=N` for the SLURM array) writes
  `18_<part>_<site>.csv`; `scripts/18b_pblh_ec_collect.R` (`--from-tables=DIR`, `--label=`) binds them into `18_*`
  network tables and figures. Called directly, never through `run_site.R`. Code `R/pblh_ec_fluxes.R`,
  `R/pblh_ec_collect.R`; methods `docs/methods_pblh_ec_fluxes.md`; runbook `docs/local/cluster_commands_spec18.md`.
- Rows: whole L2 record from the labelling date, exclusions removed; ERA5 is the main h (PBLHmod's night h is computed
  from u* and L: circular, stated in every caption); surface layer = zm/h > 0.1; u*-filtered = FLUXNET USTAR below
  the ONEFlux VUT threshold of the local year (`NEE_VUT_REF_QC > 0` reported alongside); storage only from profile SC
  (`SC_FLAG` 0; flag 1 = `SC_1P` single point; checked 2026-11-27); measured h at night only from Cloudnet (aerosol
  MLH sits on a night floor), all primary sources in the daytime Panofsky test. References `Panofsky1977`,
  `Hicks1978`, `Panofsky1978` in `docs/references/pblh_literature_2026-10.bib` (checked against the PDFs 2026-12-04).
- **Amendment 1** (2026-12-04; `R/pblh_ec_panofsky.R`, `R/pblh_ec_amend1.R`; runbook
  `docs/local/cluster_commands_spec18a1.md`; outputs in a new folder via 18a `--out`, 18b `--out`): Panofsky test in
  dimensional form σv³ = a u*³ + b w*³ (no u* on both sides; b = 0.5 k), ranked on the improvement over a permutation
  null (h shuffled within year-month × UTC-hour blocks), measured MLH as hourly mean; storage share = Σ SC / Σ NEE with
  a night-block interval (u*-passed and all night rows); NEE vs FC residual on the same rows; residual origin and
  fixed-zm check (FR-Hes). The first-run tables are recomputed unchanged.

## Paper figures (spec 20; G 2026-12-03)

- `scripts/20_paper_figures.R --from-tables=DIR1,DIR2,... [--figures=DIR] [--only=F1,...]` draws the paper figures
  (F1–F9, FS3_1–FS11_5, Table S4.1) as PNG into `<output_dir>/figures/paper/` from frozen and collected tables only
  (folders searched in order); writes `20_paper_figures_sources.csv` and `20_paper_figures_notes.csv` (fallbacks).
  Code `R/paper_figures.R`, `R/paper_figures_supp.R`, `R/paper_drivers.R`; rules in `R/plot_utils.R` (`theme_paper()`,
  `igbp_colours()`, `pair_colours()`, `paper_site_labels()`, `notch_ci()`): no title / caption in images, panel letters,
  station ids coloured by IGBP, "PBLH" never "h", pair ERA5 − PBLHmod-clim is the main pair. GAM dropped (phase 4):
  drivers figure FS5_1.
- Light cluster-side tables (`docs/local/cluster_commands_spec20.md`): `scripts/20b_driver_bins.R` (FS5_1),
  `scripts/20c_mc_rows.R` (F4 reference ERA5 − PBLHmod-clim, FS4_4; needs the 16a draws),
  `scripts/11_gamma_evaluation.R SITES --prefix=20 --growth-only` (unpaired `20_growth_display_<site>`, F8 / FS6_1),
  `scripts/19a_site_descriptors.R --rows-out=FILE` (night rows with `ta_diff_clim_pp`, F5 b). Called directly.

## Cluster runs (spec 09)

- **Per site**: `scripts/run_site.R SITE --steps=01,11a,02,04,08a [--force] [--with-oper]` runs each step in a fresh R
  process (`R/run_status.R`); logs in `<output_dir>/logs/<site>/`, status JSON per site × step in
  `<derived_dir>/run_status/`. A step whose last status is "ok" with the same inputs hash (step script, all `R/`
  files, configuration, the site's raw inputs, arguments, upstream hashes) is skipped unless `--force`; any code
  change in `R/` therefore reruns every step. The first failing step stops the site. Step `17a` (spec 17, upstream
  02; not in the default list): `--steps=02,17a,02,04` runs both passes; step 02 also hashes the site's γEC tables.
- **Measured steps (spec 09 amendment 2, spec 13)**: at the sites with a primary measured source
  (`config/measured_run_sites.txt`: FI-Hyy, FR-Gri, CH-Dav, DE-RuS, DE-HoH, FR-Fon, FR-Lus; FI-Lom removed G
  2026-11-12, no overlap; the secondary sources run with scripts 14a / 14b / 14c, not here),
  `--steps=meas_std,meas_cmp` (`scripts/09m_measured.R`; scripts per provider from `measured_site_scripts()`: standard
  files 07c / 10a / 11b, comparison 07 + 10 / 10 / 10; CH-Dav also in `11_gamma_evaluation.R`), then `08a` again (it hashes the measured standard files, so `n_measured` enters the
  reference-year proposal). Cloudnet files are downloaded first with `07b` (size report, `--confirm`, re-check).
- **SLURM**: `scripts/slurm_submit.R --what=sites|chunks [--dry-run]` renders `slurm/sites_array.sbatch` (one task per
  row of `config/run_sites.txt`) or `slurm/footprint_chunks.sbatch` (one task per chunk) with `slurm/local.env`.
  MaxArraySize on the cluster is 1001: a chunk list longer than `SLURM_MAX_ARRAY_TASKS` (default 1000) is submitted as
  several independent arrays (row offset per array). Example default: 2 CPUs per chunk (`CHUNK_CPUS_PER_TASK`).
- **Order (two passes, spec 09 amendment 3)**: `gamma_med` needs the 11a results of every site: site array
  `--steps=01,11a`, then `09_collect.R --gamma-only`, then the site arrays with the default (and measured) steps.
- **Footprints**: after step 08a and G's approval of the reference years (`scripts/09_collect.R` writes the proposal
  `output/tables/08_reference_years.csv`; rule: ≥ 9 months, a measured-overlap year preferred if its usable
  half-hours are ≥ 80 % of the best year's, else the most usable (2 %, most recent), spec 09 amendment 3; the
  approved list is committed as `config/reference_years.csv`, approved G 2026-11-04 for the 39 run sites),
  `scripts/08c_make_chunks.R` writes `<derived_dir>/footprint/chunk_list.csv` (site × case × month, half-months above
  `chunk_target_min`); each array task runs `08b --chunk-list --chunk-row` with the job's CPUs as workers (result
  independent of the worker count); then step `08` (`run_site.R SITE --steps=08`, reference year) and `09_collect.R`.
  After a change of inputs (e.g. a new measured case, spec 13), `08c --pending` (no sites) also writes
  `chunk_list_pending.csv`: only the new chunks and those whose hash (`footprint_task_hash()`, as 08b) changed; adding
  `measured` changes the `pblhmod`, `pblhmod_clim`, `era5` chunks of the months with measured values (`common_pme`).
- **Collection**: `scripts/09_collect.R` reads only the per-site tables (`01_inputs_`, `02_cases_`, `02_regimes_`,
  `11a_gamma_summary_`, `04_metrics_`, `08_coverage_`, `08_year_counts_`, `08_nee_qc_`) and writes `09_network_*.csv`;
  exceptions: `09_network_record_start.csv` (ICOS labelling date = first valid `pblhmod_default` value, G
  2026-11-12; `network_record_start()` reads the time and value columns of the step-04 standard files) and the
  spec-15 network footprint summary (`09_network_fp_*.csv`, `#` header; `fp_site_rows()` reads the footprint input
  tables and the hh chunks of the reference years; `--no-footprint` skips it). Spec 15 conventions: pairs era5 −
  pblhmod, pblhmod_clim − pblhmod, era5 − pblhmod_clim (first minus second); row set `common_pe` = valid with an FFP
  result in all three cases; main set `etc`, subset `valid_qc_used`; regime = zm/L class × day/night; exceptions >
  5 pp (reporting choice) in cells of ≥ 50 rows (smaller cells listed as `below_min_n`, not flagged; G 2026-11-19;
  figures redrawn from the tables with `scripts/09r_fp_figures.R`); ICOS labelling rule (ETC, G 2026-11-12): share of the `valid_qc` half-hours with TA ≥ 70 %,
  met if ≥ 70 %. γ supplement `09s_gamma_site.csv`, `09s_gamma_network.csv` (site bootstrap, seed 20261112).
  Network figure (G 2026-11-03): PBLHmod median ln(PBLHmod / ERA5) as filled dots with a p25–p75 bar
  (`p25_log_ratio`, `p75_log_ratio` of `pblh_metrics()`), PBLHmod-clim as open circles drawn on top, no bar.
  Supplementary version `09_network_logratio_supp` (amendment 3): also `gamma_med` (filled triangles) and
  `gamma_site` (open triangles); also writes `09_network_gamma_site.csv` and the network γ file.

## Code organisation

```
R/            functions only (no top-level code). One topic per file: read_icos.R, read_era5.R, pblh_model.R, ...
scripts/      thin entry points, numbered (01_..., 02_...); run_site.R, slurm_submit.R (spec 09)
_targets.R    pipeline (targets package) once phase 0 is done
tests/testthat/  unit tests
config/       sites.csv, other small metadata; run_sites.txt, footprint_extra_sites.txt, reference_years.csv
config.yml    path profiles
slurm/        SLURM templates (tracked) and local.env (untracked, machine data)
docs/         plan, specs, references
paper/        Quarto manuscript (later)
data/         raw/, standard/, derived/ (gitignored)
output/       figures/, tables/ (gitignored)
```

## Style

- Tidyverse style, snake_case, explicit `pkg::fun()` for non-base functions (no `library()` in R/).
- Data handling: `dplyr`/`tidyr`/`readr`/`lubridate`; `data.table` allowed where speed matters (large I/O).
- Time: `POSIXct` with `tz = "UTC"` everywhere internally.
- Vectorised code; avoid growing vectors in loops. Sequential integration (B&G) may loop, but preallocate.
- Functions are pure: inputs in, data frame out. Plotting and file writing live in separate functions.
- Every exported function has roxygen docs: purpose, params with units, return value with units, references.
- Plots: `ggplot2`, publication style, saved via `save_figure()` to `output/figures/`: png by default; pdf only for paper figures (`formats = c("png", "pdf")`). Never `windows()`.
- **Figure style (G 2026-10-30)**: every figure takes colours, labels, order and line types only from
  `pblh_sources_style` (`R/plot_utils.R`; groups: sources, footprint cases, regimes, subsets, qc classes, legacy
  variants, figure elements; read with `style_of()` / `style_ids()`) and its theme only from `theme_pblh()`. Never
  hard-code a colour or another theme (a test checks it); add a row to the table instead. Colours are placeholders
  until G sets the final theme.

## Testing

- `testthat` in `tests/testthat/`. Run with `testthat::test_dir("tests/testthat")`.
- For physics: known-value tests (hand-computed cases), limit tests (e.g. neutral limit of the stable formula),
  unit tests for conversions, and plausibility checks (PBLH > 0, finite).
- Readers: test on a small fixture file in `tests/testthat/fixtures/` (a few rows, no real data volume).
- Run the tests before declaring a task done, and report results.

## Git

- Small, focused commits with clear messages (`feat:`, `fix:`, `test:`, `docs:`, `refactor:`).
- One branch per spec (`spec-01-readers`), merge to `main` when tests pass.
- Before committing, check `git status` for data, zip, credentials: they must never be staged.
  Only exception: the tiny **synthetic** test fixtures in `tests/testthat/fixtures/` (zips included),
  rebuilt by `tests/testthat/fixtures/make_fixtures.R`. Never put real data there.

## When you finish a task

Summarise: what was implemented, files touched, tests run and results, assumptions made,
open questions/flags for the scientist. Update `docs/project_plan.md` "Open points" if relevant.
Any spec that adds or changes an output table (name, columns, grain), a figure or a stored footprint group also
updates `docs/figure_inventory.md` in the same branch.
