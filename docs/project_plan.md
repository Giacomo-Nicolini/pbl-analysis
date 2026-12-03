# Project plan: PBL height from EC data and its impact on footprint estimates

Status: agreed design, v0.1 (2026-10-08). Living document: update as decisions change.

## Research questions

1. How well can the PBL height be estimated from eddy-covariance data (PBLHmod) at ICOS stations?
2. How do PBLHmod and ERA5 BLH compare with measured PBLH, and with each other?
3. In which conditions, and why, do the estimates disagree?
4. What is the impact of PBLH errors on FFP (Kljun et al. 2015) footprint estimates, per half-hour and as climatologies?
5. Practical outcome: a recommendation on which PBLH source to use, and when.

## Scope

- Sites: ICOS ecosystem stations only, for now. Network run (spec 09): 39 of the 40 stations of `config/sites.csv`;
  IT-SR2 is not run (no data in the L2I 2026 release, station work in progress; G 2026-11-03): its metadata stay in
  `config/sites.csv`, the reason in `config/sites_not_run.csv` (spec 09 amendment 1).
- Language: R (a Python port is possible later; keep the logic language-agnostic and well documented).
- Execution: developed locally (Windows, VS Code), run on the Unitus cluster.
- Sources compared (G, 2026-10-23): the evaluation (phases 3–4) compares **PBLHmod, ERA5 and measured PBLH only**.
  The operational ICOS PBLH (`icos_oper`) is used only in the phase-1 regression (operational vs PBLHmod v2,
  spec 03); it is not part of the three-way comparison, its figures or its tables. The FI-Hyy spec-07 results that
  include it are kept as a reference test.
- ERA5 in figures (G, 2026-10-23): tower cell only (`era5_blh_center`). The bilinear values (`era5_blh_bilinear`)
  appear in the numerical results (tables) only; at FI-Hyy the two differ very little (convective pair vs measured:
  bias +111 vs +113 m, median log ratio +0.32 both), which is itself a result to report.

## Phases

| Phase | Content | Output |
|---|---|---|
| 0 | Site metadata; standard PBLH format spec; readers for ICOS L2 (FLUXES, FLUXNET, METEO) and ERA5 | `R/read_*.R`, `docs/specs/standard_format.md` |
| 1 | PBLHmod v2 (Kljun App. B + B&G slab), with options and unit tests; regression vs legacy (PBLH column in L2 FLUXES) | `R/pblh_*.R`, `tests/` |
| 2 | Standardizers for reference data (ERA5, measured, PBLHmod) into standard files | `data/standard/` |
| 3 | Evaluation: PBLHmod vs ERA5 at all sites; three-way comparison where measurements exist; triple collocation | stats, figures |
| 4 | Error attribution: conditions and causes of disagreement | binned statistics, figure FS5_1 (GAM dropped, spec 20) |
| 5 | Footprint error propagation: 5a deterministic swap of the PBLH source (spec 08); 5b Monte Carlo (half-hourly and climatologies) | sensitivity results |
| 6 | Paper (Quarto) and data/code release (Zenodo) | `paper/` |

**Data release (phase 6; G, 2026-10-29):** measured PBLH data are never released, not even derived from them as
standard files (Cloudnet, SIRTA ReOBS, MeteoSwiss STRATfinder, PI data). The release contains code, PBLHmod outputs
and results; for each measured source it cites the DOIs / references and the acknowledgement text, case by case
(licences differ: e.g. CC BY 4.0 for Cloudnet, CC BY-NC 4.0 for MeteoSwiss).
**E-PROFILE files processed by MeteoSwiss (spec 13; DE-RuS, DE-HoH, FI-Lom, FR-Fon, FR-Lus): licence to be confirmed.
Internal use only; contact the provider before sharing any result (figures, statistics, talks, drafts) derived from
them** (MeteoSwiss condition, 2026-11-06; the instrument owners are named in the files' `data_owner`).

## Phase 1: PBLHmod v2

- Base: Kljun et al. (2015) App. B (notes: `docs/references/kljun2015_appB_notes.md`). Diagnostic formulas for
  neutral and stable conditions; Batchvarova & Gryning (1991) slab model for convective conditions, integrated as a
  daily cycle from sunrise (no carry-over between days), with internal sub-steps.
- Selectable options (the comparison of options is itself a result):
  - stable/neutral formula: Nieuwstadt (1981) Eq. B1 (default, as in Kljun App. B) vs Zilitinkevich Eq. B4
    (c_s = 0.4 / 0.63 / 0.3; legacy used 0.4) vs neutral Eq. B2;
  - γ (free-atmosphere lapse rate, B&G): **optional input**. Three levels, from simplest to richest:
    1. constant (**default 0.01 K/m**, Batchvarova & Gryning 1991 as cited in Kljun 2015; legacy 0.0025 K/m run as
       sensitivity case) — EC-only, always available;
    2. climatological lookup table (site × month), computed once from ERA5 pressure levels and shipped with the code —
       operationally still EC-only;
    3. time-varying γ from ERA5 pressure levels (hourly/daily) — requires ERA5 download.
       Data note (2026-10-15): the pressure levels received are 6-hourly with only 1000/925/850 hPa below ~1.5 km.
       Sufficient for option 2 (e.g. θ gradient 850–700 hPa, site × month); option 3 would need hourly data and the
       intermediate levels (975, 950, 900, 875, 825, 800, 775, 750 hPa). Established recipe for γ from profiles:
       extrapolate the free-troposphere θ gradient above the mixed-layer top from the morning profile (`Wouters2019`).
    The function uses the richest γ provided and falls back to the constant. Comparing 1 vs 2 vs 3 is an explicit
    result: how much accuracy does the EC-only method lose without external data? (Supports the "simplicity" goal.)
    **Options 2 and 3 implemented (spec 11, 2026-10-30)**: `gamma_source = "era5_clim"` (site × month climatology)
    and `"era5_daily"` (the day's morning γ, climatology fallback), from the 6-hourly profile closest to and not
    after sunrise, least-squares θ(z) over 500–3500 m above the site (2–3 levels; levels below the ground excluded;
    plausible range 0.001–0.02 K m-1); `gamma_scope = "bg_only"` keeps the constant γ in N of the neutral Eq. B3 (sensitivity).
    The morning profile includes the residual layer in summer: that is what the growing CBL meets (G 2026-10-30).
    **Two PBLHmod variants (G 2026-10-30).** **PBLHmod** (`pblhmod_default`): the code default, EC data only,
    constant γ (now 0.01 K m-1). **PBLHmod-clim** (`pblhmod_clim`): the site × month ERA5 γ climatology (option 2),
    the improved option for users who can compute a γ climatology. Rationale: PBLHmod must be computable from EC
    data alone; PBLHmod-clim removes most of the convective deficit where a measured MLH exists (spec 11). A month
    without a climatology value falls back to the constant (flagged); no network fallback in the code.
    **Decision 3b (G 2026-11-11, spec 09):** the EC-only constant stays 0.01 K m-1 (`pblhmod_default`, named
    "PBLHmod (literature γ)"; no rerun); PBLHmod-clim is the realistic-γ variant in the main figures; `gamma_med` =
    0.004572 K m-1 is the recommended operational EC-only value for ICOS stations (paper and ETC), reported as a side
    result. Reference γ values kept as named standard sources for the supplement:
    `pblhmod_gamma001` (0.01 K m-1, Batchvarova & Gryning 1991 as cited by Kljun et al. 2015; equal to
    `pblhmod_default`, both names kept) and `pblhmod_gamma0025` (0.0025 K m-1, the legacy ETC code; no
    literature source found in our collection or in a web search, 2026-10-30). The γ tables of all sites (site ×
    month, ERA5-derived) are a deliverable, released with the Copernicus/ERA5 attribution.
    **Figures (G 2026-10-30, spec 11 and from now on):** main figures show PBLHmod, PBLHmod-clim, ERA5 and the
    measurement; other γ cases in tables only; the reference γ values in supplementary figures with the same layout,
    labelled "reference γ values".
    **γ strategy (confirmed by G 2026-11-04, spec 09 amendment 3):** default = constant 0.01 K m-1 (EC only; kept by
    decision 3b, G 2026-11-11); PBLHmod-clim = ERA5 site × month climatology; both get footprints. Side
    results, step 02 only (no footprints): `gamma_med`, one constant for all stations = median of the site medians
    of the daily ERA5 γ (pooled median kept for reference; computed by `09_collect.R` from the 11a tables, read by
    step 02 at the next run), and
    `gamma_site`, one constant per site = the site's median daily ERA5 γ; compared with ERA5 in step 04 and shown in
    the supplementary network figure `09_network_logratio_supp` (PBLHmod, PBLHmod-clim, `gamma_med`, `gamma_site`).
    Paper: publish a recommended constant and/or the γ tables of the ICOS stations as a side result (recommended
    constant: `gamma_med` = 0.004572 K m-1, decision 3b).
    **γ option "EC-derived" (spec 17, G 2026-11-25; implemented, decision D1 open):** γ fitted per clear day from the
    rise of the tower potential temperature in the B&G window of the `default` run, with the same H that drives the
    model (no ERA5): Method A (B&G integration as `run_pblh_model()` plus the mixed-layer temperature
    d θ / dt = (1 + A) w'θ' / h, Brent on log γ within 0.001–0.02 K m-1), Method B (closed-form encroachment,
    sensitivity); day selection by flags (clear sky SW_IN / SW_IN_POT ≥ 0.6, θ rise ≥ 1 K, R² ≥ 0.8, no gap, γ inside
    the bounds); site × month climatology of the used days (≥ 5). `gamma_source = "ec_clim"` = **PBLHmod-γEC**
    (`pblhmod_gamma_ec`), `"ec_daily"` (tables only). A γ fitted with the model's H also absorbs a systematic error of
    H (energy-balance non-closure): reported (spec 17 D), not corrected. First local result (2026-11-25): most fitted
    days reach the upper bound (the morning θ rise is faster than a mixed layer under the free-atmosphere γ allows),
    the used-day medians are 0.007–0.014 K m-1, i.e. not below 0.01 (see Open points, spec 17).
  - convective trigger: H > 0 vs 1/L class (must be consistent);
  - H forcing: `H_F_MDS` (gap-filled, default; values with `H_F_MDS_QC` above a threshold, default > 1, treated as
    missing because poor gap-filling can be very bad) vs `H` (FLUXES) vs `H_CORR` (energy-balance corrected,
    FLUXNET). The closure-corrected run is an exploratory sensitivity test, not based on the assumption that EC
    underestimates H.
- B&G needs continuous forcing from sunrise: forcing gaps ≤ 1 h are interpolated; longer gaps stop that day's
  integration (flagged); restart at the next sunrise.
- Model output is **raw**: no smoothing, no clipping (in particular no 50 m floor), no gap-filling of PBLH.
  Post-processing (smoothing, clipping, filling) may be added in a later stage, only if the evaluation shows it is
  needed, as a separate step that keeps the raw output.
- Spec 02: the model. Spec 03: legacy regression — run the legacy script on BE-Bra, compare with the operational
  `PBLH` column (which has an unexplained 50 m floor, probably applied after `calc_PBL_height()`) and with PBLHmod,
  then switch each legacy fix on one at a time to quantify its effect (see `legacy_review.md`).

## Standard PBLH format (all sources: PBLHmod, ERA5, measurements)

Data table per site × source:

- Required: `timestamp_start_utc`, `timestamp_end_utc`, `pblh_m`, `source_id`
- Recommended (NA allowed): `qc_flag`, `uncertainty_m`, `n_samples`

Metadata sidecar (YAML) per file. **Every field except `site_id`, `source_id` and `method_class` may be `unknown`**:

- `method_class`: `turbulence` (Doppler lidar TKE/σw, sodar), `aerosol` (ceilometer, backscatter lidar), `thermodynamic` (radiosonde, Ri_b, microwave radiometer), `model` (ERA5), `parameterisation` (PBLHmod), `unknown`
- `instrument`, `retrieval_algorithm`, `height_reference` (agl / above instrument / asl), `instrument_altitude_m`, `time_reference`, `original_resolution`, `original_qc`, `processing_history`, `contact`, `licence`, `citation`
- `metadata_completeness`: computed automatically (fraction of known fields)

**Plotting convention (G, 2026-10-29; spec 11 E):** in every comparison figure, values outside the comparable set
(distance class, aerosol window, regime) are drawn but faded (alpha 0.3) behind the comparable ones, with the legend
entry "not comparable (shown for context)"; the comparable set at full opacity. Metrics use the comparable set only.
Helpers in `R/plot_utils.R` (`geom_context_points()`, `geom_line_comparable()`); a figure where every value is
comparable is unchanged.

## Comparing different method classes

Different classes measure different "tops". The approach:

1. **Regime where definitions converge**: in a well-developed daytime convective BL, turbulence-, aerosol- and Ri-based tops roughly coincide. This is the main ground for direct comparison of all sources.
2. **Regimes where they diverge** (night, morning and evening transitions): compare only against matching classes (e.g. PBLHmod vs turbulence-based). Treat other differences as expected by definition (e.g. aerosol-based ≥ turbulence-based at night because of the residual layer), and report them as such.
3. **Co-located instruments of different classes** (e.g. Cloudnet sites with ceilometer and Doppler lidar): quantify the inter-method gap itself, as a "definitional uncertainty" band against which PBLHmod and ERA5 errors are judged.

The class is therefore not a stratum to compare against other classes; it tells which comparison is valid in which regime.

**Distance rule for measured PBLH** (G, 2026-10-22; applied in code via `distance_km` in `config/measured_sites.csv`
and `distance_class()`): < 5 km all regimes; 5–25 km daytime convective only; 25–50 km daytime climatologies only;
> 50 km not used. BE-Bra has no usable measurement within 50 km (Uccle ≈ 58 km, Diepenbeek ≈ 74 km, Cabauw ≈ 78 km).

**Censored measurements** (spec 07, G 2026-10-23). A turbulence-based MLH from Doppler-lidar ε has three kinds of
values: exact (qc 0/2), censored below the lowest reliable gate z_min (qc 1, value in (0, z_min]) and signal-limited
(qc 3, the search ended at a gate without signal: a lower bound, value in [MLH, ∞)). Metrics (bias, log ratio, …)
are computed on exact values only; qc 1 and qc 3 are summarised separately (share of model values ≤ z_min, share
below the bound and median model/bound ratio). Diurnal cycles use censored medians (Turnbull estimator,
`survival::survfit`, `Surv(type = "interval2")`) next to the plain median of exact values. Because the deep daytime
layers are mostly signal-limited in clean air, the exact values over-represent shallow layers: metrics on exact
values alone are biased towards "models too deep".

**Range compression** (spec 10, all measured pairs; G 2026-10-29/30): range compression ("too deep when shallow,
too shallow when deep") is a **hypothesis under test**.
- **Main evidence: the censored-tail test** (`censored_tail_null()`, where the measured MLH is censored, FI-Hyy):
  scatter-only null source = bound × exp(ε), ε resampled from the exact-value log ratios of the same season and
  regime; this gives a lower bound of the share ≤ z_min expected where the measurement is censored below, and an
  upper bound of the share below the bound where it is a lower bound (qc 3). An observed share beyond that bound is
  not explained by scatter (one-sided, conservative: a true depth below z_min, or above the bound, would move the null
  share further from the observed one).
- **Supporting evidence: the symmetric slope** (reduced major axis / standardised major axis on ln values,
  sign(r) · sd(ln source) / sd(ln measured), `Warton2006`) and the **Bland–Altman** trend of ln(source / measured)
  against (ln source + ln measured) / 2 (`BlandAltman1999`), both with a day-block bootstrap 95 % interval
  (`compression_slope()`), plus binned medians in equal-count bins of that mean (`bland_altman_bins()`, figure
  `10_bland_altman_<site>`). Supporting only, because the two estimates differ in definition, not only in noise
  ("equation error", `Warton2006`): a symmetric slope ≠ 1 can come from different spreads of two different quantities
  as well as from a range effect. It is also sensitive to the stratum and to the range the instrument resolves.
- **Regression dilution explains forward slopes < 1**: the forward (ln source on ln measured) and reverse Theil–Sen
  slopes are diagnostics only, as is the median log ratio by tercile of the measured MLH (affected by regression to
  the mean).
- At FI-Hyy the slope statistics use exact values only (biased, see above: censoring at both ends narrows the
  measured spread). Aerosol-based references are compared in the daytime convective window (apparent solar time at
  the interval midpoint 10–16 h, `opts$aerosol_window`); all convective hours as sensitivity.
- **Status (G 2026-10-30):** compression is **supported at FI-Hyy** by the censored-tail test (beyond the
  scatter-only bound, one-sided, conservative) and **mild at FR-Gri** (symmetric slope 0.89 [0.86, 0.93] in the
  window). Over all convective hours at FR-Gri the symmetric slope is > 1 (1.17): CHM15k does not resolve layers
  below its overlap height (a few hundred metres), so the shallow morning and evening layers in that stratum have
  a narrowed measured spread.

## ERA5 representativeness

1. Site metadata includes: ERA5 cell centre and distance to site, site elevation vs ERA5 model orography, land–sea fraction of the cell, subgrid orography std (ERA5 `sdor`), and a terrain-complexity class.
2. Neighbouring cells are available (3×3 around the tower cell, confirmed 2026-10-15): spatial spread of the 3×3 cells as a per-timestep representativeness metric. Bilinear interpolation of the 4 nearest cells to the tower position as a sensitivity case.
3. Use these as covariates in phase 4, and flag complex sites (mountain, coastal) so headline statistics are given with and without them.

## Evaluation and error attribution (phases 3–4)

- Errors: absolute and log-ratio (log(mod/ref)), since PBLH spans orders of magnitude.
- Metrics: bias, MAE, RMSE, correlation; Bland–Altman per regime and season; timing metrics (morning growth rate, time of peak, daily maximum).
  Fractional bias and normalised RMSD (`Chang2004`, as in `Sinclair2022` Eqs. 6–7; G 2026-10-29), with the reference
  as the observation: FB = (mean_obs − mean_source) / (0.5 (mean_obs + mean_source)), **FB > 0 when the observation is
  deeper** (opposite sign to `bias`); nRMSD = sqrt(mean((obs − source)²) / (mean_obs · mean_source)). Columns `fb`,
  `nrmsd` of `pblh_metrics()` (spec 04, 07 and 10 tables).
- Triple collocation (log space) where three sources are available; state the "same quantity" assumption.
- Drivers: stability class, time of day and transitions, season, cloud/precipitation, wind, H magnitude, land cover, terrain, latitude, measurement height, time since last data gap.
  Candidate ERA5-based drivers (proposed 2026-10-15, to discuss): ERA5 cloud base height (cloud presence and
  low-cloud capping of the CBL); the difference between ERA5 and EC sensible heat flux (does an ERA5 BLH error follow
  an ERA5 surface-forcing error?); 3×3 BLH spread.
- Methods: binned statistics only. **GAM dropped (G, 2026-12-03, spec 20 section 4)**: replaced by the supplementary
  figure FS5_1 (binned median and IQR of ln(PBLHmod-clim / ERA5) by ERA5 cloud class, ERA5 − EC H, ERA5 3×3 spread,
  hour and season, day and night separately, and per station against land cover, sub-grid orography SD and zm;
  `scripts/20b_driver_bins.R`, `scripts/20_paper_figures.R`); no model fitting.

## Footprint error propagation (phase 5)

- Model: official Kljun FFP R code (`calc_footprint_FFP.R` v1.3, `calc_footprint_FFP_climatology.R` v1.31), local
  only (`ffp_code_dir`), sourced into a dedicated environment, never copied or modified. All calls pass umean only
  (z0 = NaN), a deviation from ETC (which passes both).
- **Split (G, 2026-10-23):**
  - **5a, deterministic swap (spec 08):** the PBLH in the FFP is swapped, all other inputs unchanged: PBLHmod vs ERA5
    (tower cell; bilinear in tables only) vs measured MLH where available (FI-Hyy: exact values, plus qc-3 lower
    bounds as a "bound" sensitivity case); PBLHmod × 0.8 / × 1.2 as an anchor against Kljun et al. (2015) Table 5.
  - **5b, footprint uncertainty from the FFP inputs (spec 16, G 2026-11-17; no longer postponed):** six sites
    (FR-Gri, FR-Fon, FI-Hyy, BE-Bra, CH-Dav, IT-Ren), reference year, rows valid under `etc` for the three PBLH
    cases, stratified sample (zm/L class × day/night, 170 rows per stratum, stratum weights). Inputs perturbed
    relative to L2 (1σ: σv 15 % (sensitivity 10 / 20 %), u* 10 %, L 20 % via 1/L (linked to u*³ in the joint
    draws), umean 5 %, hc 10 % (d, zm, z0), z0 factor 50 % (validity only), WD 7.5°, h 30 % or `h_empirical` = σ_ln
    of the daily ln(PBLHmod / measured) at the aerosol sites by day). A: one-at-a-time ±1σ, 17 runs per row, plus hc
    and z0 with the `etc` roughness-sublayer test off (amendment 1, G 2026-11-18; 21 runs per row); B: 50
    rows per stratum × 50 joint draws × 2 h options; C: attribution by squared standardised regression
    coefficients. The PBLH-source effect of spec 15 is compared with the 1σ effects and the joint width; ICOS
    criteria as probabilities. Validity recomputed per run (a validity flip is part of the uncertainty). Not in
    scope: Monte Carlo climatologies, network-wide Monte Carlo, flux uncertainty. Methods note (to be completed by
    G): sources of the input uncertainties (EC random-error references for σv and u*, hc reliability from the BIF).
    Methods note (amendment 1): with the per-site ETC multiplier a site can sit just above the roughness-sublayer
    limit (FI-Hyy: zm/z0 2.5 % above m), so a +1σ change of hc or z0 removes the half-hour from the `etc` set
    instead of changing its footprint. The one-at-a-time effects of hc and z0 in the input ranking are therefore
    computed with the roughness-sublayer test switched off (all other `etc` conditions kept), and the share of their
    ±1σ runs that fail the test under `etc` is reported per site (`16s_validity_flips`, named in the ranking
    caption; close-out 2026-11-19: no network median): a validity flip is reported as such, never as a zero effect. z0 enters the FFP calls only through validity (umean passed, z0 = NaN), so its effect with the test
    off is zero by construction and its uncertainty is the flip share alone.
    **Status (2026-11-19): done; analysis on stand-by.** Cluster run at the six sites (reference years; 277,997 runs,
    192,268 FFP calls ≈ 176 CPU-hours at 3.3 s), base runs equal to the spec-15 values at every row; figures fixed
    and re-rendered from the collected tables (close-out). Reopens only if the co-author review changes the 1σ
    values (rerun 16a, 16b, 16c; `docs/STATUS.md`, stand-by section) or the h_empirical sites change (DE-HoH
    Ummendorf).
- Express results using dimensionless zm/h and zm/L.
- Metrics: change in fetch (peak, 50/70/80/90 %), in the footprint fraction inside the ICOS target area (relative to
  the full footprint; distribution by stability class and difference between cases), in climatology overlap (Jaccard
  of the 80 % regions) and in coverage (records crossing FFP validity limits: zm < h, zm/L, u*).
- **Coverage question (G):** how many half-hours have a valid footprint with each PBLH source, and does the source
  change which half-hours are valid? Answered per case, validity set and subset (spec 08, `08_coverage_*`).
- **Which data matter (G, 2026-10-23):** effects on all valid half-hours vs on the half-hours actually used:
  `valid_qc` (NEE QC good), `valid_qc_used` (and NEE not gap-filled in FLUXNET: removes the u*-filtered rows and other
  FLUXNET removals) and `valid_qc_h` (valid and H measured and QC-good; the u* filter applies to NEE only, so this
  keeps the stable nights retained for H, LE and other gases).
- **Validity sets (spec 08; stability from zm/L with zm = EC height − 2/3 hc, never L2 `ZL`):**

  | condition | `kljun` (Kljun et al. 2015, Eq. 27) | `kljun_norsl` | `etc` (ETC operational, `FFP_analysis_dev.R`) | `none` |
  |---|---|---|---|---|
  | roughness sublayer | zm > 20 z0 | – | zm ≥ m z0, m data-dependent per site (from 5 down by 0.1 until rejected ≤ 0.5 × retained) | – |
  | entrainment layer | zm < 0.8 h | zm < 0.8 h | zm ≤ 0.8 h | – |
  | tower below PBL | – | – | EC height ≤ h | – |
  | stability | zm/L ≥ −15.5 | zm/L ≥ −15.5 | −15.5 < zm/L ≤ 1 | – |
  | friction velocity | – (code check only) | – | u* ≥ 0.2 m s⁻¹ | – |

  Every set also includes the FFP code's own checks (h ≥ 10 m, u* ≥ 0.1 m s⁻¹, zm/L > −15.5, σv ≥ 0, u* ≥ 0,
  wind direction in [0, 360]), zm < h (needed by the FFP scaling, not enforced by the climatology code), inputs
  present, the exclusion periods and the spec-05 u* plausibility rule. `kljun` keeps no row at BE-Bra or FI-Hyy (20 z0 < zm never holds over forest):
  this resolves the open point on the published vs relaxed thresholds.
  **Methods note (spec 08 amendment 2, G 2026-11-10):** the `etc` roughness test depends only on the canopy and EC
  heights, so it keeps or removes whole height periods; the loop multiplier cannot keep a period with about a third
  of the rows or less. The multiplier is reported per site (`m_loop`, `m_used`, `m_source`;
  `09_network_etc_multiplier.csv`), and per-site overrides are listed with their reason
  (`config/etc_z0_multiplier.csv`; only DE-Tha, m = 4.1 instead of the loop's 4.6, so that its rows from 2024-06 on,
  hc ≥ 31 m, are kept). The u* ≥ 0.2 m s⁻¹ condition of `etc` is legacy `FFP.invalid.cond.flag`, independent of the
  legacy `DO.ustar.filter` switch (not used).
- **Production run (cluster):** one reference year per station (G, 2026-10-27; selection rule in spec 09 A5). Monthly
  chunks keep the unsmoothed summed fields and counts per group, so annual climatologies are built by summing months
  and smoothing at the end. Runtime ≈ 2 s per FFP half-hour (single core).
- **Execution on the cluster (spec 09, implemented 2026-10-30):** per-site driver `scripts/run_site.R` (steps 01,
  11a, 02, 04, 08a; run status with inputs hash) as a SLURM array over `config/run_sites.txt` (39 stations; IT-SR2
  not run, spec 09 amendment 1);
  footprint chunks site × case × month (half-months above `chunk_target_min`) of the approved reference year as a
  second array; collection `scripts/09_collect.R`. Footprint cases: `pblhmod`, `pblhmod_clim`, `era5` everywhere;
  `measured` where a primary measured source exists (aerosol: comparable set only); at the extra sites
  (`config/footprint_extra_sites.txt`: BE-Bra, FI-Hyy, FR-Gri, CH-Dav, SE-Svb, IT-Cp2; G may edit) also
  `era5_bilinear`, the ±20 % anchors, the reference γ values and `oper` (supplement). Storage `c5`.
- Show explicitly that a bias in h does not average out in climatologies.

## Where the PBLH source matters for EC fluxes (spec 18; Results 3.5)

The footprint barely depends on h (specs 15–16), but h decides whether the tower is in the surface layer. Spec 18
(analysis only; `scripts/18a_pblh_ec_site.R`, `18b_pblh_ec_collect.R`; methods `docs/methods_pblh_ec_fluxes.md`):
share of half-hours with zm/h > 0.1 by source (ERA5 main, PBLHmod circular at night); overlap with the u* filter
(ONEFlux VUT thresholds); bias of accepted night-time NEE above the surface layer (residual to RECO_NT within u* bins
and TA terciles, night-block bootstrap; diluted, not created, by the RECO_NT fit); storage against h (sites with a CO2
profile); the Panofsky (1977) σv test of each h; spectral correction factors (descriptive). Local test 2026-11-27 on
BE-Bra, FI-Hyy, FR-Gri, CH-Dav; cluster run pending G's go (`docs/local/cluster_commands_spec18.md`).

## Inputs

- ICOS L2 FLUXES: `H`, `USTAR`, `MO_LENGTH`, `ZL`, `T_SONIC`, `WS`, `WD`, `V_SIGMA`, `PBLH` (legacy operational output), `FETCH_*`, `FOOTPRINT_*`, QC flags.
- ICOS L2 FLUXNET: `TA_F`, `PA_F` (kPa), `H_F_MDS`, `H_CORR`, `NIGHT`, `SW_IN_POT`, `WS_F`, `P_F`.
- ICOS L2 METEO: `TA` and the `TA_<n>` profile (station-specific number of levels, detected from the file header:
  BE-Bra 10, FI-Hyy 9), `P`, `SW_IN`. Optional; the temperature profile may help at tall towers.
- Measured PBLH (spec 07): ACTRIS/Cloudnet (CC BY 4.0, API https://cloudnet.fmi.fi/api), pairs in
  `config/measured_sites.csv`: FI-Hyy–hyytiala (0.56 km, Doppler lidar HALO 46, `epsilon-lidar` 2022-01 → 2024-04),
  FI-Lom–kenttarova (1.81 km, ε 2022-08 → 2023-12 and from 2026-04), DE-RuS–juelich (5.26 km: daytime convective only,
  ε from 2023-04), SE-Nor–norunda (0.06 km, CL51 ceilometer only: aerosol, no MLH product; primary route PI data),
  FR-Gri–palaiseau (23.56 km: daytime convective only, ε from 2025-01). Inventory: `scripts/07a_cloudnet_inventory.R`.
  PI data requested by G for the atmosphere stations next to SE-Htm, SE-Nor, SE-Svb, FI-Hyy, CZ-BK1 (list and contacts
  kept locally in `docs/local/sites_PBLH_measure.txt`).
- Measured PBLH, aerosol-based (spec 10): SIRTA 1D ReOBS hourly MLH at Palaiseau (CHM15k STRATfinder, CL31 CABAM;
  AERIS, Chiriaco et al. 2018), FR-Gri–SIRTA 23.37 km (daytime convective only); pair `SIRTA-ReOBS` in
  `config/measured_sites.csv`. PI data status (2026-10-29): FR-Gri SIRTA received and used; Trappes / Melun and
  FI-Lom pending; CZ-Lnz (Lanzhot BL-View L3) pending: two sample days only (received 2026-11, spec 14).
- Measured PBLH, aerosol-based (spec 11): MeteoSwiss STRATfinder MLH of the CHM15k at Davos (DAV), 1-min values
  2021-07 → 2026-10 aggregated to half-hours (quality level 0 only), CH-Dav–DAV 0.98 km (47 m lower than the tower);
  licence CC BY-NC 4.0; primary comparison set the daytime window (night values sit on a floor, not stable-layer
  depths), pair `MeteoSwiss` in `config/measured_sites.csv`.
- Measured PBLH, aerosol-based (spec 13, 2026-11-06): MeteoSwiss E-PROFILE client files, licence to be confirmed
  (internal use only, see "Data release"): STRATfinder CHM15k at DE-RuS–Jülich JUE (5.30 km, daytime convective;
  2021-03 → 2026-11, gap 2025-11-19 → 2026-06-17) and DE-HoH–Magdeburg MAG (24.48 km, borderline, daytime convective;
  2021-01 → 2026-11); CABAM CL31 (`meteoswiss_cabam_mlh`) at FI-Lom–Kenttärova KEN (1.80 km, all regimes, 100 m above
  the mire; 2021-01 → 2024-05, no polar night), FR-Fon–Melun MEL (16.64 km; dirty-window months) and FR-Lus–Poitiers
  POI (24.87 km, borderline). Primary measured source at all five (the Cloudnet rows of FI-Lom and DE-RuS are
  inventory only). **FI-Lom KEN: inventory since G 2026-11-12** (no overlap: the EC record starts at the labelling date
  2024-11-05, the CL31 record ends 2024-05-16); Kenttärova ε-lidar after the labelling date only from 2026-04-03.
  Measured sites (7 with a primary source): FI-Hyy (Cloudnet ε), FR-Gri (SIRTA), CH-Dav, DE-RuS, DE-HoH, FR-Fon,
  FR-Lus (MeteoSwiss).
- Secondary measured sources (spec 14, G 2026-11-11): manufacturer algorithms, shown and tabulated, never pooled with
  the E-PROFILE sites nor primary (`status = secondary`), internal use only: DE-Tha Campbell SkyVUE PRO built-in MLH
  (TU Dresden, 113 m from the tower; KNMI-based gradient method, 3 layers with confidence 1–3, MLH from 2025-06-25;
  `tud_skyvue_mlh`, no layer chosen yet) and CZ-Lnz Vaisala CL61 BL-View L3 (Lanzhot grassland, ~3 km; versions
  3.1.1, 3.1.2, 3.2.2; `vaisala_blview_mlh`, all quality values kept).
- **EC record start (methods note, G 2026-11-12):** each site's EC record starts at its ICOS labelling date, the first
  valid L2 EC value; the FLUXES rows before it (the files start on 1 January, local) are empty grid rows (e.g.
  BE-Bra 2020-10-26, FI-Hyy 2018-11-06, FI-Lom 2024-11-05). Overlaps with other sources are computed from valid
  values (`comparison_period()`), never from the row range. Per-site dates for the supplement:
  `09_network_record_start.csv`.
- ERA5 (0.25°, tower cell + 8 neighbours, 2020-01-01 → 2026-10-07; formats and conventions in `CLAUDE.md`):
  - hourly `boundary_layer_height` (instantaneous; bulk Richardson diagnostic, Ri_c = 0.25), `cloud_base_height`,
    `surface_sensible_heat_flux` (hourly accumulation, J m-2, positive downward);
  - 6-hourly pressure levels (13 levels, 50–1000 hPa): temperature, geopotential;
  - static: surface geopotential, land–sea mask, sdor.
- Site metadata: `config/sites.csv` (static; `zm_m` = latest value, `canopy_height_m` = median of measurements)
  + `config/sites_timevarying.csv` (long format; `zm_m` as step periods, `canopy_height_m` as point measurements).
  Both derived from `config/sites_H_EC_canopy_formBIF.csv` (ETC/BIF source, do not edit by hand) and ETC ancillary files.
  Rules for the code: zm is a step function (before the first record use the first value, and flag it);
  canopy height is interpolated linearly between measurements and held constant outside the measured range.
- **Exclusions** (must be applied by every reader/analysis step, never silently skipped):
  - `config/exclusion_periods.csv`: hard, date-based exclusions (`site_id, date_start, date_end, scope, reason`).
    Currently: SE-Nor 2022-10-01 → 2023-04-20 (clearcut, tower lowered 36 → 12 m).
  - `config/measured_exclusions.csv` (spec 13): periods removed from one measured source only (`site_id, source_id,
    date_start, date_end, reason`, UTC dates), applied by the measured standard-file builders; the ICOS records stay.
    Currently: FR-Fon Melun six dirty-window months, FR-Lus Poitiers 2021-02 → 2021-10.
  - Tall canopy relative to zm (e.g. IT-BCi maize seasons): **phases 1–4** keep the data but add a per-half-hour flag
    and the ratio hc/zm as a covariate in the error analysis; **phase 5** applies the FFP validity criteria.
  - FFP validity criteria (Kljun et al. 2015): implemented with **configurable thresholds**, as the sets `kljun`
    (as published), `kljun_norsl` (without the roughness condition), `etc` (as used operationally at ETC) and `none`;
    thresholds in the table of the phase-5 section (spec 08). Report how many records each set keeps per site, and
    whether the phase-5 conclusions change with the set.
- ICOS target areas: KML polygons (ETC), one per station, stored in `data/raw/target_areas/XX-Yyy_TA.kml` (38 stations; some are multi-polygon, e.g. IT-Cp2, IT-Ren)
  (gitignored, not published for now). Read with `sf`; for FFP overlap, transform to a local
  metric projection centred on the tower (e.g. azimuthal equidistant), matching FFP x/y coordinates in metres.
  Needed in phase 5 only.
- Missing values: `-9999`.

## Open points

- Spec 13 (2026-11-06): (a) measured-source exclusions decided (G 2026-11-06) and applied through
  `config/measured_exclusions.csv` (FR-Fon Melun 2023-05/06, 2025-09, 2026-08/09/10; FR-Lus Poitiers 2021-02 →
  2021-10; dirty window); (b) DE-HoH (24.48 km, coordinates rounded to 0.01°) and FR-Lus (24.87 km) are within 0.5 km
  of the 25 km limit: class kept, `borderline` flag in `measured_sites.csv` and in the comparison tables (results with
  and without them); DE-RuS JUE (5.30 km) is 0.3 km above the 5 km limit, not flagged (G to say); (c) FI-Lom: Kenttärova 100 m above the tower,
  record ends 2024-05 (no footprints in the reference year 2025); (d) Jülich night MLH without a temperature overlap
  model (bit 8192, until 2025-11) differs from the later unit (night p90 1.4 km vs 0.6 km): outside the daytime
  comparable set, keep in mind for any night use; (e) CZ-Lnz BL-View: time zone, hourly convention and quality index
  to confirm (spec 14 below). (c) superseded (G 2026-11-12): no overlap at all with the EC record (labelling date
  2024-11-05); KEN row inventory.
- Spec 15 (2026-11-12, network footprint summary; for G): (a) row set `common_pe` (all three cases valid) instead of
  the pairwise common rows of the step-08 tables; (b) top 10 % selected on subset `valid` (to measure the QC / used
  removals); the expected "93 % removed" is `kljun_norsl` (`kljun`: 84 %, 17 sites); the step-08 shares are by
  PBLHmod regime, spec 15 also by zm/L class; (c) exceptions: **decided (G 2026-11-19): minimum n 50** per site × stratum, cells below listed separately
  (spec 15 amendment 2); (d) Rebmann pass / fail
  flips between cases only near the 50 % limit (20 rows outside the main set × subset, shares within 0.05 of 0.5);
  (e) figure order: land cover, then median PBLHmod h.
- fix-14c (2026-11-12, spec 14 amendment 1): (a) **decided (G): SkyVUE built-in MLH not used** (`inventory`: no
  daytime growth, confidence 1); the raw profiles stay the DE-Tha asset for a later retrieval (e.g. MeteoSwiss);
  (b) BL-View time convention: lag +1 h (3.1.1, 3.1.2, all seasons), 3.2.2 +2 h (DJF) / +3 h (other seasons);
  hypothesis 3.2.2 = Europe/Prague local time with summer time, tested by `--blview-322-tz` (diagnostics only);
  (c) the +1 h common to all versions is in the stamps, not in the matching (synthetic check): CET stamps or a
  one-hour delay of the hourly value; to ask the site / Vaisala. **Decided (G 2026-11-12, fix-14a item 11)**: the
  standard file is corrected by default (3.2.2 Europe/Prague local time → UTC, then all versions −1 h, empirical;
  `x_time_shift_h`); mechanism still to ask the site / Vaisala; after the rerun the lag test should give 0 h.
- fix-15 (2026-11-13): **decided (G 2026-11-12): CZ-Lnz BL-View main set = quality ≥ 2**, `all` and `q3` only as
  sensitivity rows wherever CZ-Lnz appears (filter by the instrument's reliability index, not by agreement with the
  references; within factor 2 vs ERA5 q1 79 %, q2 83 %, q3 87 %; q ≥ 2 keeps 2,928 of 3,897 window hours);
  `quality_min` in `config/measured_sites.csv`. Supersedes spec 14 open point (b) (BL-View quality rule).
- Spec 14 (2026-11-12, secondary sources; for G): (a) SkyVUE layer rule (layer 1, the highest-confidence layer, or
  none): superseded by fix-14c (a);
  (b) BL-View quality rule (decided by fix-15: quality ≥ 2): the meaning of 1–3 is not in the BL-View User Guide; Münkel et al. (ISARS 2012) indicate
  3 = best for the gradient-minimum index (`14_window_metrics_CZ-Lnz.csv` by class); (c) time conventions: BL-View
  stored time read as UTC (3.1.x file names UTC, `location_utc_offset` 0; but 3.2.2 `time_zone` = 2 and extracts
  cut at 23:54 UTC) and the hour = profiles hh:00–hh:59 as the hour ending at hh:00 (3.1.2 calculation time); SkyVUE
  UTC, stamp = record end (site): both checked by the lag test (`14_lag_best_<site>.csv`), nothing corrected
  automatically; (d) BL-View hours in more than one file: newest version kept (3.2.2 > 3.1.2 > 3.1.1),
  `14_blview_overlap_CZ-Lnz.csv`; (e) SkyVUE scale parameter: decoded as value × 100 / scale (factor 1 at the 100 %
  seen so far); gate height convention (centre / bottom) not in the manual; tilt field 0–1° although the site says
  not tilted; (f) the SkyVUE profiles (2048 × 5 m, from 2025-02-06) for a later retrieval (possibly MeteoSwiss): decode
  function only, no profile files.
- Phase 5a (spec 08, 2026-10-27):
  - EBImage check on the cluster (installed there): `ffp_smooth()` vs the code's `EBImage::filter2()` smoothing
    (`scripts/08v_ffp_verify.R` runs it when EBImage is available); on the PC it is verified only against an FFT
    circular convolution.
  - ~~Storage of the monthly summed fields: ≈ 14 MB per group (float32, gzip), up to 96 groups per case and month,
    i.e. ≈ 0.3–1.4 GB per case-month. One reference year × 5–7 cases ≈ 30–100 GB per station: decide which sets,
    subsets and row sets to keep before the network run.~~ See below.
  - ~~Reference year per station for the production run: selection rule to be fixed in the cluster spec.~~ Fixed in
    spec 09 A5 (G 2026-10-30): the calendar year with the most half-hours usable in both main cases (`pblhmod` and
    `era5`, valid under `etc`, `valid_qc_used`), within the FLUXES period and ERA5, ≥ 9 months of data; within 2 %,
    prefer a year overlapping the measured source, else the most recent. Proposal by `scripts/09_collect.R`, G approves.
    Amended (spec 09 amendment 3, G 2026-11-04): a year overlapping the measured source is preferred when its usable
    half-hours are ≥ 80 % of the best year's (most measured half-hours); FI-Hyy → 2022.
  - ~~Storage of the monthly summed fields~~: `c5` (5 m block sums, G 2026-10-28), implemented in spec 09; the 80 %
    regions of the chunk climatologies are packed as bitmasks (they were ≈ 100 MB per chunk as cell indices).
  - The ICOS target-area criterion (≥ 90 % from the area of interest; Rebmann2018 p. 475) fails at BE-Bra and FI-Hyy
    whatever the PBLH source (test month): report the fraction distribution, use the criterion as a site-design
    reference only.

- Site metadata to verify: canopy-height jumps at FR-Fon, FR-Hes, SE-Svb (use current values for now);
  SE-Nor IGBP after clearcut (not used in calculations).

- Time zone and timestamp convention of ICOS L2 files (UTC vs local standard time) vs ERA5 (UTC, instantaneous at the hour).
  Spec 01 check (BE-Bra, 2026-10-12): after converting with UTC+1, the mean diurnal METEO `SW_IN` peaks at
  11:15–11:45 UTC (solar noon ≈ 11:42 UTC), consistent with local standard time. To confirm at other sites.
- ~~Units of `T_SONIC` in L2 (°C or K).~~ Resolved (spec 01, BE-Bra): `T_SONIC` is in K (median 290 K). Readers
  now rename only, and abort if a column's median is implausible for its declared unit, so other sites are checked
  automatically.
- ~~ERA5 for SE-Myc must be re-extracted with the corrected coordinates.~~ Done (confirmed 2026-10-16).
- Operational L2 FLUXES contain implausible USTAR (max 49 m/s) and PBLH (max 91 km) at BE-Bra: report to ETC QC.
- METEO `PA` unit: kPa at BE-Bra (median 101.1), as assumed in spec 01.
- Polar-day convective rule (e.g. start at solar midnight) for GL-ZaF, SE-Sto, FI-Lom: spec 02 runs diagnostic only on
  polar days (`flag_polar_day`).
- ~~Operational PBLH has a 50 m floor and the exact value 1654.6 m in ~13% of rows at BE-Bra: investigate in spec 03.~~
  Explained (2026-10-16): `legacy/proc_PBL_height.R` floors at 50 m and fills NA with the day/night mean of the
  processing run (reproduced exactly at BE-Bra; see `STATUS.md`). Implication for phase 5 and for the paper: the
  operational PBLH used for ICOS footprints contains ≈ 18 % run-mean fills; the comparison must flag these rows.
- ~~ERA5 extraction details (nearest cell? downscaling? QC?), and availability of neighbouring cells.~~ Resolved
  (2026-10-15): nearest 0.25° grid point, no downscaling, 3×3 neighbours delivered (BE-Bra: cell centre 6.5 km from
  the tower). SE-Myc corrected coordinates confirmed (2026-10-16).
- Spec 04, first PBLHmod vs ERA5 comparison (BE-Bra, 2026-10-17), points to discuss:
  - Operational fill detection uses a per-calendar-year rule (spec 04 amendment 7); to be checked at other sites,
    where processing runs may not align with calendar years.
  - EC H (PBLHmod forcing) exceeds ERA5 H at midday in MAM/JJA by ≈ 90–100 W m-2 (mean diurnal peak ≈ 215 vs
    ≈ 125 W m-2), yet PBLHmod convective h is close to ERA5 (median log ratio −0.07). With γ = 0.01 K m-1 the larger
    H is offset by a γ about twice the ERA5 850–700 hPa θ gradient (monthly medians 0.0044–0.0051 K m-1). The
    850–700 hPa layer lies mostly above the BE-Bra PBL, so it is only context for γ (options 2–3).
  - ~~`mad_log_ratio`: unscaled or scaled MAD?~~ Resolved (2026-10-21): scaled MAD (× 1.4826, sd-consistent;
    spec 04 amendment 8).
  - Pair 5 (PBLHmod vs operational PBLH) is compared on half-hours, not on ERA5 hours.
  - ~~PBLHmod values > 5 km at BE-Bra (179 half-hours, 70 > 10 km) come from implausible L2 USTAR (median 6.9 m/s,
    max 49 m/s; 1,726 rows > 2 m/s), across B1/B3/B5. Decide on an input plausibility filter for the forcing (e.g.
    u*/WS limit) — input QC, not output clipping.~~ Resolved (spec 05, 2026-10-21; spec 02 amendment 12): u* is
    rejected if u*/WS > 0.5 (WS ≥ 1 m s-1) or u* > 3 m s-1; u* and L set to NA, short gaps interpolated. BE-Bra:
    2,149 of 100,186 u* values rejected (ratio 1,328, cap 46, both 775; 618 interpolated, 1,531 left NA);
    PBLHmod > 5 km 179 → 11, > 10 km 70 → 0. Still to do: **report the implausible L2 USTAR to ETC QC** (on 99 % of
    the rejected rows L2 `TAU` is missing, so USTAR cannot be cross-checked there).
  - u* filter, low wind (spec 05, BE-Bra): 577 ratio rejections at WS 1–2 m s-1 in convective conditions. Kept as
    rejected: σw/u* 0.88 on those rows vs 1.21 on kept rows suggests an overestimated u*, not free convection.
    Revisit with measured PBLH.
  - ~~The 11 PBLHmod values > 5 km left after the u* filter: 10 come from B5 on 2021-08-18 and 2022-03-11, where L2 H
    is QC-rejected but MO_LENGTH (computed from H_UNCLEANED ≈ 0, |L| ≈ 3e6 m) is kept, while the forcing uses the
    gap-filled H_F_MDS. L2 L vs L from the forcing: median ratio 0.97, but 1,237 convective rows differ by more than
    a factor 3. To be addressed in spec 06 (L computed from the forcing).~~ Resolved (spec 06, option C with
    amendment 1, 2026-10-21): L2 L checked against the forcing L where the heat flux is positive; 26,652 rows checked,
    2,476 replaced (sign 1,349, magnitude 1,127) on 956 days; values > 5 km 11 → 1; pair 1 RMSE 349 → 338 m.
  - Remaining PBLHmod value > 5 km after spec 06 (BE-Bra): 2024-01-05 09:30, B1 stable, u* 2.67 m s-1 (u*/WS 0.43,
    WS 6.2 m s-1), H missing so L not checked. Known limitation of the spec 05 u* filter (passes both tests).
  - u* of 2–3 m s-1 passes the filter at BE-Bra but is suspect (V2 in spec 06 amendment 1: a cap of 2 m s-1 removes
    all outliers): include in the report to ETC QC.
  - ~~285 night-time L replacements under spec 06 amendment 1 (Nov 2022–Jan 2023), on rows with a positive
    gap-filled H_F_MDS (QC ≤ 1) while H_UNCLEANED is negative.~~ Handled in the model by spec 06 amendment 2 (L check
    in daytime only; 0 night replacements). Still in the ETC QC report list (below).
- Source of zm, d, z0 and target area per site.
- Measured PBLH datasets: Cloudnet ε MLH at FI-Hyy done (spec 07); other Cloudnet sites next (cluster); further open
  data candidates: E-PROFILE, IGRA radiosondes; PI data requested (see "Inputs").
- Spec 07 at FI-Hyy, points to discuss: (a) "shallow too deep / deep too shallow": where the lidar MLH is below
  105 m, PBLHmod is ≤ 105 m on only 26 % of half-hours (ERA5 24 %); where it is only a lower bound, PBLHmod is below
  the bound on 40 % (JJA 62 %, JJA stable 85 %; ERA5 33 %, JJA 45 %); candidate finding; (b) half of the measured
  profiles are signal-limited (clean air, low SNR at SMEAR II), so JJA daytime censored medians are not estimable;
  (c) Cloudnet classification "drizzle/rain" near the ground on 15 % of profiles vs `rain_detected` 3.5 %: default
  precipitation flag = `rain_detected` (G), the other rules kept as sensitivity; (d) ±31 m ground reference (Cloudnet
  altitude 150 m vs ICOS 181 m; instruments ≈ 200 m from the main station, Sinclair et al. 2022).
- Spec 10 at FR-Gri, points to discuss: (a) PBLHmod is ≈ 40 % below both SIRTA ceilometer MLHs and ERA5 in the
  daytime convective window (median ln ratio −0.53 vs CHM15k, FB +0.53), while ERA5 matches CHM15k (+0.002, FB −0.01)
  and EC H matches ERA5 H; PBLHmod vs ERA5 was −0.07 at BE-Bra (convective) and −0.10 at FI-Hyy (all rows).
  Diagnostics from existing outputs (`scripts/10b_pblhmod_deficit.R`, no model change): the existing γ = 0.0025 K m-1
  case removes the deficit in the window (median ln ratio +0.08, 90 % within a factor 2, FB −0.08); combine = max with
  B2 reduces it (−0.09); the other cases (u*, L source/check) do not (−0.51 to −0.54). Not the start height: on clear
  days PBLHmod is within ≈ 20 % of CHM15k and ERA5 at 7–8 h apparent solar time and then grows too slowly (JJA 14 h:
  1103 vs 1676 m CHM15k, 1562 m ERA5); the day's window ratio depends little on h0 (median −0.59 / −0.58 / −0.45 by
  h0 tercile). Not the gap stops: 1.2 % of window hours fall on days where B&G stopped (51 of 1541 B&G days in the
  comparison period). **Decided (G 2026-10-30): γ explains the deficit (γ = 0.0025: −0.53 → +0.08); start height
  and gap stops ruled out; clear-day definition (kt ≥ 0.65, SW_IN on ≥ 90 % of daylight half-hours) confirmed.
  Next: spec 11, γ from ERA5 profiles.** (b) Compression (G 2026-10-30: supported at FI-Hyy by the censored-tail
  test, the main evidence; mild at FR-Gri; symmetric slope supporting evidence only, equation error, `Warton2006`):
  FR-Gri window, PBLHmod vs CHM15k symmetric slope 0.89 [0.86, 0.93], ERA5 0.94 [0.91, 0.98]; all convective hours
  > 1 (1.17, 1.06): the result depends on the stratum (all convective hours include the shallow morning and evening
  layers, which CHM15k does not resolve below its overlap height of a few hundred metres). FI-Hyy exact values:
  symmetric slopes > 1 (PBLHmod 1.29, ERA5 1.26; the measured spread is narrowed by censoring at both ends).
  Censored-tail test at FI-Hyy: in convective hours with the lidar MLH < 105 m, PBLHmod is ≤ 105 m on 14 % [11, 18]
  vs ≥ 25 % [23, 27] under scatter alone (ERA5 13 % vs ≥ 33 %): too deep for shallow convective layers beyond
  scatter; where the MLH is a lower bound, PBLHmod is below it on 40 % [37, 43] vs ≤ 30 % (stable 43 % vs ≤ 29 %;
  convective 39 % vs ≤ 33 %, just outside): too shallow for deep layers; ERA5 too shallow only in the stable regime
  (37 % vs ≤ 22 %). (c) CL31 (CABAM)
  < 150 m while CHM15k > 300 m on 95 of 4295 window convective hours (2.2 %; 201 of 8407 convective hours), most in
  2022 MAM–SON and 2023 DJF–MAM: low-layer detections, kept as is.
- Spec 11 (γ from ERA5; 2026-10-30). **Decided (G 2026-10-30): default unchanged (EC-only, constant γ); ERA5
  climatology = variant PBLHmod-clim** (phase 1, γ options). Results that led to it: ERA5 morning γ
  (500–3500 m above the site) median 0.0047 (BE-Bra), 0.0046 (FI-Hyy), 0.0048 (FR-Gri), 0.0044 K m-1 (CH-Dav), i.e.
  ≈ 0.47 × 0.01, little seasonal change; daily values scatter ± 20 % around the climatology (median), 39–45 % of days
  outside ± 25 %. Median ln(PBLHmod / reference), primary sets (`11_gamma_cases_metrics.csv`):
  FR-Gri vs CHM15k (window) default −0.53, ERA5 clim −0.20 [−0.22, −0.17], γ 0.0025 +0.08; CH-Dav vs STRATfinder
  (window) −0.43, −0.08 [−0.10, −0.05], +0.17; FI-Hyy vs Cloudnet exact (convective) +0.44, +0.64, +0.82 (exact values
  favour shallow layers; censored-tail test: with ERA5 clim the deep-end share below the bound is 19 % vs ≤ 25 %
  under scatter alone, consistent, where the default gave 39 % vs ≤ 33 %; shallow end still too deep, 13 % vs ≥ 18 %);
  vs ERA5 tower cell (convective): BE-Bra −0.07, +0.19, +0.42; FI-Hyy −0.11, +0.17, +0.36; FR-Gri −0.54, −0.22, +0.04;
  CH-Dav +0.09, +0.39, +0.59 (ERA5 cell orography 362 m above the tower). ERA5 daily ≈ ERA5 clim (≤ 0.03 apart);
  zmin1000 and bg_only ≈ clim (neutral B3 heights change, e.g. FR-Gri median 161 → 191 m, but not the window). The
  ERA5 γ reduces the window bias in every season at FR-Gri (−0.33 DJF to −0.10 JJA) and CH-Dav (−0.25 SON to +0.08
  MAM); γ = 0.0025 overshoots at CH-Dav and against ERA5 at BE-Bra and FI-Hyy. Open points:
  (a) the residual −0.20 of PBLHmod-clim at FR-Gri (window, vs CHM15k): why the measured window MLH is deeper than
  an ERA5-γ B&G at the low-zm crop site; candidates: the mechanical term and the entrainment constants of B5
  (A, B, C); (b) FI-Hyy censored-tail test (`11_gamma_censored_null.csv`): the night-time (stable) discrepancy is a
  stable-formula issue (B1), not γ (G 2026-10-30). It lies at the deep end, PBLHmod below the lidar lower bound on
  43 % vs ≤ 30 % under scatter alone, the same in every γ case; at the shallow end the stable set is consistent
  (32 % vs ≥ 27 %). The shallow end that remains too deep is the convective set: PBLHmod ≤ 105 m where the lidar
  MLH is < 105 m on 13 % vs ≥ 16 % (PBLHmod-clim; default 14 % vs ≥ 23 %, γ 0.0025 12 % vs ≥ 13 %); (c) **closed (decision 3b, G 2026-11-11):** the EC-only constant stays 0.01 K m-1 (`pblhmod_default`, "PBLHmod
  (literature γ)", no rerun); PBLHmod-clim is the realistic-γ variant in the main figures; `gamma_med` = 0.004572 K
  m-1 is the recommended operational EC-only value (paper and ETC), a side result. Evidence: `11_gamma_decision.csv`
  (cluster job 18120, spec 11 amendment 1): median |ln ratio| at the six aerosol sites 0.43 (default) → 0.20
  (`gamma_med`; `clim`, `gamma_site` within 0.02), overshoot ≈ +0.2 at DE-HoH and FR-Fon; vs ERA5 across the
  network −0.13 → +0.15. (`low_n` = fewer than 10 bootstrap days: a new threshold, still to confirm); (d) γ tables
  of all sites as a deliverable (ERA5 attribution); (e) **new, for later:** does the residual site spread of the ERA5
  γ cases (crop / grass too shallow, forest fine or too deep) follow the energy-balance ratio?
- Spec 17 (EC-derived γ, 2026-11-25; decision D1 open, G after the cluster results). Local test (BE-Bra, FI-Hyy,
  FR-Gri, CH-Dav): on most fitted days Method A ends at the upper bound 0.02 K m-1 (the tower θ rises faster in the
  morning than a mixed layer growing from the night-time height into the free-atmosphere γ allows; erosion of the
  nocturnal inversion and surface-layer warming are the likely reasons); the used days are a selection and their
  median γ_A (0.007–0.014 K m-1) is not below the default 0.01, while the measured MLH asks for a smaller γ (spec 11).
  To discuss before the cluster run: whether to start the fit window later (e.g. after the night-time height is
  reached or after a fixed delay from the first positive heat flux) or to accept the result as evidence against the
  EC-derived γ. Tennekes (1973), cited for Method B, is not in the project bib (to be checked and added by G).
- Timing of EC vs ERA5 sensible heat (evaluation; possible error driver for the evening transition). EC timestamps
  are correct (SW_IN_POT and EC H centred on solar noon within 4 min, Cowork 2026-10-23). With every value at its
  interval midpoint (EC start + 15 min, ERA5 accumulation timestamp − 30 min), ERA5 H is earlier than EC H:
  best-fit lag FI-Hyy 25–37 min, BE-Bra 16–25 min (`output/tables/07_h_timing_<site>.csv`, 2020–2025); at FI-Hyy in
  JJA the afternoon decline is ≈ 63 min earlier, the morning rise ≈ 15–18 min (asymmetric: physical, consistent with
  canopy heat storage at the tall forest, not a time convention). The L2 air-storage term `SH` reduces the lag
  (FI-Hyy 12–27 min, BE-Bra −1 to 14 min) but not the FI-Hyy afternoon asymmetry (51–64 min); biomass/canopy storage
  is not in `SH`. No change to the PBLHmod forcing for now; to examine with the evening-transition errors (PBLHmod
  decay timing vs ERA5 and measured MLH).
- Cloudnet ε files at Hyytiälä are volatile/experimental (2026-10); before paper results, re-check checksums against
  the API, re-run if changed, and create a Cloudnet collection with a persistent identifier for the files used
  (spec 07).
- ~~Literature: the current bib is footprint-focused. A PBL collection is needed.~~ Done (2026-10-15):
  `pblh_collection.bib` (Kljun App. B references) + `pblh_literature_2026-10.bib` and annotated
  `literature_review_pblh.md`. Keep extending as papers are added to the local bibliography folder.

## Points for the ETC QC report

Kept in the local (untracked) file `docs/local/etc_qc_report.md`: one entry per L2 data issue (site, period,
numbers, how PBLHmod handles it, status).

## Positioning in the literature (from the 2026-10-15 search; details in `docs/references/literature_review_pblh.md`)

- The Kljun App. B PBLH is already used network-wide without evaluation: ICOS ETC FFP tools (with optional ERA5
  override), FLUXNET2015 footprint climatologies (`Fang2024`), AmeriFlux footprint representativeness (`Chu2021`),
  Campbell EasyFlux (`Zhou2026`; it calls γ the "dry adiabatic lapse rate (commonly 9.8 × 10⁻³ K m⁻¹)", which is
  numerically close to our 0.01 K m⁻¹ default, but in B&G γ is the free-atmosphere potential-temperature gradient).
  `Rebmann2018` states ICOS uses Kljun 2015.
- Closest prior work: PBLH vs surface fluxes at a few US sites, daytime only (`Beamesderfer2023`, `Chu2026`); ERA5 vs
  radiosonde stratified by EC stability at one ICOS site (`Sinclair2022`, FI-Hyy). No study found evaluates EC-derived
  PBLH against ERA5 and measurements across a network and all stabilities. `Helbig2021` names this gap.
- Expectations to test: ERA5 too deep in very stable conditions and evening transitions (`Sinclair2022`,
  `Arganaraz2026`); the sign of the daytime ERA5 bias varies between studies in Europe; surface-flux stable formulas
  scatter widely (`Vickers2004`, `Steeneveld2007`); slab models overestimate without subsidence/advection
  (`Pietersen2015`); FFP sensitivity to h has only been tested as ±20 % (`Kljun2015`).
- Reference choice per class: turbulence-based (Doppler lidar, `Manninen2018`) for EC-derived PBLH; radiosonde bulk Ri
  for ERA5; ceilometer MLH only late morning to mid-afternoon (`Schween2014`: aerosol-based height +300 to +600 m vs
  Doppler lidar at transitions).
