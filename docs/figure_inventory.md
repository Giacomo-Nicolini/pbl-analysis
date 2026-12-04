# Output inventory: tables, figures, stored footprint groups

State of `main` + `spec-15-footprint-summary`, 2026-11-12. Tables in `<output_dir>/tables/`, figures in
`<output_dir>/figures/` (png). `<site>` = station code, `<per>` = period suffix of a step-08 run (`_<year>` for the
reference year, `_<YYYY-MM>` for a test month). Figures are drawn from the same in-memory data as the table listed
next to them, not by reading the table back, except where noted (*reads tables*).

Recurring column groups:
- **metrics** (`pblh_metrics()`): `n, bias, mae, rmse, r_pearson, r_spearman, n_log, n_log_excluded,
  median_log_ratio, mad_log_ratio, frac_within_factor2, fb, nrmsd, p25_log_ratio, p75_log_ratio`. Long tables store
  them as `metric, value`.
- **pairing** (spec 13): `measured_provider_site, measured_distance_km, borderline`.
- **quantiles**: `p5, p25, p50, p75, p95` (or `median, p25, p75`), plus `n`.
- **field metrics** at r = 50/70/80/90 %: `area_<r>, xmax_<r>, edge_<r>`.

## Per site: steps 01–04, 11a

| Table | Grain (one row per) | Columns | Figures |
|---|---|---|---|
| `01_inputs_<site>` | input item | `site_id, item, value` | none |
| `01_check_inputs_<site>` | input variable | `site_id, variable, n_total, n_excluded, n_valid, pct_valid, n_out_of_range, min, max` | none |
| `02_cases_<site>` | PBLHmod case | `site_id, case`, u* filter (`n_ustar, ratio_only, cap_only, both, rejected, pct, interpolated, left_na`), `gt5km, gt10km`, L check (`checked, replaced, pct_L_from_L2, sign_inconsistent`), `pct_valid, gamma_source, gamma_median, n_constant_fallback` | none |
| `02_regimes_<site>` | case × regime (all, stable, unstable_diag, convective) | `site_id, case, regime, share`, quantiles | none |
| `03_variants_<site>`, `03_reproduction_<site>` | legacy variant × stratum × statistic | `variant, stratum, statistic, value` | `03_reproduction_`, `03_waterfall[_allrows]_`, `03_one_at_a_time[_allrows]_`, `03_diurnal_<site>` |
| `03_cleanset_vs_l2_<site>` | variable | `variable, both, na_cleanset_only, na_l2_only, median_abs_diff` | none |
| `04_metrics_<site>` | pair × stratum × metric (pairs 1, 2, 6 always; 3, 7, 8, 9 (PBLHmod-γEC, spec 17) when the case exists; 4, 4b, 5 ICOS operational with `--with-oper`; strata `all`, `regime=`, `season=`, `hour_utc=`) | `pair, stratum`, metrics (long) | `04_scatter_mod_era5_`, `04_logratio_by_hour_`, `04_logratio_by_cloud_<site>` (pair 1); `09_network_logratio*` (*reads tables*, via 09) |
| `04_diurnal_<site>` | season × UTC hour × variable | `season, hour_utc, variable, median, p25, p75, n` | `04_diurnal_by_season_<site>` |
| `04_H_metrics_<site>` | H pair × stratum × metric | `pair, stratum, metric, value` | `04_H_ec_vs_era5_<site>` |
| `04_gamma_850_700_<site>` | UTC hour × month | `hour_utc, month, median, p25, p75, n` | `04_gamma_850_700_<site>` |
| (none) | ERA5 cells | none | `04_era5_spread_<site>` |
| `11a_gamma_summary_<site>` | fit layer × season | `site_id, layer, season, n_days, n_valid, share_2_levels, share_implausible, share_too_few, gamma_p25, gamma_median, gamma_p75, r2_median, gamma_orog_median, ratio_to_0.01` | none (daily γ in `11_gamma_by_month_*`) |

## Measured MLH: steps 07, 07c, 10, 10b, 13a

| Table | Grain | Columns | Figures |
|---|---|---|---|
| `07_cloudnet_inventory` | site × product × instrument × month | `site, product, instrument_name, instrument_pid, month, n_files, size_mb, n_legacy, n_volatile, mean_coverage` | none |
| `07_cloudnet_files` | Cloudnet file | `uuid, filename, site, product, measurement_date, instrument_name, instrument_pid, size_bytes, checksum_sha256, version, pid, volatile, legacy, coverage, error_level, download_url` | none |
| `07c_profile_status_<site>` | season × UTC hour × profile status | `season, hour_utc, status, Freq` | none |
| `07c_qc_by_hour_season_{UTC,local}_<site>` | season × hour × qc | `season, hour, qc, Freq` | none |
| `07c_censoring_<site>` | season × UTC hour | `season, hour_utc, n_valid, n_censored, pct_censored` | none |
| `07c_precip_rule_sensitivity_<site>` | rule × season | `rule, season, pct_profiles_precip, n_qc0…n_qc3, n_na, median_mlh_m, pct_censored` | none |
| `07c_altitude_sensitivity_<site>` | altitude variant | `variant, z_min_m, n_halfhours, pct_qc_changed, pct_censoring_changed, pct_mlh_changed, median_mlh_diff_m, pct_profiles_status_changed` | none |
| `07_metrics_<site>` | pair × stratum × metric | `pair, stratum, metric, value, comparison_class, distance_class`, pairing | `07_scatter_`, `07_logratio_by_hour_<site>` |
| `07_diurnal_<site>` | season × UTC hour × variable | `season, hour_utc, variable, median, n` | `07_diurnal_by_season_<site>` |
| `07_censoring_<site>` | season × UTC hour | `season, hour_utc, n_usable, n_below, n_lower_bound, pct_below, pct_lower_bound, frac_mod_below_zmin.<pair>` | `07_censoring_<site>` |
| `07_lower_bound_<site>` | pair × regime × season | `pair, regime, season, n, frac_mod_below_bound, median_ratio` | none |
| `07_shallow_deep_<site>` | pair × season × regime | `pair, season, regime, n_qc1, frac_le_zmin_qc1, n_qc3, frac_below_bound_qc3, median_ratio_qc3` | none |
| `07_h_timing_<site>` | season × H series | `site_id, season, series, max_H, t_max_min`, `{morning,afternoon}_{0,20}pct[_utc]`, `lag_era5_min, t_max_utc` | none |
| `10_metrics_<site>` (aerosol) | pair × stratum set × stratum × metric (sets `window_convective`, `convective`; pair 6 also `all_regimes`; strata `all`, `season=`, `hour_utc=`) | `site_id, pair, stratum_set, stratum, metric, value, no_data_reason, comparison_class, distance_class, hour_note, fb_convention`, pairing; without a common period of PBLHmod and the measurement (FI-Lom): only this table, `n = 0` per pair × set, reason in `no_data_reason` | `10_scatter_<site>` (window convective, others faded) |
| `10_compression_<site>` | pair × stratum set | `site_id, pair, stratum_set, n, n_days, r_log`, `slope_sym[_lo,_hi], intercept_sym`, `ba_mean, ba_slope[_lo,_hi], ba_intercept`, `ts_slope, ts_slope_reverse, ts_intercept, n_boot`, terciles (`ref_q33, ref_q67, n_T1–3, mlr_T1–3, f2_T1–3`), `values_note, tercile_note, reference[, comparison_class]`, pairing | `10_scatter_`, `10_bland_altman_<site>` |
| `10_bland_altman_bins_<site>` | pair × stratum set × bin | `pair, stratum_set, bin, a_lo, a_hi, gm_m, n, median_d, q25_d, q75_d, frac_within_factor2`, pairing | `10_bland_altman_<site>` |
| `10_diurnal_<site>` (aerosol) | season × UTC hour × variable | `site_id, season, hour_utc, variable, median, p25, p75, n, x_utc`, pairing | `10_diurnal_by_season_<site>` |
| `10_censored_null_<site>` (FI-Hyy) | pair × regime set × tail | `site_id, pair, regime_set, tail, n, n_days, obs_share, obs_lo, obs_hi, sim_share, sim_lo, sim_hi, sim_bound, n_exact_pool, n_fallback_regime, n_fallback_all, tail_meaning, sim_note`, pairing | none |
| `10b_cases_window_<site>` | case × hour set | `case, hours`, metrics, `reference` | none |
| `10b_growth_clear_days_<site>` | season × AST hour × variable | `season, ast_hour, variable, n, median, q25, q75, n_clear_days` | `10b_growth_clear_days_<site>` |
| `10b_h0_<site>` | day | `day_id, sunrise_utc, h0_m, h0_method, h0_lag_halfhours, n_convective, first_h_bg_m, flag_no_h0, flag_bg_stopped_gap, season, bg_run, era5_blh_m, n_win, mlr_day` | none |
| `10b_h0_summary_<site>` | season | `season, n_days, h0_p05…h0_p95, frac_h0_B1, frac_h0_lt_50m, era5_p50, era5_p25, era5_p75, rho_h0_vs_day_logratio` | none |
| `10b_stopped_days_<site>` | item | `item, value, table` | none |
| `10c_fluxes_nee_columns` | station | `site_id, l2_folder, fluxes_file, fluxnet_file, has_NEE, has_NEE_DATA_FLAG, has_NEE_VUT_REF_QC, fluxes_nee_like, fluxnet_nee_ref, n_rows, n_NEE, n_NEE_DATA_FLAG, n_NEE_DATA_FLAG_0` | none |
| `13_qc_month_hour_<site>` | month × UTC hour | `month, hour_utc, n, share_good, median_good_m, p25_good_m, p75_good_m, share_lowest_good, share_window` | `13_qc_diurnal_`, `13_qc_share_good_`, `13_qc_lowest_<site>` |
| `13_qc_monthly_<site>` | year-month | `year_month, days_with_data, days_in_month, n, share_good, share_window, share_no_temp_overlap, median_midday_m, median_night_m, share_lowest_night, segment` | `13_qc_monthly_<site>` (with `13_qc_breakpoints`) |
| `13_qc_breakpoints_<site>` | breakpoint × side | `breakpoint, segment_after, side, n, share_good, median_midday_m, median_night_m, share_lowest_night` | `13_qc_monthly_<site>` |
| `13_qc_days_<site>` | year-month | `year_month, days, missing, polar_day, polar_night, missing_polar_day, missing_polar_night` | none |
| `13_qc_sun_<site>` | sun event × season × relative hour | `event, season, h_rel, n, share_good, median_good_m` | none |
| `13_qc_events_<site>` | intervention day | `date, in_file, share_bit4` | none |
| `13_qc_temp_overlap_<site>` | firmware group | `group, months, n_night, median_night_m, p10_night_m, p90_night_m, mode_night_m, share_lowest_night, median_midday_m` | none |
| `13_qc_proposed_exclusions_<site>` | proposed month | `year_month, share_window, share_good, reason` | none |

## Secondary measured sources: steps 14a, 14b, 14c (spec 14; internal, `tables/internal/`, `figures/internal/`)

| Table | Grain | Columns | Figures |
|---|---|---|---|
| `14_skyvue_days_<site>` (14a) | SkyVUE day (complete pair, or one file only) | `day, csv, csv_layout (full / short), csv_header (present / missing: layout of message <id>), message_id (006 / 004), mlh_note ("no MLH option (message 004)"), n_truncated_dropped (TXT fragments dropped, last or mid-file), fragment_pos (after record k (byte b)), n_csv_dropped, csv_dropped_utc (time stamps of the dropped CSV rows, UTC) (close-out 2026-11-19), n_fragment_tied, n_pair_mismatch_dropped, pair_mismatch_utc, pair_mismatch_check (fix-14a June 2026), n_csv, n_txt (as read; TXT after dropping fragments), n_records, n_crc_fail, n_mlh1, n_mlh2, n_mlh3, profile_check, n_profile_records_checked, max_rel_diff_profile, scale_pct, n_gates, resolution_m, tilt_deg, interval_s_median, first_utc, last_utc, skip_reason, error`; csv_header, n_truncated_dropped, fragment_pos also on failed and skipped days | none |
| `14_blview_files_<site>` (14b) | BL-View file | `file, version, sw_version, n_profiles, first_profile_utc, last_profile_utc, n_hours, n_hours_valid, n_inconsistent, date_stamp_matches_utc, location_utc_offset, error` | none |
| `14_blview_versions_<site>` (14b) | BL-View version (`3.1.1, 3.1.2, 3.2.2, no_mlh, error`) | `version, n_files, n_files_no_valid, first_utc, last_utc, n_hours, n_hours_valid, share_valid, n_days_valid, n_q1, n_q2, n_q3, n_inconsistent` | none |
| `14_blview_overlap_<site>` (14b) | version kept × version dropped | `version_kept, version_dropped, n_hours, n_differ` | none |
| `14_lag_<site>[_tz322]` (14c) | series × reference (`pblhmod_default`, `era5_blh_center`) × season (incl. `all`) × lag (−3 … +6 h); BL-View series on the main quality set plus `blview_allq`, `blview_q3` (fix-15) | `site_id, series, reference, season, lag_h, n, n_days, r, quality_set` | `14_lag_<site>[_tz322]` |
| `14_lag_best_<site>[_tz322]` (14c) | series × reference × season (one row each, fix-14c) | `site_id, series, reference, season, best_lag_h, r_best, r_lag0, n_best, quality_set` | none |

Suffix `_tz322`: run with `--blview-322-tz` (BL-View 3.2.2 stamps re-read as local time; diagnostics only); applies to every 14c table and figure of that run. Refused since fix-14a item 11 when the standard file is already time-corrected (`x_time_shift_h`); the plain CZ-Lnz tables then show the corrected stamps (expected lag 0 h).
| `14_diurnal_clear_<site>` (14c) | series (measured series, `pblhmod_default`, `era5_blh_center`) × season × UTC hour | `series, season, hour_utc, median_m, n` | `14_diurnal_clear_<site>` |
| `14_window_metrics_<site>` (14c) | series × source (PBLHmod, ERA5) × quality set (BL-View: `q_ge2` main, `all` / `q3` sensitivity, `q1` / `q2` classes, fix-15; otherwise `all`) | `site_id, series, source, quality, quality_role, n_days`, metrics, `note` | none |
| `14_skyvue_layers_hourly_<site>` (14c, DE-Tha) | series (layers 1–3, PBLHmod, ERA5) × UTC hour | `series, hour_utc, median_m, median_conf, mean_share_conf3, n` | `14_skyvue_layers_hourly_<site>` |

Standard files (not tables): `<site>__tud_skyvue_mlh`, `<site>__vaisala_blview_mlh` (`docs/specs/standard_format.md`).

## γ evaluation: step 11 (spec 11 D, amendment 1)

| Table | Grain | Columns | Figures |
|---|---|---|---|
| `11_gamma_cases_metrics` | site × case × reference × stratum set (`<set>:<season>` for seasons) × metric | `site_id, case, reference, stratum_set, metric, value, note`; metrics `n, bias, median_log_ratio, mad_log_ratio, frac_within_factor2, r_spearman, fb, nrmsd, n_days, mlr_lo, mlr_hi, slope_sym[_lo,_hi], ba_slope[_lo,_hi]` | `11_gamma_cases_<site>` (`default`, `clim`), `11s_ref_gamma_cases_<site>` (`gamma_med`, `gamma_site`, reference γ) |
| `11_gamma_cases_season` | site × case (incl. `era5_blh_center`) × reference × set × season | `site_id, case, reference, stratum_set, season, n, n_days, median_log_ratio, mlr_lo, mlr_hi, frac_within_factor2, fb, nrmsd, r_spearman, slope_sym, low_n, distance_class, borderline, note` | none |
| `11_gamma_decision` | site | `site_id, reference, method_class, stratum_set, distance_km, distance_class, borderline, period_start_utc, period_end_utc, status, no_data_reason` (`status`: `ok`, `era5_only`, `no_overlap`, `error`, `error_growth`); per case `<k>`: `n_<k>, n_days_<k>, mlr_<k>, mlr_lo_<k>, mlr_hi_<k>, low_n_<k>, season_max_<k>, season_max_mlr_<k>, season_max_n_days_<k>, era5_mlr_<k>, era5_n_<k>` (the last two not for `era5_blh_center`); `note` | `11_gamma_decision` |
| `11_gamma_regime_heights` | site × case × regime | `site_id, case, regime, share, n, share_B2, share_B3, p25_m, median_m, p75_m, median_gamma_bg, median_gamma_n` | none |
| `11_gamma_censored_null` | site × case × regime set × tail (FI-Hyy) | as `10_censored_null` without notes and pairing, plus `case` | none |
| `11_gamma_daily_vs_clim` | site | `site_id, n_days, median_abs_rel_dev, share_outside_25pct, sd_daily, sd_clim` | `11_gamma_by_month_<sites>` |
| `11_growth_clearday_<site>` | season × AST hour × variable | `site_id, reference, season, ast_hour, variable, n, median, q25, q75, n_clear_days` (paired: hours with every value valid) | `11_growth_clearday_<site>`, `11s_ref_growth_clearday_<site>` (G 2026-11-26: unpaired display, not drawn from the table: model and ERA5 from all clear-day hours, measured from its own exact values; measured median only for hours with n ≥ 10, 1–9 values as open points; lines break at missing hours; Cloudnet: band with the share of usable half-hours with qc 1 (below z_min) and qc 3 (lower bound) per hour; `growth_display_data()`, `plot_growth_clearday()`; same for the `17_` figures) |

## EC-derived γ: steps 17a, 11 (`--prefix=17`), 17b (spec 17)

Step 02 also writes the cases `gamma_ec`, `gamma_ec_daily` (second pass, after 17a) and, on request, `gamma_g002` …
`gamma_g012` (rows of `02_cases_<site>`, `02_regimes_<site>`; with `--cases` the rows of the other cases are kept).
Step 04 writes the standard file `pblhmod_gamma_ec` and pair `9_pblhmod_gamma_ec_vs_era5_center` of `04_metrics_<site>`
when the `gamma_ec` output exists.

| Table | Grain | Columns | Figures |
|---|---|---|---|
| `<derived_dir>/gamma_ec/<site>_daily` | day with daylight | `date, window_start_utc, window_end_utc, n, n_tsonic, gamma_A, gamma_B, r2_A, r2_B, rmse_A, theta0_A, theta_rise, q_total, h0, clear_index, gamma_A_bound, flags, used, gamma` | `17_gamma_benchmark` (site median) |
| `<derived_dir>/gamma_ec/<site>_monthly` | calendar month | `site_id, month, median, p25, p75, n_days, n_fitted, n_flagged` (layout of the ERA5 monthly table) | `17_gamma_ec_vs_era5*` |
| `<derived_dir>/gamma_ec/<site>_ebr` | site | `site_id, period, n_rows, ebr, n_rows_no_g, ebr_no_g, g_available, months` | `17s_gamma_ec_ebr` |
| `17a_gamma_ec_summary_<site>` | site | `site_id, label, n_days, n_fitted, n_used, gamma_A_median, gamma_A_p25, gamma_A_p75, ratio_B_A_median, r2_A_median, n_tsonic_rows, n_bound_low, n_bound_high, share_clear_unknown, months_with_value, ebr, ebr_no_g`, `n_<flag>` per excluding flag | none |
| `17_gamma_cases_metrics`, `17_gamma_cases_season`, `17_gamma_decision`, `17_gamma_regime_heights`, `17_gamma_censored_null`, `17_gamma_daily_vs_clim`, `17_growth_clearday_<site>` | as the `11_` tables (script 11 with `--prefix=17`; cases `default, clim, gamma_med, gamma_site, gamma_ec, gamma_ec_daily` and the grid) | as the `11_` tables | `17_gamma_decision`, `17_gamma_cases_<site>`, `17_growth_clearday_<site>` (PBLHmod, PBLHmod-clim, PBLHmod-γEC, ERA5, measured), `17s_ref_*` |
| `17_gamma_benchmark` | measured site | `site_id, stratum_set, gamma_best, gamma_best_lo, gamma_best_hi, n_days, gamma_ec_median, gamma_ec_p25, gamma_ec_p75, gamma_ec_n_days, gamma_site, gamma_med, gamma_default, ec_in_best_interval` | `17_gamma_benchmark` |
| `17_gamma_benchmark_curve` | measured site × grid γ | `site_id, stratum_set, gamma, median_log_ratio, mlr_lo, mlr_hi, n_days` | none |
| `17_gamma_ec_vs_era5` | site × month | `site_id, month, gamma_ec, gamma_ec_p25, gamma_ec_p75, n_days_ec, gamma_era5, n_days_era5, ratio_ec_era5` | `17_gamma_ec_vs_era5`, `17_gamma_ec_vs_era5_seasonal` |
| `17_gamma_ec_sites` | site | `site_id, n_used_days, months_with_value, share_months, gamma_ec_site, gamma_era5_site, ratio_ec_era5, ratio_B_A, ebr, ebr_no_g, ebr_n_rows, g_available` | `17s_gamma_ec_ebr` |
| `17_gamma_ec_vs_era5_off2h`, `17_gamma_ec_sites_off2h`, `17a_gamma_ec_summary_off2h_<site>` (supplement, G 2026-11-26) | as without the suffix | as without the suffix; fits with the fit start 2 h after the first positive heat flux (`17a --start-offset-h=2`, tables in `<derived_dir>/gamma_ec_off2h/`, never read by step 02) | `17_gamma_ec_vs_era5_off2h`, `17_gamma_ec_vs_era5_seasonal_off2h`, `17s_gamma_ec_ebr_off2h` |
| `17_gamma_ratio_vs_height` (supplement, G 2026-11-26) | site × fit-start offset | `site_id, offset_h, n_used_days, months_with_value, gamma_ec_site, gamma_era5_site, ratio_ec_era5, ebr, ebr_no_g, ec_height_m, canopy_height_m, zm_m, igbp` (heights = medians on the used days; zm = EC height − 2/3 hc) | `17s_gamma_ratio_vs_height` (one panel, G 2026-11-27: ratio vs zm, log axes, colour = land-cover group (crop / grass incl. CSH, DBF, ENF / MF / EBF, wetland), filled +0 h, open +2 h, segment per site, line at 1, repelled labels for standard-fit ratio < 1.5 or > 3.2; caption: Spearman rho with zm and group medians per offset; redraw from the table with `scripts/17r_gamma_ratio_height_figure.R`) |
| `17_network_logratio` | site × pair (1, 6, 9) × stratum (`all`, `regime=convective`, `regime=stable`) × metric | `site_id, pair, stratum, metric, value` | none |
| `17_gamma_ec_bracketing` | site × zm/L class × day/night (margins `all`) | `site_id, regime, daynight, n, share_outside, share_below, share_above, median_dist_ln, p90_dist_ln` | none |

Figures: `17_gamma_benchmark` (per measured site γ_best with its bootstrap interval, the γEC site median with p25–p75,
the ERA5 site median; vertical lines 0.01 K m-1 and `gamma_med`); `17_gamma_ec_vs_era5` (monthly γEC vs ERA5, all
sites, log axes, 1:1); `17_gamma_ec_vs_era5_seasonal` (per site, γEC median with p25–p75 and the ERA5 climatology by
month); `17s_gamma_ec_ebr` (γEC / γERA5 vs the energy-balance ratio, diagnostic). PC test outputs carry the label
"test" (17a summary column `label`, 17b captions).

## Footprints: steps 08a, 08, 08c, 08t, 08v

| Table | Grain | Columns | Figures |
|---|---|---|---|
| `08_coverage_<site>[<per>]` | case × validity set × stratum (`all`, `daynight=`, `regime=`, `season=`) | `case, set, stratum, n_rows, n_with_h, n_inputs, n_valid, n_valid_qc, n_valid_qc_used, n_valid_qc_h, n_h_lt_zm, n_h_le_10`, `fail_code_{h10,ustar01,stab,nonneg}`, `fail_domain`, `fail_k_{rsl,el,stab}`, `fail_e_{rsl,el,tower,stab,ustar}` | none (`08_coverage_<site>` is drawn from the 08a input object, not this table) |
| `08_year_counts_<site>` | calendar year | `site_id, year, n_usable, n_months, n_measured, n_valid_qc, n_months_valid_qc` | none |
| `08_etc_multiplier_<site>` | site | `site_id, m_etc, m_loop, m_used, m_source, n_rows, zm_over_z0_median, zm_over_z0_min, n_rejected, n_rejected_loop, override_reason` | none |
| `08_nee_qc_<site>` | site (`year` NA) and year | `site_id, year, nee_qc_source, has_vut, has_cut, n_vut_qc, n_fluxnet, n_qc, n_qc0, n_qc_gapfilled, n_nee_good, n_used, status` | none |
| `08_ustar_check_<site>` | year × period | `site_id, year, period, n_good, n_ustar_filtered, n_gapfilled, pct_ustar_filtered_gapfilled, pct_gapfilled_explained_by_ustar` | none |
| `08_halfhour_metrics_<site><per>` | case × reference × set × subset × quantity (`x_peak, x_50…x_90`) × stratum × level (strata `all, daynight, hour, regime, season, zl_class, zmh_class`) | `case, reference, set, subset, quantity, stratum, level, n, median_lr, p25_lr, p75_lr, share_gt10, share_gt25, median_elasticity, median_dta_pp, p90_abs_dta_pp` | `08_dx80_by_zmh_`, `08_dx80_diurnal_<site><per>` (from the chunk `_hh` files) |
| `08_topaffected_<site><per>` | set × group (`all, top25, top10`) | `set, group, n, abs_lr_threshold, share_stable, share_unstable_diag, share_convective, share_night, share_removed_by_qc, share_removed_by_qc_or_used, share_removed_by_h_qc` | `08_topaffected_<site><per>` |
| `08_climatology_<site><per>` | case × period (`month`, `year`) × stored group (below), with `daynight` `day`, `night`, `all` | `case, period, period_type, set, subset, daynight, rowset, n, share80_in_target_area, f_domain, f_target_area`, field metrics, `jaccard80_vs_pblhmod` | `08_clim_contours_<site><per>` (80 % regions from the chunk climatologies) |
| `08_target_area_<site><per>` | case × set × subset × stratum (`all, daynight, zl_class`) × level | `case, set, subset, stratum, level, n, p10_ta_pct, median_ta_pct, p90_ta_pct, median_f_domain_pct, share_edge_90, share_f_domain_lt90, n_common, p10_dta_pp, median_dta_pp, p90_dta_pp` | none |
| `08_rebmann_<site><per>` | case × set × subset × row set | `case, set, subset, rows, n, share_ta90_case, share_ta90_pblhmod, share_cif80_case, share_cif80_pblhmod, pass_ta90_case, pass_ta90_pblhmod, verdict_differs` | none |
| `08_anchor_<site><per>` | case (±20 %) × set × z/L class | `case, set, zl_class, n, median_dxmax_pct, p90_abs_dxmax_pct, median_dfymax_pct, kljun_abs_dxmax_pct, kljun_abs_dfymax_pct` (one note row at sites without anchors) | none |
| `08_reference_years` (09) | station | `site_id, year, n_usable, n_months, n_measured, n_candidates, reason, rule, approved_year` | none |
| `08_target_area_masks[_check]` | station | `site_id, n_layers, layers, n_polygons, old_mask, old_n_layers_attr, cells_old, cells_new, area_old_m2, area_new_m2, first_layer, area_first_layer_m2, same, n_chunks, n_done, n_invalidated` | none |
| `08v_ffp_verify_<site>` | check part × quantity | `part, quantity, n, n_code_error, max_abs_diff, max_rel_diff, median_rel_diff, seconds_per_halfhour_code_A, seconds_per_halfhour_field_B` | none |
| `09_chunks_summary` (08c) | site | `site_id, n_chunks, n_halfhours, cpu_hours, max_est_min` | none |
| `08_storage_{sizes,metrics,summary}` (`scripts/dev/`) | storage option tests (spec 08, closed) | see the files | none |

`08_coverage_<site>` (figure): monthly share of valid half-hours per case, set × subset, from the 08a input object.

## Network collection: step 09 (reads the per-site tables; `09_network_record_start` also the step-04 standard files; the `09_network_fp_*` tables the footprint input tables and hh chunks of the reference years, spec 15)

| Table | Grain | Columns | Figures |
|---|---|---|---|
| `09_network_run_status` | site × step | `site_id, step, state, start, end, exit_code, git_commit` | none |
| `09_network_inputs` | site | `site_id, file_fluxes, file_fluxnet, file_meteo, reference_start_utc, reference_end_utc, n_halfhours, n_excluded, n_fluxes, n_fluxnet, n_meteo, meteo_ta_levels, zm_min_m, zm_max_m, hc_min_m, hc_max_m, units_checked, era5_first_utc, era5_last_utc, era5_n_hours, era5_n_valid, era5_cell_dist_km` | none |
| `09_network_era5_cells` | site | `site_id, site_lat, site_lon, site_altitude_m, cell_lat, cell_lon, cell_dist_km, orog_m, dalt_m, lsm, sdor_m, orog_min_m, orog_max_m, lsm_min, lsm_max, sdor_max_m, n_cells` | none |
| `09_network_era5_metrics` | site × pair (1, 2, 6, 7, 8) × stratum (`all`, `regime=`) × metric | `site_id, pair, stratum, metric, value` | `09_network_logratio_<n>sites` (pairs 1, 6), `09_network_logratio_supp_<n>sites` (also 7, 8) |
| `09_network_regimes` | site × case (`default, clim, gamma_med, gamma_site`) × regime | as `02_regimes` | none |
| `09_network_filters` | site × case | as `02_cases` | none |
| `09_network_gamma_monthly` | site × month | `site_id, month, median, p25, p75, n_days, n_flagged` | none |
| `09_network_gamma_summary` | month | `month, n_sites, median, p25, p75, n_sites_2_levels` | none |
| `09_network_gamma_site` | site | `site_id, gamma_site, n_days` | none |
| `09_network_footprint_coverage` | site × case × set × stratum | `site_id` + `08_coverage` columns | none |
| `09_network_nee_qc` | site × year | `site_id` + `08_nee_qc` columns | none |
| `09_network_etc_multiplier` | site | `site_id, m_loop, m_used, m_source, n_rows, n_rejected, n_rejected_loop, zm_over_z0_median, zm_over_z0_min, override_reason, reference_year` | none |
| `09_network_flags` | site × flag | `site_id, flag, detail` | none |
| `09_network_fp_target_area` (spec 15; `#` header) | scope (`site`, `network_pooled`, `network_site_median`) × site × set (`etc`, `kljun_norsl`) × subset (`valid`, `valid_qc_used`) × pair × regime (zm/L class or `all`) × day/night (or `all`) | `scope, site_id, set, subset, pair, case_a, case_b, regime, daynight, n, n_sites, p10_pp, median_pp, p90_pp, median_ta_a_pct, median_ta_b_pct` (difference = a − b, pp; rows `common_pe` of the three cases) | `09_fp_ta_diff`, `09s_fp_kljun_norsl_ta_diff`, `09s_fp_valid_ta_diff` |
| `09_network_fp_fetch` (spec 15) | as `09_network_fp_target_area` | `scope, site_id, set, subset, pair, case_a, case_b, regime, daynight, n, n_sites, p10_lnratio, median_lnratio, p90_lnratio, median_x80_a_m, p90_x80_a_m, median_x80_b_m, p90_x80_b_m` | `09_fp_fetch_ratio`, `09s_fp_*_fetch_ratio` |
| `09_network_fp_topaffected` (spec 15) | selection × scope × site × set (`etc`, `kljun_norsl`, `kljun`) × pair | `scope, site_id, set, pair, n_rows, threshold_pp, n_top, share_unstable, share_neutral, share_stable, share_regime_stable, share_regime_unstable_diag, share_regime_convective, share_night, share_DJF, share_MAM, share_JJA, share_SON, share_removed_by_qc, share_removed_by_qc_or_used, selection` (`abs_ta_diff (spec 15)`, or `abs_lnx80_era5_pblhmod (step 08)` = aggregation of the per-site `08_topaffected`) | `09_fp_topaffected`, `09s_fp_kljun_norsl_topaffected` (pair ERA5 − PBLHmod; network bar = pooled shares, fix-14c) |
| `09_network_fp_icos_criteria` (spec 15) | site × set × subset × case | `site_id, set, subset, case, n, share_ta90, pass_ta90, n_stable, share_ta90_stable, pass_ta90_stable, share_ta80, n_lab, icos_lab_share, icos_lab_pass, ta90_differs, ta90_stable_differs, icos_lab_differs` (Rebmann et al. 2018 pp. 475, 487; ICOS labelling rule (ETC) on `valid_qc`) | `09_fp_icos_criteria`, `09s_fp_*_icos_criteria` |
| `09_network_fp_exceptions` (spec 15) | site × pair × crossed stratum with \|p10\| or \|p90\| > 5 pp (main set `etc`, subset `valid_qc_used`) | `site_id, set, subset, pair, regime, daynight, n, p10_pp, median_pp, p90_pp, smaller_case, median_h_a_m, median_h_b_m, threshold_pp, min_n, status` (`exception` if n ≥ `min_n` = 50, else `below_min_n`: listed after the exceptions, not flagged; close-out 2026-11-19) | sites with a `status = exception` cell marked " *" in the `09_fp_*` / `09s_fp_*` figures |
| `09_network_fp_site_order` (close-out 2026-11-19; `#` header) | site | `site_id, igbp, median_h_pblhmod_m, order` (IGBP, then median PBLHmod h of `common_pe`, `etc` / `valid_qc_used`) | site axis of the `09_fp_*` / `09s_fp_*` figures; read by `scripts/09r_fp_figures.R` (re-render from the tables) |
| `09s_gamma_site` (spec 15) | site | `site_id, igbp, gamma_site, p25, p75, p10, p90, n_days, n_months, months_used` (K m-1) | `09s_gamma_site` |
| `09s_gamma_network` (spec 15) | one row | `gamma_med, gamma_med_lo95, gamma_med_hi95, gamma_med_pooled, site_median_min, site_median_max, n_sites, n_days, n_boot, seed` | `09s_gamma_site` (line and band) |
| `09_network_record_start` | site | `site_id, labelling_date, first_valid_utc, last_valid_utc, n_valid` (EC record start = ICOS labelling date, local date of the first valid `pblhmod_default` value; G 2026-11-12, spec 14; reads the step-04 standard file, not a per-site table) | none (supplement table) |

fix-15 (spec 15 amendment 1): the `09_fp_*` / `09s_fp_*` figures carry a short wrapped subtitle and a caption (site order, network bar, the " *" exception mark); `*_icos_criteria` uses shapes per case (style table column `shape`) and a vertical dodge.

Derived (not in `tables/`): `<derived_dir>/gamma/network_gamma.csv`, one row: `gamma_med, gamma_med_pooled, n_sites,
n_days, sites`.

## Footprint uncertainty: steps 16a, 16b, 16c (spec 16, phase 5b)

Six sites (`config/footprint_mc_sites.txt`), reference year, stratified sample (zm/L class × day/night). Derived:
`<derived_dir>/footprint_mc/<site>_draws.rds` (sample, weights, base inputs, spec-15 values, design-B deviates, seed),
`chunk_list.csv`, `h_empirical_sigma.csv`, `<site>/<site>_<part>_runs.csv.gz` (one row per run) and `_meta.rds`.
Every table has a `#` header (definitions, units, seed).

| Table | Grain | Columns | Figures |
|---|---|---|---|
| `16_oat_<site>` | sampled row × run (base, each input at −1σ / +1σ; hc and z0 also with validity `rsl_off`, spec 16 amendment 1; design A) | `row_id, timestamp_start_utc, stratum, w_row, valid_qc, valid_qc_used, input, side, validity, valid_etc, fail, rsl_fail, valid_run, ffp_ok, ta_pct, d_ta_pp, x80_m, d_lnx80, base_diff_pp, base_diff_x80_m` | `16_input_ranking`, `16_input_ranking_x80`, `16s_validity_flips` |
| `16_mc_<site>` | design-B row × h option (`h_pct30`, `h_empirical`) | `row_id, stratum, h_option, n_draws, n_valid, share_invalid, ta_p05, ta_p16, ta_p50, ta_p84, ta_p95, lnx80_p05 … lnx80_p95, width_ta_pp, width_lnx80, valid_qc, valid_qc_used` | `16s_mc_width` |
| `16_attribution_<site>` | stratum (six and `all`) × h option × response (`ta_pp`, `lnx80`) × input | `stratum, h_option, response, input, share, r2, n` | none |
| `16_network_uncertainty` | kind (`oat_1sigma`, `source_effect`, `joint_width`, `ratio`) × scope (site, network) × site × stratum (six and `all`, stratum-weighted) × quantity (`ta_pp`, `lnx80`) × item (inputs; `hc|rsl_off`, `z0f|rsl_off`) | `kind, scope, site_id, quantity, item, stratum, n, median, p25, p75, share_gt_1s, share_gt_2s, share_rsl_flip` | `16_input_ranking`, `16_input_ranking_x80` |
| `16_icos_uncertainty` | site × h option × case × criterion (`rebmann_ta90`, `icos_lab_ta70`) | `site_id, h_option, case, criterion, threshold_share, share_base, pass_base, share_p05, share_p50, share_p95, prob_pass, uncertain, n_rows, n_draws, method` | none |

Figures: `16_input_ranking` (paper candidate, Results 3.2) and `16_input_ranking_x80`: 1σ effect per input and
stratum (facets regime × day/night), sites small points, network large point with the IQR over sites, network
median |ERA5 − PBLHmod| (and |PBLHmod-clim − PBLHmod|) as reference lines; hc and z0 from the runs without the
`etc` roughness-sublayer test ("rsl test off", spec 16 amendment 1); one legend below the panels (inputs by colour,
source references as lines); the caption lists the sites with their reference years and names the site × input cells
whose runs fail the test under `etc` (close-out 2026-11-19: no network median flip share in the figure);
`16s_mc_width`: joint 1σ width vs |ERA5 − PBLHmod| per row (log-log, 1:1); `16s_validity_flips`: per site (one panel
each), share of the runs at −1σ and +1σ invalid under `etc` by input, stratum-weighted (`w_row`), with the share
failing the roughness-sublayer test in brackets (close-out 2026-11-19; before: pooled over sites by stratum). Titles
say "reference year per site". PC smoke-test outputs carry "test, one month" in the headers and subtitles.
`16c --from-tables=DIR` redraws `16_input_ranking`, `16_input_ranking_x80` and `16s_validity_flips` from collected
tables (`w_row` missing in tables before the close-out: weights from the eligible rows per stratum of
`09_network_fp_target_area`, set `etc`, subset `valid`, checked against the sample).

## Spec 19: why the PBLH source changes the footprint at CH-Dav and IT-Ren (`scripts/19a_site_descriptors.R`)

Rows of the reference year: spec-15 `common_pe` (set `etc`; subsets `valid_qc_used`, `valid`); `row_basis`
`flags_only` (no chunks: valid by the 08a flags, footprint values NA) only in local tests. Every table has a `#`
header (definitions, units).

| Table | Grain | Columns | Figures |
|---|---|---|---|
| `19_site_descriptors` | site × variable × subset × stratum (regime `all`, `unstable`, `neutral`, `stable`, `neutral_stable` × day/night/`all`); site-level variables (terrain, tower, u* threshold source, year) with subset/regime/daynight empty | `site_id, block, variable, unit, subset, regime, daynight, value, value_chr, row_basis` | `19s_alpine_drivers` |
| `19_row_level` | site (selected) × stratum (`neutral_night`, `stable_night`, `neutral_stable_night`) × response (`ta_diff_pp`, `lnx80_era5_pblhmod`) × predictors (`ln_h_era5_pblhmod`, `zm_h_era5`, `both`) | `site_id, stratum, response, predictors, n, r2, coef_1, coef_2` | none |
| `19_row_level_rows` | night row (neutral, stable) of the selected sites (figure data) | `site_id, zl_class, ta_diff_pp, lnx80_era5_pblhmod, ln_h_era5_pblhmod, zm_h_era5` | `19s_row_level` |
| `19_night_flows` | site × day/night × 30° direction bin (half-open, bin 0 = 345–15°) | `site_id, daynight, dir_bin, dir_from, dir_to, n, share` | `19s_night_flows` |
| `19_night_closeness` | site × source (PBLHmod, ERA5) × stratum, from `07_metrics_FI-Hyy` and `10_metrics_<site>` (window_convective) | `site_id, table, source, stratum_set, stratum, n, median_log_ratio, mad_log_ratio, bias_m` | none |
| `19_spec15_check` | site × regime × day/night (era5 − pblhmod, `etc`, `valid_qc_used`) | `site_id, regime, daynight, n, p10_pp, ta_diff_n, ta_diff_p10, n_equal, p10_diff_pp` | none |

Figures (supplement): `19s_alpine_drivers`: x = night (neutral + stable) median ln(PBLHmod / ERA5), y = p10 of
TA(ERA5) − TA(PBLHmod) on stable nights and on neutral nights (two panels), colour = EC height, size = max sub-grid
orography SD of the 9 ERA5 cells; second row (G 2026-11-27): x = night (neutral + stable) p90 of zm / h ERA5 (log),
colour = orography SD, size = EC height; open symbols = fewer than 50 rows, repelled labels for |p10| > 2 pp and CZ-BK1, IT-MBo,
FR-Lqu, dashed line at −5 pp; `19s_row_level`: night rows of the selected sites (facets), TA difference against
ln(h ERA5 / h PBLHmod), colour = zm / h ERA5 (log scale); `19s_night_flows`: day and night wind-direction polar
histograms of CH-Dav, IT-Ren, DE-Tha, CZ-BK1, IT-MBo, BE-Bra. `19a --from-tables=DIR` redraws the three figures from
the collected tables.

## Spec 18: PBLH source and EC fluxes (`scripts/18a_pblh_ec_site.R` per site, `scripts/18b_pblh_ec_collect.R`)

Per-site tables `18_<part>_<site>.csv` (18a) are bound by 18b into the tables below (`site_id = network`: median over
sites, with `n_sites`). Sources: `era5_blh_center`, `pblhmod_default`, `pblhmod_clim`, the measured primary source.

| Table | Grain | Columns | Figure |
|---|---|---|---|
| `18_variables` | site | `n_<VAR>` (FLUXES), `n_fn_<VAR>` (FLUXNET HH; NA = column absent), `n_profile_levels, has_sc, n_sc_profile, n_sc_flag1, n_sc_flag_other, sc_check_n, sc_check_share, storage, n_excluded, n_before_labelling, ustar_agree_night_{n, n_both, n_thr_only, n_qc_only, n_neither, agreement}, ustar_thr_source, n_rows, first_utc, last_utc, labelling_date, reference_year, zm_median_m, ec_height_median_m, canopy_height_median_m, igbp, measured_source, measured_type, n_h_era5, n_h_pblhmod, n_h_clim, n_h_meas_exact, part_1..6, sec_part_1..6, sec_total, stable_night_gt25_sources, stable_night_max_share` | none |
| `18_sl_share` | site × source × row_basis (`common`, `own`) × daynight × zl × season (each with `all`) | `share_gt_0.05, share_gt_0.1, share_gt_0.2, zm_h_median, zm_h_p90, n, n_censored_below, n_lower_bound` (measured: Cloudnet only) | `18_sl_share` |
| `18_sl_share_flags` | site | `sources, max_share` (stable-night share zm/h > 0.1 above 25 %) | none |
| `18_ustar_cross` | site × source × filter_def (`threshold`, `qc`) | `n, n_filt_above, n_filt_below, n_pass_above, n_pass_below, share_above, share_filtered, share_above_removed, share_pass_above` | none |
| `18_nee_residual` | site × source (ERA5, PBLHmod) × flux (`NEE`, `FC`) × measure (`abs`, `rel`) × stratum (`cell` = u* bin × TA tercile, `ustar_bin`, `all`) | `ustar_bin, ta_tercile, n_above, n_below, n_nights, median_above, median_below, diff, lo90, hi90, valid` | `18_nee_residual` |
| `18_storage_h` | site × part (`accumulation`, `release`, `accumulation_bin`, `sc_share`) × source × stratum | `n, statistic (spearman_rho, median), value` | `18_storage_h` |
| `18_storage_nights` | site × night | `night_id, date, ref_year, n_rows, cov, accum, zm_m, h_night_<source>, release, dh_<source>` | `18_storage_h` |
| `18_panofsky` | site × source × row_basis (`own`, `common_models`, `common_with_measured`) | `n, median_log_ratio, median_abs_log_ratio, median_abs_dev, slope, rank` | none |
| `18_panofsky_rank` | row_basis × source | `n_sites, n_first, share_first` | none |
| `18_panofsky_bins` | site × source × −h/L bin | `x_mid, n, sv_ustar_median` | `18_panofsky` |
| `18_scf_h` | site (and network) × source × x_var (`zm_h`, `neg_h_L`) × bin × scf_var | `n, median, x_mid` | `18s_scf_h` |

Figures: `18_sl_share` (stable-night share zm/h > 0.1 per site, three model sources side by side, sites ordered by
zm, line at 25 %); `18_nee_residual` (per site, median residual difference above − within the surface layer by u*
bin and overall, ERA5 and PBLHmod, 90 % interval; sites ordered by the ERA5 stable-night share; sites without a valid
cell named in the caption); `18_storage_h` (night accumulation against night median h, log x, ERA5 and PBLHmod,
binned medians, facets by site); `18_panofsky` (binned σv/u* against −h/L per source, six sites, Panofsky curve);
`18s_scf_h` (supplement; SCF against zm/h and −h/L, sites grey, median over sites, h = ERA5). Captions name the h
source and the circularity note where PBLHmod is shown; `18b --label=` appends a run label (local test: "test: 4
local sites").

**Spec 18 amendment 1** (2026-12-04; 18a writes six more per-site tables; 18b `--out=DIR` writes to a new folder, the
first-run tables stay; `18_variables` gains `n_H`, `n_fn_PA_F`, `part_A`, `part_B`, `part_C`, `part_D`, `part_D2` and
their `sec_part_*`):

| Table | Grain | Columns | Figure |
|---|---|---|---|
| `18_panofsky_v2` | site × variant (`main`, `all_hourly`, `meas_halfhour`) × source × row_basis | `n, n_days, a, a_lo90, a_hi90, b, b_lo90, b_hi90, b_ref, b_over_ref, b_ref_in_ci, partial_r2, pr2_lo90, pr2_hi90, null_pr2_median, null_pr2_p95, pr2_improvement, pr2_share_beaten, lr_score, null_lr_median, lr_improvement, lr_share_beaten, a_rob, b_rob, partial_r2_rob, n_perm, rank_improvement, rank_raw` | `18_panofsky_v2` (b) |
| `18_panofsky_v2_rank` | variant × row_basis (not `own`) × source (measured pooled) | `n_sites, n_first, n_first_raw, n_beats_null, n_lr_beats_null, median_pr2_improvement, median_partial_r2, median_b, n_b_ref_in_ci` | none |
| `18_panofsky_v2_bins` | site × source × decile of the fitted value (variant main, own rows) | `n, fitted_median, observed_median` | `18_panofsky_v2` (a) |
| `18_storage_share` | site (and network) × source (ERA5, PBLHmod) × statistic (`median_ratio`, `ratio_of_sums`, `abs_share`; spec 18 amendment 1 §B2) × row_set (`ustar_passed`, `all_night`) × zm_h_class (`all`, `zm_h_le_0.1`, `zm_h_gt_0.1`) | `n_rows, n_nights, value, lo90, hi90, share_sc_neg, sum_sc, sum_nee, sum_abs_sc, sum_abs_fc, share_night_median, n_nights_median, night_min_mean, night_min_rows, nee_min_abs` (network rows: `n_sites`, medians of `value`, `share_sc_neg`, `share_night_median`) | F9 b: `abs_share`, `ustar_passed` (§B2 default); `ratio_of_sums` for the supplement |
| `18_nee_fc_same` | site (profile stations; and network rows by `basis`) × source × flux (`NEE`, `FC`, `NEE_minus_FC`) × stratum | `ustar_bin, ta_tercile, n_above, n_below, n_nights, diff, lo90, hi90, valid, basis` | F9 d (spec 20 amendment 1) |
| `18_residual_origin` | site × kind (`season`, `year`, `height`) × level | `n_above, n_below, share_above, median_res_above, median_res_below` (season, year); `hc_median_m, hc_min_m, hc_max_m, zm_median_m, zm_min_m, zm_max_m` (height) | none |
| `18_nee_residual_zmfixed` | as `18_nee_residual` (ERA5, NEE, abs) | as `18_nee_residual` plus `zm_fixed_m, hc_median_m` | none |

Figure `18_panofsky_v2`: (a) binned observed σv³ against the fitted a u*³ + b w*³ at six stations (log axes, 1:1),
sources coloured (measured pooled); (b) partial R² of the w*³ term minus its null median per station (variant main,
own rows), filled where it beats 95 % of the null.

## Spec 20: paper figures v1 (`scripts/20_paper_figures.R`; `R/paper_figures.R`, `R/paper_figures_supp.R`)

PNG only (174 mm wide, 300 dpi) in `<output_dir>/figures/paper/` (`--figures=DIR`), drawn from the frozen and
collected tables (`--from-tables=DIR1,DIR2,...`, searched in order; no model run). No title, subtitle or caption in
the images; panel letters; station ids coloured by IGBP (`igbp_colours()`, one IGBP legend per figure); "PBLH", never
"h"; colours, shapes and labels from `pblh_sources_style` (groups `igbp`, `paper_pair`, `paper_source`,
`paper_gamma_case`, `paper_meas`, `fp_share_paper`, `paper_ustar`, `paper_flux`; elements `paper_*`). Every run writes
`20_paper_figures_sources.csv` (figure × source table actually read) and `20_paper_figures_notes.csv` (fallbacks and
reported numbers) next to the figures; `--only=` keeps the rows of the figures not redrawn.

Amendment 1 (G's review 2026-12-04; drawn into a new folder, e.g. `--figures=output/figures/paper_a1`): no grid
lines, no strip fill (`theme_paper()`); square panels in the multi-row figures (F4, F5 top, FS4_4, FS4_5, FS5_1,
FS10_1, FS10_2, FS11_2, FS11_3, FS11_5; not F5 c (spans the width) and F9 (station axes of up to 39 rows)); no
letters on panels titled by a station (FS4_5, FS6_1, FS10_2, FS10_3, FS11_2, FS11_3, FS11_4); pair colours swapped
(PBLHmod-clim − PBLHmod grey, ERA5 − PBLHmod yellow); IGBP CRO light green, WET cornflower blue; new style rows
`nee_noprof` (`paper_flux`), group `paper_daynight`, elements `paper_rows`, `paper_band_iqr`, `paper_band_p10`.
F1 draws DE-Tha as secondary (`paper_meas_class(as_secondary =)`); F2 orders the stations by the median of the
"all" case only (`paper_value_order()`); FS5_1 labels the outlying stations (`paper_label_outliers()`, Theil-Sen /
class median) and splits panel e by day and night when the 20b tables are there.

Amendment 2 (G's review 2026-12-04, second round; main figures only, `--figures=output/figures/paper_a2`): a thin
solid 0 line in F2, F3, F5 (a, b and c), F7, F8 and F9 (b, d) (F4 not: its axis is a magnitude |effect| on a sqrt
scale); F3 p10–p90 range bars with a median tick (`paper_ta_bars()`; style group `paper_ta_bar`, element
`paper_median_tick`); F5 (c) binned medians with a p10–p90 band and a strip of the zm / PBLH_ERA5 distribution
(`paper_f5c_bins()`, `paper_f5c_summary()`, `paper_f5c_parts()`; style group `paper_f5c`; `paper_row_fit_panel()`
removed), legends under each part; F7 square (`plot_paper_decision(square = TRUE)`; FS3_2 unchanged); F8 0 line
(`plot_paper_growth(zero_line = TRUE)`; FS6_1 unchanged); F9 (b) lollipop (grey segment from 0).

| Paper figure | Function | Source table(s) | Replaces (working figure) |
|---|---|---|---|
| `F1_map` | `plot_paper_map()` | `config/sites.csv`, `config/measured_sites.csv`, `rnaturalearthdata::countries50` (offline) | none |
| `F2_pblh_disagreement` | `plot_paper_logratio()` | `09_network_era5_metrics` (pairs 1, 6) | `09_network_logratio_<n>sites` |
| `F3_ta_diff` | `plot_paper_ta_daynight()`, `paper_ta_bars()` (amendment 2: p10–p90 range bars, median tick, day light tint above night, `*` at the bar end beyond the threshold) | `09_network_fp_target_area` (etc, valid_qc_used, `daynight = day, night`) | `09_fp_ta_diff` (joined strata, main pair) |
| `F4_mc_input_ranking` | `plot_paper_mc_ranking()`, `paper_mc_reference()` | `16_network_uncertainty`; `20_mc_rows_<site>` (three source lines; a 0.00 pp reference named in the legend) | `16_input_ranking` |
| `F5_night_drivers` | `plot_paper_night_drivers()`, `paper_night_drivers_table()`, `paper_row_fit()`, `paper_f5c_bins()`, `paper_f5c_summary()`, `paper_f5c_parts()` | `09_network_fp_target_area`, `19_site_descriptors`; (c) CH-Dav, IT-Ren, BE-Bra (binned 0.1 decade, n ≥ 20; distribution strip): `19_row_level_rows_clim` (else `19_row_level_rows`, ERA5 − PBLHmod) | `19s_alpine_drivers` (bottom row), `19s_row_level` |
| `F6_top_affected` | `plot_paper_topaffected()` (one legend column per panel) | `09_network_fp_topaffected` (etc, ERA5 − PBLHmod-clim) | `09_fp_topaffected` |
| `F7_daytime_evaluation` (lollipop only, `F7_lollipop` dropped, amendment 1; square, amendment 2) | `plot_paper_decision(square = TRUE)` | `11_gamma_decision` (4 cases) | `11_gamma_decision` |
| `F8_growth_clearday` | `plot_paper_growth(zero_line = TRUE)`, `paper_growth_table()` | `20_growth_display_<site>` (CH-Dav, FR-Gri, FI-Hyy), else `11_growth_clearday_<site>` | `11_growth_clearday_<site>` |
| `F9_night_flux_quality` | `plot_paper_flux_quality()`, `paper_f9_orders()`, `paper_storage_share_rows()`, `paper_flux_residual_rows()` | `18_ustar_cross`, `18_storage_nights`, `18_nee_residual`; (b) `18_storage_share` (`abs_share`, u*-passed; else `18_storage_h`, interim); (d) `18_nee_fc_same` (else `18_nee_residual`, interim) | `18_sl_share`, `18_storage_h`, `18_nee_residual` (parts) |
| `FS3_1_gamma_site` | `plot_paper_gamma_site()` | `09s_gamma_site`, `09s_gamma_network` | `09s_gamma_site` |
| `FS3_2_daytime_evaluation_all` | `plot_paper_decision()` | `11_gamma_decision` (6 cases) | `11_gamma_decision` |
| `FS4_1_ta_diff_detail` | `plot_paper_pairs_strata()` | `09_network_fp_target_area` (3 pairs, day / night) | `09_fp_ta_diff` |
| `FS4_2_fetch_ratio` | `plot_paper_pairs_strata()` | `09_network_fp_fetch` | `09_fp_fetch_ratio` |
| `FS4_3_icos_criteria` | `plot_paper_icos_criteria()` | `09_network_fp_icos_criteria` | `09_fp_icos_criteria` |
| `FS4_4_mc_width` | `plot_paper_mc_width()` | `20_mc_rows_<site>` (cluster) | `16s_mc_width` |
| `FS4_5_validity_flips` | `plot_paper_validity_flips()` | `16_oat_<site>` ([mc_flip_shares()]) | `16s_validity_flips` |
| `FS5_1_drivers` | `plot_paper_drivers()`, `driver_bins_network()` | `20_driver_bins_<site>` (all run sites), else `04_metrics_<site>` (pair 6; hour UTC, season); `19_site_descriptors` | GAM (phase 4, dropped) |
| `FS6_1_growth_all` | `plot_paper_growth()` | `20_growth_display_<site>` (7 measured sites), else `11_growth_clearday_<site>` | `11_growth_clearday_<site>` |
| `FS9_1_gamma_ec_ratio` | `plot_paper_gamma_ratio()` | `17_gamma_ratio_vs_height` | `17_gamma_ratio_vs_height` |
| `FS10_1_alpine_drivers` | `plot_paper_alpine_drivers()` | `19_site_descriptors` | `19s_alpine_drivers` |
| `FS10_2_row_level` | `plot_paper_row_level()` | `19_row_level_rows` | `19s_row_level` |
| `FS10_3_night_flows` | `plot_paper_night_flows()` | `19_night_flows` | `19s_night_flows` |
| `FS11_1_sl_share` | `plot_paper_sl_share()` | `18_sl_share`, `18_variables` | `18_sl_share` |
| `FS11_2_nee_residual` | `plot_paper_nee_residual()` | `18_nee_residual` | `18_nee_residual` |
| `FS11_3_storage_pblh` | `plot_paper_storage_h()` | `18_storage_nights` (binned medians, IQR; no scatter) | `18_storage_h` |
| `FS11_4_panofsky` | `plot_paper_panofsky_v2()` (spec 18 amendment 1: (a) observed σv³ against the fitted a u*³ + b w*³ at six stations, decile medians, 1:1 line; (b, G 2026-12-04, as the 18b working figure) improvement of the partial R² over each source's own null at every station, measured MLH pooled as "measured", filled where ≥ 95 % of the null is beaten, stations by the ERA5 improvement; fit numbers and per-source counts in the notes file); interim `plot_paper_panofsky()` | `18_panofsky_v2_bins` (variant main), `18_panofsky_v2` (variant main, own rows: panel b and notes); else `18_panofsky_bins` (first run, interim) | `18_panofsky`, `18_panofsky_v2` (a, b) |
| `FS11_5_scf` | `plot_paper_scf()`, `paper_scf_bands()` (bands p25-p75 and p10-p90 of the station medians) | `18_scf_h` | `18s_scf_h` |
| `TS4_1_footprint_differences` (`.csv`, `.md`) | `paper_table_s41()`, `paper_table_s41_md()` | `09_network_fp_target_area`, `09_network_fp_fetch` | none |

New tables of spec 20 (light scripts; cluster commands in `docs/local/cluster_commands_spec20.md`):

| Table | Grain | Columns | Figure |
|---|---|---|---|
| `20_driver_bins_<site>` (`scripts/20b_driver_bins.R`; `#` header) | site × driver (`cloud`, `dh`, `cv9`, `hour` (AST), `season`, `all`) × bin × daynight (`day`, `night`; `hour`: `all`) | `site_id, driver, bin, bin_order, daynight, n, median, p25, p75` (ln(PBLHmod-clim / ERA5 tower cell) per ERA5 hour, step-04 pair 6 rows) | `FS5_1_drivers` |
| `20_growth_display_<site>` (`scripts/11_gamma_evaluation.R --growth-only --prefix=20`) | season × AST hour × variable | `site_id, reference, type, season, ast_hour, x, variable, n, median, q25, q75, n_usable, share_lower_bound, share_below, n_clear_days` (unpaired display data, `growth_display_data()`) | `F8`, `FS6_1` |
| `20_growth_clearday_<site>` (same run) | as `11_growth_clearday_<site>` | identical content (checked at FR-Gri, FI-Hyy, CH-Dav) | none |
| `20_mc_rows_<site>` (`scripts/20c_mc_rows.R`, cluster: needs the 16a draws) | Monte Carlo row | `site_id, row_id, stratum, w_row, w_b, src_ta_pp__<pair>, src_lnx80__<pair>` (3 pairs), `width_ta_pp__<h option>, width_lnx80__<h option>` | `F4`, `FS4_4` |
| `19_row_level_rows_clim` (`scripts/19a_site_descriptors.R --rows-out=`) | night row (CH-Dav, IT-Ren, BE-Bra) | as `19_row_level_rows` plus `ta_diff_clim_pp` (ERA5 − PBLHmod-clim) | `F5` (c) |

## Stored footprint groups (spec 08 / 09 A5, storage c5)

Each chunk (site × case × month or half-month, `<derived_dir>/footprint/<site>/chunks/<site>_<case>_<part>`) stores:
- `_hh.csv.gz`: one row per half-hour, 1 m fields. Columns `timestamp_start_utc, case, h, x_peak, x_50, x_70, x_80,
  x_90, ffp_ok, n_nonfinite, n_retry, f_domain, f_target_area`, field metrics.
- `_sums.rds`: one summed field per group, as 5 m × 5 m block sums, float32, with the count `n` per group.
- `_clim.rds`: per `set|subset|rowset` × `daynight` (`day`, `night`, `all` = day + night): `n`, metrics, and the
  80 % region packed as a bitmask.
- `_meta.rds`: hash, `n`, seconds, workers, block.

Group key: `set|subset|daynight|rowset`.

- **Sets:** `kljun`, `kljun_norsl`, `etc`, `none`.
- **Subsets:** `valid`, `valid_qc`, `valid_qc_used`, `valid_qc_h`.
- **Day/night:** `day`, `night` (stored); `all` is built from the two.
- **Row sets:**
  - `own`: rows valid for the case. Every case.
  - `common_pe`: also valid for `pblhmod` and `era5`. Every case except `measured` and `bound`.
  - `common_pme`: also valid for `measured`. Only at sites with a measured case, and only for `pblhmod`,
    `pblhmod_clim`, `era5`, `measured`.

That makes up to 4 × 4 × 2 = 32 groups per row set: 64 per chunk for most cases, 96 for `pblhmod` / `pblhmod_clim` /
`era5` at measured sites, 32 for `measured` and `bound`. A group with no row is not stored. The `kljun` set is
always empty at the forest sites (BE-Bra, FI-Hyy), so they store 24 per row set.

Cases with chunks (reference year):
- **Every site:** `pblhmod`, `pblhmod_clim`, `era5`.
- **Extra sites** (`config/footprint_extra_sites.txt`: BE-Bra, FI-Hyy, FR-Gri, CH-Dav, SE-Svb, IT-Cp2): also
  `era5_bilinear`, `pblhmod_x0.8`, `pblhmod_x1.2`, `pblhmod_gamma001`, `pblhmod_gamma0025`, `oper`.
- **Sites with a primary measured source:** `measured`. Aerosol sources only on the window × convective rows.
- **FI-Hyy only:** `bound`, the turbulence lower bounds.

Climatologies used by step 08 (`08_climatology`): month (from the chunk, or its two halves joined) and year
(summed over the months), all from the block sums.
