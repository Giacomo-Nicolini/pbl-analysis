# Spec 20: paper figures v1

Figures only, from existing tables. Branch: `spec-20-paper-figures` (from `main`, after the spec-18 Panofsky rework is
merged). Agreed with G on 2026-12-02 and 2026-12-03 (outline v3 and G's figure comments). Read first: `CLAUDE.md`,
`docs/STATUS.md`, `docs/figure_inventory.md`, `docs/specs/15_footprint_summary.md`, `docs/specs/16_footprint_uncertainty_mc.md`,
`docs/specs/18_pblh_and_ec_fluxes.md`, `docs/specs/19_alpine_exception.md`. **No PBLHmod, FFP or Monte Carlo runs; no change
to any existing table or figure.** New figures go to a new folder; the working figures stay as they are.

## Why

The outline v3 (paper outline doc, tab "Outline v3") fixes the main and supplement figures. G's comments: captions live in
the text, not in the images; station IDs coloured by land cover in every figure; one fixed colour per PBLH source and per
source pair; the PBLH is always called PBLH, never h; the main text reports ERA5 − PBLHmod-clim; several figures move to
the supplement. The GAM analysis is dropped (G, 2026-12-03) and replaced by a binned drivers figure (§4).

## 1. Shared design rules (one place in the code)

Put all of this in the shared theme file (the one the existing figures use; create `R/paper_theme.R` only if there is none)
and use it in every figure below:
- **No title, subtitle or caption inside any image.** Panel letters (a, b, …) top left; axis titles with units; legends
  self-explanatory without the caption.
- **The planetary boundary-layer height is always "PBLH"** in axis titles, legends, facet labels and annotations: "PBLH
  [m]", "zm / PBLH", "PBLH / L", "ln(PBLHmod / ERA5)". Never "h" (G: it confuses the reader). Hours stay "h" only as a
  time unit ("solar time [h]").
- **Station IDs coloured by land cover (IGBP)** wherever station IDs appear as axis labels or point labels (ggtext or
  coloured `axis.text`), with one IGBP legend per figure. One qualitative, colour-blind-safe palette for the IGBP classes
  present in the 39 stations, defined once (`igbp_colours()`); G sets the final colours, so make them easy to change.
- **Source colours and shapes** (colours as now): ERA5 `#D55E00` **filled circle**, PBLHmod `#0072B2` filled circle,
  PBLHmod-clim `#009E73` open circle, measured black filled circle. **No triangles or other shapes** for the sources
  (G): sources differ by colour and fill only. Where points of different sources overlap, dodge them slightly.
- **Pair colours**, defined once (`pair_colours()`), distinct from the source and IGBP colours and used for lines, points
  and reference lines alike: ERA5 − PBLHmod-clim (main pair), PBLHmod-clim − PBLHmod, ERA5 − PBLHmod. Propose the three
  values in the summary.
- **Equal panel heights** within a figure: lay out multi-panel figures with `patchwork` (or facets) with fixed panel
  heights and collected legends, so a legend never makes one row taller than another.
- Station order: by land cover, then by the figure's own variable, unless stated.
- Size: double column 174 mm wide (single column 84 mm where marked), height as needed. **PNG only, 300 dpi** (no PDF for
  now). Fonts ≥ 7 pt at final size.
- Output folder: `{output_dir}/figures/paper/`, names `F1_map.png`, `F2_pblh_disagreement.png`, …,
  `FS4_1_ta_diff_detail.png`, …. Every figure script takes `--from-tables=DIR` so it runs on the frozen tables on the PC.
- Data sources: `data/analysis-v1/` (frozen footprint, γ, Monte Carlo tables), the collected cluster tables of specs 17,
  18 (after the Panofsky rerun) and 19. Record the exact source table of each figure in `docs/figure_inventory.md`.

## 2. Main figures

| # | Content | Data | Notes |
|---|---|---|---|
| F1 | Map of the 39 stations, coloured by IGBP; symbols: 6 aerosol MLH sites, FI-Hyy, CZ-Lnz and DE-Tha (secondary, open) | `09_network_inputs.csv` (lat, lon) | New. Offline basemap (e.g. `rnaturalearth` if installed; say what you used). Measured-site marks by a ring or label, not triangles. Station IDs only where legible, or an inset for dense areas |
| F2 | Median ln(PBLHmod/ERA5) per station: all, stable, unstable, convective; PBLHmod (filled, p25–p75) and PBLHmod-clim (open) | as `09_network_logratio_39sites` | Same content; IGBP-coloured IDs; no title |
| F3 | TA difference ERA5 − PBLHmod-clim [pp] per station, 3 panels (unstable, neutral, stable), day and night **together** (`daynight = all`); median with p10–p90 bar; network pooled row at the bottom; * = exception (spec-15 rule on the joined strata; mark separately the stations with a night-only exception) | `09_network_fp_target_area.csv`, set `etc`, subset `valid_qc_used` | New layout. Report whether any spec-15 exception disappears when day and night are joined |
| F4 | Monte Carlo input ranking (as `16_input_ranking`) | spec-16 tables | PBLH-source reference lines **solid**, in the pair colours, for ERA5 − PBLHmod-clim and PBLHmod-clim − PBLHmod (switch from ERA5 − PBLHmod; per-site values in `09_network_fp_target_area.csv`). Legend fully visible (the current one is cut). Report the new "source effect / joint 1σ" ratio (now 0.22 / 2.9 pp) |
| F5 | (a) p10 of the TA difference ERA5 − PBLHmod-clim on neutral and on stable nights (2 panels) against the night p90 of zm/PBLH_ERA5 (log x), 39 stations, IGBP colour, size = EC height, open = n < 50, line at −5 pp, labels as 19s. (b) Row level at CH-Dav and IT-Ren: night TA difference against zm/PBLH_ERA5 with the linear fit and R² | (a) `09_network_fp_target_area.csv` + `19_site_descriptors.csv`; (b) step-08 rows | **All panels the same height** (G: in 19s the bottom row is taller). (b) needs rows that are only on the cluster: if `19a` can write them for 2 sites with a flag, add that and give the one-line cluster command; otherwise draw (a) only and say so |
| F6 | The 10 % most affected half-hours (as `09_fp_topaffected`), main pair | frozen tables of `09_fp_topaffected` | Fix the removal-panel legend: "removed by footprint validity", "removed by data QC", "removed by the measured-NEE filter", "kept after all filters" (G: it now reads as if the most affected ones pass all QC). IGBP-coloured IDs |
| F7 | Daytime evaluation (as `11_gamma_decision`), see §2.1 | spec-11 tables | Make station groups and sources easy to follow |
| F8 | Clear-day growth: rows = CH-Dav, FR-Gri, FI-Hyy; columns = DJF, MAM, JJA, SON (as the three `11_growth_clearday_*`), with variability bands, see §2.2 | `11_growth_clearday_{site}.csv` or the rows behind them | One figure, shared legend, faded curves outside 10–16 h as now; FI-Hyy censoring band; free y per row |
| F9 | PBLH and EC flux quality at night, ERA5 PBLH, 4 panels: (a) per station share of night half-hours with zm/PBLH > 0.1, stacked as removed by the u* filter vs accepted, stations ordered by zm, IGBP IDs; (b) storage share of night NEE within vs above the surface layer, profile stations (paired points or dumbbells); (c) night storage accumulation vs ERA5 night PBLH: network binned median curve (log x), CH-Dav, IT-Ren, CZ-BK1 highlighted; (d) NEE − RECO_NT and FC − RECO_NT, above minus within, per station with the 90 % bootstrap interval | `18_ustar_cross.csv`, `18_storage_h.csv`, `18_nee_residual.csv` | New. FR-Hes: keep, mark if the check is still open. Equal panel heights where panels share a row |

### 2.1 F7 layout

The 7 stations × 6 sources are hard to follow (G). Do all of:
- **Main figure: 4 sources** — ERA5, PBLHmod-clim, PBLHmod γ = 0.01 (default), PBLHmod γ = 0.0046 (network median). The
  full version with γ = 0.0025 and the site-median γ goes to the supplement (FS3_2).
- **Alternating light-grey background bands** per station (zebra), so each station's group reads as one block.
- **Fixed order of the sources within every station**, the same as the legend order, with a small fixed vertical offset.
- **Variant for G to choose:** also save `F7_lollipop.png` with a thin, light-grey segment from 0 to each median, drawn
  **under** the coloured 95 % interval bars (so the bars stay fully visible). G picks one of the two.

### 2.2 F8 variability band

Around each curve a band in the curve's colour, alpha about 0.2: the **approximate 95 % confidence interval of the hourly
median**, median ± 1.58 × IQR / √n (the boxplot-notch interval, McGill et al. 1978), with n = days in that hour and
season. It shows how well the median curve is known without swamping the figure, unlike the IQR (day-to-day spread),
which would overlap everywhere. If the growth tables hold the daily values, use a day bootstrap of the median instead (1000
draws) and say which one was used. Measured curve: band only where n ≥ 10, as the line. Report the median band width per
source.

Supplement version **FS6_1**: the same figure for all 7 measured sites (rows = sites). If the growth tables for DE-RuS,
DE-HoH, FR-Fon and FR-Lus are not on the PC, give the cluster command to produce them (script 11 growth part only).

## 3. Supplement figures

Same rules. Redraw without titles, IGBP IDs, pair colours, circles only:
- FS3_1: `09s_gamma_site`. FS3_2: full F7 (all 6 sources).
- FS4_1: detailed TA difference (as `09_fp_ta_diff`: three pairs, day and night separate).
- FS4_2: fetch ratio (`09_fp_fetch_ratio`). FS4_3: ICOS criteria (`09_fp_icos_criteria`; fix the overplotting).
- FS4_4, FS4_5: `16s_mc_width`, `16s_validity_flips`.
- FS5_1: drivers of the PBLHmod/ERA5 ratio (§4).
- FS6_1: clear-day growth at all 7 measured sites (§2.2).
- FS9_1: γEC/γERA5 vs zm (from `17s_gamma_ratio_vs_height`): standard fit filled, +2 h open, joined per station, IGBP colour, 1:1 line, log x.
- FS10_1–3: `19s_alpine_drivers` (both rows, **equal heights**), `19s_row_level`, `19s_night_flows`.
- FS11_1–5: `18_sl_share` (ERA5 as filled circles, not triangles), `18_nee_residual`, `18_storage_h` (reduce the file size: it is 2 MB), `18_panofsky` (after the rework), `18s_scf_h`.
- Table S4.1 (former T3) as CSV + a formatted table: TA difference and ln x80 ratio, three pairs, rows = regime × day/night
  (+ all), columns = n, p10, median, p90, pooled and median of sites (`09_network_fp_target_area.csv`, `09_network_fp_fetch.csv`).

## 4. Drivers of the PBLHmod/ERA5 ratio (replaces the GAM; G, 2026-12-03)

One supplement figure FS5_1 from **existing** tables, no new runs and no model fitting: binned median (with IQR) of
ln(PBLHmod-clim/ERA5) by cloud class, by the ERA5 − EC sensible-heat difference, by the ERA5 3×3 spread, by hour and
season, and per station against land cover, sub-grid orography SD and zm (`04_logratio_by_cloud`, `04_H_ec_vs_era5`,
`04_era5_spread`, `19_site_descriptors.csv`). One small panel per driver, day and night separately, equal panel heights.
Report which tables exist, their row basis, and one line per driver on what it shows. Update `docs/project_plan.md`
(phase 4: GAM dropped, replaced by FS5_1).

## 5. Tests

Theme helpers (IGBP colours cover every IGBP class in `09_network_inputs.csv`; pair colours distinct from source colours;
source shapes are circles only); the coloured-axis-label helper on a synthetic table; the notch-interval function on a hand
case; each figure function runs on a 3-station synthetic table; no title or caption in any saved plot object
(`plot$labels$title`, `subtitle`, `caption` are NULL); no axis or legend label containing a stand-alone "h" for the PBLH.

## 6. Docs

`docs/figure_inventory.md` (paper figure ↔ script ↔ source table ↔ old working figure), `docs/STATUS.md`, `CLAUDE.md`
(scripts), `docs/project_plan.md` (GAM dropped).

## Acceptance criteria

Tests pass; all main and supplement figures in `figures/paper/` as PNG from the frozen and collected tables, plus
`F7_lollipop.png`; nothing existing overwritten; the cluster commands for F5(b) and FS6_1 if needed.

## Summary to report back

As in `CLAUDE.md`, plus: the proposed IGBP and pair colours; the new F4 ratio; any spec-15 exception that changes when day
and night are joined (F3); which F8 band was used and its median width; one line per driver of FS5_1; anything that could
not be drawn from the tables on the PC.
