# Spec 20, amendment 1: paper figures v1, G's review of 2026-12-04

Same branch rules as spec 20 (new branch `spec-20-amendment-1` from `main`). Figures only; nothing existing overwritten;
PNG only. Draw from the frozen tables, `data/cluster_spec20/tables/` once G brings them back, and the spec-18 tables after
the rerun of spec 18 amendment 1 (where a table is not there yet, draw the interim version and list it in the notes file,
as now).

## 1. Shared rules (theme and helpers, every figure)

- **No grey strip background** on facet/panel titles (`strip.background = element_blank()`), bold or plain text only.
- **No grid lines** inside the panels, neither horizontal nor vertical (`panel.grid = element_blank()`). Keep a thin panel
  border so each panel stays a frame; keep reference lines that carry meaning (0, −5 pp, 1:1).
- **Two-row multi-panel figures: square panels** (`aspect.ratio = 1`) wherever the content allows; say where it does not.
- **Panels titled by station name carry no panel letter** ("BE-Bra", not "a BE-Bra"). Letters stay for panels that show
  different quantities.
- **Pair colours swapped** in `pair_colours()` (so everywhere): PBLHmod-clim − PBLHmod grey `#BBBBBB`, ERA5 − PBLHmod
  yellow `#EECC66`; ERA5 − PBLHmod-clim stays `#33BBEE`.
- **IGBP palette (placeholder, final review later):** CRO a light green, WET close to cornflower blue (`#6495ED`); keep the
  others. Re-run the colour-distance check and report the smallest ΔE again.
- Shared y-axis title: only on the left-most panel of a row when all panels share it.

## 2. Main figures

- **F1:** DE-Tha shown as a measured secondary station (open symbol), like CZ-Lnz.
- **F2:** stations sorted by the median ln ratio of the "all" case, ascending with the highest on top (as in the working
  figure); IGBP-coloured IDs stay.
- **F3:** G's intention was day and night as **separate points in the same panel**, not joined into one value. Three panels
  (unstable, neutral, stable); per station two points with their p10–p90 bars, day = open circle, night = filled circle,
  both in the main-pair colour, dodged vertically; network rows for day and night at the bottom; * on the point (day or
  night) that is an exception. Data: `daynight = day` and `night` rows of `09_network_fp_target_area.csv`.
- **F4:** three solid source lines: |ERA5 − PBLHmod-clim| (main pair, from 20c), |PBLHmod-clim − PBLHmod| (grey) and
  |ERA5 − PBLHmod| (yellow). A line at 0.000 pp that cannot show on the axis is stated in the legend ("0.00 pp"), not
  dropped silently.
- **F5:** top row as now. Bottom: **one panel** as wide as the two above: night TA difference ERA5 − PBLHmod-clim against
  zm/PBLH_ERA5 for **CH-Dav, IT-Ren and BE-Bra** (BE-Bra: same tower height, flat terrain, the expected case). Points grey,
  larger (ggplot size ≈ 2, cex 1), alpha as needed; one linear fit per station, told apart by line type (as in F9) and IGBP
  colour; R² per station in the legend. Needs the rows of BE-Bra (cluster command, §4).
- **F6:** move the "removed by data QC" key into the third legend column, inside its own group, above "removed by the
  measured-NEE filter" and "kept after all filters" (separate legends per panel via patchwork `guide_area()` or a built
  legend, as you see fit). If it cannot be done cleanly, say so and leave it. Drop the category "removed by footprint
  validity" if it is empty by construction, and say why in the notes.
- **F7:** lollipop version only (thin light-grey segment from 0 under the coloured 95 % bars); **no** background bands;
  4 sources. FS3_2 (all 6 sources) in the same style.
- **F8:** keep as is.
- **F9:**
  - One station order for panels a, b and d: the order of panel a (share of night half-hours above the surface layer,
    ascending, highest on top); stations without a value in b or d are left out there.
  - (b) storage share with 90 % night-block bootstrap intervals, from the new definition of spec 18 amendment 1 §B
    (ratio of sums on u*-passed night rows). Interim (old table) until the rerun, labelled in the notes.
  - (d) NEE − RECO_NT and FC − RECO_NT on the **same stations** (profile stations) side by side, plus NEE at the stations
    without a profile in a lighter tone; line at 0.

## 3. Supplement

- **FS5_1:** y-axis title on the left-most panels only; panel e split by day and night (from 20b); panels f, g, h: label
  the outlying stations (ggrepel; the 3 with the largest absolute deviation from the panel's robust trend or median, plus
  CH-Dav and IT-Ren); panel g x-title "sub-grid orography SD [m]" (the "max of 9 ERA5 cells" goes to the caption list in the
  notes file).
- **FS11_5:** replace the per-station grey lines with a grey band per bin: p25–p75 of the station medians (darker) and
  p10–p90 (lighter), around the network median line. x-axis title under each column (left column: zm/PBLH; right column:
  −PBLH/L), not one shared title.
- All supplement figures: the shared rules of §1 (no strip fill, no grid, square panels in two-row layouts, no letters on
  station panels).

## 4. Cluster

The spec-20 runbook stays as it is, with one change: job 3 (`rows20`) also writes the rows of BE-Bra
(`--sites=CH-Dav,IT-Ren,BE-Bra --row-sites=CH-Dav,IT-Ren,BE-Bra`). Update `docs/local/cluster_commands_spec20.md`
accordingly.

## 5. Tests and docs

Tests for the theme changes (no grid, no strip fill), the swapped pair colours, the F9 common order, the F5 bottom panel on
a synthetic table. `docs/figure_inventory.md`, `docs/STATUS.md`.

## Summary to report back

As in `CLAUDE.md`, plus: the new smallest ΔE; F6 legend done or not; what is still interim.
