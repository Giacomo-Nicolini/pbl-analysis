# Spec 20, amendment 2: main figures, G's review of 2026-12-04 (second round)

Branch `spec-20-amendment-2` from `main`. Main figures only (supplement later). Same rules as before: figures only, PNG,
nothing existing overwritten; output to `output/figures/paper_a2/`.

## 1. Shared rule: zero

- A thin solid line at 0 in every panel where zero is meaningful: axes that show a **difference, ratio (log) or
  residual** (F2, F3, F4 where applicable, F5, F7, F9 b and d) and **F8** (PBLH axis; G, 2026-12-04).
- Do not change the axis limits otherwise (G: the axes are fine as they are).
- Add a test that checks the zero line on the main-figure plot objects.

## 2. Figures

- **F3: bars instead of dots.** Per station and stratum a horizontal **range bar p10–p90** (thick, rectangle, no end caps)
  with a short vertical tick at the median; day and night as two bars one above the other, day in a light tint of the
  main-pair colour, night in the full main-pair colour; network rows at the bottom as now; * at the bar end for the
  exception cells; 0 line. Legend: "day (p10–p90, median)", "night (p10–p90, median)".
- **F5 (c): redesign.** The point is that the three stations follow the same relation and differ in how often they reach
  a large zm/PBLH_ERA5 (exposure), not in sensitivity. Draw it as two stacked parts sharing one x axis (log scale, as in a
  and b; same width as a + b):
  - main part: per station the **binned median** night TA difference (ERA5 − PBLHmod-clim) against zm/PBLH_ERA5, with a
    p10–p90 band, bins of equal width in log x, bins with n ≥ 20 only; **no individual points**;
  - a narrow strip above it: per station the **distribution of zm/PBLH_ERA5** on the same night rows (density or share
    of rows per bin), so the reader sees that BE-Bra lives at small zm/PBLH while CH-Dav and IT-Ren spend much of the
    night at large values;
  - colours: CH-Dav and IT-Ren ("exception") in two distinct warm colours, BE-Bra ("no exception") in dark grey; line
    types as now; the same colours in the strip; station names in the legend with n and the share of night rows with
    zm/PBLH_ERA5 > 0.1;
  - 0 line; the −5 pp line as in a and b.
  Report per station: median and p90 of zm/PBLH_ERA5, share > 0.1, and the slope of a linear fit on the rows (for the
  text; not drawn).
- **F7:** square panel(s).
- **F9 (b):** lollipop, as in F7: per station two points (within and above the surface layer, open and filled), each
  with a thin light-grey segment from 0, offset vertically; the 90 % interval as a thin coloured bar over the segment once
  the spec-18 amendment-1 tables exist (`18_storage_share.csv`); station order as panel a; 0 line.

## 3. Tests and docs

Tests for the zero rule, the F3 bar geometry and the F5 (c) binning (n ≥ 20) on synthetic tables. `docs/figure_inventory.md`,
`docs/STATUS.md`.

## Summary to report back

As in `CLAUDE.md`, plus the F5 (c) numbers per station and what is still interim.
