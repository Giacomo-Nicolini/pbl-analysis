# Spec 18, amendment 1: Panofsky rework, storage share, same-site residuals, FR-Hes, references

Branch `spec-18-amendment-1` from `main`. Changes to `scripts/18a_pblh_ec_site.R` and `scripts/18b_pblh_ec_collect.R`
only; new output names or new columns (the existing `18_*` tables of the first cluster run stay in
`data/cluster_spec18/` untouched). Then a cluster rerun of 18a (array) and 18b with `--force`, in a new output folder.
Call the scripts directly, never through `run_site.R`. Report the cost before the run.

## A. Panofsky test, reworked (§5 of spec 18)

The first run ranked ERA5 first at 33 of 39 stations and at all 7 measured sites even against the measured MLH. That is
most likely the artefact Hicks (1978) described: σv/u* and PBLH/L share u* (L ∝ u*³), and noise in the PBLH favours the
smoothest source. Three changes:
1. **Dimensional form.** With −L = u*³ θ / (k g w′θ′) and w*³ = (g/θ) w′θ′ PBLH, the Panofsky relation
   σv/u* = (12 − 0.5 PBLH/L)^(1/3) becomes σv³ = 12 u*³ + 0.5 k w*³ (≈ 0.2 w*³ with k = 0.4). Per station and source, fit
   σv³ = a u*³ + b w*³ (least squares, no intercept; robust variant as sensitivity) on the same rows as now (day,
   −zm/L 0.05–2, zm/PBLH < 0.1, valid V_SIGMA and USTAR, w′θ′ from H with ρ cp). Report a, b (with bootstrap 90 %
   intervals, day blocks), the partial R² of the w*³ term, and b against the Panofsky value 0.5 k. No u* on both sides.
2. **Permutation null.** For each station and source, repeat the fit 200 times with the PBLH values shuffled within
   station × month × hour-of-day blocks (keeps the seasonal and diurnal climatology, breaks the half-hour link). A source
   explains σv only if its partial R² (and the ln-ratio score of the first run) beats its own null; report the score
   minus the null median and the share of nulls it beats. Rank the sources on that improvement, not on the raw score.
3. **Measured MLH hourly.** At the measured sites, use the hourly mean of the measured MLH (and the same hourly averaging
   for the other sources, as a second variant), since the half-hourly aerosol MLH is noisy.
Outputs `18_panofsky_v2.csv`, `18_panofsky_v2_rank.csv`; figure `18_panofsky_v2` (per source: σv³ against the fitted
a u*³ + b w*³ at 6 stations, and the improvement over the null per station). Methods note in the table header.

## B. Storage share of night NEE (§4)

The first run used the median of the half-hourly SC / NEE on night rows with |NEE| > 0.5 µmol m⁻² s⁻¹, on all night rows
(u*-filtered included) and without an interval. Replace it (keep the old column for comparison):
- **share = Σ SC / Σ NEE** over the rows of each station × zm/PBLH class (ratio of sums: large fluxes weigh more, rows
  near zero cannot blow it up), SC_FLAG 0 and NEE_DATA_FLAG 0;
- two row sets: **u*-passed night rows** (the set of §2–3 and of F9) and all night rows;
- 90 % night-block bootstrap interval (whole nights resampled, 1000 draws), n rows and n nights per cell;
- also the share as the median over nights of the nightly Σ SC / Σ NEE (nights with |Σ NEE| above a threshold you choose
  and report), as a sensitivity.

### B2. Addendum (2026-12-04, before the cluster run)

The local test gave shares 2–3 times lower than the first run, but two things changed at once (row set and statistic),
and night SC has both signs (accumulation, and flushing when the wind picks up), so signed sums partly cancel. To tell the
causes apart and to have the metric we want for F9b, compute every combination of:
- statistic: (i) median of the half-hourly SC / NEE (|NEE| > 0.5, the first-run statistic); (ii) Σ SC / Σ NEE (signed,
  net contribution to the night budget); (iii) **Σ |SC| / (Σ |FC| + Σ |SC|)** (share of the half-hourly exchange that
  passes through the storage term, bounded 0–1, no sign cancellation, no near-zero denominator);
- row set: u*-passed night rows; all night rows;

per station × zm/PBLH class, with the 90 % night-block bootstrap interval for (ii) and (iii), n rows and n nights. Also
the share of night rows with SC < 0, per class. Output in `18_storage_share.csv` (columns `statistic`, `row_set`). The
figure default for F9b is (iii) on u*-passed rows; (ii) goes to the supplement.

## C. Residual test on the same stations (§3)

Report the NEE − RECO_NT difference also on the profile stations only (the stations with FC − RECO_NT), so NEE and FC are
compared on the same stations and rows, and the implied storage difference (NEE minus FC difference) per station with its
bootstrap interval (resample nights jointly for both).

## D. FR-Hes check

FR-Hes has the largest residual difference (+1.15 µmol m⁻² s⁻¹). Report: the cell table (u* bin × TA tercile: n above,
n below, difference), the seasons and years the above-surface-layer rows come from, the zm and hc used over time (its
canopy-height check is open), and the same numbers with zm from the median hc. One paragraph: artefact or real.

## E. References

Add to the project bib after checking against the PDFs in `C:\WORK\bibliography_new_win11` (G added them): Panofsky et
al. 1977 (BLM, doi 10.1007/BF02186086), Hicks 1978 (BLM 15, 255–258; take the DOI from the PDF or the publisher page),
Panofsky & Wyngaard 1978 reply (doi 10.1007/BF00120613). Nothing unchecked.

## F. Cluster

Runbook `docs/local/cluster_commands_spec18a1.md` in the usual style (`~/pbl_vars.sh`; new job names; check the
`#SBATCH --array` line; `--time` on the command line; no dependency on ended jobs; checks; bring back). The permutation
null is the expensive part: report its cost first.

## Tests

The dimensional identity (σv³ form equals the Panofsky ratio form on hand values); the permutation keeps block
climatology (block means unchanged); ratio-of-sums share and its bootstrap on a synthetic night set; the same-site
selection.

## Summary to report back

As in `CLAUDE.md`, plus: local results of A–D at the four PC sites in one line each, and the cluster cost.
