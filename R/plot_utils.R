# Plot helpers: figure style (one table and one theme), saving (png + pdf), faded-context helpers.
# Rules: CLAUDE.md (Style), docs/specs/04_era5_standard_compare.md section 8, spec 09 Docs (figure style, G 2026-10-30).
#
# Figure style (G 2026-10-30): every figure takes its colours, labels, order and line types only from
# `pblh_sources_style` and its theme only from theme_pblh(), so that all figures can be restyled by editing these
# two. The colours below are placeholders (colour-blind-safe Okabe & Ito 2008 set where possible); G will replace
# them with the final theme.

# Placeholder colours, each defined once (edit here to restyle every figure).
.pblh_col <- c(
  blue = "#0072B2", green = "#009E73", vermillion = "#D55E00", orange = "#E69F00", sky = "#56B4E9",
  purple = "#CC79A7", yellow = "#F0E442", black = "#000000", grey = "#999999", grey_light = "#DDDDDD",
  grey_dark = "grey45", blue_light = "#6BAED6", blue_dark = "#08519C"
)

#' Style table of every plotted category
#'
#' One row per category: PBLH sources (standard source ids), footprint cases, regimes, footprint subsets, qc classes
#' of the measured MLH, legacy-regression variants and figure elements (bands, trend lines, highlighted classes).
#'
#' @format Tibble: `id`, `group` (`source`, `footprint_case`, `regime`, `subset`, `qc`, `legacy`, `element`,
#'   `secondary` = series of the secondary measured sources, spec 14; `land_cover` = spec 17 supplement; `fp_pair`, `fp_share` = network footprint
#'   summary, spec 15),
#'   `colour` [hex or R colour name], `label`, `order` [integer, legend and plotting order within the group],
#'   `linetype` (ggplot2 line type), `shape` (ggplot2 point shape; 16 = filled circle unless set, fix-15).
pblh_sources_style <- local({
  k <- .pblh_col
  row <- function(id, group, colour, label, order, linetype = "solid", shape = 16L) {
    dplyr::tibble(id = id, group = group, colour = unname(colour), label = label, order = as.integer(order),
                  linetype = linetype, shape = as.integer(shape))
  }
  dplyr::bind_rows(
    # PBLH sources (main figures: PBLHmod, PBLHmod-clim, ERA5, measured; supplement: reference gamma values, oper)
    row("pblhmod_default", "source", k["blue"], "PBLHmod", 1),
    row("pblhmod_clim", "source", k["green"], "PBLHmod-clim", 2),
    row("era5_blh_center", "source", k["vermillion"], "ERA5 (tower cell)", 3),
    row("era5_blh_bilinear", "source", k["vermillion"], "ERA5 (bilinear)", 4, "dashed"),
    row("cloudnet_eps_mlh", "source", k["black"], "Cloudnet ε MLH", 5),
    row("sirta_mlh_chm15k", "source", k["black"], "SIRTA CHM15k (STRATfinder)", 5),
    row("meteoswiss_stratfinder_mlh", "source", k["black"], "MeteoSwiss STRATfinder", 5),
    row("meteoswiss_cabam_mlh", "source", k["black"], "MeteoSwiss CABAM", 5),
    row("sirta_mlh_cl31", "source", k["grey"], "SIRTA CL31 (CABAM)", 6),
    row("cloudnet_censored", "source", k["black"], "Measured MLH (censored median)", 5),
    row("cloudnet_exact", "source", k["grey"], "Measured MLH (qc 0/2 median)", 6, "dashed"),
    row("pblhmod_gamma001", "source", k["sky"], "PBLHmod (γ 0.01)", 7),
    row("pblhmod_gamma0025", "source", k["orange"], "PBLHmod (γ 0.0025)", 8),
    # side-result constants of step 02 (spec 09 amendment 3; supplementary network figure only)
    row("pblhmod_gamma_med", "source", k["purple"], "PBLHmod (γ network median)", 11),
    row("pblhmod_gamma_site", "source", k["grey_dark"], "PBLHmod (γ site median)", 12),
    # EC-derived gamma (spec 17): PBLHmod-gammaEC (monthly climatology) and the daily variant (tables, spec-17 figures)
    row("pblhmod_gamma_ec", "source", k["blue_dark"], "PBLHmod-γEC", 2, "dotdash"),
    row("pblhmod_gamma_ec_daily", "source", k["blue_light"], "PBLHmod-γEC (daily)", 13, "dotted"),
    # secondary measured sources (spec 14; internal figures only)
    row("tud_skyvue_mlh", "source", k["black"], "SkyVUE PRO MLH (secondary)", 5),
    row("vaisala_blview_mlh", "source", k["black"], "BL-View MLH (secondary)", 5),
    row("icos_oper_qc0", "source", k["purple"], "ICOS operational (qc 0)", 9),
    row("icos_oper_all", "source", k["purple"], "ICOS operational (all)", 10, "dashed"),
    # footprint cases (spec 08 / 09 A5)
    # shapes (fix-15): PBLHmod filled circle, PBLHmod-clim open circle, ERA5 open triangle (network figure convention)
    row("pblhmod", "footprint_case", k["blue"], "PBLHmod", 1, shape = 16),
    row("pblhmod_clim", "footprint_case", k["green"], "PBLHmod-clim", 2, shape = 1),
    row("era5", "footprint_case", k["vermillion"], "ERA5 (tower cell)", 3, shape = 2),
    row("era5_bilinear", "footprint_case", k["vermillion"], "ERA5 (bilinear)", 4, "dashed", shape = 6),
    row("measured", "footprint_case", k["black"], "Measured MLH", 5, shape = 15),
    row("bound", "footprint_case", k["grey"], "Measured MLH (lower bound)", 6, "dashed", shape = 0),
    row("pblhmod_x0.8", "footprint_case", k["blue_light"], "PBLHmod × 0.8", 7, "dotted"),
    row("pblhmod_x1.2", "footprint_case", k["blue_dark"], "PBLHmod × 1.2", 8, "dashed"),
    row("pblhmod_gamma001", "footprint_case", k["sky"], "PBLHmod (γ 0.01)", 9),
    row("pblhmod_gamma0025", "footprint_case", k["orange"], "PBLHmod (γ 0.0025)", 10),
    row("oper", "footprint_case", k["purple"], "ICOS operational", 11),
    # regimes (labels also used for facets)
    row("all", "regime", k["black"], "all", 0),
    row("stable", "regime", k["blue"], "stable", 1),
    row("unstable_diag", "regime", k["orange"], "unstable (diagnostic)", 2),
    row("convective", "regime", k["vermillion"], "convective (B&G)", 3),
    row("mixed", "regime", k["grey"], "mixed (transition hour)", 4),
    # footprint subsets
    row("valid", "subset", k["black"], "valid", 1),
    row("valid_qc", "subset", k["blue"], "valid, NEE QC good", 2),
    row("valid_qc_used", "subset", k["green"], "valid, NEE used (u* filter)", 3),
    row("valid_qc_h", "subset", k["orange"], "valid, H measured", 4),
    # qc classes of the Cloudnet MLH (spec 07)
    row("0", "qc", k["blue"], "0 measured", 1),
    row("2", "qc", k["sky"], "2 partly censored", 2),
    row("3", "qc", k["orange"], "3 signal-limited (lower bound)", 3),
    row("1", "qc", k["grey"], "1 censored below z_min", 4),
    row("NA", "qc", k["grey_light"], "NA coverage < min", 5),
    # legacy regression (spec 03)
    row("operational", "legacy", k["purple"], "Operational L2", 1),
    row("legacy_baseline", "legacy", k["orange"], "Legacy code (L2 inputs)", 2, "22"),
    row("legacy_no_postproc", "legacy", k["orange"], "Legacy without fill / floor / smoothing", 3),
    row("pblhmod_v2", "legacy", k["blue"], "PBLHmod v2", 4),
    # figure elements
    row("aerosol_window", "element", k["yellow"], "aerosol window", 1),
    row("trend", "element", k["vermillion"], "trend", 2),
    row("context", "element", k["grey_dark"], "not comparable (shown for context)", 3),
    row("reference_line", "element", "grey50", "reference line", 4),
    row("box_fill", "element", "grey85", "box", 5),
    row("target_area", "element", "grey40", "ICOS target area", 6, "dashed"),
    row("top_all", "element", "grey60", "all", 7),
    row("top25", "element", k["orange"], "top 25 %", 8),
    row("top10", "element", k["vermillion"], "top 10 %", 9),
    row("gamma_era5", "element", k["green"], "ERA5 γ", 10),
    row("hour_00", "element", k["blue"], "00 UTC", 11),
    row("hour_12", "element", k["vermillion"], "12 UTC", 12),
    row("point_fill", "element", "white", "open point", 13),
    # series of the secondary sources (spec 14 Part C): SkyVUE layers, BL-View versions and quality classes
    row("skyvue_layer1", "secondary", k["black"], "SkyVUE layer 1", 1),
    row("skyvue_layer2", "secondary", k["grey_dark"], "SkyVUE layer 2", 2, "dashed"),
    row("skyvue_layer3", "secondary", k["grey"], "SkyVUE layer 3", 3, "dotted"),
    row("blview_all", "secondary", k["black"], "BL-View (all versions; main quality set)", 4),
    row("blview_allq", "secondary", k["grey"], "BL-View (all versions, every quality class; sensitivity)", 4, "dashed"),
    row("blview_3.1.1", "secondary", k["purple"], "BL-View 3.1.1", 5),
    row("blview_3.1.2", "secondary", k["orange"], "BL-View 3.1.2", 6),
    row("blview_3.2.2", "secondary", k["sky"], "BL-View 3.2.2", 7),
    row("blview_q1", "secondary", k["grey"], "BL-View quality 1", 8),
    row("blview_q2", "secondary", k["orange"], "BL-View quality 2", 9),
    row("blview_q3", "secondary", k["blue"], "BL-View quality 3", 10),
    # network footprint summary (spec 15): case pairs (difference = first minus second) and stacked-share categories
    row("era5_vs_pblhmod", "fp_pair", k["vermillion"], "ERA5 − PBLHmod", 1),
    row("pblhmod_clim_vs_pblhmod", "fp_pair", k["green"], "PBLHmod-clim − PBLHmod", 2),
    row("era5_vs_pblhmod_clim", "fp_pair", k["orange"], "ERA5 − PBLHmod-clim", 3),
    row("zl_unstable", "fp_share", k["vermillion"], "unstable (zm/L < −0.1)", 1),
    row("zl_neutral", "fp_share", k["grey"], "neutral", 2),
    row("zl_stable", "fp_share", k["blue"], "stable (zm/L > 0.1)", 3),
    row("day", "fp_share", k["yellow"], "day", 4),
    row("night", "fp_share", k["blue_dark"], "night", 5),
    row("kept", "fp_share", k["green"], "kept (QC and used)", 6),
    row("removed_used", "fp_share", k["orange"], "removed: NEE not used", 7),
    row("removed_qc", "fp_share", k["purple"], "removed: NEE QC", 8),
    row("ta90_line", "element", "grey50", "50 % of the time (Rebmann et al. 2018)", 18, "dashed"),
    row("lab70_line", "element", "grey30", "70 % of the good data (ICOS labelling rule)", 19, "dotted"),
    # MeteoSwiss QC report (spec 13)
    row("qc_good", "element", k["blue"], "share quality 0", 14),
    row("qc_window", "element", k["orange"], "share window-flagged", 15),
    row("qc_midday", "element", k["vermillion"], "midday median (10-16 h AST)", 16),
    row("qc_night", "element", k["blue_dark"], "night median (22-04 h AST)", 17),
    # footprint uncertainty (spec 16): inputs of the Monte Carlo, PBLH-source reference, site and network points
    row("sigmav", "mc_input", k["blue"], "σv", 1),
    row("ustar", "mc_input", k["vermillion"], "u*", 2),
    row("L", "mc_input", k["purple"], "L", 3),
    row("umean", "mc_input", k["orange"], "umean", 4),
    row("hc", "mc_input", k["green"], "hc (d, zm, z0)", 5),
    row("z0f", "mc_input", k["grey"], "z0 factor (validity only)", 6),
    row("wd", "mc_input", k["sky"], "wind direction", 7),
    row("h", "mc_input", k["black"], "h (PBLHmod ± 30 %)", 8),
    row("mc_source_era5", "element", "grey25", "PBLH source: ERA5 vs PBLHmod", 20, "dashed"),
    row("mc_source_clim", "element", "grey55", "PBLH source: PBLHmod-clim vs PBLHmod", 21, "dotted"),
    row("mc_site", "element", "grey50", "site (median)", 22),
    row("mc_network", "element", k["black"], "network (median of sites, IQR)", 23),
    row("mc_one_to_one", "element", "grey40", "1:1", 24, "dashed"),
    row("mc_rsl_off", "element", "grey40", "rsl test off", 25),
    row("mc_rsl_flip", "element", "grey30", "rsl test fails", 26),
    # Spec 19: ends of the continuous colour scales (EC height, zm / h)
    row("grad_low", "element", k["blue_light"], "low", 27),
    row("grad_high", "element", k["blue_dark"], "high", 28),
    # Spec 17 B: gamma where the median ln(PBLHmod / measured) crosses 0
    row("gamma_best", "element", k["black"], "γ_best (median ln(PBLHmod / measured) = 0; bootstrap 95 %)", 29),
    # Spec 17 supplement (G 2026-11-27): land-cover groups of 17s_gamma_ratio_vs_height (land_cover_group())
    row("lc_crop_grass", "land_cover", k["orange"], "crop / grass", 1),
    row("lc_dbf", "land_cover", k["green"], "DBF", 2),
    row("lc_evergreen_mixed", "land_cover", k["blue_dark"], "ENF / MF / EBF", 3),
    row("lc_wetland", "land_cover", k["sky"], "wetland", 4),
    # --- Spec 20 (paper figures v1, G 2026-12-03): placeholder colours until G sets the final ones -----------------
    # Land cover (IGBP) of the station ids: qualitative set (Tol palettes; spec 20 amendment 1, G 2026-12-04: CRO light
    # green, WET cornflower blue) with every pair apart for normal, protan, deutan and tritan vision (min CIEDE2000
    # 15.1 / 13.0 / 14.2 / 10.6; Machado et al. 2009 simulation). Text contrast on white >= 3 except CRO (1.65) and WET
    # (2.97). Order = station order of the paper figures (forests, shrub / grass / crop, wetland).
    row("ENF", "igbp", "#01665E", "ENF", 1),
    row("EBF", "igbp", "#5D3A9B", "EBF", 2),
    row("MF", "igbp", "#222255", "MF", 3),
    row("DBF", "igbp", "#8C510A", "DBF", 4),
    row("CSH", "igbp", "#663333", "CSH", 5),
    row("GRA", "igbp", "#EE6677", "GRA", 6),
    row("CRO", "igbp", "#A6D96A", "CRO", 7),
    row("WET", "igbp", "#6495ED", "WET", 8),
    # Source pairs (difference = first minus second); grey and yellow swapped (spec 20 amendment 1). Against the source
    # and IGBP colours: min CIEDE2000 17.3 normal, 9.5 tritan, but ERA5 - PBLHmod (yellow) and CRO (light green) merge
    # for protan / deutan vision (0.8 / 3.7; they meet only as point vs station-id text). ERA5 - PBLHmod-clim is the
    # main pair of the text.
    row("era5_vs_pblhmod_clim", "paper_pair", "#33BBEE", "ERA5 − PBLHmod-clim", 1),
    row("pblhmod_clim_vs_pblhmod", "paper_pair", "#BBBBBB", "PBLHmod-clim − PBLHmod", 2),
    row("era5_vs_pblhmod", "paper_pair", "#EECC66", "ERA5 − PBLHmod", 3),
    # PBLH sources of the paper figures: colours as the working figures, circles only (G): filled, PBLHmod-clim open
    row("era5_blh_center", "paper_source", k["vermillion"], "ERA5", 1, shape = 16),
    row("pblhmod_clim", "paper_source", k["green"], "PBLHmod-clim", 2, shape = 1),
    row("pblhmod_default", "paper_source", k["blue"], "PBLHmod", 3, shape = 16),
    row("measured", "paper_source", k["black"], "measured", 4, shape = 16),
    # PBLHmod gamma cases of F7 / FS3_2 (circles only; legend and within-station order)
    row("era5_blh_center", "paper_gamma_case", k["vermillion"], "ERA5", 1, shape = 16),
    row("clim", "paper_gamma_case", k["green"], "PBLHmod-clim", 2, shape = 1),
    row("default", "paper_gamma_case", k["blue"], "PBLHmod, γ = 0.01 (default)", 3, shape = 16),
    row("gamma_med", "paper_gamma_case", k["purple"], "PBLHmod, γ = 0.0046 (network median)", 4, shape = 16),
    row("gamma0025", "paper_gamma_case", k["orange"], "PBLHmod, γ = 0.0025 (ETC code)", 5, shape = 16),
    row("gamma_site", "paper_gamma_case", k["grey_dark"], "PBLHmod, γ = site median", 6, shape = 16),
    # Measured-site marks of the map (rings, no triangles)
    row("meas_aerosol", "paper_meas", k["black"], "aerosol MLH (primary)", 1, shape = 1),
    row("meas_turbulence", "paper_meas", k["black"], "Cloudnet ε MLH (primary; double ring)", 2, shape = 1),
    row("meas_secondary", "paper_meas", "grey55", "secondary MLH", 3, shape = 1),
    # Elements of the paper figures
    row("paper_zebra", "element", "grey94", "station band", 30),
    row("paper_stem", "element", "grey78", "0 to median", 31),
    row("paper_ref", "element", "grey45", "reference line", 32, "dashed"),
    row("paper_network", "element", k["black"], "network", 33),
    row("paper_land", "element", "grey88", "land", 34),
    row("paper_sea", "element", "white", "sea", 35),
    row("paper_border", "element", "grey60", "border", 36),
    row("removed_qc_paper", "fp_share_paper", k["purple"], "removed by data QC", 1),
    row("removed_used_paper", "fp_share_paper", k["orange"], "removed by the measured-NEE filter", 2),
    row("kept_paper", "fp_share_paper", k["green"], "kept after all filters", 3),
    row("ustar_removed", "paper_ustar", "grey70", "removed by the u* filter", 1),
    row("ustar_accepted", "paper_ustar", "grey20", "accepted (u* ≥ threshold)", 2),
    row("nee", "paper_flux", k["black"], "NEE − RECO_NT", 1, shape = 16),
    row("fc", "paper_flux", "grey50", "FC − RECO_NT", 2, shape = 1),
    # spec 20 amendment 1: F9 (d) NEE at the stations without a storage profile (lighter tone)
    row("nee_noprof", "paper_flux", "grey72", "NEE − RECO_NT (no storage profile)", 3, shape = 16),
    # spec 20 amendment 1: F3 day (open) and night (filled) points; F5 (c) rows; FS11_5 bands over the stations
    row("day", "paper_daynight", k["black"], "day", 1, shape = 1),
    row("night", "paper_daynight", k["black"], "night", 2, shape = 16),
    row("paper_rows", "element", "grey60", "night half-hours", 37),
    row("paper_band_iqr", "element", "grey65", "p25-p75 of the station medians", 38),
    row("paper_band_p10", "element", "grey85", "p10-p90 of the station medians", 39),
    # spec 20 amendment 2: F3 range bars (day = light tint of the main-pair colour, night = the main-pair colour),
    # F5 (c) stations (exceptions in two warm colours, the station without an exception in dark grey)
    row("day", "paper_ta_bar", "#ADE4F8", "day (p10–p90, median)", 1),
    row("night", "paper_ta_bar", "#33BBEE", "night (p10–p90, median)", 2),
    row("paper_median_tick", "element", k["black"], "median", 40),
    row("exception_1", "paper_f5c", "#EE7733", "exception", 1, "solid"),
    row("exception_2", "paper_f5c", "#CC3311", "exception", 2, "42"),
    row("no_exception", "paper_f5c", "grey25", "no exception", 3, "12")
  )
})

#' Style values of plotted categories
#'
#' @param ids Category ids [character].
#' @param what Column of [pblh_sources_style]: `"colour"`, `"label"`, `"linetype"`, `"order"` or `"shape"`.
#' @param group Group of the ids (`"source"`, `"footprint_case"`, ...).
#' @return Named vector (names = `ids`); aborts on an id without a style row.
style_of <- function(ids, what = "colour", group = "source") {
  st <- pblh_sources_style[pblh_sources_style$group == group, ]
  miss <- setdiff(ids, st$id)
  if (length(miss)) cli::cli_abort("No style for {.val {miss}} in group {.val {group}} ({.code pblh_sources_style}).")
  stats::setNames(st[[what]][match(ids, st$id)], ids)
}

#' Ids of a style group in plotting order
#'
#' @param group Style group.
#' @param ids Optional subset of ids to keep [character].
#' @return Character vector of ids, ordered by `order`.
style_ids <- function(group = "source", ids = NULL) {
  st <- pblh_sources_style[pblh_sources_style$group == group, ]
  st <- st[order(st$order, seq_len(nrow(st))), ]
  if (is.null(ids)) st$id else st$id[st$id %in% ids]
}

#' Theme of all figures
#'
#' @param base_size Base font size [pt].
#' @param y_text_size Size of the y-axis tick labels [pt]; `NULL` = from `base_size` (fix-15: long site axes).
#' @return A ggplot2 theme (caption left-aligned, as the subtitle).
theme_pblh <- function(base_size = 10, y_text_size = NULL) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      plot.caption = ggplot2::element_text(hjust = 0, size = ggplot2::rel(0.8)),
      plot.caption.position = "plot",
      axis.text.y = if (is.null(y_text_size)) NULL else ggplot2::element_text(size = y_text_size),
      strip.background = ggplot2::element_rect(fill = "grey92", colour = NA),
      legend.position = "bottom",
      legend.key.width = ggplot2::unit(1.2, "lines"),
      panel.spacing = ggplot2::unit(0.6, "lines")
    )
}

#' Colours of the PBLH sources
#'
#' @return Named character vector of colours, names = source ids ([pblh_sources_style], group `source`).
source_palette <- function() style_of(style_ids("source"), "colour")

#' Readable source labels
#'
#' @return Named character vector, names = source ids ([pblh_sources_style], group `source`).
source_labels <- function() style_of(style_ids("source"), "label")

#' Save a figure (png by default; pdf only for paper figures)
#'
#' A list of ggplot objects is laid out side by side, or in `nrow` rows filled row by row (base `grid` viewports;
#' no extra package). PNG at 300 dpi by default; add `"pdf"` to `formats`
#' only for the final paper figures (CLAUDE.md, Style).
#'
#' @param p A ggplot object or a list of them.
#' @param name File name without extension [character].
#' @param width_cm,height_cm Size [cm].
#' @param dir Output directory; default `<output_dir>/figures` from `config.yml`.
#' @param formats Output formats, any of `"png"`, `"pdf"` [character];
#'   default `"png"`.
#' @param nrow Rows of the layout [-] (default 1: all plots side by side).
#' @param heights Relative row heights [-] (default equal).
#' @return Named character vector of the written paths (names = formats),
#'   invisibly.
save_figure <- function(p, name, width_cm = 16, height_cm = 10, dir = NULL, formats = "png", nrow = 1L,
                        heights = NULL) {
  bad <- setdiff(formats, c("png", "pdf"))
  if (length(formats) == 0 || length(bad) > 0) cli::cli_abort("{.arg formats} must be any of {.val png}, {.val pdf}.")
  if (is.null(dir)) dir <- file.path(resolve_path(get_cfg()$output_dir, must_exist = FALSE), "figures")
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  plots <- if (inherits(p, "ggplot")) list(p) else p
  ncol <- ceiling(length(plots) / nrow)
  if (is.null(heights)) heights <- rep(1, nrow)
  if (length(heights) != nrow) cli::cli_abort("{.arg heights} must have {nrow} value{?s}.")
  draw <- function() {
    grid::grid.newpage()
    grid::pushViewport(grid::viewport(layout = grid::grid.layout(nrow, ncol, heights = grid::unit(heights, "null"))))
    for (i in seq_along(plots)) {
      print(plots[[i]], vp = grid::viewport(layout.pos.row = (i - 1) %/% ncol + 1, layout.pos.col = (i - 1) %% ncol + 1),
            newpage = FALSE)
    }
    invisible(NULL)
  }
  w <- width_cm / 2.54
  h <- height_cm / 2.54
  paths <- c()
  if ("png" %in% formats) {
    paths["png"] <- file.path(dir, paste0(name, ".png"))
    grDevices::png(paths[["png"]], width = w, height = h, units = "in", res = 300)
    tryCatch(draw(), finally = grDevices::dev.off())
  }
  if ("pdf" %in% formats) {
    paths["pdf"] <- file.path(dir, paste0(name, ".pdf"))
    pdf_dev <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
    pdf_dev(paths[["pdf"]], width = w, height = h)
    tryCatch(draw(), finally = grDevices::dev.off())
  }
  invisible(paths)
}

# --- Spec 11 E: plotting convention (G 2026-10-29). In every comparison figure, values outside the comparable set
# (distance class, aerosol window, regime) are drawn but faded (alpha 0.3) behind the comparable ones, with the
# legend entry "not comparable (shown for context)". Metrics are computed on the comparable set only. When every
# value is comparable the helpers add nothing, so the figure is unchanged.

#' Legend label of the faded context values
#'
#' @return Character.
context_label <- function() "not comparable (shown for context)"

#' Comparable / context factor
#'
#' @param comparable Logical per row (`NA` counts as not comparable).
#' @return Factor with levels `comparable`, `context`.
comparable_set <- function(comparable) {
  factor(ifelse(comparable %in% TRUE, "comparable", "context"), levels = c("comparable", "context"))
}

#' Alpha scale of the comparable set (legend shows the context entry only)
#'
#' @param context_alpha Opacity of the context values [0-1].
#' @return ggplot2 scale.
scale_alpha_comparable <- function(context_alpha = 0.3) {
  ggplot2::scale_alpha_manual(values = c(comparable = 1, context = context_alpha), breaks = "context",
                              labels = c(context = context_label()), name = NULL, drop = TRUE)
}

#' Faded points for the context rows
#'
#' @param data Data frame with the plotted columns and a logical `comparable` column.
#' @param mapping `ggplot2::aes()` of x and y.
#' @param size Point size [mm].
#' @return List of layers (empty when every row is comparable).
geom_context_points <- function(data, mapping, size = 0.5) {
  d <- data[!(data$comparable %in% TRUE), ]
  if (nrow(d) == 0) return(list())
  d$.set <- comparable_set(d$comparable)
  list(ggplot2::geom_point(data = d, mapping = utils::modifyList(mapping, ggplot2::aes(alpha = .data$.set)),
                           colour = style_of("context", "colour", "element"), size = size, stroke = 0, inherit.aes = FALSE),
       scale_alpha_comparable())
}

#' Lines faded outside the comparable set
#'
#' The whole line is drawn faded and its comparable stretches on top at full opacity (each stretch a separate group,
#' so no segment joins two stretches across a context gap).
#'
#' @param data Data frame with the x, y, colour columns, the grouping columns and a logical `comparable` column.
#' @param mapping `ggplot2::aes()` of x, y and colour (and linetype).
#' @param group_cols Columns defining one line (e.g. `c("season", "variable")`) [character].
#' @param x Name of the x column (order along the line) [character].
#' @param linewidth Line width [mm].
#' @return List of layers: a plain `geom_line()` when every row is comparable.
geom_line_comparable <- function(data, mapping, group_cols, x, linewidth = 0.6) {
  if (all(data$comparable %in% TRUE)) return(list(ggplot2::geom_line(data = data, mapping = mapping,
                                                                     linewidth = linewidth, na.rm = TRUE)))
  data <- data[do.call(order, c(unname(as.list(data[group_cols])), list(data[[x]]))), ]
  key <- interaction(data[group_cols], drop = TRUE, lex.order = TRUE)
  run <- stats::ave(as.integer(data$comparable %in% TRUE), key, FUN = function(v) cumsum(c(1L, diff(v) != 0)))
  data$.line <- interaction(key, drop = TRUE)
  data$.seg <- interaction(key, run, drop = TRUE)
  data$.set_ctx <- comparable_set(FALSE)
  com <- data[data$comparable %in% TRUE, ]
  com$.set <- comparable_set(TRUE)
  list(
    ggplot2::geom_line(data = data, mapping = utils::modifyList(mapping, ggplot2::aes(group = .data$.line,
                                                                                    alpha = .data$.set_ctx)),
                       linewidth = linewidth, na.rm = TRUE),
    ggplot2::geom_line(data = com, mapping = utils::modifyList(mapping, ggplot2::aes(group = .data$.seg,
                                                                                   alpha = .data$.set)),
                       linewidth = linewidth, na.rm = TRUE),
    scale_alpha_comparable()
  )
}

#' Display data of the clear-day growth figures (unpaired; G 2026-11-26)
#'
#' Unlike [growth_curves()] (the tables: hours with every variable valid), each variable is summarised on its own
#' valid values of the rows passed (the clear days): model and ERA5 curves from all clear-day hours, the measured
#' curve from its own exact values. Medians per season x apparent solar hour on the complete hour grid (0-23), `NA`
#' where a variable has fewer than `n_min` values, so the lines break there. For `meas_var`, the values of the bins
#' with 1 to `n_min - 1` values are returned as points. With `kind` (censored source, [measured_interval()]), the
#' share of the usable measured rows per bin that are censored below z_min (`below`, qc 1) or signal-limited lower
#' bounds (`lower_bound`, qc 3).
#'
#' @param g Tibble with `timestamp_utc` [POSIXct UTC, interval start] and the columns `vars` [m].
#' @param vars Variables [character]; @param meas_var The measured variable (one of `vars`) [character].
#' @param lon Site longitude [decimal degrees E]; @param mid_s Offset from the time stamp to the interval midpoint [s].
#' @param n_min Smallest number of values for a median [-] (default 10).
#' @param kind Measured kind per row of `g` (`exact`, `below`, `lower_bound`, `NA` = not usable), or `NULL`.
#' @return List: `lines` (`season`, `ast_hour` [h], `x` [h, bin centre], `variable`, `n`, `median`, `q25`, `q75`
#'   [m, `NA` if n < n_min; quartiles for the spec-20 notch band]), `points` (`season`, `ast_hour`, `x`, `variable`, `pblh_m` [m]), `strip` (`NULL`, or `season`,
#'   `ast_hour`, `x`, `n_usable`, `share_below`, `share_lower_bound` [0-1]).
growth_display_data <- function(g, vars, meas_var, lon, mid_s, n_min = 10, kind = NULL) {
  season <- season_of(g$timestamp_utc)
  ast <- floor(apparent_solar_hour(g$timestamp_utc + mid_s, lon))
  long <- dplyr::bind_rows(lapply(vars, function(v) {
    ok <- !is.na(g[[v]])
    dplyr::tibble(season = season[ok], ast_hour = ast[ok], variable = v, pblh_m = g[[v]][ok])
  }))
  s <- dplyr::summarise(dplyr::group_by(long, season, ast_hour, variable), n = dplyr::n(),
                        median = stats::median(pblh_m), q25 = stats::quantile(pblh_m, 0.25, names = FALSE),
                        q75 = stats::quantile(pblh_m, 0.75, names = FALSE), .groups = "drop")
  grid <- expand.grid(season = levels(season), ast_hour = 0:23, variable = vars, stringsAsFactors = FALSE)
  grid$season <- factor(grid$season, levels = levels(season))
  lines <- dplyr::left_join(dplyr::as_tibble(grid), s, by = c("season", "ast_hour", "variable"))
  lines$n[is.na(lines$n)] <- 0L
  lines$median[lines$n < n_min] <- NA_real_
  lines$q25[lines$n < n_min] <- NA_real_
  lines$q75[lines$n < n_min] <- NA_real_
  lines$x <- lines$ast_hour + 0.5
  lines <- lines[order(lines$variable, lines$season, lines$ast_hour),
                 c("season", "ast_hour", "x", "variable", "n", "median", "q25", "q75")]
  few <- s[s$variable == meas_var & s$n < n_min, c("season", "ast_hour")]
  pts <- dplyr::semi_join(long[long$variable == meas_var, ], few, by = c("season", "ast_hour"))
  pts$x <- pts$ast_hour + 0.5
  strip <- NULL
  if (!is.null(kind)) {
    u <- !is.na(kind)
    st <- dplyr::summarise(dplyr::group_by(dplyr::tibble(season = season[u], ast_hour = ast[u], kind = kind[u]),
                                           season, ast_hour),
                           n_usable = dplyr::n(), share_below = mean(kind == "below"),
                           share_lower_bound = mean(kind == "lower_bound"), .groups = "drop")
    st$x <- st$ast_hour + 0.5
    strip <- st[c("season", "ast_hour", "x", "n_usable", "share_below", "share_lower_bound")]
  }
  list(lines = lines, points = pts[c("season", "ast_hour", "x", "variable", "pblh_m")], strip = strip)
}

#' Clear-day growth figure (spec 11 D, spec 17; G 2026-11-26)
#'
#' Lines of [growth_display_data()] (broken at missing bins), the measured values of the bins with too few values as
#' small open points, and for a censored source a band under the curves with the share of the usable measured rows
#' censored below z_min (qc 1) and signal-limited (qc 3) per hour (band height = share 1, dotted line at the top).
#'
#' @param dd Output of [growth_display_data()].
#' @param pal,labs Named colours and labels per variable (names = variables, legend order).
#' @param meas_var The measured variable [character].
#' @param window Comparable window of an aerosol source [h, apparent solar time, length 2], or `NULL` (all hours).
#' @param day_labels Tibble `season`, `label` (e.g. number of clear days) written in each panel, or `NULL`.
#' @param title,subtitle,caption Texts.
#' @return ggplot.
plot_growth_clearday <- function(dd, pal, labs, meas_var, window = NULL, day_labels = NULL, title = NULL,
                                 subtitle = NULL, caption = NULL) {
  ln <- dd$lines[dd$lines$variable %in% names(pal), ]
  ln$variable <- factor(ln$variable, levels = names(pal))
  ln$comparable <- if (is.null(window)) TRUE else ln$x >= window[1] & ln$x < window[2]
  pt <- dd$points[dd$points$variable %in% names(pal), ]
  pt$variable <- factor(pt$variable, levels = names(pal))
  y_top <- max(c(ln$median, pt$pblh_m, 1), na.rm = TRUE)
  p <- ggplot2::ggplot(ln) +
    geom_line_comparable(ln, ggplot2::aes(x, median, colour = variable), c("season", "variable"), "x")
  if (nrow(pt) > 0) {
    p <- p + ggplot2::geom_point(data = pt, ggplot2::aes(x, pblh_m, colour = variable), shape = 1, size = 0.9,
                                 stroke = 0.4, show.legend = FALSE)
  }
  if (!is.null(dd$strip) && nrow(dd$strip) > 0) {
    b0 <- -0.2 * y_top
    bh <- 0.14 * y_top
    st <- dd$strip
    r1 <- dplyr::tibble(season = st$season, xmin = st$x - 0.45, xmax = st$x + 0.45, ymin = b0,
                        ymax = b0 + bh * st$share_below, kind = "1")
    r3 <- dplyr::tibble(season = st$season, xmin = st$x - 0.45, xmax = st$x + 0.45, ymin = r1$ymax,
                        ymax = r1$ymax + bh * st$share_lower_bound, kind = "3")
    rr <- dplyr::bind_rows(r1, r3)
    rr$kind <- factor(rr$kind, levels = c("1", "3"))
    frame <- dplyr::tibble(season = factor(levels(ln$season), levels = levels(ln$season)), y = b0, yend = b0 + bh)
    ref_col <- style_of("reference_line", "colour", "element")
    p <- p +
      ggplot2::geom_rect(data = rr, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, fill = kind),
                         inherit.aes = FALSE) +
      ggplot2::geom_hline(data = frame, ggplot2::aes(yintercept = y), linewidth = 0.2, colour = ref_col) +
      ggplot2::geom_hline(data = frame, ggplot2::aes(yintercept = yend), linewidth = 0.2, linetype = "dotted",
                          colour = ref_col) +
      ggplot2::scale_fill_manual(values = stats::setNames(style_of(c("1", "3"), "colour", "qc"), c("1", "3")),
                                 labels = paste0("qc ", style_of(c("1", "3"), "label", "qc")),
                                 name = "Band: share of usable\nhalf-hours per hour", drop = FALSE)
  }
  if (!is.null(day_labels)) {
    p <- p + ggplot2::geom_text(data = day_labels, ggplot2::aes(x = 5.2, y = Inf, label = label), hjust = 0,
                                vjust = 1.3, size = 2.6)
  }
  p +
    ggplot2::facet_wrap(~season, nrow = 2, drop = FALSE) +
    ggplot2::scale_colour_manual(values = pal, labels = labs, name = NULL, drop = FALSE) +
    ggplot2::scale_x_continuous(breaks = seq(4, 22, 2), limits = c(5, 21)) +
    ggplot2::scale_y_continuous(breaks = function(l) {
      b <- pretty(c(0, l[2]))
      b[b >= 0]
    }) +
    ggplot2::labs(x = "Apparent solar time [h, interval midpoint]", y = "Median PBLH / MLH [m]", title = title,
                  subtitle = subtitle, caption = caption) +
    theme_pblh() +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2, order = 1),
                    fill = ggplot2::guide_legend(ncol = 1, order = 2))
}

# --- Spec 20: paper figures v1 (shared design rules, one place; G 2026-12-02/03) ------------------------------------
# No title, subtitle or caption inside an image (captions live in the text); panel letters top left; the planetary
# boundary-layer height is always "PBLH" (never "h"); station ids coloured by land cover (IGBP) with one IGBP legend
# per figure; sources differ by colour and fill only (circles); one colour per source pair; equal panel heights
# (patchwork); 174 mm wide (84 mm single column), PNG 300 dpi, fonts >= 7 pt.

#' Colours of the land-cover (IGBP) classes
#'
#' @param classes IGBP classes [character]; `NULL` = every class of the style table.
#' @return Named character vector of colours (names = classes, station-order of the classes); aborts on a class
#'   without a style row.
igbp_colours <- function(classes = NULL) {
  ids <- if (is.null(classes)) style_ids("igbp") else style_ids("igbp", unique(classes))
  miss <- setdiff(unique(stats::na.omit(classes)), ids)
  if (length(miss)) cli::cli_abort("No IGBP colour for {.val {miss}} ({.code pblh_sources_style}, group igbp).")
  style_of(ids, "colour", "igbp")
}

#' Colours of the source pairs (difference = first minus second)
#'
#' @return Named character vector (names = pair ids: `era5_vs_pblhmod_clim` (main), `pblhmod_clim_vs_pblhmod`,
#'   `era5_vs_pblhmod`).
pair_colours <- function() style_of(style_ids("paper_pair"), "colour", "paper_pair")

#' Theme of the paper figures (spec 20)
#'
#' theme_bw at 8 pt (tick labels and legends 7 pt), strips left-aligned without fill (panel letters top left), no grid
#' lines (the thin panel border stays; reference lines are drawn by the figures), legend at the bottom (spec 20
#' amendment 1). Titles, subtitles and captions are never set by the paper figure functions.
#'
#' @param base_size Base font size [pt].
#' @param markdown_y Station ids on the y axis as coloured markdown ([paper_site_labels()]) [logical].
#' @param markdown_x Same for the x axis [logical].
#' @return A ggplot2 theme.
theme_paper <- function(base_size = 8, markdown_y = FALSE, markdown_x = FALSE) {
  t <- ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(fill = NA, colour = "grey30", linewidth = 0.3),
      axis.text = ggplot2::element_text(size = 7),
      legend.text = ggplot2::element_text(size = 7),
      legend.title = ggplot2::element_text(size = 7.5),
      strip.text = ggplot2::element_text(size = 7.5, hjust = 0, face = "bold"),
      strip.background = ggplot2::element_blank(),
      legend.position = "bottom",
      legend.key.size = ggplot2::unit(0.8, "lines"),
      legend.margin = ggplot2::margin(0, 0, 0, 0),
      panel.spacing = ggplot2::unit(0.5, "lines"),
      plot.tag = ggplot2::element_text(size = 9, face = "bold"),
      plot.tag.position = c(0, 1)
    )
  if (markdown_y) t <- t + ggplot2::theme(axis.text.y = ggtext::element_markdown(size = 7))
  if (markdown_x) t <- t + ggplot2::theme(axis.text.x = ggtext::element_markdown(size = 7))
  t
}

#' Station labels coloured by land cover (markdown for ggtext)
#'
#' @param site_id Station codes [character]; @param igbp IGBP class per station [character].
#' @param suffix Text appended to each id (e.g. exception marks) [character, recycled]; markdown characters escaped.
#' @return Named character vector (names = `site_id`) of `<span style='color:...'>id</span>` strings.
paper_site_labels <- function(site_id, igbp, suffix = "") {
  col <- igbp_colours(igbp)[igbp]
  suffix <- gsub("([*_])", "\\\\\\1", rep_len(suffix, length(site_id)))
  stats::setNames(paste0("<span style='color:", col, "'>", site_id, suffix, "</span>"), site_id)
}

#' Station order of the paper figures: land cover (IGBP style order), then a value
#'
#' @param site_id Station codes; @param igbp IGBP class per station; @param value Ordering value per station.
#' @param decreasing Order the value decreasing within a class [logical].
#' @return Station codes in order (first = top of a station axis).
paper_site_order <- function(site_id, igbp, value = NULL, decreasing = FALSE) {
  rank_igbp <- match(igbp, style_ids("igbp"))
  v <- if (is.null(value)) rep(0, length(site_id)) else if (decreasing) -value else value
  site_id[order(rank_igbp, v, site_id, na.last = TRUE)]
}

#' Station order by a value only (spec 20 amendment 1: highest on top, stations without a value last)
#'
#' @param site_id Station codes; @param value Ordering value per station.
#' @return Station codes in order (first = top of a station axis = highest value).
paper_value_order <- function(site_id, value) {
  site_id[order(-value, site_id, na.last = TRUE)]
}

#' Legend strip of the IGBP classes (one per figure, attached below with patchwork)
#'
#' @param classes IGBP classes present in the figure [character].
#' @return ggplot (classes as coloured text in one row).
igbp_legend_plot <- function(classes) {
  cl <- style_ids("igbp", unique(classes))
  d <- dplyr::tibble(x = seq_along(cl), lab = cl)
  ggplot2::ggplot(d, ggplot2::aes(x, 0, label = lab, colour = lab)) +
    ggplot2::annotate("text", x = 0.4, y = 0, label = "Land cover (IGBP):", hjust = 1, size = 7 / ggplot2::.pt) +
    ggplot2::geom_text(size = 7 / ggplot2::.pt, fontface = "bold", show.legend = FALSE) +
    ggplot2::scale_colour_manual(values = igbp_colours(cl)) +
    ggplot2::scale_x_continuous(limits = c(-2.2, max(length(cl), 6) + 0.5), expand = c(0, 0)) +
    ggplot2::theme_void()
}

#' Attach the IGBP legend strip below a figure (patchwork)
#'
#' @param p ggplot or patchwork; @param classes IGBP classes present; @param height_mm Strip height [mm].
#' @return patchwork.
with_igbp_legend <- function(p, classes, height_mm = 5) {
  patchwork::wrap_plots(p, igbp_legend_plot(classes), ncol = 1,
                        heights = grid::unit(c(1, height_mm), c("null", "mm")))
}

#' Facet labeller with panel letters ("a  unstable", "b  neutral", ...)
#'
#' @param levels Facet levels in panel order [character]; @param labels Display labels (default `levels`).
#' @param start Index of the first letter [integer].
#' @return Named character vector for `ggplot2::as_labeller()`.
paper_letters <- function(levels, labels = levels, start = 1L) {
  stats::setNames(paste0(letters[seq_along(levels) + start - 1L], "   ", labels), levels)
}

#' Approximate 95 % confidence interval of a median (boxplot notch; McGill et al. 1978)
#'
#' median +- 1.58 IQR / sqrt(n).
#'
#' @param median,q25,q75 Median and quartiles [unit of the data]; @param n Number of values [-].
#' @return Tibble `lo`, `hi` [unit of the data]; `NA` where `n` < 1.
notch_ci <- function(median, q25, q75, n) {
  half <- ifelse(is.finite(n) & n >= 1, 1.58 * (q75 - q25) / sqrt(n), NA_real_)
  dplyr::tibble(lo = median - half, hi = median + half)
}

#' Save a paper figure (PNG, 300 dpi; spec 20)
#'
#' @param p ggplot or patchwork; @param name File name without extension; @param height_mm Height [mm].
#' @param width_mm Width [mm] (174 double column, 84 single column); @param dir Output folder.
#' @return Path of the PNG, invisibly.
save_paper_figure <- function(p, name, height_mm, width_mm = 174, dir) {
  invisible(save_figure(p, name, width_cm = width_mm / 10, height_cm = height_mm / 10, dir = dir, formats = "png"))
}
