# Spec 20: paper figures v1 (PNG only), from frozen and collected tables. No model run, nothing existing overwritten:
# the figures go to <output_dir>/figures/paper/ (or --figures=DIR), with a manifest of the source table of each.
#
# Usage: Rscript scripts/20_paper_figures.R --from-tables=DIR1[,DIR2,...] [--figures=DIR] [--only=F1,F3,...]
#   --from-tables  folders searched in order for each table (first match wins; recorded in the manifest).
#   --figures      output folder (default <output_dir>/figures/paper).
#   --only         figure ids to draw (default all): F1 F2 F3 F4 F5 F6 F7 F8 F9 FS3_1 FS3_2 FS4_1 ... FS11_5 TS4_1.
# Local call (frozen v1 + collected cluster tables + PC tables):
#   Rscript scripts/20_paper_figures.R --from-tables=data/analysis-v1/tables,data/cluster_spec17/tables,data/cluster_spec18/tables,data/cluster_spec19/tables,output/tables
# Optional tables (cluster, docs/local/cluster_commands_spec20.md): 20_mc_rows_<site>.csv (F4 exact reference, FS4_4),
# 19_row_level_rows_clim.csv (F5 b with ERA5 - PBLHmod-clim), 20_growth_display_<site>.csv (F8, FS6_1),
# 20_driver_bins_<site>.csv (FS5_1 with drivers and day / night). Without them the script says which fallback it used.

for (f in list.files(here::here("R"), pattern = "\\.R$", full.names = TRUE)) source(f)

args <- commandArgs(trailingOnly = TRUE)
opt <- function(k, default = NULL) {
  x <- grep(paste0("^--", k, "="), args, value = TRUE)
  if (length(x)) sub(paste0("^--", k, "="), "", x[1]) else default
}
bad <- setdiff(sub("=.*$", "", args), c("--from-tables", "--figures", "--only"))
if (length(bad)) cli::cli_abort("Unknown argument{?s}: {.val {bad}}.")
cfg <- get_cfg()
out_root <- resolve_path(cfg$output_dir, must_exist = FALSE)
dirs <- trimws(strsplit(opt("from-tables", file.path(out_root, "tables")), ",")[[1]])
for (d in dirs) if (!dir.exists(d)) cli::cli_abort("Table folder {.path {d}} not found.")
fig_dir <- opt("figures", file.path(out_root, "figures", "paper"))
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
all_ids <- c("F1", "F2", "F3", "F4", "F5", "F6", "F7", "F8", "F9", "FS3_1", "FS3_2", "FS4_1", "FS4_2", "FS4_3",
             "FS4_4", "FS4_5", "FS5_1", "FS6_1", "FS9_1", "FS10_1", "FS10_2", "FS10_3", "FS11_1", "FS11_2", "FS11_3",
             "FS11_4", "FS11_5", "TS4_1")
only <- opt("only")
todo <- if (is.null(only)) all_ids else trimws(strsplit(only, ",")[[1]])
if (length(bad <- setdiff(todo, all_ids))) cli::cli_abort("Unknown figure id{?s}: {.val {bad}}.")

# --- table lookup with a manifest -------------------------------------------------------------------------------------
manifest <- list()
used <- function(fig, paths) manifest[[length(manifest) + 1]] <<- dplyr::tibble(figure = fig, table = paths)
find_tab <- function(name, required = TRUE) {
  for (d in dirs) if (file.exists(p <- file.path(d, name))) return(p)
  if (required) cli::cli_abort("Table {.file {name}} not found in {.path {dirs}}.")
  NULL
}
tab <- function(fig, name, required = TRUE) {
  p <- find_tab(name, required)
  if (is.null(p)) return(NULL)
  used(fig, p)
  paper_rd(p)
}
# per-site tables: the first folder that has the file of each site
site_tabs <- function(fig, prefix, ids, required = FALSE) {
  ps <- vapply(ids, function(s) {
    p <- find_tab(paste0(prefix, s, ".csv"), FALSE)
    if (is.null(p)) NA_character_ else p
  }, character(1))
  if (required && anyNA(ps)) cli::cli_abort("{.file {prefix}<site>.csv} missing for {.val {ids[is.na(ps)]}}.")
  ok <- ps[!is.na(ps)]
  if (length(ok)) used(fig, unname(ok))
  dat <- dplyr::bind_rows(lapply(names(ok), function(s) {
    x <- paper_rd(ok[[s]])
    if (!"site_id" %in% names(x)) x <- dplyr::mutate(x, site_id = s, .before = 1)
    x
  }))
  list(data = dat, missing = ids[is.na(ps)])
}
notes <- character()
note <- function(...) {
  x <- paste0(...)
  notes <<- c(notes, x)
  cli::cli_alert_info(x)
}
save <- function(id, p, name, height_mm, width_mm = 174) {
  path <- file.path(fig_dir, paste0(name, ".png"))
  save_paper_figure(p, name, height_mm, width_mm, dir = fig_dir)
  kb <- round(file.size(path) / 1024)
  cli::cli_alert_success("{id}: {.path {path}} ({kb} kB)")
}
draw <- function(id, expr) {
  if (!id %in% todo) return(invisible(NULL))
  tryCatch(expr, error = function(e) {
    note(id, ": NOT drawn (", conditionMessage(e), ")")
  })
}

# --- stations -------------------------------------------------------------------------------------------------------
read_ids <- function(f) {
  x <- trimws(readLines(here::here("config", f), warn = FALSE))
  x[nzchar(x) & !startsWith(x, "#")]
}
run_ids <- read_ids("run_sites.txt")
sites <- read_sites(resolve_path(cfg$sites_file))
meta <- paper_meta(sites, run_ids)
ms <- read_measured_sites(resolve_path(cfg$measured_sites_file))
meas_ids <- read_ids("measured_run_sites.txt")
mc_ids <- read_ids("footprint_mc_sites.txt")

ta_name <- "09_network_fp_target_area.csv"
status <- paper_exception_status(paper_rd(find_tab(ta_name)))

# --- main figures ---------------------------------------------------------------------------------------------------
draw("F1", {
  d <- meta
  # spec 20 amendment 1: DE-Tha drawn as a secondary station like CZ-Lnz (its SkyVUE row is `inventory`: built-in MLH
  # not used, G 2026-11-12; the raw profiles stay a spec-14 secondary source)
  d$meas <- unname(paper_meas_class(ms, d$site_id, as_secondary = "DE-Tha"))
  note("F1: secondary (open grey ring): ", paste(d$site_id[d$meas %in% "meas_secondary"], collapse = ", "),
       "; DE-Tha by rule (measured_sites.csv status inventory), CZ-Lnz by its status secondary.")
  used("F1", c(resolve_path(cfg$sites_file), resolve_path(cfg$measured_sites_file), "rnaturalearthdata::countries50"))
  save("F1", plot_paper_map(d), "F1_map", 120)
})

draw("F2", {
  met <- tab("F2", "09_network_era5_metrics.csv")
  save("F2", plot_paper_logratio(network_logratio_table(met), meta), "F2_pblh_disagreement", 190)
})

draw("F3", {
  ta <- tab("F3", ta_name)
  # spec 20 amendment 1: day and night as separate points; "*" on the exception points (separate strata)
  save("F3", plot_paper_ta_daynight(ta, meta), "F3_ta_diff", 200)
  ex <- status[status$separate, ]
  for (i in seq_len(nrow(ex))) note("F3 exception ", ex$site_id[i], " (marked at the bar end): ", ex$cells_separate[i])
})

draw("F4", {
  s <- tab("F4", "16_network_uncertainty.csv")
  rows <- site_tabs("F4", "20_mc_rows_", mc_ids)
  # spec 20 amendment 1: three solid source lines (main pair, PBLHmod-clim - PBLHmod grey, ERA5 - PBLHmod yellow)
  pairs <- c("era5_vs_pblhmod_clim", "pblhmod_clim_vs_pblhmod", "era5_vs_pblhmod")
  if (length(rows$missing)) {
    # interim: the two exact Monte Carlo references that exist; the main pair needs the 20c rows (cluster)
    ref <- paper_mc_reference(c("era5_vs_pblhmod", "pblhmod_clim_vs_pblhmod"), NULL, s)
    note("F4: 20_mc_rows_<site>.csv missing (", paste(rows$missing, collapse = ", "), "): INTERIM figure with the ",
         "exact Monte Carlo references ERA5 - PBLHmod and PBLHmod-clim - PBLHmod; the ERA5 - PBLHmod-clim line and the ",
         "new ratio need scripts/20c_mc_rows.R on the cluster (docs/local/cluster_commands_spec20.md).")
  } else {
    ref <- paper_mc_reference(pairs, rows$data)
  }
  z <- ref[is.finite(ref$median) & ref$median < 0.005 & ref$stratum != "all", ]
  for (p in unique(z$item)) {
    note("F4: |", p, "| = 0.00 pp in ", paste(z$stratum[z$item == p], collapse = ", "),
         ": not drawn (on the frame of the sqrt axis), stated in the legend.")
  }
  jw <- s$median[s$kind == "joint_width" & s$scope == "network" & s$stratum == "all" & s$quantity == "ta_pp" &
                   s$item == "h_pct30"]
  for (p in unique(ref$item)) {
    se <- ref$median[ref$item == p & ref$stratum == "all"]
    note("F4 ratio |", p, "| ", sprintf("%.3f", se), " pp / joint 1σ (PBLH ± 30 %) ", sprintf("%.2f", jw), " pp = ",
         sprintf("%.3f", se / jw), " (", unique(ref$method), ").")
  }
  save("F4", plot_paper_mc_ranking(s, ref), "F4_mc_input_ranking", 120)
})

draw("F5", {
  ta <- tab("F5", ta_name)
  desc <- tab("F5", "19_site_descriptors.csv")
  t <- paper_night_drivers_table(ta, desc, meta)
  nr <- tab("F5", "19_row_level_rows_clim.csv", required = FALSE)
  if (is.null(nr)) nr <- tab("F5", "19_row_level_rows.csv")
  rf_sites <- c("CH-Dav", "IT-Ren", "BE-Bra")
  rf <- paper_row_fit(nr, rf_sites)
  if (length(miss <- setdiff(rf_sites, rf$fit$site_id))) {
    note("F5 (c): no night rows for ", paste(miss, collapse = ", "), " in the row table: INTERIM without them; cluster ",
         "job rows20 with --row-sites=CH-Dav,IT-Ren,BE-Bra (docs/local/cluster_commands_spec20.md).")
  }
  if (rf$pair != "era5_vs_pblhmod_clim") {
    note("F5 (c): INTERIM with ERA5 - PBLHmod (spec-19 rows); ERA5 - PBLHmod-clim needs the rows20 job.")
  }
  # spec 20 amendment 2: exceptions (spec-15 rule, separate day / night strata) coloured, the others dark grey
  st5 <- paper_exception_status(ta)
  ex5 <- intersect(rf_sites, st5$site_id[st5$separate])
  sm <- paper_f5c_summary(rf)
  for (i in seq_len(nrow(sm))) {
    note("F5 (c) ", sm$site_id[i], if (sm$site_id[i] %in% ex5) " (exception)" else " (no exception)",
         ": n = ", sm$n[i], ", zm/PBLH_ERA5 median ", sprintf("%.3f", sm$zmh_median[i]), ", p90 ",
         sprintf("%.3f", sm$zmh_p90[i]), ", share > 0.1 ", sprintf("%.2f", sm$share_gt[i]), "; linear fit on the ",
         "rows (text only, not drawn): slope ", sprintf("%.1f", sm$slope[i]), " pp per unit zm/PBLH_ERA5, R² ",
         sprintf("%.2f", sm$r2[i]), " (", rf$pair, ").")
  }
  b5 <- paper_f5c_bins(rf$rows)
  note("F5 (c): bins 0.1 decade of zm/PBLH_ERA5, medians and p10-p90 where n >= 20 (", sum(b5$keep), " of ",
       nrow(b5), " station x bin cells); strip = share of the night rows per bin (all bins).")
  note("F5: top panels square; the bottom part spans both columns (not square).")
  save("F5", plot_paper_night_drivers(t, rf, meta, exceptions = ex5), "F5_night_drivers", 230)
})

draw("F6", {
  top <- tab("F6", "09_network_fp_topaffected.csv")
  note("F6: category 'removed by footprint validity' dropped: the 10 % rows are selected among the footprint-valid ",
       "rows (set etc), so it is empty by construction; the panel shows the filters applied after it. One legend ",
       "column per panel (separate plots collected by patchwork); 'removed by data QC' heads the third column.")
  save("F6", plot_paper_topaffected(top, meta), "F6_top_affected", 190)
})

dec_long <- NULL
draw_dec <- function(id, cases, name, h = 120, square = FALSE) {
  dec <- tab(id, "11_gamma_decision.csv")
  dl <- paper_decision_long(dec, cases)
  save(id, plot_paper_decision(dl, meta, lollipop = TRUE, square = square), name, h)
}
draw("F7", {
  # spec 20 amendment 1: lollipop version only, no background bands
  # spec 20 amendment 2: square panel
  draw_dec("F7", c("era5_blh_center", "clim", "default", "gamma_med"), "F7_daytime_evaluation", square = TRUE)
})

growth <- function(fig, ids) {
  disp <- site_tabs(fig, "20_growth_display_", ids)
  if (!length(disp$missing)) return(list(g = paper_growth_table(disp$data), kind = "display (unpaired)"))
  note(fig, ": 20_growth_display_<site>.csv missing for ", paste(disp$missing, collapse = ", "),
       "; all stations drawn from the frozen paired 11_growth_clearday tables (interim).")
  pr <- site_tabs(fig, "11_growth_clearday_", ids, required = TRUE)
  list(g = paper_growth_table(pr$data), kind = "paired (frozen)")
}
draw("F8", {
  ids <- c("CH-Dav", "FR-Gri", "FI-Hyy")
  gg <- growth("F8", ids)
  w <- gg$g[is.finite(gg$g$lo) & (gg$g$type == "turbulence" | (gg$g$x >= 10 & gg$g$x < 16)), ]
  bw <- dplyr::summarise(dplyr::group_by(w, source), median_width_m = stats::median(hi - lo), n_bins = dplyr::n(),
                         .groups = "drop")
  for (i in seq_len(nrow(bw))) {
    note("F8 band (notch, median ± 1.58 IQR / sqrt(n), ", gg$kind, "): ", bw$source[i], " median width ",
         round(bw$median_width_m[i]), " m over ", bw$n_bins[i], " bins (comparable window).")
  }
  save("F8", plot_paper_growth(gg$g, ids, meta, zero_line = TRUE), "F8_growth_clearday", 150)
})

draw("F9", {
  uc <- tab("F9", "18_ustar_cross.csv")
  nights <- tab("F9", "18_storage_nights.csv")
  nr <- tab("F9", "18_nee_residual.csv")
  # spec 20 amendment 1: (b) and (d) from the spec-18 amendment-1 tables once the cluster rerun is back
  ss <- tab("F9", "18_storage_share.csv", required = FALSE)
  if (is.null(ss)) {
    ss <- tab("F9", "18_storage_h.csv")
    note("F9 (b): 18_storage_share.csv missing: INTERIM from the first-run 18_storage_h (median of the night ",
         "SC / NEE ratios, no interval); the share sum|SC| / (sum|FC| + sum|SC|) with 90 % night-block intervals ",
         "(spec 18 amendment 1 §B2) comes with the spec-18 amendment-1 rerun (docs/local/cluster_commands_spec18a1.md).")
  } else {
    note("F9 (b): abs_share = sum|SC| / (sum|FC| + sum|SC|), u*-accepted night rows (spec 18 amendment 1 §B2); ",
         "the signed ratio_of_sums is a supplement statistic (18_storage_share.csv).")
  }
  same <- tab("F9", "18_nee_fc_same.csv", required = FALSE)
  if (is.null(same)) {
    note("F9 (d): 18_nee_fc_same.csv missing: INTERIM from the first-run 18_nee_residual (NEE and FC each on its ",
         "own rows); same-row NEE and FC come with the spec-18 amendment-1 rerun.")
  }
  b <- paper_storage_share_rows(ss)
  d <- paper_flux_residual_rows(nr, same)
  note("F9: one station order for a, b and d (share of night half-hours above the surface layer, highest on top); ",
       "stations without a value left out of b (", length(unique(b$site_id)), " stations) and d (",
       length(unique(d$site_id)), "; NEE without a storage profile in the lighter tone). Not square: station axes ",
       "of up to 39 rows. FR-Hes marked '‡' (canopy height varies; the fixed-zm check of spec 18 amendment 1 D leaves ",
       "its residual unchanged; mark kept until G decides, docs/STATUS.md).")
  save("F9", plot_paper_flux_quality(uc, b, nights, d, meta), "F9_night_flux_quality", 230)
})

# --- supplement -----------------------------------------------------------------------------------------------------
draw("FS3_1", {
  save("FS3_1", plot_paper_gamma_site(tab("FS3_1", "09s_gamma_site.csv"), tab("FS3_1", "09s_gamma_network.csv"), meta),
       "FS3_1_gamma_site", 170)
})
draw("FS3_2", {
  draw_dec("FS3_2", c("era5_blh_center", "clim", "default", "gamma_med", "gamma0025", "gamma_site"),
           "FS3_2_daytime_evaluation_all", h = 150)
})
draw("FS4_1", {
  ta <- tab("FS4_1", ta_name)
  sfx <- stats::setNames(ifelse(status$separate, " *", ""), status$site_id)
  save("FS4_1", plot_paper_pairs_strata(ta, "p10_pp", "median_pp", "p90_pp", meta,
                                        "TA difference [pp] (median, p10-p90)", suffix = sfx, threshold = 5),
       "FS4_1_ta_diff_detail", 200)
})
draw("FS4_2", {
  fe <- tab("FS4_2", "09_network_fp_fetch.csv")
  save("FS4_2", plot_paper_pairs_strata(fe, "p10_lnratio", "median_lnratio", "p90_lnratio", meta,
                                        "ln(x80 a / x80 b) [-] (median, p10-p90)"), "FS4_2_fetch_ratio", 200)
})
draw("FS4_3", {
  save("FS4_3", plot_paper_icos_criteria(tab("FS4_3", "09_network_fp_icos_criteria.csv"), meta),
       "FS4_3_icos_criteria", 200)
})
draw("FS4_4", {
  rows <- site_tabs("FS4_4", "20_mc_rows_", mc_ids)
  if (length(rows$missing)) stop("20_mc_rows_<site>.csv missing for ", paste(rows$missing, collapse = ", "),
                                 " (cluster: scripts/20c_mc_rows.R)")
  save("FS4_4", plot_paper_mc_width(rows$data), "FS4_4_mc_width", 110)
})
draw("FS4_5", {
  oat <- site_tabs("FS4_5", "16_oat_", mc_ids, required = TRUE)$data
  save("FS4_5", plot_paper_validity_flips(mc_flip_shares(oat), meta), "FS4_5_validity_flips", 120)
})
draw("FS5_1", {
  drv <- site_tabs("FS5_1", "20_driver_bins_", run_ids)
  desc <- tab("FS5_1", "19_site_descriptors.csv")
  s1 <- function(var) {
    x <- desc[desc$variable == var & is.na(desc$subset), ]
    stats::setNames(x$value, x$site_id)
  }
  if (!length(drv$missing)) {
    b <- drv$data
    hour_lab <- "Apparent solar time [h]"
    st <- b[b$driver == "all", c("site_id", "daynight", "median")]
  } else {
    note("FS5_1: 20_driver_bins_<site>.csv missing for ", length(drv$missing), " of ", length(run_ids),
         " stations: drawn from the frozen step-04 metrics (pair 6; hour UTC and season, no day / night, no cloud, ",
         "H or spread drivers). Cluster command in docs/local/cluster_commands_spec20.md.")
    met <- site_tabs("FS5_1", "04_metrics_", run_ids, required = TRUE)$data
    b <- driver_bins_from_metrics(met)
    hour_lab <- "Hour [UTC]"
    st <- b[b$driver == "all", c("site_id", "daynight", "median")]
  }
  st$igbp <- meta$igbp[match(st$site_id, meta$site_id)]
  st$sdor_max_m <- unname(s1("sdor_max_m")[st$site_id])
  st$zm_m <- unname(s1("zm_m")[st$site_id])
  net <- driver_bins_network(b)
  for (k in unique(net$driver)) {
    z <- net[net$driver == k, ]
    z <- z[order(z$daynight, z$bin_order), ]
    note("FS5_1 driver ", k, ": ", paste0(z$bin, if (any(z$daynight != "all")) paste0(" ", z$daynight) else "", " ",
                                          sprintf("%+.2f", z$median), collapse = "; "))
  }
  for (v in c("sdor_max_m", "zm_m")) {
    z <- st[is.finite(st[[v]]) & is.finite(st$median), ]
    for (dn in unique(z$daynight)) {
      zz <- z[z$daynight == dn, ]
      note("FS5_1 station ", v, " (", dn, "): Spearman ", sprintf("%.2f", stats::cor(zz[[v]], zz$median,
                                                                                    method = "spearman")),
           ", n = ", nrow(zz))
    }
  }
  pr <- paper_site_labels(st$site_id, st$igbp) # validates the classes
  if (!any(b$driver == "season" & b$daynight %in% c("day", "night"))) {
    note("FS5_1 (e): season not split by day and night (needs the 20b tables): INTERIM.")
  }
  note("FS5_1 caption: (g) sub-grid orography SD = max of the 9 ERA5 cells around the station; (f-h) labelled: the 3 ",
       "stations of largest |deviation| from the class median (f) or the Theil-Sen line in log10 x (g, h), plus CH-Dav ",
       "and IT-Ren.")
  save("FS5_1", with_igbp_legend(plot_paper_drivers(net, st, hour_lab), meta$igbp), "FS5_1_drivers", 130)
})
draw("FS6_1", {
  gg <- growth("FS6_1", meas_ids)
  save("FS6_1", plot_paper_growth(gg$g, meas_ids, meta, panel_letters = FALSE), "FS6_1_growth_all", 290)
})
draw("FS9_1", {
  save("FS9_1", plot_paper_gamma_ratio(tab("FS9_1", "17_gamma_ratio_vs_height.csv")), "FS9_1_gamma_ec_ratio", 110,
       width_mm = 120)
})
draw("FS10_1", {
  ft <- alpine_drivers_table(tab("FS10_1", "19_site_descriptors.csv"))
  save("FS10_1", plot_paper_alpine_drivers(ft, meta), "FS10_1_alpine_drivers", 190)
})
draw("FS10_2", {
  save("FS10_2", plot_paper_row_level(tab("FS10_2", "19_row_level_rows.csv"), meta), "FS10_2_row_level", 140)
})
draw("FS10_3", {
  wh <- tab("FS10_3", "19_night_flows.csv")
  wh <- wh[wh$site_id %in% c("CH-Dav", "IT-Ren", "DE-Tha", "CZ-BK1", "IT-MBo", "BE-Bra"), ]
  save("FS10_3", plot_paper_night_flows(wh, meta), "FS10_3_night_flows", 130)
})
draw("FS11_1", {
  save("FS11_1", plot_paper_sl_share(tab("FS11_1", "18_sl_share.csv"), tab("FS11_1", "18_variables.csv"), meta),
       "FS11_1_sl_share", 190)
})
draw("FS11_2", {
  save("FS11_2", plot_paper_nee_residual(tab("FS11_2", "18_nee_residual.csv"), meta), "FS11_2_nee_residual", 165)
})
draw("FS11_3", {
  save("FS11_3", plot_paper_storage_h(tab("FS11_3", "18_storage_nights.csv"), meta), "FS11_3_storage_pblh", 180)
})
draw("FS11_4", {
  fs4_sites <- c("FR-Gri", "CH-Dav", "FI-Hyy", "BE-Bra", "DE-Tha", "IT-Ren")
  v2 <- tab("FS11_4", "18_panofsky_v2_bins.csv", required = FALSE)
  if (is.null(v2)) {
    note("FS11_4: 18_panofsky_v2_bins.csv missing: INTERIM from the first-run 18_panofsky_bins (sigma_v / u* against ",
         "-PBLH / L, u* on both sides); the dimensional test comes with the spec-18 amendment-1 rerun.")
    save("FS11_4", plot_paper_panofsky(tab("FS11_4", "18_panofsky_bins.csv"), meta, fs4_sites), "FS11_4_panofsky", 90)
  } else {
    # spec 18 amendment 1 A: observed sigma_v^3 against the fitted a u*^3 + b w*^3 (variant main, own rows)
    note("FS11_4: dimensional Panofsky test from 18_panofsky_v2_bins (variant main, own rows; decile medians).")
    p2 <- tab("FS11_4", "18_panofsky_v2.csv", required = FALSE)
    if (!is.null(p2)) {
      z <- p2[p2$variant == "main" & p2$row_basis == "own" & p2$site_id %in% fs4_sites, ]
      for (i in seq_len(nrow(z))) {
        note("FS11_4 ", z$site_id[i], " ", z$source[i], ": a = ", sprintf("%.2f", z$a[i]), ", b = ",
             sprintf("%.3f", z$b[i]), " (b_ref 0.2), partial R² = ", sprintf("%.3f", z$partial_r2[i]),
             ", improvement over the null median ", sprintf("%+.3f", z$pr2_improvement[i]), ", null beaten ",
             sprintf("%.2f", z$pr2_share_beaten[i]), ", n = ", z$n[i], ".")
      }
    }
    if (is.null(p2)) {
      save("FS11_4", plot_paper_panofsky_v2(v2, meta, fs4_sites), "FS11_4_panofsky", 90)
    } else {
      # (b) improvement of each source over its own null, every station (as the 18b working figure)
      z <- p2[p2$variant == "main" & p2$row_basis == "own" & is.finite(p2$pr2_improvement), ]
      z$g <- pec_source_generic(z$source)
      for (g in unique(z$g)) {
        zg <- z[z$g == g, ]
        note("FS11_4 b ", g, ": ", sum(zg$pr2_share_beaten >= 0.95, na.rm = TRUE), " of ", nrow(zg),
             " stations beat 95 % of their null; median improvement ", sprintf("%+.3f", stats::median(zg$pr2_improvement)),
             ".")
      }
      n_st <- length(unique(z$site_id))
      save("FS11_4", plot_paper_panofsky_v2(v2, meta, fs4_sites, pan2 = p2), "FS11_4_panofsky",
           max(150, 4.2 * n_st + 40))
    }
  }
})
draw("FS11_5", {
  save("FS11_5", plot_paper_scf(tab("FS11_5", "18_scf_h.csv")), "FS11_5_scf", 190, width_mm = 130)
})
draw("TS4_1", {
  t <- paper_table_s41(tab("TS4_1", ta_name), tab("TS4_1", "09_network_fp_fetch.csv"))
  p <- file.path(fig_dir, "TS4_1_footprint_differences.csv")
  write_csv_header(t, p, c(
    "Spec 20 Table S4.1: footprint differences of the three PBLH pairs (first minus second), set etc, subset valid_qc_used.",
    "quantity ta_diff_pp = TA(a) - TA(b) [pp]; ln_x80_ratio = ln(x80 a / x80 b) [-]. n, p10, median, p90: rows pooled over the stations (09_network_fp_*); median_of_sites = median of the station medians (n_sites)."))
  writeLines(c("# Table S4.1: footprint differences of the three PBLH pairs (set etc, subset valid_qc_used)",
               paper_table_s41_md(t)), file.path(fig_dir, "TS4_1_footprint_differences.md"), useBytes = TRUE)
  used("TS4_1", c(find_tab(ta_name), find_tab("09_network_fp_fetch.csv")))
  cli::cli_alert_success("TS4_1: {.path {p}} and .md")
})

# --- manifest -------------------------------------------------------------------------------------------------------
# figures not drawn in this run (--only) keep their earlier manifest rows and notes
mf <- dplyr::distinct(dplyr::bind_rows(manifest))
mp <- file.path(fig_dir, "20_paper_figures_sources.csv")
np <- file.path(fig_dir, "20_paper_figures_notes.csv")
nt <- dplyr::tibble(figure = sub("[ :].*$", "", notes), note = notes)
if (file.exists(mp)) {
  old <- paper_rd(mp)
  mf <- dplyr::bind_rows(old[!old$figure %in% todo, ], mf)
}
if (file.exists(np)) {
  old <- paper_rd(np)
  nt <- dplyr::bind_rows(old[!old$figure %in% todo, ], nt)
}
mf <- mf[order(match(mf$figure, all_ids)), ]
nt <- nt[order(match(nt$figure, all_ids)), ]
write_csv_header(mf, mp, c("Spec 20: source table of each paper figure (first folder of --from-tables holding it).",
                           paste0("Folders of the last run: ", paste(dirs, collapse = ", "))))
write_csv_header(nt, np, "Spec 20: notes of the last run of each figure (fallbacks, reported numbers).")
cli::cli_alert_success("Manifest {.path {mp}}, notes {.path {np}} ({length(notes)} new).")
