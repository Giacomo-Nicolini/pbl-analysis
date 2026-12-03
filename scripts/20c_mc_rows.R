# Spec 20: per-row PBLH-source effects and joint 1-sigma widths of the footprint Monte Carlo (spec 16), for figure F4
# (reference line ERA5 - PBLHmod-clim) and FS4_4 (joint width against |ERA5 - PBLHmod-clim|). No FFP run: reads the
# 16a sample (<derived_dir>/footprint_mc/<site>_draws.rds, cluster only) and the collected 16_mc_<site>.csv.
# Writes <output_dir>/tables/20_mc_rows_<site>.csv (`#` header): row_id, stratum, w_row, w_b, src_ta_pp__<pair>,
# src_lnx80__<pair> (pairs era5_vs_pblhmod, pblhmod_clim_vs_pblhmod, era5_vs_pblhmod_clim; first minus second, spec-15
# values of the row) and width_ta_pp__<h option>, width_lnx80__<h option> (design B).
#
# Usage: Rscript scripts/20c_mc_rows.R [SITE ...] [--tables=DIR]
#   Default sites: config/footprint_mc_sites.txt; --tables: folder of 16_mc_<site>.csv (default <output_dir>/tables).

for (f in list.files(here::here("R"), pattern = "\\.R$", full.names = TRUE)) source(f)

args <- commandArgs(trailingOnly = TRUE)
tab_arg <- grep("^--tables=", args, value = TRUE)
ids <- setdiff(args, tab_arg)
if (length(bad <- grep("^--", ids, value = TRUE))) cli::cli_abort("Unknown argument{?s}: {.val {bad}}.")
cfg <- get_cfg()
out_dir <- file.path(resolve_path(cfg$output_dir, must_exist = FALSE), "tables")
tab_dir <- if (length(tab_arg)) sub("^--tables=", "", tab_arg) else out_dir
mc_dir <- file.path(resolve_path(cfg$derived_dir, must_exist = FALSE), "footprint_mc")
if (!length(ids)) {
  x <- trimws(readLines(here::here("config", "footprint_mc_sites.txt"), warn = FALSE))
  ids <- x[nzchar(x) & !startsWith(x, "#")]
}
for (s in ids) {
  draws <- readRDS(file.path(mc_dir, paste0(s, "_draws.rds")))
  src <- mc_source_effects(draws$sample)
  mc <- readr::read_csv(file.path(tab_dir, paste0("16_mc_", s, ".csv")), comment = "#", show_col_types = FALSE)
  for (ho in unique(mc$h_option)) {
    m <- mc[mc$h_option == ho, ]
    src[[paste0("width_ta_pp__", ho)]] <- m$width_ta_pp[match(src$row_id, m$row_id)]
    src[[paste0("width_lnx80__", ho)]] <- m$width_lnx80[match(src$row_id, m$row_id)]
  }
  src <- dplyr::mutate(src, site_id = s, .before = 1)
  p <- file.path(out_dir, paste0("20_mc_rows_", s, ".csv"))
  write_csv_header(src, p, c(
    "Spec 20 (scripts/20c_mc_rows.R): rows of the spec-16 Monte Carlo sample (16a), stratum and weights as 16a (w_row: design A, w_b: design B rows).",
    "src_ta_pp__<pair> = TA(a) - TA(b) [pp] and src_lnx80__<pair> = ln(x80 a / x80 b) [-] of the spec-15 values (08b chunks) of the row; pairs era5_vs_pblhmod, pblhmod_clim_vs_pblhmod, era5_vs_pblhmod_clim.",
    "width_ta_pp__<h option> [pp], width_lnx80__<h option> [-] = (p84 - p16) / 2 of the joint draws (16_mc_<site>.csv; NA for rows not in design B)."))
  cli::cli_alert_success("{s}: {nrow(src)} rows -> {.path {p}}")
}
