# Spec 20 section 4: per-site tables of the drivers of the PBLHmod-clim / ERA5 ratio (figure FS5_1; replaces the GAM).
# Binned medians only, no model run. Reads per site the standard files pblhmod_clim and era5_blh_center, the ERA5
# single-level cloud-base height and sensible heat flux of the tower cell and the step-02 output of PBLHmod-clim (EC H).
# Writes <output_dir>/tables/20_driver_bins_<site>.csv (`#` header; R/paper_drivers.R). Restartable: a site whose
# table exists is skipped unless --force. Call directly, never through run_site.R.
#
# Usage: Rscript scripts/20b_driver_bins.R [--sites=A,B | --sites-file=config/run_sites.txt | --site-index=N]
#          [--out=DIR] [--force]
#   --site-index=N: the N-th site of --sites-file (SLURM array task). Profile: env var R_CONFIG_ACTIVE.

for (f in list.files(here::here("R"), pattern = "\\.R$", full.names = TRUE)) source(f)

args <- commandArgs(trailingOnly = TRUE)
opt <- function(k, def = NULL) {
  v <- sub(paste0("^--", k, "="), "", grep(paste0("^--", k, "="), args, value = TRUE))
  if (length(v)) v else def
}
bad <- setdiff(sub("=.*$", "", grep("^--", args, value = TRUE)), c("--sites", "--sites-file", "--site-index", "--out", "--force"))
if (length(bad)) cli::cli_abort("Unknown argument{?s}: {.val {bad}}.")
force <- "--force" %in% args
cfg <- get_cfg()
out_dir <- opt("out", file.path(resolve_path(cfg$output_dir, must_exist = FALSE), "tables"))
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
ids <- if (!is.null(opt("sites"))) trimws(strsplit(opt("sites"), ",")[[1]]) else {
  x <- trimws(readLines(opt("sites-file", here::here("config", "run_sites.txt")), warn = FALSE))
  x[nzchar(x) & !startsWith(x, "#")]
}
if (!is.null(opt("site-index"))) {
  k <- as.integer(opt("site-index"))
  if (is.na(k) || k < 1 || k > length(ids)) cli::cli_abort("--site-index={k} outside 1..{length(ids)}.")
  ids <- ids[k]
}
sites <- read_sites(resolve_path(cfg$sites_file))

for (s in ids) {
  p <- file.path(out_dir, paste0("20_driver_bins_", s, ".csv"))
  if (!force && file.exists(p)) {
    cli::cli_alert_info("{s}: {.path {p}} exists, skipped (--force to redo).")
    next
  }
  t0 <- Sys.time()
  r <- driver_rows_site(s, cfg, sites)
  b <- driver_bins_site(r, s)
  write_csv_header(b, p, driver_bins_header())
  cli::cli_alert_success("{s}: {nrow(r)} hours ({sum(r$daynight == 'day')} day), {sum(is.finite(r$dh))} with dH, {nrow(b)} bins; {round(as.numeric(difftime(Sys.time(), t0, units = 'secs')), 1)} s -> {.path {p}}")
}
