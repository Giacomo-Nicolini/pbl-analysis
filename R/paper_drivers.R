# Spec 20 section 4: drivers of the PBLHmod-clim / ERA5 ratio (replaces the GAM; G 2026-12-03). Binned medians only,
# no model fitting. Per site (scripts/20b_driver_bins.R): hourly pairs of PBLHmod-clim (mean of the two half-hours
# around the ERA5 hour, step 04) and the ERA5 tower cell; ln(PBLHmod-clim / ERA5) binned by ERA5 cloud class, the
# ERA5 - EC sensible-heat difference, the ERA5 3x3 spread, apparent solar hour, season and overall, day and night.

#' Bin edges of the continuous drivers
#'
#' @return Named list: `dh` [W m-2, H ERA5 - H EC], `cv9` [-, ERA5 BLH coefficient of variation over the 3x3 cells].
driver_breaks <- function() {
  list(dh = c(-Inf, -100, -50, -20, 20, 50, 100, Inf), cv9 = c(0, 0.05, 0.1, 0.2, 0.4, Inf))
}

#' Interval labels of a cut (`[a,b)`, `< b`, `>= a`)
#'
#' @param br Breaks [numeric]; @return Character labels, one per interval.
driver_bin_labels <- function(br) {
  lo <- br[-length(br)]
  hi <- br[-1]
  f <- function(x) format(x, trim = TRUE, drop0trailing = TRUE)
  ifelse(is.infinite(lo), paste0("< ", f(hi)), ifelse(is.infinite(hi), paste0("≥ ", f(lo)),
                                                       paste0(f(lo), " to ", f(hi))))
}

#' Binned ln(PBLHmod-clim / ERA5) of one site by driver and day / night
#'
#' @param pt Tibble per hour: `lr` [-, ln(PBLHmod-clim / ERA5)], `daynight` (`day` / `night`), `cloud` (factor of
#'   [cloud_class()]), `dh` [W m-2, H ERA5 - H EC of the hour ending at the ERA5 time], `cv9` [-], `ast_hour` [0-23,
#'   apparent solar hour], `season` (factor).
#' @param site_id Station code.
#' @return Tibble: `site_id`, `driver` (`cloud`, `dh`, `cv9`, `hour`, `season`, `all`), `bin`, `bin_order`, `daynight`
#'   (`day`, `night`; `all` for `hour`), `n`, `median`, `p25`, `p75` [-, ln ratio].
driver_bins_site <- function(pt, site_id) {
  pt <- pt[is.finite(pt$lr) & pt$daynight %in% c("day", "night"), ]
  br <- driver_breaks()
  cl_lab <- c(no_cloud = "no cloud", cbh_le_2000 = "base ≤ 2 km", cbh_gt_2000 = "base > 2 km")
  bins <- list(
    cloud = factor(cl_lab[as.character(pt$cloud)], levels = cl_lab),
    dh = cut(pt$dh, br$dh, labels = driver_bin_labels(br$dh), right = FALSE),
    cv9 = cut(pt$cv9, br$cv9, labels = driver_bin_labels(br$cv9), right = FALSE),
    hour = factor(pt$ast_hour, levels = 0:23),
    season = factor(as.character(pt$season), levels = c("DJF", "MAM", "JJA", "SON")),
    all = factor(rep("all", nrow(pt)), levels = "all"))
  one <- function(drv, b, dn) {
    keep <- !is.na(b) & (dn == "all" | pt$daynight == dn)
    if (!any(keep)) return(NULL)
    s <- dplyr::summarise(dplyr::group_by(dplyr::tibble(bin = b[keep], lr = pt$lr[keep]), bin, .drop = TRUE),
                          n = dplyr::n(), median = stats::median(lr),
                          p25 = stats::quantile(lr, 0.25, names = FALSE),
                          p75 = stats::quantile(lr, 0.75, names = FALSE), .groups = "drop")
    dplyr::tibble(site_id = site_id, driver = drv, bin = as.character(s$bin), bin_order = as.integer(s$bin),
                  daynight = dn, n = s$n, median = s$median, p25 = s$p25, p75 = s$p75)
  }
  dplyr::bind_rows(lapply(names(bins), function(drv) {
    dns <- if (drv == "hour") "all" else c("day", "night")
    dplyr::bind_rows(lapply(dns, function(dn) one(drv, bins[[drv]], dn)))
  }))
}

#' Hourly driver rows of one site (reads the inputs)
#'
#' Standard files `pblhmod_clim` and `era5_blh_center` (with the 3x3 spread `x_blh_cv9`), the ERA5 cloud-base height
#' and sensible heat flux of the tower cell (single-level files), and the EC H used by PBLHmod-clim
#' ([ec_h_from_pblhmod()] of the step-02 output; exclusion rows dropped). Pairs as step-04 pair 6.
#'
#' @param site_id Station code; @param cfg Configuration ([get_cfg()]); @param sites Site table ([read_sites()]).
#' @return Tibble per hour with the columns of [driver_bins_site()] plus `timestamp_utc`.
driver_rows_site <- function(site_id, cfg, sites) {
  meta <- sites[sites$site_id == site_id, ]
  if (nrow(meta) != 1) cli::cli_abort("{site_id}: {nrow(meta)} rows in the site table.")
  std_dir <- file.path(resolve_path(cfg$standard_dir), site_id)
  rd <- function(src) read_standard_pblh(file.path(std_dir, paste0(site_id, "__", src, ".csv.gz")))
  clim <- rd("pblhmod_clim")
  era_c <- dplyr::rename(rd("era5_blh_center"), timestamp_utc = timestamp_start_utc)
  hours <- era_c$timestamp_utc
  pt <- pair_table(match_halfhours_to_hours(clim, hours), era_c, "6_pblhmod_clim_vs_era5_center")
  pt <- pt[pt$mod > 0 & pt$ref > 0, ]
  sl <- find_era5_files(site_id, cfg, "single_level", sites = sites)
  cbh <- read_era5_single_level(sl, "cloud_base_height", cells = "center")
  hsf <- read_era5_single_level(sl, "surface_sensible_heat_flux", cells = "center")
  p_raw <- file.path(resolve_path(cfg$derived_dir), "pblhmod", paste0(site_id, "_pblhmod_clim.csv.gz"))
  raw <- readr::read_csv(p_raw, show_col_types = FALSE, progress = FALSE, guess_max = 1e5)
  if ("excl_flag" %in% names(raw)) raw <- raw[!raw$excl_flag %in% TRUE, ]
  ech <- match_halfhours_to_accum(ec_h_from_pblhmod(raw), pt$timestamp_utc, "H_ec_Wm2")
  t <- as.numeric(pt$timestamp_utc)
  h_era5 <- hsf$H_era5_Wm2[match(t, as.numeric(hsf$timestamp_end_utc))]
  dplyr::tibble(
    timestamp_utc = pt$timestamp_utc, lr = log(pt$mod / pt$ref),
    daynight = ifelse(solar_elevation(pt$timestamp_utc, meta$lat, meta$lon) > 0, "day", "night"),
    cloud = cloud_class(cbh$cbh_m[match(t, as.numeric(cbh$timestamp_utc))]),
    dh = h_era5 - ech$value[match(t, as.numeric(ech$timestamp_utc))],
    cv9 = pt$cv9_ref,
    ast_hour = floor(apparent_solar_hour(pt$timestamp_utc, meta$lon)) %% 24,
    season = pt$season)
}

#' Driver bins from the frozen step-04 metrics (fallback, all hours)
#'
#' Pair 6 (PBLHmod-clim vs ERA5 tower cell) of `04_metrics_<site>.csv` / `09_network_era5_metrics.csv`: strata
#' `hour_utc=<h>` (driver `hour`, UTC hour), `season=<s>` and `all`; no day / night split in these tables.
#'
#' @param met Long metrics (`site_id`, `pair`, `stratum`, `metric`, `value`).
#' @return Tibble as [driver_bins_site()] (`daynight = "all"`, `hour` in UTC).
driver_bins_from_metrics <- function(met) {
  m <- met[met$pair == "6_pblhmod_clim_vs_era5_center", ]
  m <- m[m$stratum == "all" | startsWith(m$stratum, "hour_utc=") | startsWith(m$stratum, "season="), ]
  w <- stats::reshape(as.data.frame(m[m$metric %in% c("n_log", "median_log_ratio", "p25_log_ratio",
                                                                   "p75_log_ratio"), c("site_id", "stratum", "metric", "value")]),
                                   idvar = c("site_id", "stratum"), timevar = "metric", direction = "wide")
  drv <- ifelse(w$stratum == "all", "all", sub("=.*$", "", w$stratum))
  drv[drv == "hour_utc"] <- "hour"
  bin <- ifelse(w$stratum == "all", "all", sub("^.*=", "", w$stratum))
  ord <- ifelse(drv == "hour", suppressWarnings(as.integer(bin)) + 1L,
                ifelse(drv == "season", match(bin, c("DJF", "MAM", "JJA", "SON")), 1L))
  dplyr::tibble(site_id = w$site_id, driver = drv, bin = bin, bin_order = as.integer(ord), daynight = "all",
                n = w$value.n_log, median = w$value.median_log_ratio, p25 = w$value.p25_log_ratio,
                p75 = w$value.p75_log_ratio)
}

#' Network summary of the driver bins: median over sites of the site medians, with their p25-p75 over sites
#'
#' @param b Bound site tables ([driver_bins_site()] or [driver_bins_from_metrics()]).
#' @param min_n Smallest rows of a site bin to count [-].
#' @return Tibble: `driver`, `bin`, `bin_order`, `daynight`, `n_sites`, `median`, `p25`, `p75` [-].
driver_bins_network <- function(b, min_n = 30) {
  b <- b[is.finite(b$median) & b$n >= min_n, ]
  dplyr::summarise(dplyr::group_by(b, driver, bin, bin_order, daynight), n_sites = dplyr::n(),
                   p25 = stats::quantile(median, 0.25, names = FALSE),
                   p75 = stats::quantile(median, 0.75, names = FALSE), median = stats::median(median),
                   .groups = "drop")
}

#' Header of the per-site driver tables
#'
#' @return Character vector.
driver_bins_header <- function() {
  br <- driver_breaks()
  c("Spec 20 section 4 (scripts/20b_driver_bins.R): ln(PBLHmod-clim / ERA5 tower cell) [-] per ERA5 hour (PBLHmod-clim = mean of the two half-hours around the hour, both valid; step-04 pair 6), whole overlap of the two records.",
    "day / night = solar elevation at the ERA5 time > 0 / <= 0. Drivers: cloud = ERA5 cloud-base class (no cloud, base <= 2 km, base > 2 km); dh = H ERA5 - H EC [W m-2] over the hour ending at the ERA5 time (EC H as used by PBLHmod-clim);",
    paste0("cv9 = coefficient of variation of the ERA5 BLH over the 3x3 cells [-]; hour = apparent solar hour (all hours); season from the UTC month; all = every hour. Bins dh: ",
           paste(br$dh, collapse = ", "), "; cv9: ", paste(br$cv9, collapse = ", "), " (left-closed)."),
    "n = hours in the bin; median, p25, p75 of the ln ratio.")
}
