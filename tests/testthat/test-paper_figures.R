# Spec 20 section 5: paper figure helpers and figure functions on synthetic 3-station tables.

# --- helpers of the checks ------------------------------------------------------------------------------------------

# every ggplot inside a ggplot / patchwork (nested)
paper_plots <- function(p) {
  if (inherits(p, "patchwork")) {
    inner <- p$patches$plots
    last <- p
    class(last) <- setdiff(class(last), "patchwork")
    last$patches <- NULL
    return(c(unlist(lapply(inner, paper_plots), recursive = FALSE), list(last)))
  }
  if (inherits(p, "ggplot")) list(p) else list()
}
# texts of labels, scale names and scale labels of a ggplot
paper_texts <- function(g) {
  l <- ggplot2::get_labs(g)
  l$tag <- NULL # panel letters
  out <- unlist(lapply(l, function(x) if (is.character(x)) x else NULL))
  for (s in g$scales$scales) {
    if (is.character(s$name)) out <- c(out, s$name)
    if (is.character(s$labels)) out <- c(out, s$labels)
  }
  unname(out)
}
# a stand-alone "h" used for the PBLH (allowed: h as a time unit, "[h]", "0 h", "2 h")
has_bare_h <- function(x) {
  x <- gsub("\\[h\\]", "", x)
  x <- gsub("[0-9] h\\b", "", x)
  grepl("(^|[^[:alnum:]_*])h([^[:alnum:]_]|$)", x)
}
expect_paper_rules <- function(p) {
  gs <- paper_plots(p)
  expect_gt(length(gs), 0)
  if (inherits(p, "patchwork")) {
    a <- p$patches$annotation
    expect_null(a$title)
    expect_null(a$subtitle)
    expect_null(a$caption)
  }
  for (g in gs) {
    l <- ggplot2::get_labs(g)
    expect_null(l$title)
    expect_null(l$subtitle)
    expect_null(l$caption)
    tx <- paper_texts(g)
    expect_false(any(has_bare_h(tx)), info = paste(tx[has_bare_h(tx)], collapse = " | "))
  }
  # the figure renders
  f <- tempfile(fileext = ".png")
  grDevices::png(f, width = 6, height = 6, units = "in", res = 50)
  on.exit({
    grDevices::dev.off()
    unlink(f)
  })
  expect_no_error(print(p))
}

meta3 <- dplyr::tibble(site_id = c("AA-Aaa", "BB-Bbb", "CC-Ccc"), lat = c(50, 55, 62), lon = c(5, 10, 24),
                       igbp = c("ENF", "GRA", "WET"))

# --- palettes and helpers -------------------------------------------------------------------------------------------

test_that("IGBP colours cover every class of the network and abort on an unknown class", {
  sites <- read_sites(here::here("config", "sites.csv"))
  cls <- unique(stats::na.omit(sites$igbp))
  expect_true(all(cls %in% names(igbp_colours())))
  expect_length(igbp_colours(cls), length(cls))
  expect_false(anyNA(igbp_colours()))
  expect_error(igbp_colours("XYZ"), "IGBP")
})

test_that("pair colours are distinct from the source and the IGBP colours", {
  pc <- toupper(pair_colours())
  expect_named(pair_colours(), c("era5_vs_pblhmod_clim", "pblhmod_clim_vs_pblhmod", "era5_vs_pblhmod"))
  expect_length(unique(pc), 3)
  src <- toupper(style_of(style_ids("paper_source"), "colour", "paper_source"))
  expect_length(intersect(pc, src), 0)
  expect_length(intersect(pc, toupper(igbp_colours())), 0)
})

test_that("paper source shapes are circles only (filled 16, open 1)", {
  for (g in c("paper_source", "paper_gamma_case", "paper_meas")) {
    expect_true(all(style_of(style_ids(g), "shape", g) %in% c(1, 16, 21)), info = g)
  }
  expect_equal(unname(style_of(c("era5_blh_center", "pblhmod_default", "pblhmod_clim", "measured"), "shape",
                               "paper_source")), c(16, 16, 1, 16))
})

test_that("coloured station labels: one span per station, IGBP colour, markdown escaped", {
  lab <- paper_site_labels(meta3$site_id, meta3$igbp, c(" *", "", "_x"))
  expect_named(lab, meta3$site_id)
  expect_equal(unname(lab[1]), paste0("<span style='color:", igbp_colours("ENF"), "'>AA-Aaa \\*</span>"))
  expect_match(lab[[3]], "CC-Ccc\\\\_x</span>$")
  expect_match(lab[[2]], igbp_colours("GRA"), fixed = TRUE)
  expect_error(paper_site_labels("AA-Aaa", "XYZ"))
  # order: land cover first (style order), then the value
  expect_equal(paper_site_order(c("a", "b", "c", "d"), c("WET", "ENF", "ENF", "GRA"), c(1, 3, 2, 0)),
               c("c", "b", "d", "a"))
})

test_that("notch interval: hand-computed case and n < 1", {
  # median 100, IQR 80, n = 16: half width 1.58 * 80 / 4 = 31.6
  ci <- notch_ci(100, 60, 140, 16)
  expect_equal(ci$lo, 68.4)
  expect_equal(ci$hi, 131.6)
  expect_true(all(is.na(unlist(notch_ci(100, 60, 140, 0)))))
  expect_equal(nrow(notch_ci(c(1, 2), c(0, 1), c(2, 3), c(4, 9))), 2)
})

test_that("panel letters labeller", {
  x <- paper_letters(c("u", "s"), c("unstable", "stable"), start = 3L)
  expect_equal(unname(x), c("c   unstable", "d   stable"))
  expect_named(x, c("u", "s"))
})

test_that("bare-h detector flags h for the PBLH but not the time unit", {
  expect_true(has_bare_h("zm / h [-]"))
  expect_true(has_bare_h("h source"))
  expect_false(has_bare_h("Apparent solar time [h]"))
  expect_false(has_bare_h("end offset +2 h"))
  expect_false(has_bare_h("zm / PBLH > 0.1"))
  expect_false(has_bare_h("u* / u*_threshold bin"))
})

# --- synthetic tables -----------------------------------------------------------------------------------------------

syn_ta <- function() {
  g <- expand.grid(site_id = meta3$site_id, regime = c("unstable", "neutral", "stable", "all"),
                   daynight = c("day", "night", "all"), pair = style_ids("paper_pair"),
                   subset = c("valid", "valid_qc_used"), stringsAsFactors = FALSE)
  g$scope <- "site"
  net <- unique(g[c("regime", "daynight", "pair", "subset")])
  net$site_id <- "network"
  net$scope <- "network_pooled"
  d <- dplyr::bind_rows(g, net)
  d$set <- "etc"
  set.seed(1)
  d$n <- 200
  d$median_pp <- stats::rnorm(nrow(d), 0, 0.5)
  d$p10_pp <- d$median_pp - 2
  d$p90_pp <- d$median_pp + 2
  # AA-Aaa: exception only in stable night (separate) and in stable all (joined)
  k <- d$site_id == "AA-Aaa" & d$regime == "stable" & d$daynight %in% c("night", "all")
  d$p10_pp[k] <- -9
  d$median_lnratio <- d$median_pp / 10
  d$p10_lnratio <- d$p10_pp / 10
  d$p90_lnratio <- d$p90_pp / 10
  dplyr::as_tibble(d)
}

test_that("exception status: joined, separate and night-only", {
  st <- paper_exception_status(syn_ta())
  a <- st[st$site_id == "AA-Aaa", ]
  expect_true(a$joined)
  expect_true(a$separate)
  expect_true(a$night_only)
  expect_equal(a$cells_separate, "stable night")
  expect_equal(a$cells_joined, "stable all")
  expect_false(any(st$joined[st$site_id != "AA-Aaa"]))
})

test_that("F2, F3, FS4_1, FS4_2 and Table S4.1 on three stations", {
  ta <- syn_ta()
  met <- dplyr::bind_rows(lapply(meta3$site_id, function(s) {
    dplyr::bind_rows(lapply(c("all", "regime=stable", "regime=unstable_diag", "regime=convective"), function(st) {
      dplyr::tibble(site_id = s, pair = c(rep("1_pblhmod_default_vs_era5_center", 4),
                                          rep("6_pblhmod_clim_vs_era5_center", 4)), stratum = st,
                    metric = rep(c("median_log_ratio", "p25_log_ratio", "p75_log_ratio", "n_log"), 2),
                    value = c(0.1, -0.2, 0.4, 100, 0.2, -0.1, 0.5, 100))
    }))
  }))
  expect_paper_rules(plot_paper_logratio(network_logratio_table(met), meta3))
  st <- paper_exception_status(ta)
  expect_paper_rules(plot_paper_ta_joined(ta, meta3, st))
  expect_paper_rules(plot_paper_pairs_strata(ta, "p10_pp", "median_pp", "p90_pp", meta3, "TA difference [pp]",
                                             threshold = 5))
  expect_paper_rules(plot_paper_pairs_strata(ta, "p10_lnratio", "median_lnratio", "p90_lnratio", meta3,
                                             "ln(x80 a / x80 b) [-]"))
  t41 <- paper_table_s41(ta, ta)
  expect_setequal(unique(t41$quantity), c("ta_diff_pp", "ln_x80_ratio"))
  expect_equal(nrow(t41), 2 * 3 * 4 * 3)
  expect_true(all(t41$n_sites == 3))
  expect_match(paste(paper_table_s41_md(t41), collapse = "\n"), "| ERA5 − PBLHmod-clim |", fixed = TRUE)
})

test_that("F1 map on three stations", {
  d <- meta3
  d$meas <- c("meas_aerosol", NA, "meas_turbulence")
  expect_paper_rules(plot_paper_map(d))
  ms <- dplyr::tibble(icos_site = c("AA-Aaa", "CC-Ccc", "CC-Ccc"), method_class = c("aerosol", "turbulence", "aerosol"),
                      status = c("used", "used", "secondary"))
  expect_equal(unname(paper_meas_class(ms, meta3$site_id)), c("meas_aerosol", NA, "meas_turbulence"))
})

test_that("F4 reference: exact from per-row effects, else the Monte Carlo summary", {
  rows <- dplyr::bind_rows(lapply(meta3$site_id, function(s) {
    dplyr::tibble(site_id = s, row_id = 1:12, stratum = rep(mc_strata_levels(), 2), w_row = 1,
                  src_ta_pp__era5_vs_pblhmod_clim = rep(c(-1, 2), 6), src_ta_pp__pblhmod_clim_vs_pblhmod = 0.5)
  }))
  r <- paper_mc_reference(c("era5_vs_pblhmod_clim", "pblhmod_clim_vs_pblhmod"), rows)
  expect_equal(r$median[r$item == "pblhmod_clim_vs_pblhmod" & r$stratum == "all"], 0.5)
  expect_true(all(r$method == "mc_rows"))
  s <- dplyr::tibble(kind = c("source_effect", "source_effect", "oat_1sigma"), scope = "network",
                     quantity = "ta_pp", item = c("era5_vs_pblhmod", "pblhmod_clim_vs_pblhmod", "u*"),
                     stratum = "all", median = c(0.2, 0, 1))
  r2 <- paper_mc_reference(c("era5_vs_pblhmod", "pblhmod_clim_vs_pblhmod"), NULL, s)
  expect_equal(r2$median, c(0.2, 0))
  expect_true(all(r2$method == "mc_summary"))
  # figure: inputs per site and network
  s <- dplyr::bind_rows(lapply(c(mc_strata_levels(), "all"), function(st) {
    dplyr::bind_rows(lapply(c("ustar", "h", "hc", "hc|rsl_off"), function(it) {
      dplyr::tibble(kind = "oat_1sigma", quantity = "ta_pp", item = it, stratum = st,
                    scope = c("site", "site", "network"), site_id = c("AA-Aaa", "BB-Bbb", "network"),
                    median = c(1, 2, 1.5), p25 = c(NA, NA, 1), p75 = c(NA, NA, 2))
    }))
  }))
  ref <- dplyr::tibble(item = "era5_vs_pblhmod_clim", stratum = mc_strata_levels(), median = 0.3)
  expect_paper_rules(plot_paper_mc_ranking(s, ref))
})

test_that("F5 night drivers and the row-level fit", {
  ta <- syn_ta()
  desc <- dplyr::bind_rows(
    dplyr::tibble(site_id = meta3$site_id, variable = "zm_h_era5_p90", subset = "valid_qc_used",
                  regime = "neutral_stable", daynight = "night", value = c(0.01, 0.1, 0.5)),
    dplyr::tibble(site_id = meta3$site_id, variable = "ln_h_pblhmod_era5_median", subset = "valid_qc_used",
                  regime = "neutral_stable", daynight = "night", value = c(-1, 0, 1)),
    dplyr::tibble(site_id = meta3$site_id, variable = "ec_height_m", subset = NA, regime = NA, daynight = NA,
                  value = c(3, 20, 40)),
    dplyr::tibble(site_id = meta3$site_id, variable = "sdor_max_m", subset = NA, regime = NA, daynight = NA,
                  value = c(10, 50, 300)))
  t <- paper_night_drivers_table(ta, desc, meta3)
  expect_equal(nrow(t), 6)
  expect_equal(t$x[t$site_id == "CC-Ccc"][1], 0.5)
  nr <- dplyr::tibble(site_id = rep(c("CH-Dav", "IT-Ren"), each = 20), zm_h_era5 = rep(seq(0.01, 0.6, length.out = 20), 2),
                      ta_diff_pp = NA_real_)
  nr$ta_diff_clim_pp <- -40 * nr$zm_h_era5 + rep(c(0, 0.1), 20)
  rf <- paper_row_fit(nr)
  expect_equal(rf$pair, "era5_vs_pblhmod_clim")
  expect_equal(rf$fit$slope, c(-40, -40), tolerance = 0.05)
  expect_gt(min(rf$fit$r2), 0.99)
  m <- dplyr::bind_rows(meta3, dplyr::tibble(site_id = c("CH-Dav", "IT-Ren"), lat = 46, lon = 10, igbp = "ENF"))
  expect_paper_rules(plot_paper_night_drivers(t, rf, m))
  # without the clim column: the ERA5 - PBLHmod rows
  nr2 <- dplyr::transmute(nr, site_id, zm_h_era5, ta_diff_pp = ta_diff_clim_pp)
  expect_equal(paper_row_fit(nr2)$pair, "era5_vs_pblhmod")
})

test_that("F6 top-affected on three stations", {
  top <- dplyr::tibble(scope = c("site", "site", "site", "network_pooled"), site_id = c(meta3$site_id, "network"),
                       pair = "era5_vs_pblhmod_clim", set = "etc", selection = "abs_ta_diff (spec 15)",
                       threshold_pp = c(1, 2, 3, 2), share_unstable = 0.2, share_neutral = 0.3, share_stable = 0.5,
                       share_night = 0.6, share_removed_by_qc = 0.2, share_removed_by_qc_or_used = 0.5)
  expect_paper_rules(plot_paper_topaffected(top, meta3))
})

test_that("F7 / FS3_2 daytime evaluation (fixed source order, lollipop variant)", {
  cs <- c("era5_blh_center", "clim", "default", "gamma_med", "gamma0025", "gamma_site")
  dec <- dplyr::tibble(site_id = c(meta3$site_id, "XX-Nan"), reference = c("a", "b", "c", NA))
  for (k in cs) {
    dec[[paste0("mlr_", k)]] <- c(0.1, -0.2, 0.3, NA)
    dec[[paste0("mlr_lo_", k)]] <- dec[[paste0("mlr_", k)]] - 0.05
    dec[[paste0("mlr_hi_", k)]] <- dec[[paste0("mlr_", k)]] + 0.05
    dec[[paste0("n_days_", k)]] <- 30
  }
  dl <- paper_decision_long(dec, cs[1:4])
  expect_equal(nrow(dl), 3 * 4)
  expect_paper_rules(plot_paper_decision(dl, meta3))
  expect_paper_rules(plot_paper_decision(paper_decision_long(dec, cs), meta3, lollipop = TRUE))
})

syn_growth <- function() {
  g <- expand.grid(site_id = meta3$site_id, season = c("DJF", "MAM", "JJA", "SON"), ast_hour = 5:20,
                   variable = c("measured", "era5_blh_center", "default", "clim"), stringsAsFactors = FALSE)
  g$reference <- ifelse(g$site_id == "CC-Ccc", "cloudnet_epsilon", "sirta_mlh_chm15k")
  g$n <- 20
  g$median <- 100 + 50 * g$ast_hour
  g$q25 <- g$median - 100
  g$q75 <- g$median + 100
  g$share_below <- ifelse(g$site_id == "CC-Ccc", 0.2, NA)
  g$share_lower_bound <- ifelse(g$site_id == "CC-Ccc", 0.3, NA)
  dplyr::as_tibble(g)
}

test_that("F8 growth: notch band, small-n bins dropped, three stations", {
  x <- syn_growth()
  x$n[1] <- 5
  g <- paper_growth_table(x)
  expect_true(is.na(g$median[1]) && is.na(g$lo[1]))
  i <- which(!is.na(g$median))[1]
  expect_equal(g$hi[i] - g$lo[i], 2 * 1.58 * 200 / sqrt(20))
  expect_setequal(unique(g$type), c("aerosol", "turbulence"))
  expect_paper_rules(plot_paper_growth(g, meta3$site_id, meta3))
})

test_that("F9 night flux quality on three stations", {
  ids <- meta3$site_id
  uc <- dplyr::tibble(site_id = ids, source = "era5_blh_center", filter_def = "threshold", n = 100,
                      n_filt_above = 20, n_pass_above = 10, n_filt_below = 30, n_pass_below = 40)
  st <- dplyr::tibble(site_id = rep(ids, 2), source = "era5_blh_center", part = "sc_share",
                      stratum = rep(c("zm_h_le_0.1", "zm_h_gt_0.1"), each = 3), value = c(0.05, 0.1, 0.02, 0.3, 0.4, 0.2))
  nights <- dplyr::tibble(site_id = rep(ids, each = 200), h_night_era5_blh_center = rep(exp(seq(3, 7.5, length.out = 200)), 3),
                          accum = rep(seq(40000, 5000, length.out = 200), 3))
  nr <- dplyr::tibble(site_id = rep(ids, 2), source = "era5_blh_center", measure = "abs", stratum = "all",
                      flux = rep(c("NEE", "FC"), each = 3), diff = c(0.1, 0.2, -0.1, 0.2, 0.1, 0), lo90 = -0.3,
                      hi90 = 0.5)
  vars <- dplyr::tibble(site_id = ids, zm_median_m = c(30, 2, 1))
  p <- plot_paper_flux_quality(uc, st, nights, nr, vars, meta3, highlight = "AA-Aaa", flag = "BB-Bbb")
  expect_paper_rules(p)
})

test_that("supplement figures on three stations", {
  ids <- meta3$site_id
  st <- dplyr::tibble(site_id = ids, gamma_site = c(0.004, 0.005, 0.006), p25 = 0.003, p75 = 0.007)
  net <- dplyr::tibble(gamma_med = 0.0046, gamma_med_lo95 = 0.004, gamma_med_hi95 = 0.005)
  expect_paper_rules(plot_paper_gamma_site(st, net, meta3))
  ic <- dplyr::tibble(site_id = rep(ids, 3), set = "etc", subset = "valid_qc_used",
                      case = rep(c("era5", "pblhmod_clim", "pblhmod"), each = 3), share_ta90 = 0.4,
                      share_ta90_stable = 0.3, icos_lab_share = rep(c(0.9, 0.5, 0.7), 3))
  expect_paper_rules(plot_paper_icos_criteria(ic, meta3))
  rows <- dplyr::tibble(site_id = "AA-Aaa", stratum = rep(mc_strata_levels(), 3), width_ta_pp__h_pct30 = 1:18,
                        src_ta_pp__era5_vs_pblhmod_clim = (1:18) / 3)
  expect_paper_rules(plot_paper_mc_width(rows))
  fs <- dplyr::tibble(site_id = rep(ids, each = 2), input = rep(c("ustar", "h"), 3), share_invalid = rep(c(0, 0.1), 3),
                      share_rsl = rep(c(0, 0.05), 3))
  expect_paper_rules(plot_paper_validity_flips(fs, meta3))
  bins <- dplyr::bind_rows(
    dplyr::tibble(driver = "cloud", bin = c("none", "low"), bin_order = 1:2, daynight = "day", median = c(0, 0.1),
                  p25 = -0.1, p75 = 0.2, n_sites = 3),
    dplyr::tibble(driver = "season", bin = c("DJF", "JJA"), bin_order = c(1, 3), daynight = "night",
                  median = c(0, 0.1), p25 = -0.1, p75 = 0.2, n_sites = 3))
  sv <- dplyr::tibble(site_id = rep(ids, 2), daynight = rep(c("day", "night"), each = 3), median = 0.1,
                      igbp = rep(meta3$igbp, 2), sdor_max_m = 50, zm_m = 10)
  expect_paper_rules(plot_paper_drivers(bins, sv))
  r <- dplyr::tibble(site_id = rep(ids, 2), offset_h = rep(c(0, 2), each = 3), ratio_ec_era5 = c(1, 2, 3, 1.5, 2.5, 3.5),
                     zm_m = rep(c(2, 10, 30), 2), igbp = rep(meta3$igbp, 2))
  expect_paper_rules(plot_paper_gamma_ratio(r))
  ft <- dplyr::tibble(site_id = rep(ids, 2), panel = rep(c("stable night", "neutral night"), each = 3), x = 0.1,
                      x_zmh = rep(c(0.01, 0.1, 0.5), 2), y = rep(c(-1, -6, 0), 2), n = rep(c(100, 20, 100), 2), ec_height_m = 10,
                      sdor_max_m = 40, below_min_n = rep(c(FALSE, TRUE, FALSE), 2), label = rep(c("AA-Aaa", "", ""), 2))
  expect_paper_rules(plot_paper_alpine_drivers(ft, meta3))
  rl <- dplyr::tibble(site_id = rep(ids, each = 10), ta_diff_pp = -(1:30), ln_h_era5_pblhmod = (1:30) / 10,
                      zm_h_era5 = (1:30) / 50)
  expect_paper_rules(plot_paper_row_level(rl, meta3))
  wh <- expand.grid(site_id = ids, daynight = c("day", "night"), dir_bin = seq(0, 330, 30), stringsAsFactors = FALSE)
  wh$share <- 1 / 12
  expect_paper_rules(plot_paper_night_flows(wh, meta3))
  sl <- dplyr::tibble(site_id = rep(ids, 3), source = rep(c("era5_blh_center", "pblhmod_default", "pblhmod_clim"),
                                                          each = 3),
                      row_basis = "common", daynight = "night", zl = "stable", season = "all", share_gt_0.1 = 0.3)
  vars <- dplyr::tibble(site_id = ids, zm_median_m = c(30, 2, 1))
  expect_paper_rules(plot_paper_sl_share(sl, vars, meta3))
  nr <- dplyr::tibble(site_id = rep(ids, each = 2), source = "era5_blh_center", flux = "NEE", measure = "abs",
                      stratum = rep(c("all", "bin"), 3), ustar_bin = rep(c(NA, "1-1.5"), 3), diff = 0.1, lo90 = 0, hi90 = 0.2)
  expect_paper_rules(plot_paper_nee_residual(nr, meta3))
  nights <- dplyr::tibble(site_id = rep(ids, each = 100), h_night_era5_blh_center = rep(exp(seq(3, 7.5, length.out = 100)), 3),
                          h_night_pblhmod_default = 200, accum = 20000)
  expect_paper_rules(plot_paper_storage_h(nights, meta3))
  pb <- dplyr::tibble(site_id = rep(ids, each = 4), source = "era5_blh_center", x_mid = rep(c(1, 3, 10, 30), 3),
                      n = 50, sv_ustar_median = 2)
  expect_paper_rules(plot_paper_panofsky(pb, meta3, ids))
  scf <- dplyr::tibble(site_id = rep(c(ids, "network"), each = 2), source = "era5_blh_center",
                       x_var = rep(c("zm_h", "h_l"), 4), scf_var = "H_SCF_STAT", n = 50, median = 1.1, x_mid = 0.1)
  expect_paper_rules(plot_paper_scf(scf))
})

test_that("no hex colour, colour name or other theme in the paper figure files (spec 20 style rule)", {
  for (f in c("paper_figures.R", "paper_figures_supp.R", "paper_drivers.R")) {
    x <- readLines(here::here("R", f), warn = FALSE, encoding = "UTF-8")
    x <- x[!grepl("^\\s*#", x)]
    expect_false(any(grepl("\"#[0-9A-Fa-f]{6}\"", x)), info = f)
    expect_false(any(grepl("theme_(bw|minimal|classic|pub)\\(", x)), info = f)
  }
})
