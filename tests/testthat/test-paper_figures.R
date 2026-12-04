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

test_that("pair colours swapped (spec 20 amendment 1): grey PBLHmod-clim - PBLHmod, yellow ERA5 - PBLHmod", {
  pc <- toupper(pair_colours())
  expect_equal(pc[["era5_vs_pblhmod_clim"]], "#33BBEE")
  expect_equal(pc[["pblhmod_clim_vs_pblhmod"]], "#BBBBBB")
  expect_equal(pc[["era5_vs_pblhmod"]], "#EECC66")
})

test_that("paper theme: no grid lines, no strip fill, thin panel border (spec 20 amendment 1)", {
  th <- theme_paper()
  expect_s3_class(th$panel.grid, "element_blank")
  expect_s3_class(th$strip.background, "element_blank")
  expect_s3_class(th$panel.border, "element_rect")
  expect_true(is.na(th$panel.border$fill))
  # inherited elements resolve to blank too (major and minor grid, x and y; strips of facet_wrap and facet_grid)
  for (el in c("panel.grid.major.x", "panel.grid.major.y", "panel.grid.minor.x", "panel.grid.minor.y",
               "strip.background.x", "strip.background.y")) {
    expect_s3_class(ggplot2::calc_element(el, th), "element_blank")
  }
  expect_s3_class(ggplot2::calc_element("strip.background", theme_paper(markdown_y = TRUE)), "element_blank")
})

test_that("value order: highest on top, stations without a value last", {
  expect_equal(paper_value_order(c("a", "b", "c", "d"), c(1, NA, 3, 2)), c("c", "d", "a", "b"))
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
  # F3 (amendment 2): range bars, "*" at the bar end of the exception cell only
  p3 <- plot_paper_ta_daynight(ta, meta3)
  expect_paper_rules(p3)
  g3 <- paper_plots(p3)[[1]]
  star <- g3$layers[[which(vapply(g3$layers, function(l) inherits(l$geom, "GeomText"), logical(1)))]]$data
  expect_equal(nrow(star), 1)
  expect_equal(c(star$site_id, as.character(star$regime), as.character(star$daynight)), c("AA-Aaa", "stable", "night"))
  expect_equal(star$star_x, -9)                                   # |p10| beyond the threshold: the left bar end
  geoms <- vapply(g3$layers, function(l) class(l$geom)[1], "")
  expect_true(all(c("GeomRect", "GeomSegment") %in% geoms))
  expect_false(any(c("GeomPoint", "GeomErrorbar") %in% geoms))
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

test_that("F3 bar geometry (amendment 2): p10-p90 rectangle, day above night, median tick, star end", {
  d <- dplyr::tibble(scope = "site", site_id = "AA-Aaa", y = 3, daynight = c("day", "night"), n = c(200, 30),
                     p10_pp = c(-1, -9), median_pp = c(0.5, -2), p90_pp = c(2, 6))
  b <- paper_ta_bars(d, threshold = 5, min_n = 50)
  expect_true(all(b$ymin < b$ymid & b$ymid < b$ymax))
  expect_gt(min(b$ymin[b$daynight == "day"]), max(b$ymax[b$daynight == "night"]))  # day above night, no overlap
  expect_true(all(b$tmin < b$ymin & b$tmax > b$ymax))                               # tick spans the bar
  expect_equal(b$ex, c(FALSE, FALSE))                                               # night: n < min_n
  b2 <- paper_ta_bars(dplyr::mutate(d, n = 200), threshold = 5, min_n = 50)
  expect_equal(b2$ex, c(FALSE, TRUE))
  expect_equal(b2$star_x[2], -9)                                                     # |p10| > 5: left end
  expect_equal(b2$star_hjust[2], 1.4)
  b3 <- paper_ta_bars(dplyr::mutate(d, n = 200, p10_pp = c(-1, -2)), threshold = 5, min_n = 50)
  expect_equal(b3$star_x[2], 6)                                                      # only p90 beyond: right end
  # colours: night = the main pair, day = a lighter tint
  expect_equal(unname(style_of("night", "colour", "paper_ta_bar")), unname(pair_colours()[["era5_vs_pblhmod_clim"]]))
  lum <- function(h) sum(grDevices::col2rgb(h))
  expect_gt(lum(style_of("day", "colour", "paper_ta_bar")), lum(style_of("night", "colour", "paper_ta_bar")))
})

test_that("F1 map on three stations", {
  d <- meta3
  d$meas <- c("meas_aerosol", NA, "meas_turbulence")
  expect_paper_rules(plot_paper_map(d))
  ms <- dplyr::tibble(icos_site = c("AA-Aaa", "CC-Ccc", "CC-Ccc"), method_class = c("aerosol", "turbulence", "aerosol"),
                      status = c("used", "used", "secondary"))
  expect_equal(unname(paper_meas_class(ms, meta3$site_id)), c("meas_aerosol", NA, "meas_turbulence"))
  # amendment 1: a station drawn as secondary by rule (DE-Tha: row status inventory)
  ms2 <- dplyr::bind_rows(ms, dplyr::tibble(icos_site = "BB-Bbb", method_class = "aerosol", status = "inventory"))
  expect_equal(unname(paper_meas_class(ms2, meta3$site_id, as_secondary = "BB-Bbb")),
               c("meas_aerosol", "meas_secondary", "meas_turbulence"))
  expect_true(is.na(paper_meas_class(ms2, "BB-Bbb")))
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
  nr <- dplyr::tibble(site_id = rep(c("CH-Dav", "IT-Ren", "BE-Bra"), each = 20),
                      zm_h_era5 = rep(seq(0.01, 0.6, length.out = 20), 3), ta_diff_pp = NA_real_)
  nr$ta_diff_clim_pp <- rep(c(-40, -40, -20), each = 20) * nr$zm_h_era5 + rep(c(0, 0.1), 30)
  rf <- paper_row_fit(nr)
  expect_equal(rf$pair, "era5_vs_pblhmod_clim")
  expect_equal(rf$fit$site_id, c("CH-Dav", "IT-Ren", "BE-Bra"))
  expect_equal(rf$fit$slope, c(-40, -40, -20), tolerance = 0.05)
  expect_gt(min(rf$fit$r2), 0.99)
  m <- dplyr::bind_rows(meta3, dplyr::tibble(site_id = c("CH-Dav", "IT-Ren", "BE-Bra"), lat = 46, lon = 10,
                                             igbp = c("ENF", "ENF", "MF")))
  # F5 (c) (amendment 2): binned medians (no points), strip of the distribution; exceptions warm, the other dark grey
  nr3 <- dplyr::tibble(site_id = rep(c("CH-Dav", "IT-Ren", "BE-Bra"), each = 40),
                       zm_h_era5 = rep(rep(c(0.02, 0.2), each = 20), 3), ta_diff_clim_pp = -1)
  nr3$ta_diff_clim_pp <- -20 * nr3$zm_h_era5 + rep(c(0, 0.1), 60)
  expect_paper_rules(plot_paper_night_drivers(t, paper_row_fit(nr3), m))
  cp <- paper_f5c_parts(paper_row_fit(nr3))
  gm <- vapply(cp$main$layers, function(l) class(l$geom)[1], "")
  expect_false("GeomPoint" %in% gm)
  ln <- ggplot2::layer_data(cp$main, which(gm == "GeomLine"))
  expect_equal(length(unique(ln$linetype)), 3)
  expect_setequal(unique(ln$colour), unname(style_of(c("exception_1", "exception_2", "no_exception"), "colour",
                                                     "paper_f5c")))
  labs <- cp$main$scales$get_scales("linetype")$labels
  expect_match(labs[["BE-Bra"]], "^BE-Bra \\(no exception\\): n = 40, 50 % of the rows")
  expect_match(labs[["CH-Dav"]], "^CH-Dav \\(exception\\)")
  sm <- paper_f5c_summary(rf)
  expect_equal(sm$share_gt[sm$site_id == "BE-Bra"], mean(nr$zm_h_era5[nr$site_id == "BE-Bra"] > 0.1))
  # without the clim column: the ERA5 - PBLHmod rows
  nr2 <- dplyr::transmute(nr, site_id, zm_h_era5, ta_diff_pp = ta_diff_clim_pp)
  expect_equal(paper_row_fit(nr2)$pair, "era5_vs_pblhmod")
})

test_that("F5 (c) binning (amendment 2): equal log width, medians only where n >= 20", {
  set.seed(3)
  rows <- dplyr::bind_rows(
    dplyr::tibble(site_id = "AA-Aaa", x = c(rep(0.012, 25), rep(0.05, 19), rep(0.3, 40))),
    dplyr::tibble(site_id = "BB-Bbb", x = c(rep(0.05, 30), rep(0.5, 5))))
  rows$y <- -10 * rows$x + stats::rnorm(nrow(rows), 0, 0.01)
  b <- paper_f5c_bins(rows, width = 0.1, min_n = 20)
  expect_equal(sum(b$n), nrow(rows))
  expect_equal(log10(b$x_hi) - log10(b$x_lo), rep(0.1, nrow(b)), tolerance = 1e-9)
  expect_true(all(b$x_lo <= b$x_mid & b$x_mid < b$x_hi))
  a <- b[b$site_id == "AA-Aaa", ]
  expect_equal(a$n, c(25, 19, 40))
  expect_equal(a$keep, c(TRUE, FALSE, TRUE))
  expect_true(is.na(a$median[2]) && is.na(a$p10[2]) && is.na(a$p90[2]))
  expect_equal(a$median[3], stats::median(rows$y[rows$site_id == "AA-Aaa" & rows$x == 0.3]))
  expect_equal(sum(a$share), 1)
  bb <- b[b$site_id == "BB-Bbb", ]
  expect_equal(bb$keep, c(TRUE, FALSE))
  # same bin edges for both stations
  expect_equal(b$x_lo[b$site_id == "AA-Aaa" & b$n == 19], b$x_lo[b$site_id == "BB-Bbb" & b$n == 30])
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
  p7 <- plot_paper_decision(dl, meta3)
  expect_paper_rules(p7)
  expect_paper_rules(plot_paper_decision(paper_decision_long(dec, cs), meta3))
  # amendment 1: lollipop by default, no background bands
  geoms <- vapply(paper_plots(p7)[[1]]$layers, function(l) class(l$geom)[1], "")
  expect_true("GeomSegment" %in% geoms)
  expect_false("GeomRect" %in% geoms)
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
  st <- dplyr::tibble(site_id = rep(ids, 2), source = "era5_blh_center", part = "sc_share", statistic = "median",
                      stratum = rep(c("zm_h_le_0.1", "zm_h_gt_0.1"), each = 3), value = c(0.05, 0.1, 0.02, 0.3, 0.4, 0.2))
  nights <- dplyr::tibble(site_id = rep(ids, each = 200), h_night_era5_blh_center = rep(exp(seq(3, 7.5, length.out = 200)), 3),
                          accum = rep(seq(40000, 5000, length.out = 200), 3))
  nr <- dplyr::tibble(site_id = rep(ids, 2), source = "era5_blh_center", measure = "abs", stratum = "all",
                      flux = rep(c("NEE", "FC"), each = 3), diff = c(0.1, 0.2, -0.1, 0.2, 0.1, 0), lo90 = -0.3,
                      hi90 = 0.5)
  # interim tables (first run)
  b <- paper_storage_share_rows(st)
  expect_true(all(b$kind == "median_of_ratios") && all(is.na(b$lo)))
  d <- paper_flux_residual_rows(nr)
  expect_setequal(d$fl, c("nee", "fc"))
  p <- plot_paper_flux_quality(uc, b, nights, d, meta3, highlight = "AA-Aaa", flag = "BB-Bbb")
  expect_paper_rules(p)
  # amendment-1 tables: ratio of sums with interval; NEE and FC on the same rows at the profile stations, NEE at the
  # others in the lighter tone (CC-Ccc: same-row cells invalid)
  ss <- expand.grid(zm_h_class = c("zm_h_le_0.1", "zm_h_gt_0.1"), site_id = c(ids, "network"),
                    statistic = storage_share_statistics(), row_set = c("ustar_passed", "all_night"),
                    stringsAsFactors = FALSE)
  ss$source <- "era5_blh_center"
  ss$value <- ifelse(ss$statistic == "abs_share", 0.1, 0.3)
  ss$lo90 <- ss$value / 2
  ss$hi90 <- ss$value * 2
  b2 <- paper_storage_share_rows(ss)
  expect_equal(nrow(b2), 6)
  expect_true(all(b2$kind == "abs_share") && all(b2$value == 0.1))  # §B2: F9 b default
  expect_true(all(paper_storage_share_rows(ss, statistic = "ratio_of_sums")$value == 0.3))
  expect_error(paper_storage_share_rows(ss, statistic = "share"))
  same <- dplyr::tibble(site_id = rep(c("AA-Aaa", "CC-Ccc"), each = 2), source = "era5_blh_center", stratum = "all",
                        flux = rep(c("NEE", "FC"), 2), diff = c(0.1, 0.2, NA, NA), lo90 = 0, hi90 = 0.3)
  d2 <- paper_flux_residual_rows(nr, same)
  expect_equal(sort(d2$fl[d2$site_id == "AA-Aaa"]), c("fc", "nee"))
  expect_equal(d2$fl[d2$site_id == "CC-Ccc"], "nee_noprof")
  expect_equal(d2$fl[d2$site_id == "BB-Bbb"], "nee_noprof")
  expect_paper_rules(plot_paper_flux_quality(uc, b2, nights, d2, meta3, highlight = "AA-Aaa"))
})

test_that("F9 common order: panel a (share above the surface layer, highest on top) for b and d", {
  a <- dplyr::tibble(site_id = c("AA-Aaa", "BB-Bbb", "CC-Ccc", "DD-Ddd"), n = 100, n_filt_above = c(5, 30, 10, 1),
                     n_pass_above = c(5, 10, 40, 1))
  b <- dplyr::tibble(site_id = c("AA-Aaa", "CC-Ccc", "DD-Ddd"))
  d <- dplyr::tibble(site_id = c("DD-Ddd", "BB-Bbb", "CC-Ccc", "CC-Ccc"))
  o <- paper_f9_orders(a, b, d)
  expect_equal(o$a, c("CC-Ccc", "BB-Bbb", "AA-Aaa", "DD-Ddd"))
  expect_equal(o$b, c("CC-Ccc", "AA-Aaa", "DD-Ddd"))
  expect_equal(o$d, c("CC-Ccc", "BB-Bbb", "DD-Ddd"))
})

test_that("FS5_1 outlier labels: Theil-Sen trend and class median, one label per station plus the fixed stations", {
  x <- 1:10
  y <- 2 * x
  y[7] <- y[7] + 50 # outlier
  s <- paste0("S", 1:10)
  lab <- paper_label_outliers(s, x, y, rep("day", 10), "trend", k = 1, always = "S2")
  expect_equal(sort(stats::na.omit(lab)), c("S2", "S7"))
  lab2 <- paper_label_outliers(c("a", "b", "c", "a"), c("ENF", "ENF", "GRA", "ENF"), c(0, 0.1, 5, 3),
                               c("day", "day", "day", "night"), "median", k = 1, always = character())
  expect_equal(sum(!is.na(lab2)), 1)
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
  pd <- plot_paper_drivers(bins, sv)
  expect_paper_rules(pd)
  # day / night colours come from the style table (no NA grey from a "day.day" name)
  cl <- ggplot2::layer_data(pd[[1]], 3)$colour
  expect_false(any(is.na(cl)))
  expect_true(all(cl %in% unname(c(style_of("day", "colour", "fp_share"), style_of("night", "colour", "fp_share")))))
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
  # FS11_4 v2 (spec 18 amendment 1): variant main only, non-positive values dropped, one panel per station
  v2 <- expand.grid(site_id = ids, variant = c("main", "all_hourly"), source = c("era5_blh_center", "pblhmod_clim"),
                    bin = 1:10, stringsAsFactors = FALSE)
  v2$n <- 100
  v2$fitted_median <- 0.05 * v2$bin
  v2$observed_median <- ifelse(v2$bin == 1 & v2$site_id == "AA-Aaa", 0, 0.05 * v2$bin * 1.1)
  p2 <- plot_paper_panofsky_v2(v2, meta3, ids)
  expect_paper_rules(p2)
  ld <- ggplot2::layer_data(paper_plots(p2)[[1]], 3)
  expect_equal(nrow(ld), 3 * 2 * 10 - 2)                         # main only; the zero observed medians (both sources) dropped
  expect_equal(length(unique(ld$PANEL)), 3)
  # FS11_4 (b): improvement over the own null; measured MLH pooled, filled where >= 95 % of the null is beaten
  pan2 <- data.frame(site_id = rep(ids, each = 3), variant = "main", row_basis = "own",
                     source = rep(c("era5_blh_center", "pblhmod_clim", "sirta_mlh_chm15k"), 3),
                     pr2_improvement = c(0.05, 0.01, 0.02, 0.10, -0.01, NA, 0.02, 0.03, 0.04),
                     pr2_share_beaten = c(0.99, 0.50, 0.97, 1, 0.2, NA, 0.96, 0.99, 0.3), stringsAsFactors = FALSE)
  pan2 <- rbind(pan2, transform(pan2, row_basis = "common", pr2_improvement = 9))
  pb2 <- plot_paper_panofsky_v2(v2, meta3, ids, pan2 = pan2)
  expect_paper_rules(pb2)
  pl <- Filter(function(p) identical(p$labels$tag, "b"), paper_plots(pb2))
  expect_length(pl, 1)
  lb <- ggplot2::layer_data(pl[[1]], 3)
  expect_equal(nrow(lb), 8)                                         # own rows only, NA improvement dropped
  expect_equal(sum(lb$shape == 16), 5)                              # beats 95 % of the null
  b <- ggplot2::ggplot_build(pl[[1]])
  expect_true("measured" %in% b$plot$scales$get_scales("colour")$get_limits())
  scf <- expand.grid(site_id = c(paste0("S", 1:6), "network"), x_var = c("zm_h", "neg_h_L"), bin = c("b1", "b2"),
                     scf_var = c("H_SCF_STAT", "LE_SCF_STAT"), stringsAsFactors = FALSE)
  scf$source <- "era5_blh_center"
  scf$n <- 50
  scf$median <- 1 + rep(seq(0.01, 0.07, length.out = 7), length.out = nrow(scf))
  scf$x_mid <- ifelse(scf$bin == "b1", 0.01, 0.1)
  bd <- paper_scf_bands(scf)
  expect_equal(nrow(bd), 2 * 2 * 2)
  expect_true(all(bd$p10 <= bd$p25 & bd$p25 <= bd$p75 & bd$p75 <= bd$p90))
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

test_that("zero rule (amendment 2): a thin solid 0 line in the main figures", {
  zero_in <- function(g) any(vapply(g$layers, function(l) {
    gm <- class(l$geom)[1]
    if (!gm %in% c("GeomVline", "GeomHline")) return(FALSE)
    v <- if (gm == "GeomVline") l$data$xintercept else l$data$yintercept
    lt <- l$aes_params$linetype
    isTRUE(any(v == 0)) && (is.null(lt) || identical(lt, "solid"))
  }, logical(1)))
  n_zero <- function(p) sum(vapply(paper_plots(p), zero_in, logical(1)))
  ta <- syn_ta()
  met <- dplyr::bind_rows(lapply(meta3$site_id, function(s) {
    dplyr::tibble(site_id = s, pair = rep(c("1_pblhmod_default_vs_era5_center", "6_pblhmod_clim_vs_era5_center"),
                                          each = 4), stratum = "all",
                  metric = rep(c("median_log_ratio", "p25_log_ratio", "p75_log_ratio", "n_log"), 2),
                  value = c(0.1, -0.2, 0.4, 100, 0.2, -0.1, 0.5, 100))
  }))
  expect_gte(n_zero(plot_paper_logratio(network_logratio_table(met), meta3)), 1)     # F2
  expect_gte(n_zero(plot_paper_ta_daynight(ta, meta3)), 1)                          # F3
  # F5: panels a-b and the main part of c
  desc <- dplyr::bind_rows(
    dplyr::tibble(site_id = meta3$site_id, variable = "zm_h_era5_p90", subset = "valid_qc_used",
                  regime = "neutral_stable", daynight = "night", value = c(0.01, 0.1, 0.5)),
    dplyr::tibble(site_id = meta3$site_id, variable = "ec_height_m", subset = NA, regime = NA, daynight = NA,
                  value = c(3, 20, 40)))
  t <- paper_night_drivers_table(ta, desc, meta3)
  nr <- dplyr::tibble(site_id = rep(c("CH-Dav", "IT-Ren", "BE-Bra"), each = 40),
                      zm_h_era5 = rep(rep(c(0.02, 0.2), each = 20), 3), ta_diff_clim_pp = -1)
  m <- dplyr::bind_rows(meta3, dplyr::tibble(site_id = c("CH-Dav", "IT-Ren", "BE-Bra"), lat = 46, lon = 10,
                                             igbp = c("ENF", "ENF", "MF")))
  expect_gte(n_zero(plot_paper_night_drivers(t, paper_row_fit(nr), m)), 2)
  # F7 (square), F8
  dec <- dplyr::tibble(site_id = meta3$site_id, reference = "a", mlr_era5_blh_center = c(0.1, -0.2, 0.3),
                       mlr_lo_era5_blh_center = -0.3, mlr_hi_era5_blh_center = 0.4, n_days_era5_blh_center = 30)
  p7 <- plot_paper_decision(paper_decision_long(dec, "era5_blh_center"), meta3, square = TRUE)
  expect_gte(n_zero(p7), 1)
  expect_equal(paper_plots(p7)[[1]]$theme$aspect.ratio, 1)
  g <- paper_growth_table(syn_growth())
  expect_gte(n_zero(plot_paper_growth(g, meta3$site_id, meta3, zero_line = TRUE)), 1)
  expect_equal(n_zero(plot_paper_growth(g, meta3$site_id, meta3)), 0)                  # FS6_1 unchanged
  # F9: panels b and d
  ids <- meta3$site_id
  uc <- dplyr::tibble(site_id = ids, source = "era5_blh_center", filter_def = "threshold", n = 100,
                      n_filt_above = 20, n_pass_above = 10, n_filt_below = 30, n_pass_below = 40)
  b <- dplyr::tibble(site_id = rep(ids, 2), cls = rep(c("within", "above"), each = 3), value = 0.2, lo = 0.1,
                     hi = 0.3, kind = "abs_share")
  nights <- dplyr::tibble(site_id = rep(ids, each = 50), h_night_era5_blh_center = rep(exp(seq(3, 7, length.out = 50)), 3),
                          accum = 1000)
  d <- dplyr::tibble(site_id = ids, fl = "nee", diff = 0.1, lo90 = 0, hi90 = 0.2, kind = "same_rows")
  p9 <- plot_paper_flux_quality(uc, b, nights, d, meta3, highlight = "AA-Aaa")
  expect_gte(n_zero(p9), 2)
  # F9 (b) lollipop: grey segment from 0
  pb <- Filter(function(g) identical(g$labels$tag, "b") || identical(ggplot2::get_labs(g)$tag, "b"), paper_plots(p9))[[1]]
  sg <- pb$layers[[which(vapply(pb$layers, function(l) inherits(l$geom, "GeomSegment"), logical(1)))]]
  expect_equal(unname(sg$aes_params$colour), unname(style_of("paper_stem", "colour", "element")))
})
