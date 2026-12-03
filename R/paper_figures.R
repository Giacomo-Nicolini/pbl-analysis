# Spec 20: main paper figures v1 (F1-F9). Figures only, from the frozen and collected tables; every function takes
# data frames and returns a ggplot / patchwork, without title, subtitle or caption (captions live in the text).
# Shared design rules: R/plot_utils.R (theme_paper(), igbp_colours(), pair_colours(), paper_site_labels(), ...).
# Station ids are coloured by land cover (IGBP); the planetary boundary-layer height is always "PBLH".

#' Read a `#`-commented table
#'
#' @param path File path; @return Tibble.
paper_rd <- function(path) {
  readr::read_csv(path, comment = "#", show_col_types = FALSE, progress = FALSE, guess_max = 1e5)
}

#' Station metadata of the paper figures
#'
#' @param sites Site table ([read_sites()]); @param ids Stations of the network run [character].
#' @return Tibble: `site_id`, `lat`, `lon` [deg], `igbp`.
paper_meta <- function(sites, ids) {
  m <- sites[match(ids, sites$site_id), c("site_id", "lat", "lon", "igbp")]
  if (anyNA(m$site_id)) cli::cli_abort("Stations missing in the site table: {.val {ids[is.na(m$site_id)]}}.")
  m
}

# y position of stations (first of `order` on top) and the matching continuous scale with coloured labels
paper_y <- function(id, order) length(order) + 1 - match(id, order)
paper_station_scale <- function(order, labels) {
  n <- length(order)
  ggplot2::scale_y_continuous(breaks = n:1, labels = unname(labels[order]), limits = c(0.4, n + 0.6),
                              expand = c(0, 0))
}
# Labels of a station axis with an optional bold network row
paper_axis_labels <- function(order, meta, suffix = NULL, network = "Network (pooled)") {
  st <- setdiff(order, "network")
  sfx <- if (is.null(suffix)) "" else unname(suffix[st])
  sfx[is.na(sfx)] <- ""
  lab <- paper_site_labels(st, meta$igbp[match(st, meta$site_id)], sfx)
  if ("network" %in% order) lab <- c(lab, network = paste0("**", network, "**"))
  lab
}
paper_pair_label <- function(p) style_of(p, "label", "paper_pair")
paper_src <- function(ids, what = "colour") style_of(ids, what, "paper_source")

# --- F1 ------------------------------------------------------------------------------------------------------------

#' Measured-site class of each station (map marks)
#'
#' @param ms Measured-site table ([read_measured_sites()]: `icos_site`, `method_class`, `status`).
#' @param ids Stations [character].
#' @return Named character (names = `ids`): `meas_aerosol`, `meas_turbulence`, `meas_secondary` or `NA`.
paper_meas_class <- function(ms, ids) {
  vapply(ids, function(s) {
    x <- ms[ms$icos_site == s, ]
    u <- x[x$status %in% "used", ]
    if (nrow(u)) return(paste0("meas_", u$method_class[1]))
    if (any(x$status %in% "secondary")) return("meas_secondary")
    NA_character_
  }, character(1))
}

#' F1: map of the stations, coloured by IGBP, rings at the measured sites
#'
#' Basemap: Natural Earth 1:50 m countries (`rnaturalearthdata::countries50`, offline), ETRS89-LAEA (EPSG:3035).
#' Main map with every station; right: the dense part of central-western Europe enlarged, with its labels.
#'
#' @param d Tibble: `site_id`, `lat`, `lon`, `igbp`, `meas` ([paper_meas_class()]).
#' @param inset Inset box [lon min, lon max, lat min, lat max].
#' @return patchwork.
plot_paper_map <- function(d, inset = c(1.5, 15.5, 47.2, 53.6)) {
  crs <- 3035
  world <- sf::st_transform(rnaturalearthdata::countries50[, "geometry"], crs)
  pts <- sf::st_transform(sf::st_as_sf(d, coords = c("lon", "lat"), crs = 4326, remove = FALSE), crs)
  xy <- sf::st_coordinates(pts)
  pts$x <- xy[, 1]
  pts$y <- xy[, 2]
  in_box <- d$lon >= inset[1] & d$lon <= inset[2] & d$lat >= inset[3] & d$lat <= inset[4]
  # inset outline: densified in lon / lat so that it follows the parallels and meridians after projection
  s <- seq(0, 1, length.out = 50)
  dx <- inset[2] - inset[1]
  dy <- inset[4] - inset[3]
  ring <- rbind(cbind(inset[1] + s * dx, inset[3]), cbind(inset[2], inset[3] + s * dy),
                cbind(inset[2] - s * dx, inset[4]), cbind(inset[1], inset[4] - s * dy))
  ring <- rbind(ring, ring[1, ])
  box <- sf::st_transform(sf::st_sfc(sf::st_polygon(list(ring)), crs = 4326), crs)
  cls <- style_ids("igbp", unique(d$igbp))
  mc <- style_ids("paper_meas", unique(stats::na.omit(d$meas)))
  rings <- pts[!is.na(pts$meas), ]
  base <- function(xlim, ylim, lab_rows, size_lab, outline = NULL) {
    g <- ggplot2::ggplot() +
      ggplot2::geom_sf(data = world, fill = style_of("paper_land", "colour", "element"),
                       colour = style_of("paper_border", "colour", "element"), linewidth = 0.15)
    if (!is.null(outline)) {
      g <- g + ggplot2::geom_sf(data = outline, fill = NA, colour = style_of("paper_ref", "colour", "element"),
                                linewidth = 0.3)
    }
    g +
      ggplot2::geom_point(data = rings, ggplot2::aes(x, y, colour = meas), shape = 1, size = 3.4, stroke = 0.7) +
      ggplot2::geom_point(data = rings[rings$meas == "meas_turbulence", ], ggplot2::aes(x, y), shape = 1, size = 4.8,
                          stroke = 0.5, colour = style_of("meas_turbulence", "colour", "paper_meas")) +
      ggplot2::geom_point(data = pts, ggplot2::aes(x, y, fill = igbp), shape = 21, size = 1.7, stroke = 0.2,
                          colour = style_of("paper_sea", "colour", "element")) +
      ggrepel::geom_text_repel(data = lab_rows, ggplot2::aes(x, y, label = site_id, colour = igbp), size = size_lab,
                               seed = 20261203, min.segment.length = 0.2, segment.size = 0.2, box.padding = 0.25,
                               max.overlaps = Inf, show.legend = FALSE) +
      ggplot2::scale_fill_manual(values = igbp_colours(cls), breaks = cls, name = "Land cover (IGBP)") +
      ggplot2::scale_colour_manual(values = c(igbp_colours(cls), style_of(mc, "colour", "paper_meas")), breaks = mc,
                                   labels = style_of(mc, "label", "paper_meas"), name = "Measured PBLH") +
      ggplot2::coord_sf(crs = crs, xlim = xlim, ylim = ylim, expand = FALSE, datum = sf::st_crs(4326)) +
      ggplot2::labs(x = NULL, y = NULL) +
      ggplot2::guides(fill = ggplot2::guide_legend(ncol = 4, override.aes = list(size = 2.2)),
                      colour = ggplot2::guide_legend(ncol = 1)) +
      theme_paper() +
      ggplot2::theme(panel.background = ggplot2::element_rect(fill = style_of("paper_sea", "colour", "element")),
                     axis.text = ggplot2::element_text(size = 6), legend.box = "vertical",
                     legend.box.just = "left", legend.title.position = "top")
  }
  r <- function(v, pad) c(min(v) - pad, max(v) + pad)
  bb <- sf::st_bbox(box)
  main <- base(r(pts$x, 2.2e5), r(pts$y, 2e5), pts[!in_box, ], 2.1, outline = box) + ggplot2::labs(tag = "a")
  zoom <- base(c(bb[["xmin"]], bb[["xmax"]]), c(bb[["ymin"]], bb[["ymax"]]), pts[in_box, ], 2.3) +
    ggplot2::labs(tag = "b")
  # a over the full height on the left; b and the legends in the right column
  patchwork::wrap_plots(A = main, B = zoom, C = patchwork::guide_area(), design = "AB\nAC", widths = c(1, 1.3),
                        heights = c(1.3, 1), guides = "collect")
}

# --- F2 ------------------------------------------------------------------------------------------------------------

#' F2: median ln(PBLHmod / ERA5) per station and regime (PBLHmod filled with p25-p75, PBLHmod-clim open)
#'
#' @param d Output of [network_logratio_table()] (sources `pblhmod_default`, `pblhmod_clim`).
#' @param meta Station metadata ([paper_meta()]).
#' @return patchwork (figure and IGBP legend strip).
plot_paper_logratio <- function(d, meta) {
  regs <- c("all", "stable", "unstable_diag", "convective")
  rlab <- c(all = "all", stable = "stable", unstable_diag = "unstable", convective = "convective")
  d <- d[d$regime %in% regs & d$site_id %in% meta$site_id, ]
  o <- d[d$source == "pblhmod_default" & d$regime == "all", ]
  ord <- paper_site_order(meta$site_id, meta$igbp, o$median[match(meta$site_id, o$site_id)])
  src <- c("pblhmod_default", "pblhmod_clim")
  off <- c(pblhmod_default = 0.17, pblhmod_clim = -0.17)
  d$y <- paper_y(d$site_id, ord) + off[d$source]
  d$source <- factor(d$source, levels = src)
  d$regime <- factor(d$regime, levels = regs)
  ref <- style_of("paper_ref", "colour", "element")
  p <- ggplot2::ggplot(d, ggplot2::aes(median, y, colour = source, shape = source)) +
    ggplot2::geom_vline(xintercept = 0, colour = ref, linewidth = 0.3) +
    ggplot2::geom_vline(xintercept = c(-log(2), log(2)), colour = ref, linewidth = 0.3, linetype = "dashed") +
    ggplot2::geom_linerange(data = d[d$source == "pblhmod_default" & is.finite(d$p25), ],
                            ggplot2::aes(xmin = p25, xmax = p75), linewidth = 0.35, show.legend = FALSE) +
    ggplot2::geom_point(size = 1.3, stroke = 0.5) +
    ggplot2::facet_wrap(~regime, nrow = 1, labeller = ggplot2::as_labeller(paper_letters(regs, rlab[regs]))) +
    paper_station_scale(ord, paper_axis_labels(ord, meta)) +
    ggplot2::scale_colour_manual(values = paper_src(src), labels = paper_src(src, "label"), name = NULL) +
    ggplot2::scale_shape_manual(values = paper_src(src, "shape"), labels = paper_src(src, "label"), name = NULL) +
    ggplot2::labs(x = "ln(PBLHmod / ERA5) [-]", y = NULL) +
    theme_paper(markdown_y = TRUE)
  with_igbp_legend(p, meta$igbp)
}

# --- F3 ------------------------------------------------------------------------------------------------------------

#' Exception status of the stations for one pair: spec-15 rule on separate and on joined day / night strata
#'
#' Rule (spec 15): |p10| or |p90| of the TA difference > `threshold` pp in a zm/L class stratum with >= `min_n` rows.
#'
#' @param ta `09_network_fp_target_area.csv`; @param pair,set,subset Rows used; @param threshold [pp]; @param min_n [-].
#' @return Tibble per station: `site_id`, `joined` (exception with day and night joined), `separate` (exception in a
#'   day or night stratum), `night_only` (separate exception cells all at night), `cells_separate`, `cells_joined`.
paper_exception_status <- function(ta, pair = "era5_vs_pblhmod_clim", set = "etc", subset = "valid_qc_used",
                                   threshold = 5, min_n = 50) {
  x <- ta[ta$scope == "site" & ta$pair == pair & ta$set == set & ta$subset == subset &
            ta$regime %in% c("unstable", "neutral", "stable"), ]
  x$ex <- x$n >= min_n & (abs(x$p10_pp) > threshold | abs(x$p90_pp) > threshold)
  sep <- x[x$daynight %in% c("day", "night") & x$ex, ]
  joi <- x[x$daynight == "all" & x$ex, ]
  ids <- unique(x$site_id)
  cells <- function(z, s) paste(paste(z$regime, z$daynight)[z$site_id == s], collapse = "; ")
  dplyr::tibble(site_id = ids, joined = ids %in% joi$site_id, separate = ids %in% sep$site_id,
                night_only = vapply(ids, function(s) {
                  z <- sep[sep$site_id == s, ]
                  nrow(z) > 0 && all(z$daynight == "night")
                }, logical(1)),
                cells_separate = vapply(ids, cells, "", z = sep, USE.NAMES = FALSE),
                cells_joined = vapply(ids, cells, "", z = joi, USE.NAMES = FALSE))
}

#' F3: TA difference ERA5 - PBLHmod-clim per station, day and night joined, three zm/L classes
#'
#' @param ta `09_network_fp_target_area.csv`; @param meta Station metadata; @param status [paper_exception_status()].
#' @param pair,set,subset Rows shown; @param threshold Exception threshold [pp] (dashed lines).
#' @return patchwork.
plot_paper_ta_joined <- function(ta, meta, status, pair = "era5_vs_pblhmod_clim", set = "etc",
                                 subset = "valid_qc_used", threshold = 5) {
  d <- ta[ta$scope %in% c("site", "network_pooled") & ta$pair == pair & ta$set == set & ta$subset == subset &
            ta$daynight == "all" & ta$regime %in% c("unstable", "neutral", "stable"), ]
  d$site_id[d$scope == "network_pooled"] <- "network"
  d <- d[d$site_id %in% c(meta$site_id, "network"), ]
  a <- ta[ta$scope == "site" & ta$pair == pair & ta$set == set & ta$subset == subset & ta$regime == "all" &
            ta$daynight == "all", ]
  ord <- c(paper_site_order(meta$site_id, meta$igbp, a$median_pp[match(meta$site_id, a$site_id)]), "network")
  sfx <- stats::setNames(paste0(ifelse(status$joined, " *", ""), ifelse(status$night_only, " †", "")), status$site_id)
  regs <- c("unstable", "neutral", "stable")
  d$regime <- factor(d$regime, levels = regs)
  d$y <- paper_y(d$site_id, ord)
  col <- pair_colours()[[pair]]
  ref <- style_of("paper_ref", "colour", "element")
  p <- ggplot2::ggplot(d, ggplot2::aes(median_pp, y)) +
    ggplot2::geom_vline(xintercept = 0, colour = ref, linewidth = 0.3) +
    ggplot2::geom_vline(xintercept = c(-threshold, threshold), colour = ref, linewidth = 0.3, linetype = "dashed") +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = p10_pp, xmax = p90_pp), width = 0, linewidth = 0.4, colour = col,
                           orientation = "y") +
    ggplot2::geom_point(size = 1.2, colour = col) +
    ggplot2::facet_wrap(~regime, nrow = 1, labeller = ggplot2::as_labeller(paper_letters(regs))) +
    paper_station_scale(ord, paper_axis_labels(ord, meta, sfx)) +
    ggplot2::labs(x = paste0("TA difference ", paper_pair_label(pair), " [pp] (median, p10-p90)"), y = NULL) +
    theme_paper(markdown_y = TRUE)
  with_igbp_legend(p, meta$igbp)
}

# --- F4 ------------------------------------------------------------------------------------------------------------

#' PBLH-source reference of the Monte Carlo figure, per stratum
#'
#' Same statistic as the spec-16 `source_effect` rows: per site the median of |source effect| per stratum
#' (row-weighted for `all`, [mc_stratum_stats()] as in [mc_site_summary()]), then the median over the sites
#' ([mc_network_summary()]). From the per-row effects of [scripts/20c_mc_rows.R] (all three pairs) when given, else
#' from the `source_effect` rows of `16_network_uncertainty.csv` (pairs `era5_vs_pblhmod`, `pblhmod_clim_vs_pblhmod`
#' only: ERA5 - PBLHmod-clim needs the 20c rows). A spec-15 table proxy was rejected: |median difference| per stratum
#' gives 0.055 pp for ERA5 - PBLHmod against the Monte Carlo 0.217 pp (the median of |x| is not |median of x|).
#'
#' @param pairs Pair ids; @param rows Bound `20_mc_rows_<site>.csv` or `NULL`; @param s `16_network_uncertainty.csv`.
#' @param quantity `ta_pp` or `lnx80`.
#' @return Tibble: `item` (pair), `stratum`, `median` [pp or -], `method` (`mc_rows` or `mc_summary`); pairs without
#'   a value are absent.
paper_mc_reference <- function(pairs, rows = NULL, s = NULL, quantity = "ta_pp") {
  lev <- c(mc_strata_levels(), "all")
  if (!is.null(rows) && nrow(rows)) {
    out <- dplyr::bind_rows(lapply(pairs, function(p) {
      col <- paste0(if (quantity == "ta_pp") "src_ta_pp__" else "src_lnx80__", p)
      st <- dplyr::bind_rows(lapply(split(rows, rows$site_id), function(r) {
        mc_stratum_stats(abs(r[[col]]), r$stratum, r$w_row)
      }))
      dplyr::summarise(dplyr::group_by(st, stratum), median = stats::median(median, na.rm = TRUE), .groups = "drop") |>
        dplyr::mutate(item = p, method = "mc_rows")
    }))
    return(out[out$stratum %in% lev, c("item", "stratum", "median", "method")])
  }
  x <- s[s$kind == "source_effect" & s$scope == "network" & s$quantity == quantity & s$item %in% pairs &
           s$stratum %in% lev, ]
  dplyr::tibble(item = x$item, stratum = x$stratum, median = x$median, method = "mc_summary")
}

#' F4: Monte Carlo input ranking with the PBLH-source references in the pair colours
#'
#' @param s `16_network_uncertainty.csv` (site and network rows); @param ref [paper_mc_reference()].
#' @param rsl_off Inputs taken from the runs without the e_rsl test (spec 16 amendment 1).
#' @return ggplot.
plot_paper_mc_ranking <- function(s, ref, rsl_off = c("hc", "z0f")) {
  d <- s[s$kind == "oat_1sigma" & s$quantity == "ta_pp", ]
  have <- rsl_off[paste0(rsl_off, "|rsl_off") %in% d$item]
  d <- d[!d$item %in% have, ]
  ro <- d$item %in% paste0(have, "|rsl_off")
  d$item[ro] <- sub("\\|rsl_off$", "", d$item[ro])
  net_all <- d[d$scope == "network" & d$stratum == "all", ]
  d <- mc_strata_facets(d)
  ref <- mc_strata_facets(ref[is.finite(ref$median), ])
  pr <- style_ids("paper_pair", unique(ref$item))
  ids <- style_ids("mc_input", unique(d$item))
  ord <- ids[order(net_all$median[match(ids, net_all$item)], na.last = FALSE)]
  labs <- stats::setNames(style_of(ord, "label", "mc_input"), ord)
  labs[ord %in% have] <- paste0(labs[ord %in% have], " (", style_of("mc_rsl_off", "label", "element"), ")")
  labs["h"] <- "PBLH (PBLHmod ± 30 %)"
  d$item <- factor(d$item, levels = ord)
  site <- d[d$scope == "site", ]
  net <- d[d$scope == "network", ]
  rl <- c(levels(d$regime))
  strips <- paper_letters(paste(rep(rl, 2), rep(c("day", "night"), each = 3)))
  d_key <- function(x) factor(paste(x$regime, x$daynight), levels = names(strips))
  site$panel <- d_key(site)
  net$panel <- d_key(net)
  ref$panel <- d_key(ref)
  ref$item <- factor(ref$item, levels = pr)
  ggplot2::ggplot(mapping = ggplot2::aes(y = item)) +
    ggplot2::geom_vline(data = ref, ggplot2::aes(xintercept = median, colour = item), linewidth = 0.7,
                        key_glyph = "path") +
    ggplot2::geom_point(data = site, ggplot2::aes(x = median), colour = style_of("mc_site", "colour", "element"),
                        size = 0.8, na.rm = TRUE) +
    ggplot2::geom_errorbar(data = net, ggplot2::aes(xmin = p25, xmax = p75, colour = item), width = 0,
                           linewidth = 0.5, orientation = "y", na.rm = TRUE, show.legend = FALSE) +
    ggplot2::geom_point(data = net, ggplot2::aes(x = median, colour = item), size = 2, na.rm = TRUE,
                        show.legend = FALSE) +
    ggplot2::facet_wrap(~panel, nrow = 2, labeller = ggplot2::as_labeller(strips)) +
    ggplot2::scale_colour_manual(values = c(style_of(ids, "colour", "mc_input"), pair_colours()[pr]), breaks = pr,
                                 labels = paste0("PBLH source: |", paper_pair_label(pr), "|"), name = NULL) +
    ggplot2::scale_y_discrete(labels = labs) +
    ggplot2::scale_x_continuous(trans = "sqrt", expand = ggplot2::expansion(mult = c(0.03, 0.05))) +
    ggplot2::labs(x = "1σ effect on the target-area fraction [pp] (sites: grey; network: median and IQR over sites)",
                  y = NULL) +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(linewidth = 0.9), nrow = 1)) +
    theme_paper() +
    ggplot2::theme(legend.key.width = ggplot2::unit(1.6, "lines"))
}

# --- F5 ------------------------------------------------------------------------------------------------------------

#' F5 (a) table: night p10 of the TA difference against the night p90 of zm / PBLH_ERA5
#'
#' @param ta `09_network_fp_target_area.csv`; @param desc `19_site_descriptors.csv`; @param meta Station metadata.
#' @param pair,set,subset Rows; @param min_n Open symbol below this n; @param label_pp Label |p10| above this [pp].
#' @param label_sites Stations always labelled.
#' @return Tibble: `site_id`, `igbp`, `panel` (`neutral`, `stable`), `x` [-], `y` [pp], `n`, `ec_height_m`,
#'   `sdor_max_m`, `x_ln` [-, night median ln(PBLHmod / ERA5)], `open`, `label`.
paper_night_drivers_table <- function(ta, desc, meta, pair = "era5_vs_pblhmod_clim", set = "etc",
                                      subset = "valid_qc_used", min_n = 50, label_pp = 2,
                                      label_sites = c("CZ-BK1", "IT-MBo", "FR-Lqu")) {
  g <- function(var, reg = "neutral_stable", dn = "night") {
    x <- desc[desc$variable == var & desc$subset %in% subset & desc$regime %in% reg & desc$daynight %in% dn, ]
    stats::setNames(x$value, x$site_id)
  }
  s1 <- function(var) {
    x <- desc[desc$variable == var & is.na(desc$subset), ]
    stats::setNames(x$value, x$site_id)
  }
  xz <- g("zm_h_era5_p90")
  xl <- g("ln_h_pblhmod_era5_median")
  eh <- s1("ec_height_m")
  sd <- s1("sdor_max_m")
  out <- dplyr::bind_rows(lapply(c("neutral", "stable"), function(p) {
    t <- ta[ta$scope == "site" & ta$pair == pair & ta$set == set & ta$subset == subset & ta$regime == p &
              ta$daynight == "night" & ta$site_id %in% meta$site_id, ]
    dplyr::tibble(site_id = t$site_id, panel = p, y = t$p10_pp, n = t$n)
  }))
  out$igbp <- meta$igbp[match(out$site_id, meta$site_id)]
  out$x <- unname(xz[out$site_id])
  out$x_ln <- unname(xl[out$site_id])
  out$ec_height_m <- unname(eh[out$site_id])
  out$sdor_max_m <- unname(sd[out$site_id])
  out$open <- out$n < min_n
  out$label <- ifelse(out$site_id %in% label_sites | (is.finite(out$y) & abs(out$y) > label_pp), out$site_id, NA)
  out
}

# Scatter of the night p10 (F5 a, FS10_1): colour IGBP, open = n < min, labels repelled in the IGBP colour
paper_night_scatter <- function(t, xvar, xlab, sizevar, size_name, threshold = 5, letters_from = 1L, log_x = TRUE,
                                pair = "era5_vs_pblhmod_clim") {
  t <- t[is.finite(t[[xvar]]) & is.finite(t$y), ]
  cls <- style_ids("igbp", unique(t$igbp))
  t$sym <- factor(ifelse(t$open, "n < 50", "n ≥ 50"), levels = c("n ≥ 50", "n < 50"))
  pl <- c("neutral", "stable")
  p <- ggplot2::ggplot(t, ggplot2::aes(.data[[xvar]], y)) +
    ggplot2::geom_hline(yintercept = -threshold, colour = style_of("paper_ref", "colour", "element"),
                        linetype = "dashed", linewidth = 0.3) +
    ggplot2::geom_point(ggplot2::aes(colour = igbp, size = .data[[sizevar]], shape = sym), stroke = 0.6) +
    ggrepel::geom_text_repel(ggplot2::aes(label = label, colour = igbp), size = 2.3, seed = 20261203,
                             min.segment.length = 0, segment.size = 0.2, box.padding = 0.3, max.overlaps = Inf,
                             na.rm = TRUE, show.legend = FALSE) +
    ggplot2::facet_wrap(~panel, labeller = ggplot2::as_labeller(
      paper_letters(pl, paste(pl, "night"), start = letters_from))) +
    ggplot2::scale_colour_manual(values = igbp_colours(cls), breaks = cls, name = "Land cover (IGBP)") +
    ggplot2::scale_shape_manual(values = c(`n ≥ 50` = 16, `n < 50` = 1), name = "rows in the stratum") +
    ggplot2::scale_size_continuous(range = c(0.8, 3.6), name = size_name) +
    ggplot2::labs(x = xlab, y = paste0("p10 of the TA difference\n", paper_pair_label(pair), " [pp]")) +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2, override.aes = list(size = 2)),
                    shape = ggplot2::guide_legend(nrow = 2), size = ggplot2::guide_legend(nrow = 2)) +
    theme_paper()
  if (log_x) p <- p + ggplot2::scale_x_log10()
  p
}

#' F5 (b) data: the night rows of the selected stations and the linear fit
#'
#' @param nr Night rows ([alpine_night_rows()], `19_row_level_rows.csv` or the `--rows-out` file).
#' @param sites Stations shown.
#' @return List: `rows` (`site_id`, `x` [-, zm / PBLH ERA5], `y` [pp]), `fit` (`site_id`, `n`, `r2`, `slope`,
#'   `intercept`), `pair` (pair of `y`: `era5_vs_pblhmod_clim` if `ta_diff_clim_pp` has values, else `era5_vs_pblhmod`).
paper_row_fit <- function(nr, sites = c("CH-Dav", "IT-Ren")) {
  use_clim <- "ta_diff_clim_pp" %in% names(nr) && any(is.finite(nr$ta_diff_clim_pp))
  y <- if (use_clim) nr$ta_diff_clim_pp else nr$ta_diff_pp
  r <- dplyr::tibble(site_id = nr$site_id, x = nr$zm_h_era5, y = y)
  r <- r[r$site_id %in% sites & is.finite(r$x) & is.finite(r$y), ]
  fit <- dplyr::bind_rows(lapply(sites, function(s) {
    z <- r[r$site_id == s, ]
    if (nrow(z) < 3) return(NULL)
    m <- stats::lm(y ~ x, data = z)
    dplyr::tibble(site_id = s, n = nrow(z), r2 = summary(m)$r.squared, intercept = stats::coef(m)[[1]],
                  slope = stats::coef(m)[[2]])
  }))
  list(rows = r, fit = fit, pair = if (use_clim) "era5_vs_pblhmod_clim" else "era5_vs_pblhmod")
}

#' F5: night drivers of the footprint difference (a) across the network, (b) row level at two alpine stations
#'
#' @param t [paper_night_drivers_table()]; @param rf [paper_row_fit()]; @param meta Station metadata.
#' @return patchwork (two rows of equal panel height).
plot_paper_night_drivers <- function(t, rf, meta) {
  a <- paper_night_scatter(t, "x", "night p90 of zm / PBLH_ERA5 [-] (neutral and stable rows)", "ec_height_m",
                           "EC height [m]")
  r <- rf$rows
  sites <- unique(r$site_id)
  r$panel <- factor(r$site_id, levels = sites)
  f <- rf$fit
  f$panel <- factor(f$site_id, levels = sites)
  f$lab <- sprintf("R² = %.2f\nn = %d", f$r2, f$n)
  xr <- tapply(r$x, r$site_id, range)
  ln <- dplyr::bind_rows(lapply(seq_len(nrow(f)), function(i) {
    x <- seq(xr[[f$site_id[i]]][1], xr[[f$site_id[i]]][2], length.out = 50)
    dplyr::tibble(panel = f$panel[i], x = x, y = f$intercept[i] + f$slope[i] * x)
  }))
  col <- pair_colours()[[rf$pair]]
  b <- ggplot2::ggplot(r, ggplot2::aes(x, y)) +
    ggplot2::geom_hline(yintercept = 0, colour = style_of("paper_ref", "colour", "element"), linewidth = 0.3) +
    ggplot2::geom_point(size = 0.5, alpha = 0.35, colour = style_of("paper_network", "colour", "element"),
                        stroke = 0) +
    ggplot2::geom_line(data = ln, colour = col, linewidth = 0.9) +
    ggplot2::geom_text(data = f, ggplot2::aes(x = Inf, y = Inf, label = lab), hjust = 1.1, vjust = 1.2, size = 2.4) +
    ggplot2::facet_wrap(~panel, scales = "free_x", labeller = ggplot2::as_labeller(
      paper_letters(sites, paste(sites, "(night rows)"), start = 3L))) +
    ggplot2::labs(x = "zm / PBLH_ERA5 [-]", y = paste0("TA difference\n", paper_pair_label(rf$pair), " [pp]")) +
    theme_paper()
  patchwork::wrap_plots(a, b, ncol = 1, heights = c(1, 1), guides = "collect") &
    ggplot2::theme(legend.position = "right", legend.box = "vertical")
}

# --- F6 ------------------------------------------------------------------------------------------------------------

#' F6: the 10 % most affected half-hours (|TA difference| of the main pair): stability, day / night and filters
#'
#' The selection runs on the half-hours valid for the footprint (set etc), so footprint validity removes none of them
#' by construction; the third panel splits them by the data filters applied afterwards.
#'
#' @param top `09_network_fp_topaffected.csv`; @param meta Station metadata; @param pair,set Rows shown.
#' @return patchwork.
plot_paper_topaffected <- function(top, meta, pair = "era5_vs_pblhmod_clim", set = "etc") {
  d <- top[top$scope %in% c("site", "network_pooled") & top$pair == pair & top$set == set &
             top$selection == "abs_ta_diff (spec 15)", ]
  d$row <- ifelse(d$scope == "site", d$site_id, "network")
  d <- d[d$row %in% c(meta$site_id, "network"), ]
  s <- d[d$scope == "site", ]
  ord <- c(paper_site_order(meta$site_id, meta$igbp, s$threshold_pp[match(meta$site_id, s$site_id)], TRUE), "network")
  pn <- c("stab", "dn", "filt")
  pl <- c(stab = "stability (zm/L)", dn = "day / night", filt = "filters after footprint validity")
  long <- dplyr::bind_rows(
    dplyr::tibble(row = d$row, panel = "stab", cat = "zl_unstable", share = d$share_unstable),
    dplyr::tibble(row = d$row, panel = "stab", cat = "zl_neutral", share = d$share_neutral),
    dplyr::tibble(row = d$row, panel = "stab", cat = "zl_stable", share = d$share_stable),
    dplyr::tibble(row = d$row, panel = "dn", cat = "day", share = 1 - d$share_night),
    dplyr::tibble(row = d$row, panel = "dn", cat = "night", share = d$share_night),
    dplyr::tibble(row = d$row, panel = "filt", cat = "kept_paper", share = 1 - d$share_removed_by_qc_or_used),
    dplyr::tibble(row = d$row, panel = "filt", cat = "removed_used_paper",
                  share = d$share_removed_by_qc_or_used - d$share_removed_by_qc),
    dplyr::tibble(row = d$row, panel = "filt", cat = "removed_qc_paper", share = d$share_removed_by_qc))
  long$y <- paper_y(long$row, ord)
  long$panel <- factor(long$panel, levels = pn)
  c1 <- c("zl_unstable", "zl_neutral", "zl_stable", "day", "night")
  c2 <- style_ids("fp_share_paper")
  cats <- c(c1, c2)
  cols <- c(style_of(c1, "colour", "fp_share"), style_of(c2, "colour", "fp_share_paper"))
  labs <- c(style_of(c1, "label", "fp_share"), style_of(c2, "label", "fp_share_paper"))
  long$cat <- factor(long$cat, levels = rev(cats))
  p <- ggplot2::ggplot(long, ggplot2::aes(100 * share, y, fill = cat)) +
    ggplot2::geom_col(width = 0.75, orientation = "y") +
    ggplot2::facet_wrap(~panel, nrow = 1, labeller = ggplot2::as_labeller(paper_letters(pn, pl[pn]))) +
    paper_station_scale(ord, paper_axis_labels(ord, meta)) +
    ggplot2::scale_fill_manual(values = cols, labels = labs, breaks = cats, name = NULL) +
    ggplot2::scale_x_continuous(expand = c(0, 0)) +
    ggplot2::labs(x = paste0("Share of the 10 % half-hours with the largest |TA difference ", paper_pair_label(pair),
                             "| [%]"), y = NULL) +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 3, byrow = FALSE)) +
    theme_paper(markdown_y = TRUE) +
    ggplot2::theme(panel.spacing.x = ggplot2::unit(0.9, "lines"))
  with_igbp_legend(p, meta$igbp)
}

# --- F7 / FS3_2 -----------------------------------------------------------------------------------------------------

#' Long table of the daytime evaluation (spec 11 decision table)
#'
#' @param dec `11_gamma_decision.csv`; @param cases Cases ([pblh_sources_style] group `paper_gamma_case`).
#' @return Tibble: `site_id`, `reference`, `case`, `mlr`, `lo`, `hi` [-], `n_days`.
paper_decision_long <- function(dec, cases) {
  dec <- dec[!is.na(dec$reference), ]
  dplyr::bind_rows(lapply(cases, function(k) {
    dplyr::tibble(site_id = dec$site_id, reference = dec$reference, case = k, mlr = dec[[paste0("mlr_", k)]],
                  lo = dec[[paste0("mlr_lo_", k)]], hi = dec[[paste0("mlr_hi_", k)]],
                  n_days = dec[[paste0("n_days_", k)]])
  }))
}

#' F7 / FS3_2: daytime evaluation against the measured PBLH, sources in a fixed order within zebra station bands
#'
#' @param dl [paper_decision_long()]; @param meta Station metadata; @param lollipop Thin grey segment from 0 to each
#'   median, under the 95 % intervals [logical].
#' @return patchwork.
plot_paper_decision <- function(dl, meta, lollipop = FALSE) {
  cs <- style_ids("paper_gamma_case", unique(dl$case))
  m <- meta[meta$site_id %in% dl$site_id, ]
  o <- dl[dl$case == "era5_blh_center", ]
  ord <- paper_site_order(m$site_id, m$igbp, o$mlr[match(m$site_id, o$site_id)])
  off <- seq(0.3, -0.3, length.out = length(cs))
  dl$y <- paper_y(dl$site_id, ord) + off[match(dl$case, cs)]
  dl$case <- factor(dl$case, levels = cs)
  n <- length(ord)
  zb <- dplyr::tibble(ymin = seq_len(n) - 0.5, ymax = seq_len(n) + 0.5)[seq(1, n, by = 2), ]
  ref <- style_of("paper_ref", "colour", "element")
  p <- ggplot2::ggplot(dl, ggplot2::aes(mlr, y, colour = case, shape = case)) +
    ggplot2::geom_rect(data = zb, ggplot2::aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
                       fill = style_of("paper_zebra", "colour", "element"), inherit.aes = FALSE) +
    ggplot2::geom_vline(xintercept = 0, colour = ref, linewidth = 0.3)
  if (lollipop) {
    p <- p + ggplot2::geom_segment(ggplot2::aes(x = 0, xend = mlr, yend = y),
                                   colour = style_of("paper_stem", "colour", "element"), linewidth = 0.3,
                                   show.legend = FALSE, na.rm = TRUE)
  }
  p <- p +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.55, orientation = "y",
                           na.rm = TRUE) +
    ggplot2::geom_point(size = 1.6, stroke = 0.7, fill = style_of("paper_sea", "colour", "element"), na.rm = TRUE) +
    paper_station_scale(ord, paper_axis_labels(ord, meta)) +
    ggplot2::scale_colour_manual(values = style_of(cs, "colour", "paper_gamma_case"),
                                 labels = style_of(cs, "label", "paper_gamma_case"), breaks = cs, name = NULL) +
    ggplot2::scale_shape_manual(values = style_of(cs, "shape", "paper_gamma_case"),
                                labels = style_of(cs, "label", "paper_gamma_case"), breaks = cs, name = NULL) +
    ggplot2::labs(x = "Median ln(PBLH / measured PBLH) [-] (day-block bootstrap 95 % interval)", y = NULL) +
    ggplot2::guides(colour = ggplot2::guide_legend(ncol = 2), shape = ggplot2::guide_legend(ncol = 2)) +
    theme_paper(markdown_y = TRUE) +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
  with_igbp_legend(p, m$igbp)
}

# --- F8 / FS6_1 -----------------------------------------------------------------------------------------------------

#' Growth-curve table of the paper figure (display data or the paired table)
#'
#' @param x `20_growth_display_<site>.csv` (unpaired, spec 20) or `11_growth_clearday_<site>.csv` (paired, frozen),
#'   several sites bound.
#' @param min_n Smallest number of days for a median and its band [-].
#' @return Tibble: `site_id`, `type` (`aerosol` / `turbulence`), `season`, `x` [h, apparent solar time, bin centre],
#'   `source` (paper source id), `n`, `median`, `lo`, `hi` [m, notch interval, [notch_ci()]], `share_below`,
#'   `share_lower_bound` [0-1 or NA].
paper_growth_table <- function(x, min_n = 10) {
  map <- c(measured = "measured", era5_blh_center = "era5_blh_center", default = "pblhmod_default",
           clim = "pblhmod_clim")
  x <- x[x$variable %in% names(map), ]
  if (!"type" %in% names(x)) x$type <- ifelse(startsWith(x$reference, "cloudnet"), "turbulence", "aerosol")
  for (k in c("share_below", "share_lower_bound")) if (!k %in% names(x)) x[[k]] <- NA_real_
  ok <- is.finite(x$n) & x$n >= min_n & is.finite(x$median)
  ci <- notch_ci(x$median, x$q25, x$q75, x$n)
  src <- unname(map[x$variable])
  hour_mid <- x$ast_hour + 0.5
  dplyr::tibble(site_id = x$site_id, type = x$type, season = factor(x$season, levels = c("DJF", "MAM", "JJA", "SON")),
                source = src, n = x$n, median = ifelse(ok, x$median, NA_real_), lo = ifelse(ok, ci$lo, NA_real_),
                hi = ifelse(ok, ci$hi, NA_real_), share_below = x$share_below,
                share_lower_bound = x$share_lower_bound) |>
    dplyr::mutate(x = hour_mid, .after = season)
}

#' F8 / FS6_1: clear-day growth, rows = stations, columns = seasons, notch band around each median curve
#'
#' Curves and bands faded outside the comparable window of the aerosol sources; for a turbulence source (Cloudnet) a
#' strip under the curves with the share of the usable measured half-hours censored below z_min (qc 1) and
#' signal-limited (qc 3).
#'
#' @param g [paper_growth_table()]; @param sites Stations (row order); @param meta Station metadata.
#' @param window Comparable window of the aerosol sources [h, apparent solar time].
#' @return ggplot.
plot_paper_growth <- function(g, sites, meta, window = c(10, 16)) {
  g <- g[g$site_id %in% sites, ]
  srcs <- style_ids("paper_source", unique(g$source))
  g$source <- factor(g$source, levels = srcs)
  g$site <- factor(g$site_id, levels = sites)
  g$comp <- g$type == "turbulence" | (g$x >= window[1] & g$x < window[2])
  # strip of the censored source, per station scaled to its own y range
  ytop <- tapply(pmax(g$hi, g$median, na.rm = TRUE), g$site_id, max, na.rm = TRUE)
  st <- unique(g[g$type == "turbulence" & is.finite(g$share_below), c("site_id", "site", "season", "x", "share_below",
                                                                          "share_lower_bound")])
  rr <- NULL
  if (nrow(st)) {
    b0 <- -0.2 * ytop[st$site_id]
    bh <- 0.14 * ytop[st$site_id]
    r1 <- dplyr::tibble(site = st$site, season = st$season, xmin = st$x - 0.45, xmax = st$x + 0.45, ymin = b0,
                        ymax = b0 + bh * st$share_below, kind = "1")
    r3 <- dplyr::tibble(site = st$site, season = st$season, xmin = st$x - 0.45, xmax = st$x + 0.45, ymin = r1$ymax,
                        ymax = r1$ymax + bh * st$share_lower_bound, kind = "3")
    rr <- dplyr::bind_rows(r1, r3)
    rr$kind <- factor(rr$kind, levels = c("1", "3"))
  }
  lab_site <- paper_site_labels(sites, meta$igbp[match(sites, meta$site_id)])
  nl <- length(sites) * 4
  pan <- expand.grid(season = factor(c("DJF", "MAM", "JJA", "SON"), levels = c("DJF", "MAM", "JJA", "SON")),
                     site = factor(sites, levels = sites))
  pan$lab <- letters[seq_len(nl)]
  pan$lab[seq_len(nl) > 26] <- paste0(letters[(seq_len(nl)[seq_len(nl) > 26] - 1) %/% 26],
                                      letters[(seq_len(nl)[seq_len(nl) > 26] - 1) %% 26 + 1])
  comp <- g[g$comp, ]
  p <- ggplot2::ggplot(g, ggplot2::aes(x, median, colour = source, fill = source, group = source)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = lo, ymax = hi), alpha = 0.07, colour = NA, na.rm = TRUE) +
    ggplot2::geom_line(alpha = 0.3, linewidth = 0.45, na.rm = TRUE) +
    ggplot2::geom_ribbon(data = comp, ggplot2::aes(ymin = lo, ymax = hi), alpha = 0.2, colour = NA, na.rm = TRUE) +
    ggplot2::geom_line(data = comp, linewidth = 0.6, na.rm = TRUE)
  if (!is.null(rr)) {
    p <- p + ggplot2::geom_rect(data = rr, ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
                                                        alpha = kind), inherit.aes = FALSE,
                                fill = style_of("paper_ref", "colour", "element")) +
      ggplot2::scale_alpha_manual(values = c(`1` = 0.9, `3` = 0.35), name = "Cloudnet: share of usable half-hours",
                                  labels = c(`1` = "censored below z_min (qc 1)", `3` = "lower bound (qc 3)"))
  }
  p +
    ggplot2::geom_text(data = pan, ggplot2::aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE, hjust = -0.5,
                       vjust = 1.4, size = 2.8, fontface = "bold") +
    ggplot2::facet_grid(site ~ season, scales = "free_y",
                        labeller = ggplot2::labeller(site = ggplot2::as_labeller(lab_site))) +
    ggplot2::scale_colour_manual(values = paper_src(srcs), labels = paper_src(srcs, "label"), name = NULL) +
    ggplot2::scale_fill_manual(values = paper_src(srcs), labels = paper_src(srcs, "label"), name = NULL) +
    ggplot2::scale_x_continuous(breaks = seq(6, 20, 2), limits = c(5, 21)) +
    ggplot2::labs(x = "Apparent solar time [h]", y = "Median PBLH on clear days [m]") +
    theme_paper() +
    ggplot2::theme(strip.text.y = ggtext::element_markdown(size = 7.5, angle = -90), legend.box = "vertical",
                   legend.spacing.y = grid::unit(0.05, "lines"))
}

# --- F9 ------------------------------------------------------------------------------------------------------------

#' F9: PBLH and EC flux quality at night (ERA5 PBLH)
#'
#' (a) share of the night half-hours with zm / PBLH > 0.1, split into removed by the u* filter and accepted, stations
#' ordered by zm; (b) storage share of the night NEE within vs above the surface layer (profile stations); (c) night
#' CO2 storage accumulation against the night median ERA5 PBLH: pooled binned median of the profile stations and the
#' highlighted stations; (d) NEE - RECO_NT and FC - RECO_NT, above minus within the surface layer, 90 % interval.
#'
#' @param uc `18_ustar_cross.csv`; @param st `18_storage_h.csv`; @param nights `18_storage_nights.csv`;
#' @param nr `18_nee_residual.csv`; @param vars `18_variables.csv`; @param meta Station metadata.
#' @param highlight Stations drawn in (c); @param flag Stations marked "‡" (open check) [character].
#' @param source PBLH source [character]; @param min_n Smallest nights of a bin in (c) [-].
#' @return patchwork.
plot_paper_flux_quality <- function(uc, st, nights, nr, vars, meta, highlight = c("CH-Dav", "IT-Ren", "CZ-BK1"),
                                    flag = "FR-Hes", source = "era5_blh_center", min_n = 10) {
  sfx <- stats::setNames(rep(" ‡", length(flag)), flag)
  zm <- stats::setNames(vars$zm_median_m, vars$site_id)
  ref <- style_of("paper_ref", "colour", "element")
  # (a)
  a <- uc[uc$site_id %in% meta$site_id & uc$source == source & uc$filter_def == "threshold", ]
  ord_a <- a$site_id[order(-zm[a$site_id])]
  la <- dplyr::bind_rows(dplyr::tibble(site_id = a$site_id, cat = "ustar_removed", share = a$n_filt_above / a$n),
                         dplyr::tibble(site_id = a$site_id, cat = "ustar_accepted", share = a$n_pass_above / a$n))
  la$y <- paper_y(la$site_id, ord_a)
  cu <- style_ids("paper_ustar")
  la$cat <- factor(la$cat, levels = rev(cu))
  pa <- ggplot2::ggplot(la, ggplot2::aes(100 * share, y, fill = cat)) +
    ggplot2::geom_col(width = 0.75, orientation = "y") +
    paper_station_scale(ord_a, paper_axis_labels(ord_a, meta, sfx)) +
    ggplot2::scale_fill_manual(values = style_of(cu, "colour", "paper_ustar"), breaks = cu,
                               labels = style_of(cu, "label", "paper_ustar"), name = NULL) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.03))) +
    ggplot2::labs(x = "Night half-hours with zm / PBLH > 0.1 [%]", y = "stations by zm (highest on top)", tag = "a") +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 2)) +
    theme_paper(markdown_y = TRUE)
  # (b)
  b <- st[st$part == "sc_share" & st$source == source & st$site_id %in% meta$site_id, ]
  b$cls <- ifelse(b$stratum == "zm_h_gt_0.1", "above", "within")
  bw <- tidyr_wide <- stats::reshape(as.data.frame(b[c("site_id", "cls", "value")]), idvar = "site_id",
                                     timevar = "cls", direction = "wide")
  mb <- meta[meta$site_id %in% bw$site_id, ]
  ord_b <- paper_site_order(mb$site_id, mb$igbp, bw$value.above[match(mb$site_id, bw$site_id)], TRUE)
  b$y <- paper_y(b$site_id, ord_b)
  bw$y <- paper_y(bw$site_id, ord_b)
  b$cls <- factor(b$cls, levels = c("within", "above"))
  pb <- ggplot2::ggplot(b, ggplot2::aes(100 * value, y)) +
    ggplot2::geom_vline(xintercept = 0, colour = ref, linewidth = 0.3) +
    ggplot2::geom_segment(data = bw, ggplot2::aes(x = 100 * value.within, xend = 100 * value.above, y = y, yend = y),
                          colour = style_of("paper_stem", "colour", "element"), linewidth = 0.5, inherit.aes = FALSE,
                          na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(shape = cls), size = 1.4, stroke = 0.6, colour = paper_src(source)) +
    paper_station_scale(ord_b, paper_axis_labels(ord_b, meta, sfx)) +
    ggplot2::scale_shape_manual(values = c(within = 1, above = 16), name = NULL,
                                labels = c(within = "within the surface layer (zm / PBLH ≤ 0.1)",
                                           above = "above the surface layer (zm / PBLH > 0.1)")) +
    ggplot2::labs(x = "Median SC / NEE at night [%] (profile stations)", y = NULL, tag = "b") +
    ggplot2::guides(shape = ggplot2::guide_legend(nrow = 2)) +
    theme_paper(markdown_y = TRUE)
  # (c)
  hcol <- paste0("h_night_", source)
  nn <- dplyr::tibble(site_id = nights$site_id, h = nights[[hcol]], acc = nights$accum / 1e3)
  nn <- nn[is.finite(nn$h) & nn$h > 0 & is.finite(nn$acc), ]
  br <- c(0, 50, 100, 200, 400, 800, 1600, Inf)
  nn$bin <- cut(nn$h, br, right = FALSE)
  mid <- c(35, sqrt(50 * 100), sqrt(100 * 200), sqrt(200 * 400), sqrt(400 * 800), sqrt(800 * 1600), 2200)
  summ <- function(z, who) {
    s <- dplyr::summarise(dplyr::group_by(z, bin), n = dplyr::n(), med = stats::median(acc),
                          q25 = stats::quantile(acc, 0.25, names = FALSE),
                          q75 = stats::quantile(acc, 0.75, names = FALSE), .groups = "drop")
    s$x <- mid[as.integer(s$bin)]
    s$who <- who
    s[s$n >= min_n, ]
  }
  net <- summ(nn, "network")
  hl <- dplyr::bind_rows(lapply(intersect(highlight, unique(nn$site_id)), function(s) summ(nn[nn$site_id == s, ], s)))
  lt <- c(network = "solid", stats::setNames(c("22", "42", "12")[seq_along(unique(hl$who))], unique(hl$who)))
  ends <- dplyr::bind_rows(lapply(split(hl, hl$who), function(z) z[which.max(z$x), ]))
  ends$igbp <- meta$igbp[match(ends$who, meta$site_id)]
  ends$lab <- ends$who
  pc <- ggplot2::ggplot(mapping = ggplot2::aes(x, med)) +
    ggplot2::geom_ribbon(data = net, ggplot2::aes(ymin = q25, ymax = q75), alpha = 0.15,
                         fill = style_of("paper_network", "colour", "element")) +
    ggplot2::geom_line(data = hl, ggplot2::aes(linetype = who), colour = ref, linewidth = 0.6) +
    ggplot2::geom_line(data = net, ggplot2::aes(linetype = who), colour = style_of("paper_network", "colour", "element"),
                       linewidth = 0.9) +
    ggtext::geom_richtext(data = ends, ggplot2::aes(label = paper_site_labels(lab, igbp)), hjust = -0.05, size = 2.4,
                          fill = NA, label.colour = NA, label.padding = grid::unit(0, "pt")) +
    ggplot2::scale_linetype_manual(values = lt, breaks = "network",
                                   labels = c(network = "profile stations pooled (median, IQR)"), name = NULL) +
    ggplot2::scale_x_log10(expand = ggplot2::expansion(mult = c(0.02, 0.2))) +
    ggplot2::labs(x = "Night median PBLH_ERA5 [m]", y = "Night CO2 storage accumulation [mmol m-2]", tag = "c") +
    theme_paper()
  # (d)
  d <- nr[nr$source == source & nr$measure == "abs" & nr$stratum == "all" & is.finite(nr$diff) &
            nr$site_id %in% meta$site_id, ]
  dn <- d[d$flux == "NEE", ]
  md <- meta[meta$site_id %in% d$site_id, ]
  ord_d <- paper_site_order(md$site_id, md$igbp, dn$diff[match(md$site_id, dn$site_id)], TRUE)
  fx <- c(NEE = "nee", FC = "fc")
  d$fl <- factor(fx[d$flux], levels = style_ids("paper_flux"))
  d$y <- paper_y(d$site_id, ord_d) + ifelse(d$flux == "NEE", 0.15, -0.15)
  fl <- style_ids("paper_flux")
  pd <- ggplot2::ggplot(d, ggplot2::aes(diff, y, colour = fl, shape = fl)) +
    ggplot2::geom_vline(xintercept = 0, colour = ref, linewidth = 0.3) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = lo90, xmax = hi90), width = 0, linewidth = 0.4, orientation = "y") +
    ggplot2::geom_point(size = 1.3, stroke = 0.6) +
    paper_station_scale(ord_d, paper_axis_labels(ord_d, meta, sfx)) +
    ggplot2::scale_colour_manual(values = style_of(fl, "colour", "paper_flux"), labels = style_of(fl, "label", "paper_flux"),
                                 name = NULL) +
    ggplot2::scale_shape_manual(values = style_of(fl, "shape", "paper_flux"), labels = style_of(fl, "label", "paper_flux"),
                                name = NULL) +
    ggplot2::labs(x = "Above minus within the surface layer [µmol m-2 s-1]\n(u*-accepted night half-hours, 90 % interval)",
                  y = NULL, tag = "d") +
    theme_paper(markdown_y = TRUE)
  cls <- unique(c(meta$igbp[meta$site_id %in% c(ord_a, ord_b, ord_d)]))
  top <- patchwork::wrap_plots(pa, pb, ncol = 2)
  bottom <- patchwork::wrap_plots(pc, pd, ncol = 2)
  with_igbp_legend(patchwork::wrap_plots(top, bottom, ncol = 1, heights = c(1.15, 1)), cls)
}
