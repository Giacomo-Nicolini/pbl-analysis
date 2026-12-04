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
#' @param as_secondary Stations drawn as secondary although their row is not `secondary` (spec 20 amendment 1: DE-Tha,
#'   SkyVUE built-in MLH set to `inventory` but kept as a secondary source of spec 14) [character].
#' @return Named character (names = `ids`): `meas_aerosol`, `meas_turbulence`, `meas_secondary` or `NA`.
paper_meas_class <- function(ms, ids, as_secondary = character()) {
  vapply(ids, function(s) {
    x <- ms[ms$icos_site == s, ]
    u <- x[x$status %in% "used", ]
    if (nrow(u)) return(paste0("meas_", u$method_class[1]))
    if (any(x$status %in% "secondary") || s %in% as_secondary) return("meas_secondary")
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
  # amendment 1: by the median of the "all" case only, highest on top
  o <- d[d$source == "pblhmod_default" & d$regime == "all", ]
  ord <- paper_value_order(meta$site_id, o$median[match(meta$site_id, o$site_id)])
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

#' F3 bar geometry: one p10-p90 range bar per station x stratum, day above night, and the median tick
#'
#' @param d Rows of `09_network_fp_target_area.csv` with `y` (station position) and `daynight` (`day`, `night`).
#' @param threshold Exception threshold [pp]; @param min_n [-]; @param offset,half Bar centre offset from the station
#'   position and half bar height [y units]; @param tick Half height of the median tick [y units].
#' @return `d` with `ymid`, `ymin`, `ymax` (bar), `tmin`, `tmax` (median tick), `ex` (exception cell, spec-15 rule),
#'   `star_x` [pp, the bar end beyond the threshold: p10 if |p10| > threshold, else p90], `star_hjust`.
paper_ta_bars <- function(d, threshold = 5, min_n = 50, offset = 0.19, half = 0.15, tick = 0.19) {
  d$ymid <- d$y + ifelse(d$daynight == "day", offset, -offset)
  d$ymin <- d$ymid - half
  d$ymax <- d$ymid + half
  d$tmin <- d$ymid - tick
  d$tmax <- d$ymid + tick
  lo <- is.finite(d$p10_pp) & abs(d$p10_pp) > threshold
  d$ex <- d$scope == "site" & d$n >= min_n & (lo | (is.finite(d$p90_pp) & abs(d$p90_pp) > threshold))
  d$star_x <- ifelse(lo, d$p10_pp, d$p90_pp)
  d$star_hjust <- ifelse(lo, 1.4, -0.4)
  d
}

#' F3: TA difference ERA5 - PBLHmod-clim per station, day and night as range bars, three zm/L classes
#'
#' Spec 20 amendment 2: per station and stratum a horizontal p10-p90 range bar (rectangle, no end caps) with a short
#' vertical tick at the median; day above night, day in a light tint of the main-pair colour, night in the main-pair
#' colour ([pblh_sources_style] group `paper_ta_bar`); network (pooled) rows at the bottom; "*" at the bar end beyond
#' the threshold for an exception (spec-15 rule on that stratum: |p10| or |p90| > `threshold` with n >= `min_n`).
#'
#' @param ta `09_network_fp_target_area.csv`; @param meta Station metadata.
#' @param pair,set,subset Rows shown; @param threshold Exception threshold [pp] (dashed lines); @param min_n [-].
#' @return patchwork.
plot_paper_ta_daynight <- function(ta, meta, pair = "era5_vs_pblhmod_clim", set = "etc", subset = "valid_qc_used",
                                   threshold = 5, min_n = 50) {
  regs <- c("unstable", "neutral", "stable")
  d <- ta[ta$scope %in% c("site", "network_pooled") & ta$pair == pair & ta$set == set & ta$subset == subset &
            ta$daynight %in% c("day", "night") & ta$regime %in% regs, ]
  d$site_id[d$scope == "network_pooled"] <- "network"
  d <- d[d$site_id %in% c(meta$site_id, "network"), ]
  a <- ta[ta$scope == "site" & ta$pair == pair & ta$set == set & ta$subset == subset & ta$regime == "all" &
            ta$daynight == "all", ]
  ord <- c(paper_site_order(meta$site_id, meta$igbp, a$median_pp[match(meta$site_id, a$site_id)]), "network")
  d$regime <- factor(d$regime, levels = regs)
  d$y <- paper_y(d$site_id, ord)
  d <- paper_ta_bars(d[is.finite(d$p10_pp) & is.finite(d$p90_pp), ], threshold, min_n)
  dn <- c("day", "night")
  d$daynight <- factor(d$daynight, levels = dn)
  ref <- style_of("paper_ref", "colour", "element")
  p <- ggplot2::ggplot(d) +
    ggplot2::geom_vline(xintercept = 0, colour = ref, linewidth = 0.3, linetype = "solid") +
    ggplot2::geom_vline(xintercept = c(-threshold, threshold), colour = ref, linewidth = 0.3, linetype = "dashed") +
    ggplot2::geom_rect(ggplot2::aes(xmin = p10_pp, xmax = p90_pp, ymin = ymin, ymax = ymax, fill = daynight),
                       colour = NA) +
    ggplot2::geom_segment(ggplot2::aes(x = median_pp, xend = median_pp, y = tmin, yend = tmax),
                          colour = style_of("paper_median_tick", "colour", "element"), linewidth = 0.45,
                          na.rm = TRUE) +
    ggplot2::geom_text(data = d[d$ex, ], ggplot2::aes(x = star_x, y = ymid, label = "*", hjust = star_hjust),
                       vjust = 0.75, size = 2.8, na.rm = TRUE) +
    ggplot2::facet_wrap(~regime, nrow = 1, labeller = ggplot2::as_labeller(paper_letters(regs))) +
    paper_station_scale(ord, paper_axis_labels(ord, meta)) +
    ggplot2::scale_fill_manual(values = style_of(dn, "colour", "paper_ta_bar"),
                               labels = style_of(dn, "label", "paper_ta_bar"), breaks = dn, name = NULL) +
    ggplot2::labs(x = paste0("TA difference ", paper_pair_label(pair), " [pp]"), y = NULL) +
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
#' @param zero_pp References below this value are not drawn (they sit on the frame of the sqrt axis) and are named in
#'   the legend as "0.00 pp" with their panels [pp].
#' @return ggplot.
plot_paper_mc_ranking <- function(s, ref, rsl_off = c("hc", "z0f"), zero_pp = 0.005) {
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
  # amendment 1: a reference at 0.00 pp (sqrt axis: on the frame) is stated in the legend instead of drawn
  zero <- ref$median < zero_pp
  zl <- vapply(pr, function(p) {
    z <- ref$panel[ref$item == p & zero]
    if (!length(z)) return("")
    paste0(" (0.00 pp: ", paste(sub("^[a-z]   ", "", strips[sort(unique(as.character(z)))]), collapse = ", "), ")")
  }, character(1))
  ref <- ref[!zero, ]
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
                                 limits = c(ids, pr), labels = paste0("PBLH source: |", paper_pair_label(pr), "|", zl),
                                 name = NULL) +
    ggplot2::scale_y_discrete(labels = labs) +
    ggplot2::scale_x_continuous(trans = "sqrt", expand = ggplot2::expansion(mult = c(0.03, 0.05))) +
    ggplot2::labs(x = "1σ effect on the target-area fraction [pp] (sites: grey; network: median and IQR over sites)",
                  y = NULL) +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(linewidth = 0.9), ncol = 1)) +
    theme_paper() +
    ggplot2::theme(legend.key.width = ggplot2::unit(1.6, "lines"), aspect.ratio = 1)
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
# zero_line: thin solid line at 0 (spec 20 amendment 2, main figure F5; FS10_1 keeps its layout until the supplement
# amendment)
paper_night_scatter <- function(t, xvar, xlab, sizevar, size_name, threshold = 5, letters_from = 1L, log_x = TRUE,
                                pair = "era5_vs_pblhmod_clim", zero_line = FALSE) {
  t <- t[is.finite(t[[xvar]]) & is.finite(t$y), ]
  cls <- style_ids("igbp", unique(t$igbp))
  t$sym <- factor(ifelse(t$open, "n < 50", "n ≥ 50"), levels = c("n ≥ 50", "n < 50"))
  pl <- c("neutral", "stable")
  p <- ggplot2::ggplot(t, ggplot2::aes(.data[[xvar]], y))
  if (zero_line) {
    p <- p + ggplot2::geom_hline(yintercept = 0, colour = style_of("paper_ref", "colour", "element"), linewidth = 0.3)
  }
  p <- p +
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
paper_row_fit <- function(nr, sites = c("CH-Dav", "IT-Ren", "BE-Bra")) {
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

#' F5 (c) bins: binned night TA difference and the distribution of zm / PBLH_ERA5 per station
#'
#' Bins of equal width in log10(zm / PBLH_ERA5), common to all stations (edges on multiples of `width`).
#'
#' @param rows `rows` of [paper_row_fit()] (`site_id`, `x` [-, zm / PBLH_ERA5], `y` [pp]).
#' @param width Bin width [decades of x]; @param min_n Smallest rows of a bin for its median and band [-].
#' @return Tibble per station x bin with at least one row: `site_id`, `bin` [integer], `x_lo`, `x_hi`, `x_mid` [-,
#'   geometric centre], `n`, `share` [-, n / station rows], `median`, `p10`, `p90` [pp; NA where n < `min_n`], `keep`
#'   (n >= `min_n`).
paper_f5c_bins <- function(rows, width = 0.1, min_n = 20L) {
  r <- rows[is.finite(rows$x) & rows$x > 0 & is.finite(rows$y), ]
  if (!nrow(r)) return(dplyr::tibble())
  lx <- log10(r$x)
  r$bin <- as.integer(floor(lx / width + 1e-9))
  q <- function(v, p) stats::quantile(v, p, names = FALSE, type = 7)
  out <- dplyr::summarise(dplyr::group_by(r, site_id, bin), n = dplyr::n(), median = stats::median(y),
                          p10 = q(y, 0.1), p90 = q(y, 0.9), .groups = "drop")
  tot <- table(r$site_id)
  out$share <- out$n / as.numeric(tot[out$site_id])
  out$x_lo <- 10^(out$bin * width)
  out$x_hi <- 10^((out$bin + 1) * width)
  out$x_mid <- 10^((out$bin + 0.5) * width)
  out$keep <- out$n >= min_n
  out$median[!out$keep] <- NA_real_
  out$p10[!out$keep] <- NA_real_
  out$p90[!out$keep] <- NA_real_
  out[c("site_id", "bin", "x_lo", "x_hi", "x_mid", "n", "share", "median", "p10", "p90", "keep")]
}

#' F5 (c) per-station summary (exposure to large zm / PBLH_ERA5; for the legend and the text)
#'
#' @param rf [paper_row_fit()]; @param threshold zm / PBLH_ERA5 threshold [-].
#' @return Tibble: `site_id`, `n`, `zmh_median`, `zmh_p90` [-], `share_gt` [-, rows with x > `threshold`], `slope`
#'   [pp per unit zm / PBLH_ERA5, linear fit on the rows], `r2` [-].
paper_f5c_summary <- function(rf, threshold = 0.1) {
  r <- rf$rows
  s <- dplyr::summarise(dplyr::group_by(r, site_id), n = dplyr::n(), zmh_median = stats::median(x),
                        zmh_p90 = stats::quantile(x, 0.9, names = FALSE), share_gt = mean(x > threshold),
                        .groups = "drop")
  s$slope <- rf$fit$slope[match(s$site_id, rf$fit$site_id)]
  s$r2 <- rf$fit$r2[match(s$site_id, rf$fit$site_id)]
  s
}

#' F5 (c): night TA difference against zm / PBLH_ERA5 (binned) and the stations' exposure to large zm / PBLH_ERA5
#'
#' Spec 20 amendment 2: main part = per station the binned median with a p10-p90 band (bins of [paper_f5c_bins()],
#' n >= `min_n`), no individual points; strip above = per station the share of the night rows per bin (all bins), same
#' x axis (log). Exceptions in two warm colours, the other station in dark grey ([pblh_sources_style] group
#' `paper_f5c`); legend: station, n and share of rows with zm / PBLH_ERA5 > 0.1. 0 line and the -`threshold` pp line.
#'
#' @param rf [paper_row_fit()]; @param exceptions Stations with a spec-15 exception, in colour order; @param letter
#'   Panel letter; @param width,min_n Binning ([paper_f5c_bins()]); @param threshold Exception threshold [pp].
#' @return List of two ggplots: `strip`, `main`.
paper_f5c_parts <- function(rf, exceptions = c("CH-Dav", "IT-Ren"), letter = "c", width = 0.1, min_n = 20L,
                            threshold = 5) {
  bins <- paper_f5c_bins(rf$rows, width, min_n)
  sm <- paper_f5c_summary(rf)
  sites <- rf$fit$site_id
  ex <- intersect(exceptions, sites)
  kind <- stats::setNames(rep("no_exception", length(sites)), sites)
  kind[ex] <- c("exception_1", "exception_2")[seq_along(ex)]
  col <- stats::setNames(style_of(kind, "colour", "paper_f5c"), sites)
  lt <- stats::setNames(style_of(kind, "linetype", "paper_f5c"), sites)
  k <- match(sites, sm$site_id)
  lab <- stats::setNames(sprintf("%s (%s): n = %d, %.0f %% of the rows with zm / PBLH_ERA5 > 0.1", sites,
                                 style_of(kind, "label", "paper_f5c"), sm$n[k], 100 * sm$share_gt[k]), sites)
  bins$site_id <- factor(bins$site_id, levels = sites)
  xr <- range(c(bins$x_lo, bins$x_hi))
  xs <- ggplot2::scale_x_log10(limits = xr, expand = ggplot2::expansion(mult = 0.02))
  sc <- list(ggplot2::scale_colour_manual(values = col, labels = lab, breaks = sites, name = NULL),
             ggplot2::scale_fill_manual(values = col, labels = lab, breaks = sites, name = NULL),
             ggplot2::scale_linetype_manual(values = lt, labels = lab, breaks = sites, name = NULL))
  ref <- style_of("paper_ref", "colour", "element")
  bins$panel <- paste0(letter, "   night half-hours")
  strip <- ggplot2::ggplot(bins, ggplot2::aes(x_mid, 100 * share, colour = site_id, linetype = site_id)) +
    ggplot2::geom_line(linewidth = 0.6) +
    ggplot2::facet_wrap(~panel) +
    xs + sc[c(1, 3)] +
    ggplot2::scale_y_continuous(breaks = function(l) pretty(l, 2)) +
    ggplot2::labs(x = NULL, y = "rows per\nbin [%]") +
    theme_paper() +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank(),
                   plot.margin = ggplot2::margin(2, 5.5, 0, 5.5))
  kb <- bins[bins$keep, ]
  main <- ggplot2::ggplot(kb, ggplot2::aes(x_mid, median, colour = site_id, fill = site_id, linetype = site_id)) +
    ggplot2::geom_hline(yintercept = 0, colour = ref, linewidth = 0.3) +
    ggplot2::geom_hline(yintercept = -threshold, colour = ref, linewidth = 0.3, linetype = "dashed") +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = p10, ymax = p90), alpha = 0.15, colour = NA, show.legend = FALSE) +
    ggplot2::geom_line(linewidth = 0.8) +
    xs + sc +
    ggplot2::labs(x = "zm / PBLH_ERA5 [-]",
                  y = paste0("TA difference\n", paper_pair_label(rf$pair), " [pp]\n(bin median, p10-p90)")) +
    ggplot2::guides(colour = ggplot2::guide_legend(ncol = 1, override.aes = list(linewidth = 0.7)),
                    linetype = ggplot2::guide_legend(ncol = 1), fill = "none") +
    theme_paper() +
    ggplot2::theme(legend.key.width = ggplot2::unit(2, "lines"), plot.margin = ggplot2::margin(0, 5.5, 5.5, 5.5))
  list(strip = strip, main = main)
}

#' F5: night drivers of the footprint difference (a, b) across the network, (c) row level at three stations
#'
#' Top row square panels with a 0 line; the bottom part (c) is as wide as the two above (not square): strip of the
#' zm / PBLH_ERA5 distribution over the binned TA difference ([paper_f5c_parts()]).
#'
#' @param t [paper_night_drivers_table()]; @param rf [paper_row_fit()]; @param meta Station metadata.
#' @param exceptions Stations with a spec-15 exception among those of `rf` (colour order).
#' @return patchwork.
plot_paper_night_drivers <- function(t, rf, meta, exceptions = c("CH-Dav", "IT-Ren")) {
  # legends under each part, so that a + b and c have the same width (spec 20 amendment 2); one legend for c (strip
  # and main part share the station scales)
  a <- paper_night_scatter(t, "x", "night p90 of zm / PBLH_ERA5 [-] (neutral and stable rows)", "ec_height_m",
                           "EC height [m]", zero_line = TRUE) +
    ggplot2::theme(aspect.ratio = 1, legend.position = "bottom", legend.box = "horizontal")
  cp <- paper_f5c_parts(rf, exceptions)
  strip <- cp$strip + ggplot2::guides(colour = "none", linetype = "none")
  bottom <- patchwork::wrap_plots(strip, cp$main, ncol = 1, heights = c(0.25, 1)) &
    ggplot2::theme(legend.position = "bottom")
  patchwork::wrap_plots(a, bottom, ncol = 1, heights = c(1, 1))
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
  # amendment 1: one plot (and one legend column) per panel, collected side by side under the panels
  grp <- list(stab = list(ids = c("zl_unstable", "zl_neutral", "zl_stable"), g = "fp_share"),
              dn = list(ids = c("day", "night"), g = "fp_share"),
              filt = list(ids = style_ids("fp_share_paper"), g = "fp_share_paper"))
  lab_x <- paste0("Share of the 10 % half-hours with the largest |TA difference ", paper_pair_label(pair), "| [%]")
  ps <- lapply(seq_along(pn), function(i) {
    k <- pn[i]
    z <- long[long$panel == k, ]
    cats <- grp[[k]]$ids
    z$cat <- factor(z$cat, levels = rev(cats))
    z$strip <- paper_letters(k, pl[[k]], start = i)
    g <- ggplot2::ggplot(z, ggplot2::aes(100 * share, y, fill = cat)) +
      ggplot2::geom_col(width = 0.75, orientation = "y") +
      ggplot2::facet_wrap(~strip) +
      paper_station_scale(ord, paper_axis_labels(ord, meta)) +
      ggplot2::scale_fill_manual(values = style_of(cats, "colour", grp[[k]]$g), breaks = cats,
                                 labels = style_of(cats, "label", grp[[k]]$g), name = NULL) +
      ggplot2::scale_x_continuous(expand = c(0, 0)) +
      ggplot2::labs(x = if (i == 2) lab_x else NULL, y = NULL) +
      ggplot2::guides(fill = ggplot2::guide_legend(ncol = 1)) +
      theme_paper(markdown_y = TRUE)
    if (i > 1) g <- g + ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank())
    if (i < length(pn)) g <- g + ggplot2::theme(plot.margin = ggplot2::margin(2, 9, 2, 2))
    g
  })
  p <- patchwork::wrap_plots(ps, nrow = 1, guides = "collect") &
    ggplot2::theme(legend.position = "bottom", legend.justification = "left")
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

#' F7 / FS3_2: daytime evaluation against the measured PBLH, sources in a fixed order within each station
#'
#' Spec 20 amendment 1: lollipop version only (thin light-grey segment from 0 under the 95 % bars), no background
#' bands.
#'
#' @param dl [paper_decision_long()]; @param meta Station metadata; @param lollipop Thin grey segment from 0 to each
#'   median, under the 95 % intervals [logical].
#' @param square Square panel [logical]: `TRUE` for F7 (spec 20 amendment 2), `FALSE` for FS3_2 (supplement, unchanged).
#' @return patchwork.
plot_paper_decision <- function(dl, meta, lollipop = TRUE, square = FALSE) {
  cs <- style_ids("paper_gamma_case", unique(dl$case))
  m <- meta[meta$site_id %in% dl$site_id, ]
  o <- dl[dl$case == "era5_blh_center", ]
  ord <- paper_site_order(m$site_id, m$igbp, o$mlr[match(m$site_id, o$site_id)])
  off <- seq(0.3, -0.3, length.out = length(cs))
  dl$y <- paper_y(dl$site_id, ord) + off[match(dl$case, cs)]
  dl$case <- factor(dl$case, levels = cs)
  ref <- style_of("paper_ref", "colour", "element")
  p <- ggplot2::ggplot(dl, ggplot2::aes(mlr, y, colour = case, shape = case)) +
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
    theme_paper(markdown_y = TRUE)
  if (square) p <- p + ggplot2::theme(aspect.ratio = 1)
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
#' @param panel_letters Panel letters in the corners [logical]: `TRUE` for F8 (kept as is), `FALSE` for FS6_1 (spec 20
#'   amendment 1: panels titled by station carry no letter).
#' @param zero_line Thin solid line at PBLH = 0 [logical]: `TRUE` for F8 (spec 20 amendment 2), `FALSE` for FS6_1
#'   (supplement, unchanged).
#' @return ggplot.
plot_paper_growth <- function(g, sites, meta, window = c(10, 16), panel_letters = TRUE, zero_line = FALSE) {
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
  p <- ggplot2::ggplot(g, ggplot2::aes(x, median, colour = source, fill = source, group = source))
  if (zero_line) {
    p <- p + ggplot2::geom_hline(yintercept = 0, colour = style_of("paper_ref", "colour", "element"), linewidth = 0.3)
  }
  p <- p +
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
  if (panel_letters) {
    p <- p + ggplot2::geom_text(data = pan, ggplot2::aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE,
                                hjust = -0.5, vjust = 1.4, size = 2.8, fontface = "bold")
  }
  p +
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

#' F9 (b) rows: storage share of the night NEE within and above the surface layer
#'
#' @param x `18_storage_share.csv` (spec 18 amendment 1 B2: three statistics x two row sets, 90 % night-block
#'   bootstrap interval for `ratio_of_sums` and `abs_share`) or, interim, `18_storage_h.csv` (first run: median of the
#'   night ratios, no interval).
#' @param source PBLH source; @param sites Stations kept.
#' @param statistic,row_set Statistic and row set of `18_storage_share.csv` (default `abs_share` on the u*-passed rows:
#'   F9 b default of §B2, G 2026-12-04; `ratio_of_sums` for the supplement).
#' @return Tibble: `site_id`, `cls` (`within`, `above`), `value`, `lo`, `hi` [-, fraction; `lo`, `hi` NA in the
#'   interim table and for `median_ratio`], `kind` (the statistic, or `median_of_ratios` for the interim table).
paper_storage_share_rows <- function(x, source = "era5_blh_center", sites = NULL, statistic = "abs_share",
                                     row_set = "ustar_passed") {
  cls <- c(zm_h_le_0.1 = "within", zm_h_gt_0.1 = "above")
  # the amendment-1 table has row_set (the first-run 18_storage_h also has a statistic column)
  if (all(c("statistic", "row_set", "zm_h_class") %in% names(x))) {
    stopifnot(statistic %in% storage_share_statistics())
    x <- x[x$source == source & x$statistic == statistic & x$row_set == row_set & x$zm_h_class %in% names(cls) &
             x$site_id != "network", ]
    out <- dplyr::tibble(site_id = x$site_id, cls = unname(cls[x$zm_h_class]), value = x$value, lo = x$lo90,
                         hi = x$hi90, kind = statistic)
  } else {
    x <- x[x$part == "sc_share" & x$source == source & x$stratum %in% names(cls), ]
    out <- dplyr::tibble(site_id = x$site_id, cls = unname(cls[x$stratum]), value = x$value, lo = NA_real_,
                         hi = NA_real_, kind = "median_of_ratios")
  }
  if (!is.null(sites)) out <- out[out$site_id %in% sites, ]
  out[is.finite(out$value), ]
}

#' F9 (d) rows: NEE - RECO_NT and FC - RECO_NT, above minus within the surface layer
#'
#' Profile stations: NEE and FC side by side; from `18_nee_fc_same.csv` (spec 18 amendment 1 C: same rows, joint
#' bootstrap) or, interim, from `18_nee_residual.csv` (first run: each flux on its own rows). Stations without a storage
#' profile (or without a valid same-row value): NEE from `18_nee_residual.csv` (`nee_noprof`, lighter tone).
#'
#' @param nr `18_nee_residual.csv`; @param same `18_nee_fc_same.csv` or `NULL`; @param source PBLH source.
#' @param sites Stations kept.
#' @return Tibble: `site_id`, `fl` (`nee`, `fc`, `nee_noprof`), `diff`, `lo90`, `hi90` [µmol m-2 s-1], `kind`
#'   (`same_rows` or `own_rows`).
paper_flux_residual_rows <- function(nr, same = NULL, source = "era5_blh_center", sites = NULL) {
  r <- nr[nr$source == source & nr$measure == "abs" & nr$stratum == "all" & is.finite(nr$diff), ]
  if (!is.null(same)) {
    s <- same[same$source == source & same$stratum == "all" & same$flux %in% c("NEE", "FC") &
                same$site_id != "network" & is.finite(same$diff), ]
    prof <- dplyr::tibble(site_id = s$site_id, fl = tolower(s$flux), diff = s$diff, lo90 = s$lo90, hi90 = s$hi90,
                          kind = "same_rows")
    # a profile station whose same-row cells are all invalid (FI-Hyy) shows its NEE in the lighter tone
    prof_ids <- intersect(prof$site_id[prof$fl == "nee"], prof$site_id[prof$fl == "fc"])
    prof <- prof[prof$site_id %in% prof_ids, ]
  } else {
    prof_ids <- unique(r$site_id[r$flux == "FC"])
    s <- r[r$site_id %in% prof_ids & r$flux %in% c("NEE", "FC"), ]
    prof <- dplyr::tibble(site_id = s$site_id, fl = tolower(s$flux), diff = s$diff, lo90 = s$lo90, hi90 = s$hi90,
                          kind = "own_rows")
  }
  o <- r[r$flux == "NEE" & !r$site_id %in% prof_ids, ]
  out <- dplyr::bind_rows(prof, dplyr::tibble(site_id = o$site_id, fl = "nee_noprof", diff = o$diff, lo90 = o$lo90,
                                              hi90 = o$hi90, kind = "own_rows"))
  if (!is.null(sites)) out <- out[out$site_id %in% sites, ]
  out
}

#' F9 station orders: the order of panel a for every station panel (spec 20 amendment 1)
#'
#' Panel a: share of the night half-hours with zm / PBLH > 0.1 (removed plus accepted by the u* filter), highest on
#' top; panels b and d keep that order and leave out the stations without a value.
#'
#' @param a Rows of `18_ustar_cross.csv` (one source, `filter_def` threshold); @param b [paper_storage_share_rows()];
#' @param d [paper_flux_residual_rows()].
#' @return List of station codes (first = top): `a`, `b`, `d`.
paper_f9_orders <- function(a, b, d) {
  share <- (a$n_filt_above + a$n_pass_above) / a$n
  oa <- paper_value_order(a$site_id, share)
  list(a = oa, b = oa[oa %in% b$site_id], d = oa[oa %in% d$site_id])
}

#' F9: PBLH and EC flux quality at night (ERA5 PBLH)
#'
#' (a) share of the night half-hours with zm / PBLH > 0.1, split into removed by the u* filter and accepted, highest on
#' top; (b) storage share of the night NEE within vs above the surface layer (profile stations, order of a); (c) night
#' CO2 storage accumulation against the night median ERA5 PBLH: pooled binned median of the profile stations and the
#' highlighted stations; (d) NEE - RECO_NT and FC - RECO_NT, above minus within the surface layer, 90 % interval, on
#' the profile stations, and NEE at the other stations in a lighter tone (order of a). Not square: panels a, b, d are
#' station axes of up to 39 rows.
#'
#' @param uc `18_ustar_cross.csv`; @param b [paper_storage_share_rows()]; @param nights `18_storage_nights.csv`;
#' @param d [paper_flux_residual_rows()]; @param meta Station metadata.
#' @param highlight Stations drawn in (c); @param flag Stations marked "‡" (open check) [character].
#' @param source PBLH source [character]; @param min_n Smallest nights of a bin in (c) [-].
#' @return patchwork.
plot_paper_flux_quality <- function(uc, b, nights, d, meta, highlight = c("CH-Dav", "IT-Ren", "CZ-BK1"),
                                    flag = "FR-Hes", source = "era5_blh_center", min_n = 10) {
  sfx <- stats::setNames(rep(" ‡", length(flag)), flag)
  ref <- style_of("paper_ref", "colour", "element")
  a <- uc[uc$site_id %in% meta$site_id & uc$source == source & uc$filter_def == "threshold", ]
  b <- b[b$site_id %in% meta$site_id, ]
  d <- d[d$site_id %in% meta$site_id, ]
  ord <- paper_f9_orders(a, b, d)
  # (a)
  la <- dplyr::bind_rows(dplyr::tibble(site_id = a$site_id, cat = "ustar_removed", share = a$n_filt_above / a$n),
                         dplyr::tibble(site_id = a$site_id, cat = "ustar_accepted", share = a$n_pass_above / a$n))
  la$y <- paper_y(la$site_id, ord$a)
  cu <- style_ids("paper_ustar")
  la$cat <- factor(la$cat, levels = rev(cu))
  pa <- ggplot2::ggplot(la, ggplot2::aes(100 * share, y, fill = cat)) +
    ggplot2::geom_col(width = 0.75, orientation = "y") +
    paper_station_scale(ord$a, paper_axis_labels(ord$a, meta, sfx)) +
    ggplot2::scale_fill_manual(values = style_of(cu, "colour", "paper_ustar"), breaks = cu,
                               labels = style_of(cu, "label", "paper_ustar"), name = NULL) +
    ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.03))) +
    ggplot2::labs(x = "Night half-hours with zm / PBLH > 0.1 [%]", y = NULL, tag = "a") +
    ggplot2::guides(fill = ggplot2::guide_legend(nrow = 2)) +
    theme_paper(markdown_y = TRUE)
  # (b)
  bw <- stats::reshape(as.data.frame(b[c("site_id", "cls", "value")]), idvar = "site_id", timevar = "cls",
                       direction = "wide")
  b$y <- paper_y(b$site_id, ord$b) + ifelse(b$cls == "above", 0.15, -0.15)
  b$cls <- factor(b$cls, levels = c("within", "above"))
  kb <- if (nrow(b)) unique(b$kind) else "median_of_ratios"
  xb <- if (length(kb) != 1) {
    "Storage share at night [%]"
  } else {
    switch(kb,
           abs_share = "Σ |SC| / (Σ |FC| + Σ |SC|) at night [%]\n(u*-accepted rows, 90 % interval)",
           ratio_of_sums = "Σ SC / Σ NEE at night [%] (u*-accepted rows, 90 % interval)",
           "Median SC / NEE at night [%]")
  }
  # spec 20 amendment 2: lollipop as F7 (thin light-grey segment from 0), the 90 % interval as a thin bar over it
  pb <- ggplot2::ggplot(b, ggplot2::aes(100 * value, y)) +
    ggplot2::geom_vline(xintercept = 0, colour = ref, linewidth = 0.3) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = 100 * value, yend = y),
                          colour = style_of("paper_stem", "colour", "element"), linewidth = 0.3, na.rm = TRUE) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = 100 * lo, xmax = 100 * hi), width = 0, linewidth = 0.4,
                           colour = paper_src(source), orientation = "y", na.rm = TRUE) +
    ggplot2::geom_point(ggplot2::aes(shape = cls), size = 1.4, stroke = 0.6, colour = paper_src(source),
                        fill = style_of("paper_sea", "colour", "element")) +
    paper_station_scale(ord$b, paper_axis_labels(ord$b, meta, sfx)) +
    ggplot2::scale_shape_manual(values = c(within = 1, above = 16), name = NULL,
                                labels = c(within = "within the surface layer (zm / PBLH ≤ 0.1)",
                                           above = "above the surface layer (zm / PBLH > 0.1)")) +
    ggplot2::labs(x = xb, y = NULL, tag = "b") +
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
  fl <- style_ids("paper_flux")
  off <- c(nee = 0.15, fc = -0.15, nee_noprof = 0)
  d$y <- paper_y(d$site_id, ord$d) + unname(off[d$fl])
  fl <- intersect(fl, unique(d$fl))
  d$fl <- factor(d$fl, levels = fl)
  prof <- d$fl %in% c("nee", "fc")
  xd <- if (any(prof) && all(d$kind[prof] == "same_rows")) {
    "Above minus within the surface layer [µmol m-2 s-1]\n(u*-accepted night half-hours, same rows, 90 % interval)"
  } else {
    "Above minus within the surface layer [µmol m-2 s-1]\n(u*-accepted night half-hours, 90 % interval)"
  }
  pd <- ggplot2::ggplot(d, ggplot2::aes(diff, y, colour = fl, shape = fl)) +
    ggplot2::geom_vline(xintercept = 0, colour = ref, linewidth = 0.3) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = lo90, xmax = hi90), width = 0, linewidth = 0.4, orientation = "y",
                           na.rm = TRUE) +
    ggplot2::geom_point(size = 1.3, stroke = 0.6) +
    paper_station_scale(ord$d, paper_axis_labels(ord$d, meta, sfx)) +
    ggplot2::scale_colour_manual(values = style_of(fl, "colour", "paper_flux"), breaks = fl,
                                 labels = style_of(fl, "label", "paper_flux"), name = NULL) +
    ggplot2::scale_shape_manual(values = style_of(fl, "shape", "paper_flux"), breaks = fl,
                                labels = style_of(fl, "label", "paper_flux"), name = NULL) +
    ggplot2::labs(x = xd, y = NULL, tag = "d") +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2), shape = ggplot2::guide_legend(nrow = 2)) +
    theme_paper(markdown_y = TRUE)
  cls <- unique(c(meta$igbp[meta$site_id %in% c(ord$a, ord$b, ord$d)]))
  top <- patchwork::wrap_plots(pa, pb, ncol = 2)
  bottom <- patchwork::wrap_plots(pc, pd, ncol = 2)
  with_igbp_legend(patchwork::wrap_plots(top, bottom, ncol = 1, heights = c(1.15, 1)), cls)
}
