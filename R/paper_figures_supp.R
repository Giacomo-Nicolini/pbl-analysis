# Spec 20: supplementary paper figures v1 (FS3_1 ... FS11_5) and Table S4.1. Same rules as the main figures
# (R/paper_figures.R): no title, subtitle or caption; panel letters; station ids coloured by IGBP; "PBLH", never "h".

# Station strip labels (markdown) of a facet over stations
paper_strip_labeller <- function(ids, meta, suffix = "") {
  ggplot2::as_labeller(paper_site_labels(ids, meta$igbp[match(ids, meta$site_id)], suffix))
}
paper_strip_markdown <- function() ggplot2::theme(strip.text = ggtext::element_markdown(size = 7.5, hjust = 0))
# Panel letter in the corner of each facet panel (geom_text; facets over stations)
paper_panel_letters <- function(levels, var) {
  d <- dplyr::tibble(v = factor(levels, levels = levels), lab = letters[seq_along(levels)])
  names(d)[1] <- var
  ggplot2::geom_text(data = d, ggplot2::aes(x = -Inf, y = Inf, label = lab), inherit.aes = FALSE, hjust = -0.5,
                     vjust = 1.4, size = 2.8, fontface = "bold")
}

# --- FS3_1 ---------------------------------------------------------------------------------------------------------

#' FS3_1: ERA5 morning γ per station (median and IQR), network median with its 95 % site-bootstrap interval, γ = 0.01
#'
#' @param st `09s_gamma_site.csv`; @param net `09s_gamma_network.csv`; @param meta Station metadata.
#' @return patchwork.
plot_paper_gamma_site <- function(st, net, meta) {
  st <- st[is.finite(st$gamma_site) & st$site_id %in% meta$site_id, ]
  m <- meta[meta$site_id %in% st$site_id, ]
  ord <- paper_site_order(m$site_id, m$igbp, st$gamma_site[match(m$site_id, st$site_id)])
  st$y <- paper_y(st$site_id, ord)
  cs <- c("gamma_med", "default")
  ln <- dplyr::tibble(x = c(net$gamma_med, 0.01), case = factor(cs, levels = cs))
  lab <- c(gamma_med = "network median γ = 0.0046 K m-1 (95 % site bootstrap)", default = "γ = 0.01 K m-1 (literature)")
  p <- ggplot2::ggplot(st, ggplot2::aes(gamma_site, y)) +
    ggplot2::annotate("rect", xmin = net$gamma_med_lo95, xmax = net$gamma_med_hi95, ymin = -Inf, ymax = Inf,
                      fill = style_of("gamma_med", "colour", "paper_gamma_case"), alpha = 0.15) +
    ggplot2::geom_vline(data = ln, ggplot2::aes(xintercept = x, colour = case), linewidth = 0.5) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = p25, xmax = p75), width = 0, linewidth = 0.4, orientation = "y",
                           colour = style_of("paper_ref", "colour", "element")) +
    ggplot2::geom_point(size = 1.3, colour = style_of("paper_network", "colour", "element")) +
    paper_station_scale(ord, paper_axis_labels(ord, meta)) +
    ggplot2::scale_colour_manual(values = style_of(cs, "colour", "paper_gamma_case"), labels = lab[cs], name = NULL) +
    ggplot2::labs(x = "Daily morning γ [K m-1] (ERA5, 500-3500 m above the station): median and IQR", y = NULL) +
    ggplot2::guides(colour = ggplot2::guide_legend(nrow = 2)) +
    theme_paper(markdown_y = TRUE)
  with_igbp_legend(p, m$igbp)
}

# --- FS4_1, FS4_2 ---------------------------------------------------------------------------------------------------

#' FS4_1 / FS4_2: footprint differences of the three pairs per station, regime x day / night (separate strata)
#'
#' @param x `09_network_fp_target_area.csv` or `09_network_fp_fetch.csv`; @param lo,mid,hi Columns (p10, median, p90).
#' @param meta Station metadata; @param xlab Axis label; @param set,subset Rows; @param suffix Marks per station.
#' @param threshold Dashed lines at +- this value (`NULL`: none).
#' @return patchwork.
plot_paper_pairs_strata <- function(x, lo, mid, hi, meta, xlab, set = "etc", subset = "valid_qc_used", suffix = NULL,
                                    threshold = NULL) {
  pr <- style_ids("paper_pair")
  d <- x[x$scope %in% c("site", "network_pooled") & x$set == set & x$subset == subset & x$pair %in% pr &
           x$regime %in% c("unstable", "neutral", "stable") & x$daynight %in% c("day", "night"), ]
  d$site_id[d$scope == "network_pooled"] <- "network"
  d <- d[d$site_id %in% c(meta$site_id, "network"), ]
  a <- x[x$scope == "site" & x$set == set & x$subset == subset & x$pair == pr[1] & x$regime == "all" &
           x$daynight == "all", ]
  ord <- c(paper_site_order(meta$site_id, meta$igbp, a[[mid]][match(meta$site_id, a$site_id)]), "network")
  off <- c(0.25, 0, -0.25)
  d$y <- paper_y(d$site_id, ord) + off[match(d$pair, pr)]
  d$pair <- factor(d$pair, levels = pr)
  key <- paste(rep(c("unstable", "neutral", "stable"), 2), rep(c("day", "night"), each = 3))
  d$panel <- factor(paste(d$regime, d$daynight), levels = key)
  ref <- style_of("paper_ref", "colour", "element")
  p <- ggplot2::ggplot(d, ggplot2::aes(.data[[mid]], y, colour = pair)) +
    ggplot2::geom_vline(xintercept = 0, colour = ref, linewidth = 0.3)
  if (!is.null(threshold)) {
    p <- p + ggplot2::geom_vline(xintercept = c(-threshold, threshold), colour = ref, linewidth = 0.3,
                                 linetype = "dashed")
  }
  p <- p +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = .data[[lo]], xmax = .data[[hi]]), width = 0, linewidth = 0.3,
                           orientation = "y") +
    ggplot2::geom_point(size = 0.7) +
    ggplot2::facet_wrap(~panel, nrow = 1, labeller = ggplot2::as_labeller(paper_letters(key))) +
    paper_station_scale(ord, paper_axis_labels(ord, meta, suffix)) +
    ggplot2::scale_colour_manual(values = pair_colours()[pr], labels = paper_pair_label(pr), name = NULL) +
    ggplot2::labs(x = xlab, y = NULL) +
    ggplot2::guides(colour = ggplot2::guide_legend(override.aes = list(size = 1.6))) +
    theme_paper(markdown_y = TRUE) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(size = 6))
  with_igbp_legend(p, meta$igbp)
}

# --- FS4_3 ---------------------------------------------------------------------------------------------------------

#' FS4_3: ICOS footprint criteria per station and PBLH case, cases dodged (fixed offsets, small open / filled circles)
#'
#' @param ic `09_network_fp_icos_criteria.csv`; @param meta Station metadata; @param set,subset Rows.
#' @return patchwork.
plot_paper_icos_criteria <- function(ic, meta, set = "etc", subset = "valid_qc_used") {
  map <- c(era5 = "era5_blh_center", pblhmod_clim = "pblhmod_clim", pblhmod = "pblhmod_default")
  ic <- ic[ic$set == set & ic$subset == subset & ic$case %in% names(map) & ic$site_id %in% meta$site_id, ]
  ic$source <- map[ic$case]
  pn <- c("ta90_all", "ta90_stable", "lab70")
  pl <- c(ta90_all = "TA ≥ 90 %, all rows", ta90_stable = "TA ≥ 90 %, stable rows",
          lab70 = "TA ≥ 70 %, good data (ICOS labelling)")
  long <- dplyr::bind_rows(
    dplyr::tibble(site_id = ic$site_id, source = ic$source, panel = "ta90_all", share = ic$share_ta90),
    dplyr::tibble(site_id = ic$site_id, source = ic$source, panel = "ta90_stable", share = ic$share_ta90_stable),
    dplyr::tibble(site_id = ic$site_id, source = ic$source, panel = "lab70", share = ic$icos_lab_share))
  o <- ic[ic$case == "pblhmod_clim", ]
  ord <- paper_site_order(meta$site_id, meta$igbp, o$icos_lab_share[match(meta$site_id, o$site_id)], TRUE)
  src <- unname(map)
  off <- c(0.27, 0, -0.27)
  long$y <- paper_y(long$site_id, ord) + off[match(long$source, src)]
  long$source <- factor(long$source, levels = src)
  long$panel <- factor(long$panel, levels = pn)
  ln <- dplyr::tibble(panel = factor(pn, levels = pn), x = c(50, 50, 70))
  n <- length(ord)
  zb <- dplyr::tibble(ymin = seq_len(n) - 0.5, ymax = seq_len(n) + 0.5)[seq(1, n, by = 2), ]
  p <- ggplot2::ggplot(long, ggplot2::aes(100 * share, y, colour = source, shape = source)) +
    ggplot2::geom_rect(data = zb, ggplot2::aes(xmin = -Inf, xmax = Inf, ymin = ymin, ymax = ymax),
                       fill = style_of("paper_zebra", "colour", "element"), inherit.aes = FALSE) +
    ggplot2::geom_vline(data = ln, ggplot2::aes(xintercept = x), colour = style_of("paper_ref", "colour", "element"),
                        linetype = "dashed", linewidth = 0.3) +
    ggplot2::geom_point(size = 1.3, stroke = 0.55, na.rm = TRUE) +
    ggplot2::facet_wrap(~panel, nrow = 1, labeller = ggplot2::as_labeller(paper_letters(pn, pl[pn]))) +
    paper_station_scale(ord, paper_axis_labels(ord, meta)) +
    ggplot2::scale_colour_manual(values = paper_src(src), labels = paper_src(src, "label"), name = NULL) +
    ggplot2::scale_shape_manual(values = paper_src(src, "shape"), labels = paper_src(src, "label"), name = NULL) +
    ggplot2::scale_x_continuous(limits = c(0, 100)) +
    ggplot2::labs(x = "Share of the half-hours [%]", y = NULL) +
    theme_paper(markdown_y = TRUE) +
    ggplot2::theme(panel.grid.major.y = ggplot2::element_blank())
  with_igbp_legend(p, meta$igbp)
}

# --- FS4_4, FS4_5 --------------------------------------------------------------------------------------------------

#' FS4_4: joint 1σ width of the target-area fraction against |ERA5 - PBLHmod-clim| per Monte Carlo row
#'
#' @param rows Bound `20_mc_rows_<site>.csv`; @param h_option h option of the width; @param floor_pp Floor of the log
#'   axes [pp].
#' @return ggplot.
plot_paper_mc_width <- function(rows, h_option = "h_pct30", floor_pp = 0.001) {
  pair <- "era5_vs_pblhmod_clim"
  d <- dplyr::tibble(stratum = rows$stratum, width = pmax(rows[[paste0("width_ta_pp__", h_option)]], floor_pp),
                     src = pmax(abs(rows[[paste0("src_ta_pp__", pair)]]), floor_pp))
  d <- mc_strata_facets(d[is.finite(d$width) & is.finite(d$src), ])
  key <- paste(rep(c("unstable", "neutral", "stable"), 2), rep(c("day", "night"), each = 3))
  d$panel <- factor(paste(d$regime, d$daynight), levels = key)
  ggplot2::ggplot(d, ggplot2::aes(width, src)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = style_of("paper_ref", "colour", "element"),
                         linetype = "dashed") +
    ggplot2::geom_point(size = 0.6, alpha = 0.5, colour = pair_colours()[[pair]]) +
    ggplot2::scale_x_log10() + ggplot2::scale_y_log10() +
    ggplot2::facet_wrap(~panel, nrow = 2, labeller = ggplot2::as_labeller(paper_letters(key))) +
    ggplot2::labs(x = "Joint 1σ width of the target-area fraction [pp] (PBLH ± 30 %)",
                  y = paste0("|TA difference ", paper_pair_label(pair), "| [pp]")) +
    theme_paper() + ggplot2::theme(aspect.ratio = 1)
}

#' FS4_5: share of perturbed Monte Carlo runs invalid under the etc set, per station and input
#'
#' @param fs [mc_flip_shares()]; @param meta Station metadata.
#' @return patchwork.
plot_paper_validity_flips <- function(fs, meta) {
  ids <- style_ids("mc_input", unique(fs$input))
  lab <- stats::setNames(style_of(ids, "label", "mc_input"), ids)
  lab["h"] <- "PBLH (PBLHmod ± 30 %)"
  fs$input <- factor(fs$input, levels = rev(ids))
  m <- meta[meta$site_id %in% fs$site_id, ]
  sites <- paper_site_order(m$site_id, m$igbp)
  fs$site <- factor(fs$site_id, levels = sites)
  pc <- function(p) ifelse(p < 5e-4, "< 0.1", ifelse(p < 0.01, sprintf("%.1f", 100 * p), sprintf("%.0f", 100 * p)))
  fs$txt <- ifelse(fs$share_invalid > 0, paste0(pc(fs$share_invalid), " %",
                                               ifelse(fs$share_rsl > 0, paste0(" (rsl ", pc(fs$share_rsl), " %)"), "")),
                   "")
  sl <- paper_site_labels(sites, m$igbp[match(sites, m$site_id)]) # no letters on station panels (amendment 1)
  p <- ggplot2::ggplot(fs, ggplot2::aes(100 * share_invalid, input)) +
    ggplot2::geom_col(ggplot2::aes(fill = input), width = 0.7) +
    ggplot2::geom_text(ggplot2::aes(label = txt), hjust = -0.05, size = 2.3) +
    ggplot2::facet_wrap(~site, ncol = 3, labeller = ggplot2::as_labeller(stats::setNames(sl, sites))) +
    ggplot2::scale_fill_manual(values = style_of(ids, "colour", "mc_input"), guide = "none") +
    ggplot2::scale_y_discrete(labels = lab) +
    ggplot2::scale_x_continuous(limits = c(0, 100), breaks = seq(0, 100, 25),
                                expand = ggplot2::expansion(mult = c(0, 0.02))) +
    ggplot2::labs(x = "Perturbed runs (−1σ and +1σ) invalid under the etc set [%] (rsl: share failing the roughness-sublayer test)",
                  y = NULL) +
    theme_paper() + paper_strip_markdown() + ggplot2::theme(aspect.ratio = 1)
  with_igbp_legend(p, m$igbp)
}

# --- FS5_1 ---------------------------------------------------------------------------------------------------------

#' Stations labelled in a station-value panel of FS5_1 (spec 20 amendment 1)
#'
#' Deviation of each point from the panel's robust reference, per day / night group: the Theil-Sen line in `x`
#' ([theil_sen()] of `R/compression.R`; `method = "trend"`) or the median of its class (`method = "median"`, `x` = class). One label per station (its
#' point of largest |deviation|); labelled: the `k` stations of largest |deviation| and the stations in `always`.
#'
#' @param site_id,x,y,group Point values (`x` numeric for `trend`, class for `median`; `group` = day / night).
#' @param method `trend` or `median`; @param k Outlying stations labelled [-]; @param always Stations always labelled.
#' @return Character, the station id on the labelled point of each labelled station, else NA.
paper_label_outliers <- function(site_id, x, y, group, method = c("trend", "median"), k = 3,
                                 always = c("CH-Dav", "IT-Ren")) {
  method <- match.arg(method)
  dev <- rep(NA_real_, length(y))
  for (g in unique(group)) {
    i <- which(group == g)
    if (method == "trend") {
      ts <- theil_sen(x[i], y[i])
      dev[i] <- y[i] - (ts[["intercept"]] + ts[["slope"]] * x[i])
    } else {
      dev[i] <- y[i] - stats::ave(y[i], x[i], FUN = function(v) stats::median(v, na.rm = TRUE))
    }
  }
  a <- abs(dev)
  a[!is.finite(a)] <- -Inf
  best <- vapply(split(seq_along(a), site_id), function(j) j[which.max(a[j])], integer(1))
  top <- names(sort(stats::setNames(a[best], names(best)), decreasing = TRUE))[seq_len(min(k, length(best)))]
  lab <- rep(NA_character_, length(y))
  sel <- best[names(best) %in% c(top, always)]
  lab[sel] <- site_id[sel]
  lab
}

#' FS5_1: drivers of ln(PBLHmod-clim / ERA5): binned network medians and station values, day and night
#'
#' @param bins Network bins ([driver_bins_network()]): `driver`, `bin`, `bin_order`, `daynight`, `median`, `p25`,
#'   `p75`, `n_sites`.
#' @param st Station values: `site_id`, `daynight`, `median` [-], `igbp`, `sdor_max_m` [m], `zm_m` [m].
#' @param hour_lab Axis label of the hour driver (AST or UTC, by the source of the bins).
#' @param label_always Stations always labelled in panels f-h ([paper_label_outliers()]).
#' @return patchwork (2 rows x 4 square panels, IGBP legend strip).
plot_paper_drivers <- function(bins, st, hour_lab = "Apparent solar time [h]", label_always = c("CH-Dav", "IT-Ren")) {
  dn <- intersect(c("all", "day", "night"), unique(c(bins$daynight, st$daynight)))
  # unname(): style_of() returns a named vector, and c(day = <named>) would give "day.day" (colours lost to NA)
  dn_col <- c(all = unname(style_of("paper_network", "colour", "element")),
              day = unname(style_of("day", "colour", "fp_share")),
              night = unname(style_of("night", "colour", "fp_share")))[dn]
  dn_lab <- c(all = "day and night", day = "day", night = "night")[dn]
  ref <- style_of("paper_ref", "colour", "element")
  scl <- ggplot2::scale_colour_manual(values = dn_col, labels = dn_lab, limits = dn, name = NULL)
  yl <- "ln(PBLHmod-clim / ERA5) [-]"
  shp <- c(all = 16, day = 16, night = 1)[dn]
  shp_scl <- ggplot2::scale_shape_manual(values = shp, labels = dn_lab, limits = dn, name = NULL)
  one <- function(drv, xlab, tag, angle = 0) {
    d <- bins[bins$driver == drv, ]
    if (!nrow(d)) {
      # driver not in the tables (frozen step-04 fallback): say what the panel needs instead of an empty frame
      return(ggplot2::ggplot() +
               ggplot2::annotate("text", x = 0.5, y = 0.5, size = 2.2,
                                 label = "needs the 20_driver_bins tables\n(cluster, scripts/20b_driver_bins.R)") +
               ggplot2::scale_x_continuous(limits = c(0, 1)) + ggplot2::scale_y_continuous(limits = c(0, 1)) +
               ggplot2::labs(x = xlab, y = yl, tag = tag) + theme_paper() +
               ggplot2::theme(axis.text = ggplot2::element_blank(), axis.ticks = ggplot2::element_blank(),
                              panel.grid = ggplot2::element_blank()))
    }
    d$daynight <- factor(d$daynight, levels = dn)
    lv <- unique(d$bin[order(d$bin_order)])
    d$bin <- factor(d$bin, levels = lv)
    pd <- ggplot2::position_dodge(width = 0.5)
    g <- ggplot2::ggplot(d, ggplot2::aes(bin, median, colour = daynight, group = daynight)) +
      ggplot2::geom_hline(yintercept = 0, colour = ref, linewidth = 0.3) +
      # show.legend = TRUE: keys for every level in every panel (the hour panel has "all" only), so that the
      # panels' legends are identical and patchwork collects them into one
      ggplot2::geom_linerange(ggplot2::aes(ymin = p25, ymax = p75), position = pd, linewidth = 0.4,
                              show.legend = TRUE) +
      ggplot2::geom_point(ggplot2::aes(shape = daynight), position = pd, size = 1.1, show.legend = TRUE) +
      scl + shp_scl + ggplot2::labs(x = xlab, y = yl, tag = tag) + theme_paper()
    if (drv == "hour") g <- g + ggplot2::scale_x_discrete(breaks = as.character(seq(0, 23, 3)))
    if (angle) g <- g + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = angle, hjust = 1))
    g
  }
  # station panels: colour = land cover (IGBP strip below the figure), shape = day / night; outlying stations labelled
  # (amendment 1: 3 largest |deviation| from the Theil-Sen line in log10 x or the class median, plus label_always)
  cls <- style_ids("igbp", unique(st$igbp))
  igbp_scl <- ggplot2::scale_colour_manual(values = igbp_colours(cls), breaks = cls, guide = "none")
  repel <- function(d) {
    # unlabelled points get "" (not NA), so that ggrepel keeps them as obstacles for the labels
    d$label[is.na(d$label)] <- ""
    ggrepel::geom_text_repel(data = d, ggplot2::aes(label = label), size = 2, seed = 20261204, min.segment.length = 0,
                             segment.size = 0.2, box.padding = 0.35, point.padding = 0.25, point.size = 1.2,
                             max.overlaps = Inf, show.legend = FALSE)
  }
  sv <- function(xvar, xlab, tag, log_x = FALSE) {
    d <- st[is.finite(st[[xvar]]) & is.finite(st$median), ]
    d$label <- paper_label_outliers(d$site_id, if (log_x) log10(d[[xvar]]) else d[[xvar]], d$median, d$daynight,
                                    "trend", always = label_always)
    d$daynight <- factor(d$daynight, levels = dn)
    g <- ggplot2::ggplot(d, ggplot2::aes(.data[[xvar]], median, colour = igbp, shape = daynight)) +
      ggplot2::geom_hline(yintercept = 0, colour = ref, linewidth = 0.3) +
      ggplot2::geom_point(size = 1.2, stroke = 0.6, alpha = 0.9) +
      repel(d) +
      ggplot2::scale_shape_manual(values = shp, labels = dn_lab, breaks = dn,
                                  name = NULL, drop = FALSE, guide = "none") +
      igbp_scl + ggplot2::labs(x = xlab, y = yl, tag = tag) + theme_paper()
    if (log_x) g <- g + ggplot2::scale_x_log10()
    g
  }
  # IGBP panel: dodge (day left, night right) and a fixed jitter computed here, so that the labels sit on the points
  d <- st[is.finite(st$median) & !is.na(st$igbp), ]
  d$label <- paper_label_outliers(d$site_id, d$igbp, d$median, d$daynight, "median", always = label_always)
  set.seed(20261203)
  d$xpos <- match(d$igbp, cls) + c(all = 0, day = -0.15, night = 0.15)[d$daynight] +
    stats::runif(nrow(d), -0.08, 0.08)
  d$daynight <- factor(d$daynight, levels = dn)
  pi <- ggplot2::ggplot(d, ggplot2::aes(xpos, median, colour = igbp, shape = daynight)) +
    ggplot2::geom_hline(yintercept = 0, colour = ref, linewidth = 0.3) +
    ggplot2::geom_point(size = 1.2, stroke = 0.6, alpha = 0.9) +
    repel(d) +
    ggplot2::scale_shape_manual(values = shp, labels = dn_lab, breaks = dn,
                                name = NULL, drop = FALSE, guide = "none") +
    igbp_scl + ggplot2::labs(x = "Land cover (IGBP)", y = yl, tag = "f") + theme_paper(markdown_x = TRUE) +
    ggplot2::scale_x_continuous(breaks = seq_along(cls), limits = c(0.5, length(cls) + 0.5),
                                labels = paste0("<span style='color:", igbp_colours(cls), "'>", cls, "</span>")) +
    ggplot2::theme(axis.text.x = ggtext::element_markdown(size = 6, angle = 90, vjust = 0.5, hjust = 1))
  ps <- list(
    one("cloud", "ERA5 cloud class", "a", 30),
    one("dh", "ERA5 − EC H [W m-2]", "b", 30),
    one("cv9", "ERA5 3×3 PBLH spread (CV) [-]", "c", 30),
    one("hour", hour_lab, "d"),
    one("season", "Season", "e"),
    pi,
    sv("sdor_max_m", "sub-grid orography SD [m]", "g", TRUE),
    sv("zm_m", "zm [m]", "h", TRUE))
  # amendment 1: y title on the left-most panel of each row only; square panels
  ps <- lapply(seq_along(ps), function(i) {
    ps[[i]] + ggplot2::theme(axis.title.y = if (i %% 4 == 1) ggplot2::element_text(size = 7) else ggplot2::element_blank(),
                             aspect.ratio = 1, plot.tag.location = "margin",
                             plot.tag.position = "topleft")
  })
  patchwork::wrap_plots(ps, ncol = 4, guides = "collect") & ggplot2::theme(legend.position = "bottom")
}

# --- FS9_1 ---------------------------------------------------------------------------------------------------------

#' FS9_1: γEC / γERA5 against zm, +0 h (filled) and +2 h (open) end offsets joined per station
#'
#' @param r `17_gamma_ratio_vs_height.csv` (`site_id`, `offset_h`, `ratio_ec_era5`, `zm_m`, `igbp`).
#' @return patchwork.
plot_paper_gamma_ratio <- function(r) {
  r <- r[is.finite(r$ratio_ec_era5) & is.finite(r$zm_m) & r$zm_m > 0, ]
  cls <- style_ids("igbp", unique(r$igbp))
  r$off <- factor(paste0("+", r$offset_h, " h"), levels = c("+0 h", "+2 h"))
  p <- ggplot2::ggplot(r, ggplot2::aes(zm_m, ratio_ec_era5, colour = igbp)) +
    ggplot2::geom_hline(yintercept = 1, colour = style_of("paper_ref", "colour", "element"), linetype = "dashed",
                        linewidth = 0.3) +
    ggplot2::geom_line(ggplot2::aes(group = site_id), linewidth = 0.3, alpha = 0.7) +
    ggplot2::geom_point(ggplot2::aes(shape = off), size = 1.5, stroke = 0.6) +
    ggplot2::scale_x_log10() +
    ggplot2::scale_y_log10() +
    ggplot2::scale_colour_manual(values = igbp_colours(cls), breaks = cls, guide = "none") +
    ggplot2::scale_shape_manual(values = c(`+0 h` = 16, `+2 h` = 1), name = "end of the fit window after the H peak") +
    ggplot2::labs(x = "zm [m]", y = "γEC / γERA5 [-] (site medians)") +
    theme_paper()
  with_igbp_legend(p, r$igbp)
}

# --- FS10_1 - FS10_3 -----------------------------------------------------------------------------------------------

#' FS10_1: night drivers of the TA difference ERA5 - PBLHmod (spec 19), two rows of equal height
#'
#' @param ft [alpine_drivers_table()]; @param meta Station metadata.
#' @return patchwork.
plot_paper_alpine_drivers <- function(ft, meta) {
  ft$panel <- sub(" night$", "", ft$panel)
  ft$igbp <- meta$igbp[match(ft$site_id, meta$site_id)]
  ft$open <- ft$below_min_n
  ft$label[!nzchar(ft$label)] <- NA
  a <- paper_night_scatter(ft, "x", "night median ln(PBLHmod / ERA5) [-] (neutral and stable rows)", "sdor_max_m",
                           "sub-grid orography SD [m]", log_x = FALSE, pair = "era5_vs_pblhmod")
  b <- paper_night_scatter(ft, "x_zmh", "night p90 of zm / PBLH_ERA5 [-] (neutral and stable rows)", "ec_height_m",
                           "EC height [m]", letters_from = 3L, pair = "era5_vs_pblhmod")
  patchwork::wrap_plots(a, b, ncol = 1, heights = c(1, 1), guides = "collect") &
    ggplot2::theme(legend.position = "right", legend.box = "vertical", aspect.ratio = 1)
}

#' FS10_2: row-level night TA difference ERA5 - PBLHmod against ln(PBLH ERA5 / PBLHmod)
#'
#' @param nr `19_row_level_rows.csv`; @param meta Station metadata.
#' @return ggplot.
plot_paper_row_level <- function(nr, meta) {
  nr <- nr[is.finite(nr$ta_diff_pp) & is.finite(nr$ln_h_era5_pblhmod) & nr$site_id %in% meta$site_id, ]
  m <- meta[meta$site_id %in% nr$site_id, ]
  sites <- paper_site_order(m$site_id, m$igbp)
  nr$site <- factor(nr$site_id, levels = sites)
  sl <- paper_site_labels(sites, m$igbp[match(sites, m$site_id)]) # no letters on station panels (amendment 1)
  p <- ggplot2::ggplot(nr, ggplot2::aes(ln_h_era5_pblhmod, ta_diff_pp, colour = zm_h_era5)) +
    ggplot2::geom_hline(yintercept = 0, colour = style_of("paper_ref", "colour", "element"), linewidth = 0.3) +
    ggplot2::geom_point(size = 0.4, alpha = 0.5, stroke = 0) +
    ggplot2::scale_colour_gradient(low = style_of("grad_low", "colour", "element"),
                                   high = style_of("grad_high", "colour", "element"), name = "zm / PBLH_ERA5 [-]",
                                   trans = "log10") +
    ggplot2::facet_wrap(~site, labeller = ggplot2::as_labeller(stats::setNames(sl, sites))) +
    ggplot2::labs(x = "ln(PBLH ERA5 / PBLHmod) [-]",
                  y = paste0("TA difference ", paper_pair_label("era5_vs_pblhmod"), " [pp]")) +
    theme_paper() + paper_strip_markdown() + ggplot2::theme(aspect.ratio = 1)
  with_igbp_legend(p, m$igbp)
}

#' FS10_3: day and night wind-direction distributions (polar histograms)
#'
#' @param wh `19_night_flows.csv` (selected stations); @param meta Station metadata.
#' @return patchwork.
plot_paper_night_flows <- function(wh, meta) {
  m <- meta[meta$site_id %in% wh$site_id, ]
  sites <- paper_site_order(m$site_id, m$igbp)
  wh$site <- factor(wh$site_id, levels = sites)
  wh$daynight <- factor(wh$daynight, levels = c("day", "night"))
  sl <- paper_site_labels(sites, m$igbp[match(sites, m$site_id)]) # no letters on station panels (amendment 1)
  p <- ggplot2::ggplot(wh, ggplot2::aes(dir_bin, share, fill = daynight)) +
    ggplot2::geom_col(width = 30, position = "identity", alpha = 0.55, colour = style_of("paper_ref", "colour", "element"),
                      linewidth = 0.1) +
    ggplot2::scale_fill_manual(values = style_of(c("day", "night"), "colour", "fp_share"),
                               labels = style_of(c("day", "night"), "label", "fp_share"), name = NULL) +
    ggplot2::scale_x_continuous(breaks = c(0, 90, 180, 270), labels = c("N", "E", "S", "W"), limits = c(-15, 345)) +
    ggplot2::coord_polar(start = -15 * pi / 180) +
    ggplot2::facet_wrap(~site, labeller = ggplot2::as_labeller(stats::setNames(sl, sites))) +
    ggplot2::labs(x = NULL, y = "Share of the half-hours [-]") +
    theme_paper() + paper_strip_markdown() + ggplot2::theme(aspect.ratio = 1)
  with_igbp_legend(p, m$igbp)
}

# --- FS11_1 - FS11_5 -----------------------------------------------------------------------------------------------

#' FS11_1: stable-night share of the half-hours above the surface layer (zm / PBLH > 0.1), three PBLH sources
#'
#' @param sl `18_sl_share.csv`; @param vars `18_variables.csv`; @param meta Station metadata.
#' @return patchwork.
plot_paper_sl_share <- function(sl, vars, meta) {
  src <- c("era5_blh_center", "pblhmod_default", "pblhmod_clim")
  x <- sl[sl$row_basis == "common" & sl$daynight == "night" & sl$zl == "stable" & sl$season == "all" &
            sl$site_id %in% meta$site_id & sl$source %in% src, ]
  zm <- stats::setNames(vars$zm_median_m, vars$site_id)
  ids <- unique(x$site_id)
  ord <- ids[order(-zm[ids])]
  off <- c(0.22, 0, -0.22)
  x$y <- paper_y(x$site_id, ord) + off[match(x$source, src)]
  x$source <- factor(x$source, levels = src)
  p <- ggplot2::ggplot(x, ggplot2::aes(100 * share_gt_0.1, y, colour = source, shape = source)) +
    ggplot2::geom_vline(xintercept = 25, colour = style_of("paper_ref", "colour", "element"), linetype = "dashed",
                        linewidth = 0.3) +
    ggplot2::geom_point(size = 1.2, stroke = 0.6) +
    paper_station_scale(ord, paper_axis_labels(ord, meta)) +
    ggplot2::scale_colour_manual(values = paper_src(src), labels = paper_src(src, "label"), name = NULL) +
    ggplot2::scale_shape_manual(values = paper_src(src, "shape"), labels = paper_src(src, "label"), name = NULL) +
    ggplot2::scale_x_continuous(limits = c(0, 100)) +
    ggplot2::labs(x = "Stable-night half-hours with zm / PBLH > 0.1 [%]", y = "stations by zm (highest on top)") +
    theme_paper(markdown_y = TRUE)
  with_igbp_legend(p, meta$igbp[meta$site_id %in% ids])
}

#' FS11_2: NEE - RECO_NT above minus within the surface layer by u* bin, per station (90 % interval)
#'
#' @param nr `18_nee_residual.csv`; @param meta Station metadata; @param flux,measure Rows; @param flag Stations marked.
#' @return patchwork.
plot_paper_nee_residual <- function(nr, meta, flux = "NEE", measure = "abs", flag = "FR-Hes") {
  src <- c("era5_blh_center", "pblhmod_default", "pblhmod_clim")
  x <- nr[nr$flux == flux & nr$measure == measure & nr$stratum != "cell" & nr$site_id %in% meta$site_id &
            nr$source %in% src & is.finite(nr$diff), ]
  x$ustar_bin[x$stratum == "all"] <- "all"
  x$ustar_bin <- factor(x$ustar_bin, levels = c("1-1.5", "1.5-2", ">2", "all"))
  x$source <- factor(x$source, levels = intersect(src, unique(x$source)))
  m <- meta[meta$site_id %in% x$site_id, ]
  sites <- paper_site_order(m$site_id, m$igbp)
  x$site <- factor(x$site_id, levels = sites)
  # no letters on station panels (amendment 1)
  sl <- paper_site_labels(sites, m$igbp[match(sites, m$site_id)], ifelse(sites %in% flag, " ‡", ""))
  s <- levels(x$source)
  p <- ggplot2::ggplot(x, ggplot2::aes(ustar_bin, diff, colour = source, shape = source)) +
    ggplot2::geom_hline(yintercept = 0, colour = style_of("paper_ref", "colour", "element"), linewidth = 0.3) +
    ggplot2::geom_pointrange(ggplot2::aes(ymin = lo90, ymax = hi90), position = ggplot2::position_dodge(width = 0.6),
                             size = 0.15, linewidth = 0.3) +
    ggplot2::scale_colour_manual(values = paper_src(s), labels = paper_src(s, "label"), name = NULL) +
    ggplot2::scale_shape_manual(values = paper_src(s, "shape"), labels = paper_src(s, "label"), name = NULL) +
    ggplot2::facet_wrap(~site, ncol = 7, labeller = ggplot2::as_labeller(stats::setNames(sl, sites))) +
    ggplot2::labs(x = "u* / u*_threshold bin",
                  y = paste0("Median ", flux, " − RECO_NT, above minus within\nthe surface layer [µmol m-2 s-1]")) +
    theme_paper() + paper_strip_markdown() + ggplot2::theme(aspect.ratio = 1) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(size = 5.5, angle = 45, hjust = 1))
  with_igbp_legend(p, m$igbp)
}

#' FS11_3: night CO2 storage accumulation against the night median PBLH, binned medians with IQR per station
#'
#' Replaces the scatter of every night (spec 20: file size) by binned medians (log-spaced PBLH bins).
#'
#' @param nights `18_storage_nights.csv`; @param meta Station metadata; @param min_n Smallest nights per bin.
#' @return patchwork.
plot_paper_storage_h <- function(nights, meta, min_n = 10) {
  src <- c("era5_blh_center", "pblhmod_default")
  br <- c(0, 50, 100, 200, 400, 800, 1600, Inf)
  mid <- c(35, sqrt(5000), sqrt(2e4), sqrt(8e4), sqrt(3.2e5), sqrt(1.28e6), 2200)
  long <- dplyr::bind_rows(lapply(src, function(s) {
    dplyr::tibble(site_id = nights$site_id, source = s, h = nights[[paste0("h_night_", s)]], acc = nights$accum / 1e3)
  }))
  long <- long[is.finite(long$h) & long$h > 0 & is.finite(long$acc) & long$site_id %in% meta$site_id, ]
  long$bin <- cut(long$h, br, right = FALSE)
  b <- dplyr::summarise(dplyr::group_by(long, site_id, source, bin), n = dplyr::n(), med = stats::median(acc),
                        q25 = stats::quantile(acc, 0.25, names = FALSE),
                        q75 = stats::quantile(acc, 0.75, names = FALSE), .groups = "drop")
  b <- b[b$n >= min_n, ]
  b$x <- mid[as.integer(b$bin)]
  m <- meta[meta$site_id %in% b$site_id, ]
  sites <- paper_site_order(m$site_id, m$igbp)
  b$site <- factor(b$site_id, levels = sites)
  b$source <- factor(b$source, levels = src)
  sl <- paper_site_labels(sites, m$igbp[match(sites, m$site_id)]) # no letters on station panels (amendment 1)
  p <- ggplot2::ggplot(b, ggplot2::aes(x, med, colour = source, fill = source)) +
    ggplot2::geom_hline(yintercept = 0, colour = style_of("paper_ref", "colour", "element"), linewidth = 0.3) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = q25, ymax = q75), alpha = 0.2, colour = NA) +
    ggplot2::geom_line(linewidth = 0.5) +
    ggplot2::geom_point(size = 0.6) +
    ggplot2::scale_colour_manual(values = paper_src(src), labels = paper_src(src, "label"), name = NULL) +
    ggplot2::scale_fill_manual(values = paper_src(src), labels = paper_src(src, "label"), name = NULL) +
    ggplot2::scale_x_log10() +
    ggplot2::facet_wrap(~site, ncol = 5, scales = "free_y", labeller = ggplot2::as_labeller(stats::setNames(sl, sites))) +
    ggplot2::labs(x = "Night median PBLH [m]", y = "Night CO2 storage accumulation [mmol m-2] (median, IQR)") +
    theme_paper() + paper_strip_markdown() + ggplot2::theme(aspect.ratio = 1)
  with_igbp_legend(p, m$igbp)
}

#' FS11_4: binned σv / u* against -PBLH / L per source, with the Panofsky et al. (1977) curve
#'
#' Curve (12 + 0.5 (-PBLH / L))^(1/3) (Panofsky et al. 1977, as in `R/pblh_ec_fluxes.R`).
#'
#' @param bins `18_panofsky_bins.csv`; @param meta Station metadata; @param sites Stations shown; @param min_n Bins.
#' @return patchwork.
plot_paper_panofsky <- function(bins, meta, sites, min_n = 20) {
  src <- c("era5_blh_center", "pblhmod_default", "pblhmod_clim")
  x <- bins[bins$site_id %in% sites & bins$n >= min_n & is.finite(bins$sv_ustar_median) & bins$source %in% src, ]
  m <- meta[meta$site_id %in% x$site_id, ]
  sites <- paper_site_order(m$site_id, m$igbp)
  x$site <- factor(x$site_id, levels = sites)
  s <- intersect(src, unique(x$source))
  x$source <- factor(x$source, levels = s)
  xr <- range(x$x_mid, na.rm = TRUE)
  cv <- dplyr::tibble(x_mid = exp(seq(log(max(xr[1], 0.1)), log(xr[2]), length.out = 60)))
  cv$y <- (12 + 0.5 * cv$x_mid)^(1 / 3) # Panofsky et al. (1977)
  sl <- paper_site_labels(sites, m$igbp[match(sites, m$site_id)]) # no letters on station panels (amendment 1)
  p <- ggplot2::ggplot(x, ggplot2::aes(x_mid, sv_ustar_median, colour = source, shape = source)) +
    ggplot2::geom_line(data = cv, ggplot2::aes(x_mid, y), inherit.aes = FALSE,
                       colour = style_of("paper_ref", "colour", "element"), linetype = "dashed") +
    ggplot2::geom_line(linewidth = 0.4) + ggplot2::geom_point(size = 0.9, stroke = 0.5) +
    ggplot2::scale_colour_manual(values = paper_src(s), labels = paper_src(s, "label"), name = NULL) +
    ggplot2::scale_shape_manual(values = paper_src(s, "shape"), labels = paper_src(s, "label"), name = NULL) +
    ggplot2::scale_x_log10() +
    ggplot2::facet_wrap(~site, ncol = 6, labeller = ggplot2::as_labeller(stats::setNames(sl, sites))) +
    ggplot2::labs(x = "−PBLH / L [-]", y = "Median σv / u* [-]") +
    theme_paper() + paper_strip_markdown() + ggplot2::theme(aspect.ratio = 1)
  with_igbp_legend(p, m$igbp)
}

#' FS11_4 (spec 18 amendment 1): binned observed σv³ against the fitted a u*³ + b w*³ per source, 1:1 line
#'
#' The dimensional Panofsky test (Panofsky et al. 1977 Eq. 6 with u* only on the right; Hicks 1978): per station and
#' PBLH source, the medians of the observed σv³ in deciles of the fitted value (variant `main`, the source's own rows;
#' `18_panofsky_v2_bins`). Replaces the first-run σv / u* form ([plot_paper_panofsky()]).
#'
#' (b), when `pan2` is given: per station the improvement of each source over its own null (partial R² of the w*³
#' term minus the median of the h-shuffled fits; variant `main`, own rows), filled where the score beats `beat` of the
#' null, stations ordered by the ERA5 improvement (highest on top); measured MLH sources pooled as "measured"
#' ([pec_source_generic()]), as in the 18b working figure `18_panofsky_v2`.
#'
#' @param bins `18_panofsky_v2_bins.csv` (`site_id`, `variant`, `source`, `bin`, `n`, `fitted_median`,
#'   `observed_median` [m3 s-3]); @param meta Station metadata; @param sites Stations of panel a.
#' @param pan2 `18_panofsky_v2.csv` or `NULL` (panel a only); @param beat Share of the null beaten for a filled
#'   symbol [-].
#' @return patchwork.
plot_paper_panofsky_v2 <- function(bins, meta, sites, pan2 = NULL, beat = 0.95) {
  src <- c("era5_blh_center", "pblhmod_default", "pblhmod_clim")
  x <- bins[bins$site_id %in% sites & bins$variant == "main" & bins$source %in% src &
              is.finite(bins$fitted_median) & is.finite(bins$observed_median) & bins$fitted_median > 0 &
              bins$observed_median > 0, ]
  m <- meta[meta$site_id %in% x$site_id, ]
  sites <- paper_site_order(m$site_id, m$igbp)
  x$site <- factor(x$site_id, levels = sites)
  s_all <- c(src, "measured")
  s <- intersect(s_all, c(unique(x$source), if (!is.null(pan2)) pec_source_generic(unique(pan2$source))))
  x$source <- factor(x$source, levels = s)
  sl <- paper_site_labels(sites, m$igbp[match(sites, m$site_id)]) # no letters on station panels (amendment 1)
  br <- 10^(-3:2)
  bl <- c("0.001", "0.01", "0.1", "1", "10", "100")
  sc <- list(ggplot2::scale_colour_manual(values = paper_src(s), labels = paper_src(s, "label"), limits = s,
                                          name = NULL),
             # with panel b, filled symbols in a too (open = "null not beaten" in b)
             ggplot2::scale_shape_manual(values = if (is.null(pan2)) paper_src(s, "shape") else
                                           stats::setNames(rep(16, length(s)), s),
                                         labels = paper_src(s, "label"), limits = s,
                                         name = NULL))
  pa <- ggplot2::ggplot(x, ggplot2::aes(fitted_median, observed_median, colour = source, shape = source)) +
    ggplot2::geom_abline(slope = 1, intercept = 0, colour = style_of("paper_ref", "colour", "element"),
                         linetype = "dashed", linewidth = 0.3) +
    ggplot2::geom_line(linewidth = 0.4) + ggplot2::geom_point(size = 0.9, stroke = 0.5) +
    sc +
    ggplot2::scale_x_log10(breaks = br, labels = bl) + ggplot2::scale_y_log10(breaks = br, labels = bl) +
    ggplot2::facet_wrap(~site, ncol = if (is.null(pan2)) 6 else 3,
                        labeller = ggplot2::as_labeller(stats::setNames(sl, sites))) +
    ggplot2::labs(x = "Fitted a u*³ + b w*³ [m3 s-3] (decile medians)", y = "Observed σv³ [m3 s-3] (median)") +
    theme_paper() + paper_strip_markdown() + ggplot2::theme(aspect.ratio = 1)
  if (is.null(pan2)) return(with_igbp_legend(pa, m$igbp))
  # (b) improvement over the own null, all stations
  z <- pan2[pan2$variant == "main" & pan2$row_basis == "own" & pan2$site_id %in% meta$site_id &
              is.finite(pan2$pr2_improvement), ]
  z$source <- pec_source_generic(z$source)
  e5 <- z[z$source == "era5_blh_center", ]
  ord <- paper_value_order(e5$site_id, e5$pr2_improvement)
  ord <- c(ord, setdiff(unique(z$site_id), ord))
  off <- stats::setNames(seq(0.27, -0.27, length.out = length(s_all)), s_all)
  z$y <- paper_y(z$site_id, ord) + unname(off[z$source])
  z$source <- factor(z$source, levels = s)
  z$beats <- factor(ifelse(z$pr2_share_beaten >= beat, "yes", "no"), levels = c("yes", "no"))
  pb <- ggplot2::ggplot(z, ggplot2::aes(pr2_improvement, y, colour = source)) +
    ggplot2::geom_vline(xintercept = 0, colour = style_of("paper_ref", "colour", "element"), linewidth = 0.3) +
    ggplot2::geom_segment(ggplot2::aes(x = 0, xend = pr2_improvement, yend = y),
                          colour = style_of("paper_stem", "colour", "element"), linewidth = 0.3) +
    ggplot2::geom_point(ggplot2::aes(shape = beats), size = 1.3, stroke = 0.5) +
    ggplot2::scale_colour_manual(values = paper_src(s), labels = paper_src(s, "label"), limits = s, name = NULL) +
    ggplot2::scale_shape_manual(values = c(yes = 16, no = 1), name = NULL,
                                labels = c(yes = paste0("≥ ", round(100 * beat), " % of the null beaten"),
                                           no = paste0("< ", round(100 * beat), " %"))) +
    paper_station_scale(ord, paper_axis_labels(ord, meta)) +
    ggplot2::labs(x = "Partial R² of the w*³ term minus its null median [-]", y = NULL, tag = "b") +
    ggplot2::guides(colour = ggplot2::guide_legend(order = 1, nrow = 1),
                    shape = ggplot2::guide_legend(order = 2, nrow = 1, override.aes = list(
                      colour = style_of("paper_median_tick", "colour", "element")))) +
    theme_paper(markdown_y = TRUE)
  # one source legend (b; same colours in a); a pinned to the top of the left column
  pa <- pa + ggplot2::labs(tag = "a") + ggplot2::guides(colour = "none", shape = "none")
  left <- patchwork::wrap_plots(pa, patchwork::plot_spacer(), ncol = 1, heights = c(1, 0.9))
  out <- patchwork::wrap_plots(left, pb, ncol = 2, widths = c(1.5, 1), guides = "collect") &
    ggplot2::theme(legend.position = "bottom", legend.box = "vertical")
  with_igbp_legend(out, unique(meta$igbp[meta$site_id %in% c(sites, ord)]))
}

#' FS11_5 bands: spread of the station medians per bin
#'
#' @param scf `18_scf_h.csv` (one source); @param min_n Smallest rows of a station bin [-]; @param min_sites Smallest
#'   stations of a band [-].
#' @return Tibble per `x_var`, `scf_var`, `bin`: `x` [-, network bin position, else median of the station positions],
#'   `n_sites`, `p10`, `p25`, `p75`, `p90` [-, quantiles of the station medians].
paper_scf_bands <- function(scf, min_n = 20, min_sites = 5) {
  s <- scf[scf$site_id != "network" & is.finite(scf$median) & is.finite(scf$n) & scf$n >= min_n, ]
  net <- scf[scf$site_id == "network", ]
  b <- dplyr::summarise(dplyr::group_by(s, x_var, scf_var, bin), n_sites = dplyr::n(),
                        x_site = stats::median(x_mid, na.rm = TRUE),
                        p10 = stats::quantile(median, 0.1, names = FALSE),
                        p25 = stats::quantile(median, 0.25, names = FALSE),
                        p75 = stats::quantile(median, 0.75, names = FALSE),
                        p90 = stats::quantile(median, 0.9, names = FALSE), .groups = "drop")
  k <- match(paste(b$x_var, b$scf_var, b$bin), paste(net$x_var, net$scf_var, net$bin))
  b$x <- ifelse(is.finite(net$x_mid[k]), net$x_mid[k], b$x_site)
  b <- b[b$n_sites >= min_sites & is.finite(b$x) & b$x > 0, ]
  b[c("x_var", "scf_var", "bin", "x", "n_sites", "p10", "p25", "p75", "p90")]
}

#' FS11_5: spectral correction factors against zm / PBLH and -PBLH / L (unstable rows): network median and the spread
#' of the station medians
#'
#' Spec 20 amendment 1: grey bands per bin, p25-p75 of the station medians (darker) and p10-p90 (lighter), around the
#' network median line; an x-axis title under each column; square panels.
#'
#' @param scf `18_scf_h.csv`; @param source PBLH source; @param min_n Bins.
#' @return ggplot.
plot_paper_scf <- function(scf, source = "era5_blh_center", min_n = 20) {
  x <- scf[scf$source == source, ]
  src <- paper_src(source, "label")
  xv <- c(zm_h = paste0("zm / PBLH_", src, " [-]"), neg_h_L = paste0("−PBLH_", src, " / L [-]"))
  xvar_lab <- function(v) factor(unname(xv[ifelse(v == "zm_h", "zm_h", "neg_h_L")]), levels = unname(xv))
  bands <- paper_scf_bands(x, min_n)
  net <- x[x$site_id == "network" & is.finite(x$median) & is.finite(x$x_mid) & x$x_mid > 0, ]
  vars <- intersect(c("H_SCF_STAT", "LE_SCF_STAT", "FC_SCF_STAT"), unique(c(net$scf_var, bands$scf_var)))
  vars <- c(vars, setdiff(unique(c(net$scf_var, bands$scf_var)), vars))
  vlab <- stats::setNames(sub("_SCF_STAT$", "", vars), vars)
  for (nm in c("bands", "net")) {
    z <- get(nm)
    z$xv <- xvar_lab(z$x_var)
    z$sv <- factor(z$scf_var, levels = vars)
    assign(nm, z)
  }
  lt <- expand.grid(xv = factor(unname(xv), levels = unname(xv)), sv = factor(vars, levels = vars))
  lt <- lt[order(lt$sv, lt$xv), ]
  lt$lab <- letters[seq_len(nrow(lt))]
  # letter at the smallest x of its column (log axis: no x = 0 or -Inf)
  xmin <- tapply(c(bands$x, net$x_mid), c(as.character(bands$xv), as.character(net$xv)), min, na.rm = TRUE)
  lt$x <- unname(xmin[as.character(lt$xv)])
  lt <- lt[is.finite(lt$x), ]
  bk <- c("paper_band_p10", "paper_band_iqr")
  ggplot2::ggplot(mapping = ggplot2::aes(x = x)) +
    ggplot2::geom_ribbon(data = bands, ggplot2::aes(ymin = p10, ymax = p90, fill = "paper_band_p10")) +
    ggplot2::geom_ribbon(data = bands, ggplot2::aes(ymin = p25, ymax = p75, fill = "paper_band_iqr")) +
    ggplot2::geom_line(data = net, ggplot2::aes(x = x_mid, y = median, colour = "network"), linewidth = 0.9) +
    ggplot2::geom_text(data = lt, ggplot2::aes(x = x, y = Inf, label = lab), inherit.aes = FALSE, hjust = -0.6,
                       vjust = 1.4, size = 2.8, fontface = "bold") +
    ggplot2::scale_x_log10() +
    ggplot2::facet_grid(sv ~ xv, scales = "free", switch = "x", labeller = ggplot2::labeller(sv = vlab)) +
    ggplot2::scale_fill_manual(values = style_of(bk, "colour", "element"), breaks = bk,
                               labels = style_of(bk, "label", "element"), name = NULL) +
    ggplot2::scale_colour_manual(values = c(network = unname(paper_src(source))),
                                 labels = c(network = "network (median of the station medians)"), name = NULL) +
    ggplot2::labs(x = NULL, y = "Median spectral correction factor [-]") +
    theme_paper() +
    ggplot2::theme(strip.placement = "outside", strip.text.x = ggplot2::element_text(size = 7.5, hjust = 0.5),
                   strip.text.y = ggplot2::element_text(size = 7.5, angle = -90), aspect.ratio = 1)
}

# --- Table S4.1 ----------------------------------------------------------------------------------------------------

#' Table S4.1: TA difference [pp] and ln x80 ratio [-] of the three pairs by regime x day / night
#'
#' @param ta `09_network_fp_target_area.csv`; @param fetch `09_network_fp_fetch.csv`; @param set,subset Rows.
#' @return Tibble: `quantity`, `pair`, `regime`, `daynight`, `n` (pooled rows), `n_sites`, `p10`, `median`, `p90`
#'   (pooled), `median_of_sites` (median of the station medians).
paper_table_s41 <- function(ta, fetch, set = "etc", subset = "valid_qc_used") {
  one <- function(x, q, lo, mid, hi) {
    x <- x[x$set == set & x$subset == subset & x$pair %in% style_ids("paper_pair"), ]
    pool <- x[x$scope == "network_pooled", ]
    site <- x[x$scope == "site", ]
    ms <- dplyr::summarise(dplyr::group_by(site, pair, regime, daynight), n_sites = sum(is.finite(.data[[mid]])),
                           median_of_sites = stats::median(.data[[mid]], na.rm = TRUE), .groups = "drop")
    out <- dplyr::tibble(quantity = q, pair = pool$pair, regime = pool$regime, daynight = pool$daynight, n = pool$n,
                         p10 = pool[[lo]], median = pool[[mid]], p90 = pool[[hi]])
    dplyr::left_join(out, ms, by = c("pair", "regime", "daynight")) |>
      dplyr::relocate(n_sites, .after = n)
  }
  out <- dplyr::bind_rows(one(ta, "ta_diff_pp", "p10_pp", "median_pp", "p90_pp"),
                          one(fetch, "ln_x80_ratio", "p10_lnratio", "median_lnratio", "p90_lnratio"))
  out$pair <- factor(out$pair, levels = style_ids("paper_pair"))
  out$regime <- factor(out$regime, levels = c("unstable", "neutral", "stable", "all"))
  out$daynight <- factor(out$daynight, levels = c("day", "night", "all"))
  out <- out[order(out$quantity != "ta_diff_pp", out$pair, out$regime, out$daynight), ]
  out$pair <- as.character(out$pair)
  out$regime <- as.character(out$regime)
  out$daynight <- as.character(out$daynight)
  out
}

#' Table S4.1 as a markdown table (formatted)
#'
#' @param t [paper_table_s41()]. @return Character lines.
paper_table_s41_md <- function(t) {
  f <- function(v, q) ifelse(is.finite(v), formatC(v, format = "f", digits = if (q == "ta_diff_pp") 2 else 3), "")
  lines <- character()
  for (q in unique(t$quantity)) {
    x <- t[t$quantity == q, ]
    unit <- if (q == "ta_diff_pp") "TA difference [pp]" else "ln(x80 a / x80 b) [-]"
    lines <- c(lines, "", paste0("### ", unit), "",
               "| Pair | Regime | Day / night | n | Stations | p10 | Median | p90 | Median of stations |",
               "|---|---|---|---:|---:|---:|---:|---:|---:|",
               paste0("| ", paper_pair_label(x$pair), " | ", x$regime, " | ", x$daynight, " | ",
                      format(x$n, big.mark = ","), " | ", x$n_sites, " | ", f(x$p10, q), " | ", f(x$median, q), " | ",
                      f(x$p90, q), " | ", f(x$median_of_sites, q), " |"))
  }
  lines
}
