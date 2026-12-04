# Spec 18 amendment 1, parts B-D: storage share of night NEE (ratio of sums), the residual test on the same rows for
# NEE and FC (profile stations), and the origin of the above-surface-layer rows (FR-Hes check, every site).

#' Storage-share statistics of spec 18 amendment 1 §B2, in table order
#'
#' `median_ratio` (i) = median of the half-hourly SC / NEE on rows with |NEE| > `nee_min_abs` (the first run's
#' statistic); `ratio_of_sums` (ii) = sum(SC) / sum(NEE), signed (net contribution of storage to the night budget);
#' `abs_share` (iii) = sum(|SC|) / (sum(|FC|) + sum(|SC|)), bounded 0-1, no sign cancellation, no near-zero
#' denominator (F9 b default, G 2026-12-04).
#' @return Character vector.
storage_share_statistics <- function() c("median_ratio", "ratio_of_sums", "abs_share")

#' Spec 18 amendment 1 (B, B2): storage share of night-time NEE, three statistics x two row sets
#'
#' Rows: night, profile SC (`SC_FLAG == 0`), L2 NEE with `NEE_DATA_FLAG == 0` and L2 FC (NEE = FC + SC), h valid; the
#' same rows for every statistic, so that the statistics can be compared ([storage_share_statistics()]). Per row set x
#' zm/h class: (i) `median_ratio`, (ii) `ratio_of_sums`, (iii) `abs_share`; 90 % interval for (ii) and (iii) from one
#' night-block bootstrap ([night_block_boot()], nights resampled jointly for both). `share_sc_neg` = share of the rows
#' with SC < 0 (flushing). Sensitivity of (ii), on its rows only: median over nights of the nightly sum(SC) / sum(NEE),
#' nights with at least `night_min_rows` rows in the cell and |mean NEE| >= `night_min_mean`.
#'
#' @param r Rows ([pblh_ec_site_rows()]; uses `sc`, `nee_l2`, `fc` [umol m-2 s-1]); @param site_id Station.
#' @param sources h sources; @param threshold zm/h threshold [-]; @param n_boot,seed Bootstrap.
#' @param night_min_mean Nightly |mean NEE| floor [umol m-2 s-1]; @param night_min_rows Minimum rows of a night in the
#'   cell; @param nee_min_abs |NEE| floor of statistic (i) [umol m-2 s-1].
#' @return Tibble, one row per source x statistic x row set x class: `site_id`, `source`, `statistic`, `row_set`
#'   (`ustar_passed` = USTAR >= VUT threshold, the rows of sections 2-3 and of F9; `all_night`), `zm_h_class` (`all`,
#'   `zm_h_le_0.1`, `zm_h_gt_0.1`), `n_rows`, `n_nights` (rows and nights the statistic uses; for (i) those with
#'   |NEE| > `nee_min_abs`), `value`, `lo90`, `hi90` [-, fraction; interval NA for (i)], `share_sc_neg` [-],
#'   `sum_sc`, `sum_nee`, `sum_abs_sc`, `sum_abs_fc` [mmol m-2 over the cell's rows], `share_night_median` [-],
#'   `n_nights_median`, `night_min_mean`, `night_min_rows` (NA except on `ratio_of_sums`), `nee_min_abs`.
storage_share_table <- function(r, site_id, sources = c("era5_blh_center", "pblhmod_default"), threshold = 0.1,
                                n_boot = 1000L, seed = 20261204L, night_min_mean = 1, night_min_rows = 4L,
                                nee_min_abs = 0.5) {
  base <- r$night %in% TRUE & r$sc_flag %in% 0 & is.finite(r$sc) & is.finite(r$nee_l2) & r$nee_data_flag %in% 0 &
    is.finite(r$fc) & is.finite(r$zm_m) & !is.na(r$night_id)
  sets <- list(ustar_passed = r$below_thr %in% FALSE, all_night = rep(TRUE, nrow(r)))
  mmol <- 1800 / 1e3 # umol m-2 s-1 over a half-hour -> mmol m-2
  out <- list()
  for (s in sources) {
    h <- r[[paste0("h_", s)]]
    okh <- is.finite(h) & h > 0
    above <- (r$zm_m / h) > threshold
    for (rs in names(sets)) for (cl in c("all", "zm_h_le_0.1", "zm_h_gt_0.1")) {
      sel <- base & okh & sets[[rs]]
      if (cl != "all") sel <- sel & (above %in% (cl == "zm_h_gt_0.1"))
      i <- which(sel)
      sc <- r$sc[i]; nee <- r$nee_l2[i]; fc <- r$fc[i]; nid <- r$night_id[i]
      # (ii) and (iii) together: one bootstrap, nights resampled jointly
      two <- function(ix) {
        d <- sum(nee[ix]); a <- sum(abs(fc[ix])) + sum(abs(sc[ix]))
        c(if (length(ix) && abs(d) > 0) sum(sc[ix]) / d else NA_real_,
          if (length(ix) && a > 0) sum(abs(sc[ix])) / a else NA_real_)
      }
      bt <- night_block_boot(nid, two, n_boot, seed)
      g <- split(seq_along(i), nid)
      nn <- vapply(g, length, integer(1))
      sn <- vapply(g, function(k) sum(nee[k]), numeric(1))
      ss <- vapply(g, function(k) sum(sc[k]), numeric(1))
      use <- nn >= night_min_rows & abs(sn / pmax(nn, 1)) >= night_min_mean
      old <- abs(nee) > nee_min_abs
      cell <- dplyr::tibble(site_id = site_id, source = s, statistic = storage_share_statistics(), row_set = rs,
                            zm_h_class = cl)
      out[[length(out) + 1]] <- dplyr::bind_cols(cell, dplyr::tibble(
        n_rows = c(sum(old), length(i), length(i)),
        n_nights = c(length(unique(nid[old])), length(g), length(g)),
        value = c(q_fin(sc[old] / nee[old], 0.5), unname(bt$est)),
        lo90 = c(NA_real_, unname(bt$lo)), hi90 = c(NA_real_, unname(bt$hi)),
        share_sc_neg = if (length(i)) mean(sc < 0) else NA_real_,
        sum_sc = sum(sc) * mmol, sum_nee = sum(nee) * mmol, sum_abs_sc = sum(abs(sc)) * mmol,
        sum_abs_fc = sum(abs(fc)) * mmol,
        share_night_median = c(NA_real_, if (any(use)) stats::median(ss[use] / sn[use]) else NA_real_, NA_real_),
        n_nights_median = c(NA_integer_, sum(use), NA_integer_),
        night_min_mean = c(NA_real_, night_min_mean, NA_real_), night_min_rows = c(NA_integer_, night_min_rows,
                                                                                    NA_integer_),
        nee_min_abs = nee_min_abs))
    }
  }
  dplyr::bind_rows(out)
}

#' Spec 18 amendment 1 (C): residual test for NEE and FC on the same rows, and the implied storage difference
#'
#' Rows of [nee_residual_table()] for FC (night, u*-passed, `NEE_VUT_REF_QC == 0`, RECO_NT, TA_F, profile SC) that also
#' have NEE_VUT_REF: NEE and FC are compared on identical rows; TA_F terciles from these rows. Cells, validity and
#' pooling as [residual_cell_diffs()]; `NEE_minus_FC` = the NEE difference minus the FC difference (the storage
#' part); intervals from one night-block bootstrap shared by the three (nights resampled jointly). Absolute residuals.
#'
#' @param r Rows; @param site_id Station; @param sources h sources; @param threshold zm/h threshold [-].
#' @param min_n Minimum rows per side; @param n_boot,seed Bootstrap.
#' @return Tibble: `site_id`, `source`, `flux` (`NEE`, `FC`, `NEE_minus_FC`), `stratum`, `ustar_bin`, `ta_tercile`,
#'   `n_above`, `n_below`, `n_nights`, `diff`, `lo90`, `hi90` [umol m-2 s-1], `valid`; empty without profile rows.
nee_fc_same_rows_table <- function(r, site_id, sources = c("era5_blh_center", "pblhmod_default"), threshold = 0.1,
                                   min_n = 30L, n_boot = 1000L, seed = 20261127L) {
  base <- r$night %in% TRUE & r$below_thr %in% FALSE & r$nee_qc %in% 0 & is.finite(r$reco_nt) & is.finite(r$ta_f_k) &
    is.finite(r$zm_m) & !is.na(r$night_id) & is.finite(r$nee_vut) & is.finite(r$fc) & r$sc_flag %in% 0
  if (!any(base)) return(dplyr::tibble())
  tq <- stats::quantile(r$ta_f_k[base], c(1 / 3, 2 / 3), names = FALSE)
  terc <- as.character(cut(r$ta_f_k, c(-Inf, tq, Inf), labels = c("T1", "T2", "T3")))
  ub <- ustar_ratio_bin(r$ustar_ratio)
  cells <- expand.grid(ub = c("1-1.5", "1.5-2", ">2"), tt = c("T1", "T2", "T3"), stringsAsFactors = FALSE)
  lab <- dplyr::bind_rows(
    dplyr::tibble(stratum = "cell", ustar_bin = cells$ub, ta_tercile = cells$tt),
    dplyr::tibble(stratum = "ustar_bin", ustar_bin = c("1-1.5", "1.5-2", ">2"), ta_tercile = "all"),
    dplyr::tibble(stratum = "all", ustar_bin = "all", ta_tercile = "all"))
  out <- list()
  for (s in sources) {
    h <- r[[paste0("h_", s)]]
    i <- which(base & is.finite(h) & h > 0 & !is.na(ub))
    if (!length(i)) next
    rn <- r$nee_vut[i] - r$reco_nt[i]
    rf <- r$fc[i] - r$reco_nt[i]
    above <- (r$zm_m[i] / h[i]) > threshold
    cell_of <- match(paste(ub[i], terc[i]), paste(cells$ub, cells$tt))
    stat <- function(ix) {
      a <- residual_cell_diffs(rn, cell_of, above, ix, cells$ub, min_n)
      b <- residual_cell_diffs(rf, cell_of, above, ix, cells$ub, min_n)
      c(a, b, a - b)
    }
    bt <- night_block_boot(r$night_id[i], stat, n_boot, seed)
    cnt <- dplyr::bind_rows(lapply(seq_len(nrow(lab)), function(j) {
      ok <- switch(lab$stratum[j], cell = ub[i] == lab$ustar_bin[j] & terc[i] == lab$ta_tercile[j],
                   ustar_bin = ub[i] == lab$ustar_bin[j], all = rep(TRUE, length(i)))
      dplyr::tibble(n_above = sum(ok & above), n_below = sum(ok & !above), n_nights = length(unique(r$night_id[i][ok])))
    }))
    k <- nrow(lab)
    for (j in 1:3) {
      sl <- ((j - 1) * k + 1):(j * k)
      out[[length(out) + 1]] <- dplyr::bind_cols(
        dplyr::tibble(site_id = site_id, source = s, flux = c("NEE", "FC", "NEE_minus_FC")[j]), lab, cnt,
        dplyr::tibble(diff = unname(bt$est[sl]), lo90 = unname(bt$lo[sl]), hi90 = unname(bt$hi[sl]),
                      valid = is.finite(unname(bt$est[sl]))))
    }
  }
  dplyr::bind_rows(out)
}

#' Spec 18 amendment 1 (D): where the above-surface-layer rows of the residual test come from, and the heights used
#'
#' Rows of the NEE residual test ([nee_residual_table()], ERA5 by default). Counts above / within the surface layer and
#' the median residual NEE_VUT_REF - RECO_NT by season and by year (local); per year the canopy height and zm used
#' (all rows of the year, `config/sites_timevarying.csv` as [get_site_heights()]).
#'
#' @param r Rows; @param site_id Station; @param source h source; @param threshold zm/h threshold [-].
#' @return Tibble: `site_id`, `source`, `kind` (`season`, `year`, `height`), `level`, `n_above`, `n_below`,
#'   `share_above` [-], `median_res_above`, `median_res_below` [umol m-2 s-1], `hc_median_m`, `hc_min_m`, `hc_max_m`,
#'   `zm_median_m`, `zm_min_m`, `zm_max_m` [m] (height rows: all rows of the year).
residual_origin_table <- function(r, site_id, source = "era5_blh_center", threshold = 0.1) {
  h <- r[[paste0("h_", source)]]
  ub <- ustar_ratio_bin(r$ustar_ratio)
  i <- r$night %in% TRUE & r$below_thr %in% FALSE & r$nee_qc %in% 0 & is.finite(r$reco_nt) & is.finite(r$ta_f_k) &
    is.finite(r$zm_m) & !is.na(r$night_id) & is.finite(r$nee_vut) & is.finite(h) & h > 0 & !is.na(ub)
  res <- r$nee_vut - r$reco_nt
  above <- (r$zm_m / h) > threshold
  grp <- list(season = r$season, year = as.character(r$year_local))
  out <- list()
  for (k in names(grp)) {
    lv <- sort(unique(grp[[k]][i]))
    for (l in lv) {
      j <- i & grp[[k]] %in% l
      out[[length(out) + 1]] <- dplyr::tibble(
        site_id = site_id, source = source, kind = k, level = l, n_above = sum(j & above), n_below = sum(j & !above),
        share_above = sum(j & above) / max(1, sum(j)), median_res_above = q_fin(res[j & above], 0.5),
        median_res_below = q_fin(res[j & !above], 0.5))
    }
  }
  for (y in sort(unique(r$year_local))) {
    j <- r$year_local %in% y
    out[[length(out) + 1]] <- dplyr::tibble(
      site_id = site_id, source = source, kind = "height", level = as.character(y),
      hc_median_m = med_fin(r$canopy_height_m[j]), hc_min_m = suppressWarnings(min(r$canopy_height_m[j], na.rm = TRUE)),
      hc_max_m = suppressWarnings(max(r$canopy_height_m[j], na.rm = TRUE)), zm_median_m = med_fin(r$zm_m[j]),
      zm_min_m = suppressWarnings(min(r$zm_m[j], na.rm = TRUE)), zm_max_m = suppressWarnings(max(r$zm_m[j], na.rm = TRUE)))
  }
  x <- dplyr::bind_rows(out)
  for (k in c("hc_min_m", "hc_max_m", "zm_min_m", "zm_max_m")) if (k %in% names(x)) x[[k]][!is.finite(x[[k]])] <- NA_real_
  x
}

#' Spec 18 amendment 1 (D): the NEE residual test with zm from the median canopy height
#'
#' @param r Rows; @param site_id Station; @param n_boot Bootstrap replicates; @param source h source.
#' @return [nee_residual_table()] output for NEE (absolute residuals) with zm = EC height - 2/3 median(hc) over the
#'   rows, plus `zm_fixed_m`, `hc_median_m` [m]; empty without canopy height.
nee_residual_zmfixed <- function(r, site_id, n_boot = 1000L, source = "era5_blh_center") {
  hc <- med_fin(r$canopy_height_m)
  if (!is.finite(hc)) return(dplyr::tibble())
  r2 <- r
  r2$zm_m <- r$ec_height_m - 2 / 3 * hc
  x <- nee_residual_table(r2, site_id, sources = source, fluxes = "NEE", n_boot = n_boot)
  x <- x[x$measure == "abs", ]
  if (!nrow(x)) return(x)
  x$zm_fixed_m <- med_fin(r2$zm_m)
  x$hc_median_m <- hc
  x
}
