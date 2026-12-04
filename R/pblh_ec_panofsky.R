# Spec 18 amendment 1, part A: Panofsky test in dimensional form, with a permutation null.
#
# Panofsky et al. (1977, Panofsky1977, Eq. 6): sigma_v / u* = (12 + 0.5 zi / -L)^(1/3) in the unstable surface layer.
# With w*^3 = (g / T) (H / rho cp) zi (their Eq. 2) and -L = u*^3 T / (k g H / rho cp), zi / -L = k w*^3 / u*^3, so
#   sigma_v^3 = 12 u*^3 + 0.5 k w*^3   (b = 0.5 k = 0.2 with k = 0.4).
# Fitting sigma_v^3 = a u*^3 + b w*^3 keeps u* off the left-hand side: the ratio form sigma_v / u* against h / L shares
# u* on both axes (L ~ u*^3), which makes spurious correlation and favours the smoothest h (Hicks1978). The w*^3 term
# uses the L2 sensible heat flux H (Panofsky et al. use the virtual heat flux) and the row's own h.
# Permutation null: h shuffled within station x calendar month (year-month) x UTC hour blocks, among the fitted rows:
# the seasonal and diurnal climatology of h is kept, its half-hour link to sigma_v broken.

#' Panofsky et al. (1977) value of b in sigma_v^3 = a u*^3 + b w*^3
#'
#' @return b = 0.5 k [-] (0.2 with the von Karman constant of [pblh_constants()]); Panofsky1977 Eq. 6 with Eq. 2.
panofsky_b_reference <- function() 0.5 * pblh_constants()$k

#' Convective velocity scale cubed
#'
#' @param heat_flux Sensible heat flux [W m-2, positive upward]; @param h Boundary-layer height [m].
#' @param ta_k Air temperature [K] (taken as the potential temperature at the tower); @param pa_pa Air pressure [Pa].
#' @return w*^3 = (g / T) (H / (rho cp)) h [m3 s-3] (Deardorff 1970; Panofsky1977 Eq. 2), rho = p / (R_d T) [kg m-3];
#'   `NA` where an input is missing.
convective_velocity_cubed <- function(heat_flux, h, ta_k, pa_pa) {
  cst <- pblh_constants()
  rho <- pa_pa / (cst$r_d * ta_k)
  cst$g / ta_k * heat_flux / (rho * cst$cp) * h
}

#' Hourly mean of a half-hourly series (UTC clock hours)
#'
#' @param t_start Half-hour starts [POSIXct UTC]; @param x Values (e.g. h [m]).
#' @return Values of the same length: mean of the finite values of the clock hour, `NA` if none.
hourly_mean <- function(t_start, x) {
  key <- floor(as.numeric(t_start) / 3600)
  ok <- is.finite(x)
  s <- tapply(ifelse(ok, x, 0), key, sum)
  n <- tapply(ok, key, sum)
  m <- ifelse(n > 0, s / n, NA_real_)
  as.vector(m)[match(key, as.numeric(names(m)))]
}

#' Shuffle values within blocks
#'
#' @param x Values; @param block Block id per value (any atomic type).
#' @return `x` permuted at random within each block (block sizes, block sums and means unchanged).
perm_within_blocks <- function(x, block) {
  o0 <- order(block)
  o1 <- order(block, stats::runif(length(x)))
  out <- x
  out[o0] <- x[o1]
  out
}

#' Fit sigma_v^3 = a u*^3 + b w*^3 without intercept
#'
#' Least squares (normal equations), or Huber M-estimation (iteratively reweighted, k = 1.345, scale = MAD of the
#' residuals) when `robust`. Partial R^2 of the w*^3 term = 1 - SSE(full) / SSE(u*^3 only), the reduced model fitted
#' with the same weights.
#'
#' @param y sigma_v^3 [m3 s-3]; @param u3 u*^3 [m3 s-3]; @param w3 w*^3 [m3 s-3].
#' @param robust Huber fit [logical]; @param maxit Maximum iterations.
#' @return Numeric `c(a, b, partial_r2)` [-]; `NA` with fewer than 10 rows or a singular system.
panofsky_fit <- function(y, u3, w3, robust = FALSE, maxit = 50L) {
  if (length(y) < 10) return(c(a = NA_real_, b = NA_real_, partial_r2 = NA_real_))
  w <- rep(1, length(y))
  one <- function(w) {
    xx <- matrix(c(sum(w * u3 * u3), sum(w * u3 * w3), sum(w * u3 * w3), sum(w * w3 * w3)), 2)
    xy <- c(sum(w * u3 * y), sum(w * w3 * y))
    tryCatch(solve(xx, xy), error = function(e) c(NA_real_, NA_real_))
  }
  beta <- one(w)
  if (robust && all(is.finite(beta))) {
    for (it in seq_len(maxit)) {
      res <- y - beta[1] * u3 - beta[2] * w3
      s <- stats::median(abs(res)) / 0.6745
      if (!is.finite(s) || s <= 0) break
      w <- pmin(1, 1.345 / pmax(abs(res / s), 1e-12))
      nb <- one(w)
      if (!all(is.finite(nb))) break
      done <- max(abs(nb - beta)) <= 1e-8 * max(1, abs(beta))
      beta <- nb
      if (done) break
    }
  }
  if (!all(is.finite(beta))) return(c(a = NA_real_, b = NA_real_, partial_r2 = NA_real_))
  sse <- sum(w * (y - beta[1] * u3 - beta[2] * w3)^2)
  a0 <- sum(w * u3 * y) / sum(w * u3 * u3)
  sse0 <- sum(w * (y - a0 * u3)^2)
  c(a = beta[1], b = beta[2], partial_r2 = if (sse0 > 0) 1 - sse / sse0 else NA_real_)
}

#' ln-ratio score of the first run: median |ln(observed / Panofsky) - its median|
#'
#' @param obs sigma_v / u* [-]; @param h [m]; @param L [m].
#' @return Median absolute deviation of ln(obs / [panofsky_sv_ustar()]) from its median [-].
panofsky_lr_score <- function(obs, h, L) {
  lr <- log(obs / panofsky_sv_ustar(h, L))
  lr <- lr[is.finite(lr)]
  if (!length(lr)) return(NA_real_)
  stats::median(abs(lr - stats::median(lr)))
}

#' Spec 18 amendment 1 (A): dimensional Panofsky test with a permutation null, per source
#'
#' Rows: day (SW_IN_POT > 0), 0.05 <= -zm/L <= 2, valid V_SIGMA and USTAR (L2), H > 0 (L2), TA_F and PA_F, zm/h < 0.1
#' for the source (as the first run, plus H). Per variant x row basis x source: least-squares fit of
#' sigma_v^3 = a u*^3 + b w*^3 ([panofsky_fit()]) with 90 % day-block bootstrap intervals (whole local solar days
#' resampled), the Huber fit as sensitivity, b / (0.5 k), the partial R^2 of the w*^3 term and the first run's ln-ratio
#' score; both scores against `n_perm` fits with h shuffled within year-month x UTC-hour blocks
#' ([perm_within_blocks()]; the row set is kept). Variants: `main` (models half-hourly; measured MLH as its hourly
#' mean), `all_hourly` (every source as its hourly mean), `meas_halfhour` (measured sites only: measured half-hourly,
#' the first run's treatment). Ranks within variant x basis on the improvement over the null (1 = largest).
#'
#' @param r Rows ([pblh_ec_site_rows()]); @param site_id Station; @param meas_src Measured source or `NA`.
#' @param threshold zm/h threshold [-]; @param n_boot Bootstrap replicates; @param n_perm Permutations.
#' @param seed Seed; @param n_bins Bins of the fitted value for the figure table.
#' @return List: `stats` (tibble `site_id`, `variant`, `source`, `row_basis` (`own`, `common_models`,
#'   `common_with_measured`), `n`, `n_days`, `a`, `a_lo90`, `a_hi90`, `b`, `b_lo90`, `b_hi90` [-], `b_ref` [-, 0.5 k],
#'   `b_over_ref`, `b_ref_in_ci` [logical], `partial_r2`, `pr2_lo90`, `pr2_hi90`, `null_pr2_median`, `null_pr2_p95`,
#'   `pr2_improvement` (partial R^2 - null median), `pr2_share_beaten` [-], `lr_score`, `null_lr_median`,
#'   `lr_improvement` (null median - score: positive = better than the null), `lr_share_beaten`, `a_rob`, `b_rob`,
#'   `partial_r2_rob`, `rank_improvement`, `rank_raw` (by partial R^2), `n_perm`) and `bins` (tibble `site_id`,
#'   `variant` (`main`), `source`, `bin`, `n`, `fitted_median`, `observed_median` [m3 s-3]; own rows).
panofsky_v2_table <- function(r, site_id, meas_src = NA_character_, threshold = 0.1, n_boot = 1000L, n_perm = 200L,
                              seed = 20261204L, n_bins = 10L) {
  srcs <- pec_sources()
  zl <- r$zm_m / r$L
  base <- r$sw_in_pot > 0 & is.finite(zl) & -zl >= 0.05 & -zl <= 2 & is.finite(r$v_sigma) & is.finite(r$ustar) &
    r$ustar > 0 & r$v_sigma > 0 & is.finite(r$heat_flux) & r$heat_flux > 0 & is.finite(r$ta_f_k) &
    is.finite(r$pa_f_pa) & !is.na(r$day_id)
  base[is.na(base)] <- FALSE
  hh <- lapply(stats::setNames(srcs, srcs), function(s) r[[paste0("h_", s)]])
  hr <- lapply(hh, function(h) hourly_mean(r$timestamp_start_utc, h))
  variants <- list(main = hh, all_hourly = hr)
  if (!is.na(meas_src)) {
    mh <- hourly_mean(r$timestamp_start_utc, r$h_meas)
    variants$main[[meas_src]] <- mh
    variants$all_hourly[[meas_src]] <- mh
    variants$meas_halfhour <- c(hh, stats::setNames(list(r$h_meas), meas_src))
  }
  block <- paste(format(r$timestamp_start_utc, "%Y%m", tz = "UTC"), format(r$timestamp_start_utc, "%H", tz = "UTC"))
  block <- match(block, unique(block))   # integer ids: order() on integers is ~60 x faster than on strings
  y_all <- r$v_sigma^3
  u3_all <- r$ustar^3
  obs_all <- r$v_sigma / r$ustar
  b_ref <- panofsky_b_reference()
  st <- list()
  bins <- list()
  for (vn in names(variants)) {
    hs <- variants[[vn]]
    ok_s <- lapply(hs, function(h) base & is.finite(h) & h > 0 & (r$zm_m / h) < threshold)
    sets <- c(list(own = NULL, common_models = srcs), if (!is.na(meas_src)) list(common_with_measured = c(srcs, meas_src)))
    for (b in names(sets)) {
      ss <- if (b == "own") names(hs) else sets[[b]]
      ic <- if (b == "own") NULL else Reduce(`&`, ok_s[ss])
      x <- dplyr::bind_rows(lapply(ss, function(s) {
        i <- which(if (is.null(ic)) ok_s[[s]] else ic)
        h <- hs[[s]][i]
        y <- y_all[i]; u3 <- u3_all[i]
        w3 <- convective_velocity_cubed(r$heat_flux[i], h, r$ta_f_k[i], r$pa_f_pa[i])
        f <- panofsky_fit(y, u3, w3)
        fr <- panofsky_fit(y, u3, w3, robust = TRUE)
        lr <- panofsky_lr_score(obs_all[i], h, r$L[i])
        bt <- if (length(i) >= 10) {
          night_block_boot(r$day_id[i], function(ix) panofsky_fit(y[ix], u3[ix], w3[ix]), n_boot, seed)
        } else list(lo = rep(NA_real_, 3), hi = rep(NA_real_, 3))
        set.seed(seed + 1L)
        np <- if (length(i) >= 10) n_perm else 0L
        nul <- matrix(NA_real_, np, 2)
        if (np) {
          bl <- block[i]
          for (k in seq_len(np)) {
            hp <- perm_within_blocks(h, bl)
            w3p <- convective_velocity_cubed(r$heat_flux[i], hp, r$ta_f_k[i], r$pa_f_pa[i])
            nul[k, ] <- c(panofsky_fit(y, u3, w3p)[3], panofsky_lr_score(obs_all[i], hp, r$L[i]))
          }
        }
        qn <- function(v, p) if (sum(is.finite(v))) unname(stats::quantile(v, p, na.rm = TRUE)) else NA_real_
        if (vn == "main" && b == "own" && all(is.finite(f[1:2]))) {
          fit <- f[1] * u3 + f[2] * w3
          br <- unique(stats::quantile(fit, seq(0, 1, length.out = n_bins + 1), names = FALSE))
          if (length(br) >= 3) {
            g <- cut(fit, br, include.lowest = TRUE, labels = FALSE)
            bins[[length(bins) + 1]] <<- dplyr::tibble(
              site_id = site_id, variant = vn, source = s, bin = seq_len(length(br) - 1L),
              n = as.integer(tabulate(g, length(br) - 1L)),
              fitted_median = vapply(seq_len(length(br) - 1L), function(k) q_fin(fit[g == k], 0.5), numeric(1)),
              observed_median = vapply(seq_len(length(br) - 1L), function(k) q_fin(y[g == k], 0.5), numeric(1)))
          }
        }
        dplyr::tibble(
          site_id = site_id, variant = vn, source = s, row_basis = b, n = length(i),
          n_days = length(unique(r$day_id[i])),
          a = unname(f[1]), a_lo90 = bt$lo[1], a_hi90 = bt$hi[1], b = unname(f[2]), b_lo90 = bt$lo[2],
          b_hi90 = bt$hi[2], b_ref = b_ref, b_over_ref = unname(f[2]) / b_ref,
          b_ref_in_ci = is.finite(bt$lo[2]) & is.finite(bt$hi[2]) & bt$lo[2] <= b_ref & b_ref <= bt$hi[2],
          partial_r2 = unname(f[3]), pr2_lo90 = bt$lo[3], pr2_hi90 = bt$hi[3],
          null_pr2_median = qn(nul[, 1], 0.5), null_pr2_p95 = qn(nul[, 1], 0.95),
          pr2_improvement = unname(f[3]) - qn(nul[, 1], 0.5),
          pr2_share_beaten = if (np && is.finite(f[3])) mean(nul[, 1] < f[3], na.rm = TRUE) else NA_real_,
          lr_score = lr, null_lr_median = qn(nul[, 2], 0.5), lr_improvement = qn(nul[, 2], 0.5) - lr,
          lr_share_beaten = if (np && is.finite(lr)) mean(nul[, 2] > lr, na.rm = TRUE) else NA_real_,
          a_rob = unname(fr[1]), b_rob = unname(fr[2]), partial_r2_rob = unname(fr[3]), n_perm = np)
      }))
      if (b == "own" || nrow(x) == 0 || x$n[1] < 10) {
        x$rank_improvement <- NA_integer_
        x$rank_raw <- NA_integer_
      } else {
        x$rank_improvement <- as.integer(rank(-x$pr2_improvement, ties.method = "min", na.last = "keep"))
        x$rank_raw <- as.integer(rank(-x$partial_r2, ties.method = "min", na.last = "keep"))
      }
      st[[length(st) + 1]] <- x
    }
  }
  list(stats = dplyr::bind_rows(st), bins = dplyr::bind_rows(bins))
}
