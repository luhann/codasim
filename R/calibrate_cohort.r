# 16-point Gauss-Legendre quadrature on (0, 1) with precomputed standard normal quantiles
.codasim_gl16 = local({
  k = seq_len(15L)
  b = k / sqrt(4 * k^2 - 1)
  jac = matrix(0, 16L, 16L)
  jac[cbind(k, k + 1L)] = b
  jac[cbind(k + 1L, k)] = b
  eg = eigen(jac, symmetric = TRUE)
  u = 0.5 * (eg$values + 1)
  w = eg$vectors[1L, ]^2
  ord = order(u)
  list(u = u[ord], w = w[ord], z = stats::qnorm(u[ord]))
})

# Fast base-R all-pairs index generator (1 <= col1 < col2 <= m)
.pair_indices = function(m) {
  k = seq_len(m - 1L)
  rk = rev(k)
  cbind(
    rep.int(k, rk),
    sequence(rk, from = seq.int(2L, m)),
    deparse.level = 0L
  )
}

# Run an expression under a fixed local seed without altering R's global .Random.seed
.preserve_rng = function(seed, expr) {
  ge = globalenv()
  has_seed = exists(".Random.seed", envir = ge, inherits = FALSE)
  if (has_seed) {
    old_seed = ge[[".Random.seed"]]
  }
  on.exit({
    if (has_seed) {
      ge[[".Random.seed"]] = old_seed
    } else if (exists(".Random.seed", envir = ge, inherits = FALSE)) {
      rm(".Random.seed", envir = ge)
    }
  })
  set.seed(seed)
  force(expr)
}

# Vectorised conditional presence probability Pr(Z_{t+L} = 1 | Z_t = 1) under latent Gaussian correlation r
.bvn_cond_prob = function(pi_vec, r) {
  if (r <= 0) {
    return(pi_vec)
  }
  if (r >= 1 - 1e-12) {
    return(rep(1, length(pi_vec)))
  }
  c_th = stats::qnorm(pmax(1e-15, pmin(1 - 1e-15, 1 - pi_vec)))
  inv_s = 1 / sqrt(1 - r^2)
  acc = numeric(length(pi_vec))
  for (q in seq_along(.codasim_gl16$u)) {
    v_q = stats::qnorm(pmax(1e-15, pmin(1 - 1e-15, 1 - pi_vec * .codasim_gl16$u[q])))
    acc = acc + .codasim_gl16$w[q] * stats::pnorm((r * v_q - c_th) * inv_s)
  }
  acc
}

# Smooth probability that a taxon is detected in at least 1 of T visits in one subject
.prob_seen_in_subject = function(p_det_vec, n_visits, tau_z, rho_z) {
  p_det_vec = pmin(1 - 1e-12, pmax(1e-12, p_det_vec))
  if (n_visits <= 1L) {
    return(p_det_vec)
  }
  if (tau_z <= 1e-8 && rho_z <= 1e-8) {
    return(-expm1(n_visits * log1p(-p_det_vec)))
  }
  c_th = stats::qnorm(1 - p_det_vec)
  wt_s = sqrt(tau_z)
  inv_ar = 1 / sqrt(max(1 - tau_z, 1e-12))
  acc_unseen = numeric(length(p_det_vec))

  for (q in seq_along(.codasim_gl16$z)) {
    c_cond = (c_th - wt_s * .codasim_gl16$z[q]) * inv_ar
    pi_b = pmin(1 - 1e-12, pmax(1e-15, stats::pnorm(-c_cond)))
    if (rho_z <= 1e-8) {
      p_unseen_b = exp(n_visits * log1p(-pi_b))
    } else {
      p11 = .bvn_cond_prob(pi_b, rho_z)
      p01 = pmin(1 - 1e-12, pmax(0, pi_b * (1 - p11) / pmax(1 - pi_b, 1e-12)))
      p_unseen_b = (1 - pi_b) * exp((n_visits - 1L) * log1p(-p01))
    }
    acc_unseen = acc_unseen + .codasim_gl16$w[q] * p_unseen_b
  }
  pmin(1 - 1e-12, pmax(1e-15, 1 - acc_unseen))
}

# Extract count matrix and sample metadata from a matrix, data.frame, phyloseq, or SummarizedExperiment
.extract_cohort_inputs = function(x, meta, taxa_are_rows) {
  if (isS4(x)) {
    slot_names = names(attributes(x))
    if ("otu_table" %in% slot_names) {
      otu = attr(x, "otu_table")
      tar = isTRUE(attr(otu, "taxa_are_rows"))
      mat = matrix(as.numeric(otu), nrow = nrow(otu), ncol = ncol(otu), dimnames = dimnames(otu))
      if (tar) {
        mat = t(mat)
      }
      if (is.null(meta) && "sam_data" %in% slot_names && !is.null(attr(x, "sam_data"))) {
        sd_obj = attr(x, "sam_data")
        sd_cols = if (!is.null(attr(sd_obj, ".Data"))) attr(sd_obj, ".Data") else unclass(sd_obj)
        names(sd_cols) = attr(sd_obj, "names")
        meta = structure(
          sd_cols,
          row.names = attr(sd_obj, "row.names"),
          class = "data.frame"
        )
      }
      return(list(mat = mat, meta = meta))
    }
    if ("assays" %in% slot_names) {
      assays_obj = attr(x, "assays")
      data_obj = attr(assays_obj, "data")
      lst = if (!is.null(data_obj)) attr(data_obj, "listData") else attr(assays_obj, "listData")
      if (is.list(lst) && length(lst) >= 1L) {
        mat = t(as.matrix(lst[[1L]]))
        storage.mode(mat) = "double"
        if (is.null(meta) && "colData" %in% slot_names && !is.null(attr(x, "colData"))) {
          cd_obj = attr(x, "colData")
          cd_cols = attr(cd_obj, "listData")
          if (is.list(cd_cols)) {
            rn = attr(cd_obj, "rownames")
            if (is.null(rn)) rn = seq_len(nrow(mat))
            meta = structure(cd_cols, row.names = rn, class = "data.frame")
          }
        }
        return(list(mat = mat, meta = meta))
      }
    }
  }

  if (!is.matrix(x) && !is.data.frame(x)) {
    stop("x must be a count matrix, data.frame, phyloseq, or SummarizedExperiment object", call. = FALSE)
  }
  mat = as.matrix(x)
  if (!is.numeric(mat) || anyNA(mat) || any(mat < 0)) {
    stop("x must contain non-negative numeric read counts without missing values", call. = FALSE)
  }
  if (taxa_are_rows) {
    mat = t(mat)
  }
  storage.mode(mat) = "double"
  if (!is.null(meta)) {
    attr(meta, "class") = "data.frame"
  }
  list(mat = mat, meta = meta)
}

#' Calibrate Longitudinal or Cross-Sectional Microbiome Simulation Parameters
#'
#' Estimates [sim_microbiome()] parameters directly from an empirical microbiome count table (or a `phyloseq` /
#' `SummarizedExperiment` object) using fast method-of-moments, Empirical Bayes, and unseen-species estimators:
#'
#' 1. **Sequencing depth (`depth`):** Median sample read count \eqn{d_0} and robust log-scale dispersion
#'    (\eqn{\mathrm{MAD}(\log N_{it})}).
#' 2. **Continuous log-abundance dynamics (`sd_subject`, `sd_ar`, `rho`, `shape`):** Time-centred pairwise log-ratios
#'    among prevalent dominant taxa remove library-size and closure denominators, separating persistent between-subject
#'    variance (\eqn{\sigma_{\text{subject}}^2}), within-subject AR(1) variance and autocorrelation
#'    (\eqn{\sigma_{\text{ar}}^2, \rho}), and Gamma overdispersion (\eqn{\psi_1(\kappa)}) after subtracting finite-count
#'    trigamma shot noise.
#' 3. **Colonisation persistence (`rho_presence`, `subject_presence`):** Multi-lag binary re-detection rates across
#'    intermediate prevalence bands invert the bivariate Gaussian probit probability (accounting for sampling zeros) to
#'    separate persistent carriage (\eqn{\tau^{(z)}}) from transient AR(1) colonisation (\eqn{\rho^{(z)}}).
#' 4. **Prevalence/abundance classes (`taxa`, `prop`, `mean`, `presence`):** Partitions observed taxa into
#'    `transient` (\eqn{\le 1\%}), `coloniser` (\eqn{1\text{--}10\%}), `common` (\eqn{10\text{--}50\%}), and `core`
#'    (\eqn{> 50\%}) prevalence bands, applies Empirical Bayes shrinkage to noisy low-detection log-abundances, estimates
#'    the censored transient pool via the subject-level Chao2 incidence estimator with Good--Turing frequency smoothing,
#'    and refines `mean` and `presence` against multinomial closure and sampling zeros.
#'
#' @name calibrate_cohort
#' @param x A non-negative count `matrix` or `data.frame` (samples in rows and taxa in columns by default), a `phyloseq`
#'   object, or a `SummarizedExperiment` / `TreeSummarizedExperiment` object.
#' @param subject Optional vector of subject identifiers (length matching samples in `x`), or a single column name in
#'   `meta` (or `sample_data(x)` / `colData(x)`). When `NULL` or when every sample belongs to a distinct subject,
#'   cross-sectional (`time = 1`) parameters are calibrated.
#' @param time Optional numeric, `Date`, or `POSIXt` vector of sample collection times/ages, or a single column name in
#'   `meta`. When `NULL` for repeated-measures data, visits are assumed to be sequentially ordered (`1, 2, ...`) within
#'   each subject.
#' @param meta Optional `data.frame` of sample metadata used to look up `subject` and `time` when supplied as column
#'   names.
#' @param step Optional positive number giving the duration of one simulated discrete time step in the units of `time`
#'   (for example, `30.4375` days for monthly steps when `time` is in days or `Date`s). Defaults to the median positive
#'   interval between consecutive visits within subjects.
#' @param taxa_are_rows Logical; set `TRUE` if `x` is a matrix or `data.frame` with taxa in rows and samples in columns.
#'   Ignored for `phyloseq` and `SummarizedExperiment` inputs, whose orientation is detected automatically.
#' @param resolution Either `"taxon"` (default), which retains smooth Empirical-Bayes per-taxon baselines and
#'   prevalences within each class, or `"class"`, which collapses non-core classes to a single class-level scalar `mean`
#'   and `presence` (as in [sim_cohort()]).
#' @param inflate_rare Logical (`TRUE` by default). When `TRUE`, estimates the unseen zero-censored transient taxon pool
#'   so simulated cohorts match the empirical number of observed taxa after finite-sample censoring. Set `FALSE` for
#'   pre-filtered top-taxon tables where `taxa` should equal the number of non-zero columns in `x`.
#' @return An object of class `"codasim_calibration"` containing:
#'   \describe{
#'     \item{`params`}{Named list of calibrated arguments ready for [sim_microbiome()] or [sim_calibrated()].}
#'     \item{`class`}{Character vector of length `params$taxa` giving the calibrated class of each latent taxon.}
#'     \item{`class_summary`}{`data.frame` summarising latent and observed taxon counts, proportions, median `presence`,
#'       and median conditional `mean` per class.}
#'     \item{`diagnostics`}{List of sample, subject, censoring, step-size, and variogram diagnostic summaries.}
#'   }
#' @export
calibrate_cohort = function(
  x,
  subject = NULL,
  time = NULL,
  meta = NULL,
  step = NULL,
  taxa_are_rows = FALSE,
  resolution = c("taxon", "class"),
  inflate_rare = TRUE
) {
  resolution = match.arg(resolution)
  if (!is.logical(taxa_are_rows) || length(taxa_are_rows) != 1L || is.na(taxa_are_rows)) {
    stop("taxa_are_rows must be TRUE or FALSE", call. = FALSE)
  }
  if (!is.logical(inflate_rare) || length(inflate_rare) != 1L || is.na(inflate_rare)) {
    stop("inflate_rare must be TRUE or FALSE", call. = FALSE)
  }
  if (!is.null(step) && (!is.numeric(step) || length(step) != 1L || is.na(step) || step <= 0)) {
    stop("step must be a single positive number or NULL", call. = FALSE)
  }

  inp = .extract_cohort_inputs(x, meta = meta, taxa_are_rows = taxa_are_rows)
  mat = inp$mat
  meta = inp$meta

  if (!is.null(meta)) {
    if (!is.null(rownames(mat)) && !is.null(rownames(meta)) && all(rownames(mat) %in% rownames(meta))) {
      meta = meta[rownames(mat), , drop = FALSE]
    }
    if (is.character(subject) && length(subject) == 1L && subject %in% colnames(meta)) {
      subject = meta[[subject]]
    }
    if (is.character(time) && length(time) == 1L && time %in% colnames(meta)) {
      time = meta[[time]]
    }
  }

  if (!is.null(subject) && length(subject) != nrow(mat)) {
    stop("subject must have length equal to the number of samples in x (or name a column in meta)", call. = FALSE)
  }
  if (!is.null(time) && length(time) != nrow(mat)) {
    stop("time must have length equal to the number of samples in x (or name a column in meta)", call. = FALSE)
  }

  lib = rowSums(mat)
  keep_rows = lib > 0
  if (!any(keep_rows)) {
    stop("x contains no positive read counts", call. = FALSE)
  }
  if (!all(keep_rows)) {
    warning(sum(!keep_rows), " empty sample(s) with zero total reads were excluded before calibration", call. = FALSE)
    mat = mat[keep_rows, , drop = FALSE]
    lib = lib[keep_rows]
    if (!is.null(subject)) subject = subject[keep_rows]
    if (!is.null(time)) time = time[keep_rows]
  }

  keep_cols = colSums(mat) > 0
  mat = mat[, keep_cols, drop = FALSE]
  n_samp = nrow(mat)
  n_obs = ncol(mat)
  if (n_samp < 2L || n_obs < 2L) {
    stop("x must contain at least 2 non-empty samples and 2 observed taxa", call. = FALSE)
  }

  has_long = !is.null(subject) && length(unique(subject)) < n_samp
  if (!has_long) {
    subject_chr = as.character(seq_len(n_samp))
    n_subj = n_samp
    t_med = 1L
    time_num = rep(1, n_samp)
    step_val = 1
  } else {
    subject_chr = as.character(subject)
    if (anyNA(subject_chr)) {
      stop("subject must not contain missing values", call. = FALSE)
    }
    u_subj = unique(subject_chr)
    n_subj = length(u_subj)
    tab_subj = tabulate(match(subject_chr, u_subj))
    t_med = as.integer(max(1L, round(stats::median(tab_subj))))

    if (is.null(time)) {
      time_num = stats::ave(as.numeric(seq_len(n_samp)), subject_chr, FUN = seq_along)
      if (is.null(step)) step = 1
    } else if (inherits(time, c("Date", "POSIXt"))) {
      time_num = as.numeric(as.Date(time))
    } else if (is.character(time) || is.factor(time)) {
      time_chr = as.character(time)
      time_num = suppressWarnings(as.numeric(time_chr))
      if (anyNA(time_num)) {
        time_date = tryCatch(as.Date(time_chr), error = function(e) rep(as.Date(NA), length(time_chr)))
        if (!anyNA(time_date)) {
          time_num = as.numeric(time_date)
        }
      }
    } else {
      time_num = as.numeric(time)
    }
    if (anyNA(time_num) || !all(is.finite(time_num))) {
      stop("time must not contain missing or non-finite values", call. = FALSE)
    }

    if (is.null(step)) {
      ord_s = order(subject_chr, time_num)
      diffs = unlist(tapply(time_num[ord_s], subject_chr[ord_s], function(v) {
        d = diff(v)
        d[d > 0]
      }), use.names = FALSE)
      step_val = if (length(diffs) > 0L) stats::median(diffs) else 1
    } else {
      step_val = as.numeric(step)
    }
  }

  # 1. Library size distribution
  d0 = round(stats::median(lib))
  log_lib = log(lib)
  sigma_d = stats::mad(log_lib)
  if (sigma_d <= 0) {
    sigma_d = stats::sd(log_lib)
  }
  depth_est = c(d0, round(sigma_d, 4))

  # 2. Forward within-subject sample pairs binned to integer lags
  s1_all = integer(0L)
  s2_all = integer(0L)
  lag_all = integer(0L)
  t_bin = rep(0, n_samp)

  if (has_long) {
    t_rel = time_num - stats::ave(time_num, subject_chr, FUN = min)
    t_bin_raw = round(t_rel / step_val)
    tab_b = table(t_bin_raw)
    big_bins = as.numeric(names(tab_b)[tab_b >= 15L])
    if (length(big_bins) >= 2L) {
      t_bin = big_bins[max.col(-abs(outer(t_bin_raw, big_bins, "-")))]
    }

    ord_s = order(subject_chr, time_num)
    by_id = split(ord_s, subject_chr[ord_s])
    s1_l = vector("list", length(by_id))
    s2_l = vector("list", length(by_id))
    dt_l = vector("list", length(by_id))
    k = 0L
    for (idx in by_id) {
      m = length(idx)
      if (m >= 2L) {
        prs = .pair_indices(m)
        i1 = idx[prs[, 1L]]
        i2 = idx[prs[, 2L]]
        dt = (time_num[i2] - time_num[i1]) / step_val
        kp = dt > 0
        if (any(kp)) {
          k = k + 1L
          s1_l[[k]] = i1[kp]
          s2_l[[k]] = i2[kp]
          dt_l[[k]] = dt[kp]
        }
      }
    }
    if (k > 0L) {
      s1_raw = unlist(s1_l[seq_len(k)], use.names = FALSE)
      s2_raw = unlist(s2_l[seq_len(k)], use.names = FALSE)
      dt_raw = unlist(dt_l[seq_len(k)], use.names = FALSE)
      lag_r = as.integer(round(dt_raw))
      ok_l = lag_r >= 1L & lag_r <= 24L & abs(dt_raw - lag_r) <= pmax(0.45, 0.16 * lag_r)
      s1_all = s1_raw[ok_l]
      s2_all = s2_raw[ok_l]
      lag_all = lag_r[ok_l]
    }
  }

  # 3. Vectorised per-taxon prevalence, relative abundance, and subject incidence
  pos_mask = mat > 0
  n_pos = colSums(pos_mask)
  prev = n_pos / n_samp
  ra = mat / lib
  mean_ra = colMeans(ra)
  cond_ra = colSums(ra) / n_pos
  zero_prop = mean(!pos_mask)

  subj_inc = if (has_long) {
    colSums(rowsum(pos_mask + 0L, subject_chr, reorder = FALSE) > 0)
  } else {
    as.numeric(n_pos)
  }

  # 4. Continuous log-abundance dynamics via time-centred core pairwise log-ratios
  abund_pool = which(prev >= 0.25)
  if (length(abund_pool) < 5L) {
    abund_pool = order(prev, mean_ra, decreasing = TRUE)[seq_len(min(6L, n_obs))]
  }
  n_anc = min(max(sum(prev > 0.50), 5L), 8L, length(abund_pool))
  core_cand = abund_pool[order(mean_ra[abund_pool], decreasing = TRUE)[seq_len(n_anc)]]

  avail_lags = sort(unique(lag_all))
  if (length(avail_lags) > 0L) {
    lag_counts = tabulate(lag_all, nbins = max(avail_lags))
    min_pairs = max(15L, min(100L, as.integer(0.75 * n_subj)))
    avail_lags = avail_lags[lag_counts[avail_lags] >= min_pairs]
  }

  if (length(core_cand) >= 2L) {
    prs_c = .pair_indices(length(core_cand))
    n_cp = nrow(prs_c)
    v0_vec = rep(NA_real_, n_cp)
    shot_vec = rep(NA_real_, n_cp)
    cov_lag_mat = matrix(NA_real_, n_cp, length(avail_lags))
    n_lag_mat = matrix(0L, n_cp, length(avail_lags))

    for (ci in seq_len(n_cp)) {
      j1 = core_cand[prs_c[ci, 1L]]
      j2 = core_cand[prs_c[ci, 2L]]
      ok = pos_mask[, j1] & pos_mask[, j2]
      if (sum(ok) >= 15L) {
        y = rep(NA_real_, n_samp)
        y[ok] = log((mat[ok, j1] + 0.5) / (mat[ok, j2] + 0.5))
        if (has_long && length(unique(t_bin[ok])) >= 2L) {
          b_means = tapply(y[ok], t_bin[ok], mean)
          cnt_b = tapply(y[ok], t_bin[ok], length)
          gm = mean(y[ok])
          shrunk_m = (cnt_b * b_means + 5 * gm) / (cnt_b + 5)
          yc = y - as.numeric(shrunk_m[as.character(t_bin)])
        } else {
          yc = y - mean(y, na.rm = TRUE)
        }
        v0_vec[ci] = 0.5 * stats::var(yc, na.rm = TRUE)
        shot_vec[ci] = 0.5 * mean(trigamma(mat[ok, j1] + 0.5) + trigamma(mat[ok, j2] + 0.5))
        for (li in seq_along(avail_lags)) {
          kp_l = lag_all == avail_lags[li]
          v1 = yc[s1_all[kp_l]]
          v2 = yc[s2_all[kp_l]]
          okp = !is.na(v1) & !is.na(v2)
          n_okp = sum(okp)
          if (n_okp >= 12L) {
            cov_lag_mat[ci, li] = 0.5 * mean(v1[okp] * v2[okp])
            n_lag_mat[ci, li] = n_okp
          }
        }
      }
    }
    g0 = mean(v0_vec, na.rm = TRUE)
    shot = mean(shot_vec, na.rm = TRUE)
  } else {
    g0 = NA_real_
    shot = NA_real_
    cov_lag_mat = matrix(NA_real_, 0L, 0L)
    n_lag_mat = matrix(0L, 0L, 0L)
  }

  if (!is.finite(g0)) {
    g0 = 2.8
    shot = 0.02
  }

  lag_fit = integer(0L)
  g_fit = numeric(0L)
  if (length(avail_lags) >= 2L && !all(is.na(cov_lag_mat))) {
    w_lag = colSums(n_lag_mat)
    keep_lag = w_lag > 0 & colSums(!is.na(cov_lag_mat)) > 0
    lag_fit = avail_lags[keep_lag]
    w_fit = w_lag[keep_lag]
    g_fit = vapply(which(keep_lag), function(li) {
      ok_c = !is.na(cov_lag_mat[, li])
      sum(cov_lag_mat[ok_c, li] * n_lag_mat[ok_c, li]) / sum(n_lag_mat[ok_c, li])
    }, numeric(1L))
  }

  if (length(lag_fit) >= 2L) {
    max_lat = max(0.05, g0 - shot - 0.15)
    best_sse = Inf
    best_dyn = c(vs = 0.15, va = 0.70, rho = 0.60)
    for (r in seq(0.05, 0.95, by = 0.005)) {
      xr = r^lag_fit
      sw = sum(w_fit)
      sx = sum(w_fit * xr)
      sxx = sum(w_fit * xr^2)
      sy = sum(w_fit * g_fit)
      sxy = sum(w_fit * xr * g_fit)
      det2 = sw * sxx - sx^2
      if (det2 > 1e-12) {
        vs = (sxx * sy - sx * sxy) / det2
        va = (sw * sxy - sx * sy) / det2
      } else {
        vs = 0
        va = max(0, sy / max(sx, 1e-12))
      }
      if (vs < 0) {
        vs = 0
        va = max(0, sxy / max(sxx, 1e-12))
      }
      if (va < 0) {
        va = 0
        vs = max(0, sy / sw)
      }
      if (vs + va > max_lat) {
        sf = max_lat / (vs + va)
        vs = vs * sf
        va = va * sf
      }
      sse = sum(w_fit * (g_fit - (vs + va * xr))^2)
      if (sse < best_sse) {
        best_sse = sse
        best_dyn = c(vs = vs, va = va, rho = r)
      }
    }
    v_subj = unname(best_dyn["vs"])
    v_ar = unname(best_dyn["va"])
    rho_est = unname(best_dyn["rho"])
  } else if (has_long && length(lag_fit) == 1L) {
    v_tot = max(0.1, g0 - shot)
    cov1 = max(0, min(g_fit[1L], 0.85 * v_tot))
    rho_est = 0.60
    v_subj = 0.30 * cov1
    v_ar = min(0.85 * v_tot - v_subj, (cov1 - v_subj) / (rho_est^lag_fit[1L]))
  } else {
    v_tot = max(0.1, g0 - shot)
    v_subj = if (has_long) 0.15 * v_tot else 0
    v_ar = 0.50 * v_tot
    rho_est = if (has_long) 0.60 else 0
  }

  v_gamma = max(0.05, g0 - shot - v_subj - v_ar)
  kappa_est = exp(stats::uniroot(
    function(lk) trigamma(exp(lk)) - v_gamma,
    interval = c(log(1e-3), log(1e4))
  )$root)

  # 5. Colonisation persistence (rho_presence, subject_presence) across intermediate prevalence bands
  sd_lat = sqrt(v_subj + v_ar)
  g_log_mean = digamma(kappa_est) - log(kappa_est)
  log_ra_pos = ifelse(pos_mask, log(pmax(ra, 1e-12)), 0)
  ell_bar = colSums(log_ra_pos) / n_pos

  q_pos_obs = .preserve_rng(20260102L, {
    z_q = exp(stats::rnorm(300L, sd = sd_lat)) * stats::rgamma(300L, shape = kappa_est, scale = 1 / kappa_est)
    n_q = exp(stats::rnorm(300L, mean = log(d0), sd = sigma_d))
    ell_grid = seq(min(ell_bar) - 1, max(ell_bar) + 1, length.out = 40L)
    qg = vapply(ell_grid, function(el) {
      lam_c = n_q * exp(el - g_log_mean) * z_q
      max(0.15, mean(-expm1(-lam_c)))
    }, numeric(1L))
    stats::approx(ell_grid, qg, xout = ell_bar, rule = 2)$y
  })

  bands_p = list(
    rare      = which(n_pos >= 2L & prev <= 0.01),
    coloniser = which(prev > 0.01 & prev <= 0.10),
    common    = which(prev > 0.10 & prev <= 0.50)
  )
  bands_p = bands_p[lengths(bands_p) >= 3L]
  if (length(bands_p) == 0L && any(prev < 0.95)) {
    cand_p = which(prev < 0.95)
    if (length(cand_p) >= 2L) bands_p = list(all = cand_p)
  }

  p_lags = avail_lags[avail_lags <= 6L | (avail_lags %% 6L == 0L)]
  if (length(p_lags) < 2L) {
    p_lags = avail_lags
  }

  if (has_long && length(p_lags) >= 2L && length(bands_p) >= 1L) {
    r_mat = matrix(NA_real_, nrow = length(bands_p), ncol = length(p_lags))
    w_mat = matrix(0, nrow = length(bands_p), ncol = length(p_lags))

    for (bi in seq_along(bands_p)) {
      b_idx = bands_p[[bi]]
      q_sub = q_pos_obs[b_idx]
      pi_sub = pmin(0.995, prev[b_idx] / q_sub)
      w_sub = prev[b_idx]
      for (li in seq_along(p_lags)) {
        kp_l = lag_all == p_lags[li]
        m1 = pos_mask[s1_all[kp_l], b_idx, drop = FALSE]
        m2 = pos_mask[s2_all[kp_l], b_idx, drop = FALSE]
        s1_cnt = sum(m1)
        if (s1_cnt >= 12L) {
          target = sum(m1 & m2) / s1_cnt
          f_r = function(r) sum(w_sub * q_sub * .bvn_cond_prob(pi_sub, r)) / sum(w_sub) - target
          r_val = if (f_r(0) >= 0) {
            0
          } else if (f_r(0.98) <= 0) {
            0.98
          } else {
            stats::uniroot(f_r, c(0, 0.98), tol = 1e-4)$root
          }
          r_mat[bi, li] = r_val
          w_mat[bi, li] = sqrt(s1_cnt)
        }
      }
    }

    ok_pl = colSums(w_mat > 0) > 0
    if (sum(ok_pl) >= 2L) {
      lag_p = p_lags[ok_pl]
      r_lag = vapply(which(ok_pl), function(li) {
        ok_b = !is.na(r_mat[, li])
        sum(r_mat[ok_b, li] * w_mat[ok_b, li]) / sum(w_mat[ok_b, li])
      }, numeric(1L))
      w_p = colSums(w_mat[, ok_pl, drop = FALSE])

      best_psse = Inf
      best_pz = c(tau = 0.25, rho = 0.45)
      for (rz in seq(0.02, 0.95, by = 0.01)) {
        z_diff = 1 - rz^lag_p
        num = sum(w_p * z_diff * (r_lag - rz^lag_p))
        den = sum(w_p * z_diff^2)
        tz = if (den > 1e-12) min(0.95, max(0, num / den)) else 0
        pred = tz + (1 - tz) * (rz^lag_p)
        sse_p = sum(w_p * (r_lag - pred)^2)
        if (sse_p < best_psse) {
          best_psse = sse_p
          best_pz = c(tau = tz, rho = rz)
        }
      }
      tau_z_est = unname(best_pz["tau"])
      rho_z_est = unname(best_pz["rho"])
    } else {
      tau_z_est = 0.25
      rho_z_est = 0.45
    }
  } else {
    tau_z_est = 0
    rho_z_est = 0
  }

  # 6. Prevalence classes, Empirical Bayes conditional log-RA, Chao2 unseen tail, and closure debiasing
  noise_var_j = (v_subj / pmax(subj_inc, 1)) + ((v_ar + v_gamma) / n_pos)

  # Adaptive rare thresholds ensure singletons/doublets remain in `transient` even for small cohorts (n < 200),
  # while staying identical to 1%, 10%, and 50% for n >= 200
  b1_cut = min(0.25, max(0.01, 2 / n_samp))
  b2_cut = min(0.40, max(0.10, 4 / n_samp))

  idx_b1 = which(prev <= b1_cut)
  idx_b2 = which(prev > b1_cut & prev <= b2_cut)
  idx_b3 = which(prev > b2_cut & prev <= 0.50)
  idx_b4 = which(prev > 0.50)
  if (length(idx_b4) == 0L) {
    top_k = order(prev, mean_ra, decreasing = TRUE)[seq_len(min(5L, n_obs))]
    idx_b4 = top_k
    idx_b3 = setdiff(idx_b3, top_k)
    idx_b2 = setdiff(idx_b2, top_k)
    idx_b1 = setdiff(idx_b1, top_k)
  }

  idx_b1 = idx_b1[order(prev[idx_b1], ell_bar[idx_b1])]
  idx_b2 = idx_b2[order(prev[idx_b2], ell_bar[idx_b2])]
  idx_b3 = idx_b3[order(prev[idx_b3], ell_bar[idx_b3])]
  idx_b4 = idx_b4[order(mean_ra[idx_b4], decreasing = TRUE)]

  eb_shrink = function(idx) {
    if (length(idx) <= 1L) {
      return(ell_bar[idx])
    }
    eb = ell_bar[idx]
    nv = noise_var_j[idx]
    mu_c = stats::median(eb)
    tau2_c = max(0, stats::var(eb) - mean(nv))
    wt = tau2_c / (tau2_c + nv)
    mu_c + wt * (eb - mu_c)
  }

  ell_b1_obs = eb_shrink(idx_b1)
  ell_b2 = eb_shrink(idx_b2)
  ell_b3 = eb_shrink(idx_b3)
  ell_b4 = ell_bar[idx_b4]

  n_unseen = 0L
  if (inflate_rare && length(idx_b1) >= 5L) {
    q1 = sum(subj_inc == 1L)
    q2 = sum(subj_inc == 2L)
    if (q1 > 1L) {
      n_unseen = as.integer(round(((n_subj - 1) / max(n_subj, 1)) * (q1 * (q1 - 1)) / (2 * (q2 + 1))))
    }
  }

  f1 = sum(n_pos[idx_b1] == 1L)
  f2 = sum(n_pos[idx_b1] == 2L)
  f3 = max(sum(n_pos[idx_b1] == 3L), 1L)
  p_det_b1_obs = prev[idx_b1]

  if (n_unseen > 0L && f1 > 0L) {
    is_k1 = n_pos[idx_b1] == 1L
    is_k2 = n_pos[idx_b1] == 2L
    k0_raw = f1 / n_unseen
    k1_raw = max(k0_raw, 2 * max(f2, 1L) / f1)
    k2_raw = if (f2 > 0L) max(k1_raw, min(2, 3 * f3 / f2)) else 2
    tot_mass = f1 + 2 * f2
    raw_mass = n_unseen * k0_raw + f1 * k1_raw + f2 * k2_raw
    scale_gt = tot_mass / raw_mass
    p_unseen = rep((k0_raw * scale_gt) / n_samp, n_unseen)
    p_det_b1_obs[is_k1] = (k1_raw * scale_gt) / n_samp
    if (f2 > 0L) {
      p_det_b1_obs[is_k2] = (k2_raw * scale_gt) / n_samp
    }
    p_det_b1 = c(p_unseen, p_det_b1_obs)
    sing_ell = if (any(is_k1)) stats::median(ell_b1_obs[is_k1]) else stats::median(ell_b1_obs)
    ell_b1 = c(rep(sing_ell, n_unseen), ell_b1_obs)
  } else {
    p_det_b1 = p_det_b1_obs
    ell_b1 = ell_b1_obs
  }

  obs_per_class = c(
    transient = length(idx_b1),
    coloniser = length(idx_b2),
    common    = length(idx_b3),
    core      = length(idx_b4)
  )
  raw_classes = list(
    transient = list(p_det = p_det_b1, ell = ell_b1),
    coloniser = list(p_det = prev[idx_b2], ell = ell_b2),
    common    = list(p_det = prev[idx_b3], ell = ell_b3),
    core      = list(p_det = prev[idx_b4], ell = ell_b4, cra = cond_ra[idx_b4])
  )
  keep_cls = vapply(raw_classes, function(cl) length(cl$p_det) > 0L, logical(1L))
  raw_classes = raw_classes[keep_cls]
  obs_per_class = obs_per_class[keep_cls]
  cls_names = names(raw_classes)
  ntaxa_vec = vapply(raw_classes, function(cl) length(cl$p_det), integer(1L))
  names(ntaxa_vec) = cls_names
  d_lat = sum(ntaxa_vec)
  prop_vec = ntaxa_vec / d_lat

  if (resolution == "class") {
    for (nm in setdiff(cls_names, "core")) {
      raw_classes[[nm]]$p_det = rep(mean(raw_classes[[nm]]$p_det), length(raw_classes[[nm]]$p_det))
      raw_classes[[nm]]$ell   = rep(stats::median(raw_classes[[nm]]$ell), length(raw_classes[[nm]]$ell))
    }
  }

  p_det_vec = unlist(lapply(raw_classes, `[[`, "p_det"), use.names = FALSE)
  ell_vec = unlist(lapply(raw_classes, `[[`, "ell"), use.names = FALSE)

  # Match expected observed taxa under correlated longitudinal visits using a fast 40-point log-grid
  if (inflate_rare && "transient" %in% cls_names && n_unseen > 0L) {
    tr_idx = seq_len(ntaxa_vec["transient"])
    other_idx = setdiff(seq_len(d_lat), tr_idx)
    p_grid = exp(seq(log(1e-8), log(0.95), length.out = 48L))
    ps_grid = .prob_seen_in_subject(p_grid, t_med, tau_z_est, rho_z_est)
    p_cohort_grid = -expm1(n_subj * log1p(-ps_grid))

    interp_cohort_seen = function(pv) {
      stats::approx(log(p_grid), p_cohort_grid, xout = log(pmin(0.95, pmax(1e-8, pv))), rule = 2)$y
    }

    other_exp_obs = if (length(other_idx) > 0L) sum(interp_cohort_seen(p_det_vec[other_idx])) else 0
    target_tr_obs = n_obs - other_exp_obs
    exp_tr_fn = function(mult) sum(interp_cohort_seen(p_det_vec[tr_idx] * mult))

    if (target_tr_obs > 1 && exp_tr_fn(0.05) < target_tr_obs && exp_tr_fn(5.0) > target_tr_obs) {
      mult_opt = stats::uniroot(function(m) exp_tr_fn(m) - target_tr_obs, c(0.05, 5.0), tol = 1e-5)$root
      p_det_vec[tr_idx] = pmin(0.5, p_det_vec[tr_idx] * mult_opt)
    }
  }

  # Deterministic quasi-Monte-Carlo closure & sampling-zero calibration
  cal_vecs = .preserve_rng(20260101L, {
    n_b = 600L
    pi_cur = pmin(1, pmax(1e-6, p_det_vec))
    if (all(p_det_vec >= 1 - 1e-12)) {
      pi_cur[] = 1
    }
    mu_cur = exp(ell_vec - g_log_mean) * d0
    mu_cur = mu_cur * (d0 / sum(pi_cur * mu_cur))

    reads_b = pmax(1L, round(exp(stats::rnorm(n_b, mean = log(d0), sd = sigma_d))))
    n_heavy_max = min(max(60L, ntaxa_vec[length(ntaxa_vec)]), 250L, d_lat)
    ord_heavy = order(pi_cur * mu_cur, decreasing = TRUE)[seq_len(n_heavy_max)]
    rest_idx = setdiff(seq_len(d_lat), ord_heavy)
    n_h = length(ord_heavy)

    z_u_h = matrix(stats::runif(n_b * n_h), nrow = n_b, ncol = n_h)
    eta_z_h = matrix(stats::rnorm(n_b * n_h, sd = sd_lat), nrow = n_b, ncol = n_h)
    g_h = matrix(stats::rgamma(n_b * n_h, shape = kappa_est, scale = 1 / kappa_est), nrow = n_b, ncol = n_h)

    m_draw = 800L
    w_unit = exp(stats::rnorm(m_draw, sd = sd_lat)) *
      stats::rgamma(m_draw, shape = kappa_est, scale = 1 / kappa_est)
    b_idx = rep(seq_len(n_b), length.out = m_draw)
    reads_sub = reads_b[b_idx]
    u_ztp = stats::runif(m_draw)

    core_pos = if ("core" %in% cls_names) {
      ends_tmp = cumsum(ntaxa_vec)
      (ends_tmp["core"] - ntaxa_vec["core"] + 1L):ends_tmp["core"]
    } else {
      integer(0L)
    }
    core_cra_map = numeric(d_lat)
    if (length(core_pos) > 0L) {
      core_cra_map[core_pos] = raw_classes$core$cra
    }
    non_core = setdiff(seq_len(d_lat), core_pos)

    for (iter in seq_len(5L)) {
      pres_h = sweep(z_u_h, 2L, pi_cur[ord_heavy], "<")
      lam_h = sweep(exp(eta_z_h) * g_h, 2L, mu_cur[ord_heavy], "*") * pres_h
      s_rest = if (length(rest_idx) > 0L) {
        sum(pi_cur[rest_idx] * mu_cur[rest_idx]) * exp(0.5 * sd_lat^2)
      } else {
        0
      }
      s_tot = rowSums(lam_h) + s_rest
      s_sub = pmax(s_tot[b_idx], 1e-9)

      if (length(non_core) > 0L) {
        mu_grid = exp(seq(
          log(max(1e-3, min(mu_cur[non_core]) * 0.2)),
          log(max(mu_cur[non_core]) * 4),
          length.out = 36L
        ))
        q_grid = numeric(length(mu_grid))
        ell_grid = numeric(length(mu_grid))
        for (gi in seq_along(mu_grid)) {
          lam_g = mu_grid[gi] * w_unit
          p_g = lam_g / (lam_g + s_sub)
          lam_cnt = reads_sub * p_g
          q_v = -expm1(-lam_cnt)
          q_grid[gi] = max(0.01, mean(q_v))
          p_cdf = pmin(1 - 1e-12, exp(-lam_cnt) + u_ztp * q_v)
          y_ztp = pmax(1, stats::qpois(p_cdf, lambda = lam_cnt))
          ell_grid[gi] = sum(q_v * log(y_ztp / reads_sub)) / sum(q_v)
        }
        ell_sim = stats::approx(log(mu_grid), ell_grid, xout = log(mu_cur[non_core]), rule = 2)$y
        mu_cur[non_core] = mu_cur[non_core] * exp(0.85 * (ell_vec[non_core] - ell_sim))
        q_sim = stats::approx(log(mu_grid), q_grid, xout = log(mu_cur[non_core]), rule = 2)$y
        pi_cur[non_core] = ifelse(
          p_det_vec[non_core] >= 1 - 1e-12,
          1,
          pmin(0.999, pmax(1e-6, p_det_vec[non_core] / pmax(q_sim, 0.02)))
        )
      }

      for (j in core_pos) {
        hi = match(j, ord_heavy)
        s_minus = if (!is.na(hi)) pmax(s_tot[b_idx] - lam_h[b_idx, hi], 1e-9) else s_sub
        lam_j = mu_cur[j] * w_unit
        p_j = lam_j / (lam_j + s_minus)
        q_v = -expm1(-reads_sub * p_j)
        q_pos = max(0.02, mean(q_v))
        cra_sim = mean(p_j) / q_pos
        mu_cur[j] = mu_cur[j] * (core_cra_map[j] / max(cra_sim, 1e-12))^0.85
        pi_cur[j] = if (p_det_vec[j] >= 1 - 1e-12) 1 else min(0.999, max(1e-6, p_det_vec[j] / q_pos))
      }

      mu_cur = mu_cur * (d0 / sum(pi_cur * mu_cur))
    }

    list(mu = mu_cur, pi = pi_cur)
  })

  ends = cumsum(ntaxa_vec)
  starts = ends - ntaxa_vec + 1L
  mean_list = vector("list", length(ntaxa_vec))
  pres_list = vector("list", length(ntaxa_vec))
  names(mean_list) = cls_names
  names(pres_list) = cls_names

  med_pres = numeric(length(ntaxa_vec))
  med_mean = numeric(length(ntaxa_vec))
  for (k in seq_along(ntaxa_vec)) {
    idx_k = starts[k]:ends[k]
    mk = cal_vecs$mu[idx_k]
    pk = cal_vecs$pi[idx_k]
    med_mean[k] = round(stats::median(mk), 2)
    med_pres[k] = signif(stats::median(pk), 4)
    if (resolution == "class" && cls_names[k] != "core") {
      mean_list[[k]] = med_mean[k]
      pres_list[[k]] = signif(mean(pk), 4)
    } else {
      mean_list[[k]] = mk
      pres_list[[k]] = pk
    }
  }

  class_summary = data.frame(
    class = cls_names,
    latent_taxa = as.integer(ntaxa_vec),
    observed_taxa = as.integer(obs_per_class),
    prop = round(as.numeric(prop_vec), 4),
    median_presence = med_pres,
    median_mean = med_mean,
    stringsAsFactors = FALSE
  )

  params = list(
    n = as.integer(n_subj),
    taxa = as.integer(d_lat),
    prop = prop_vec,
    mean = mean_list,
    time = as.integer(t_med),
    sd_subject = round(sqrt(v_subj), 4),
    sd_ar = round(sqrt(v_ar), 4),
    rho = round(rho_est, 4),
    shape = round(kappa_est, 4),
    depth = depth_est,
    presence = pres_list,
    rho_presence = round(rho_z_est, 4),
    subject_presence = round(tau_z_est, 4)
  )

  structure(
    list(
      params = params,
      class = rep(cls_names, times = ntaxa_vec),
      class_summary = class_summary,
      diagnostics = list(
        n_samples = n_samp,
        n_subjects = n_subj,
        n_observed_taxa = n_obs,
        n_unseen_taxa = n_unseen,
        longitudinal = has_long,
        step = step_val,
        zero_prop = zero_prop,
        resolution = resolution,
        lr_half_var_lag0 = g0,
        lr_lags = lag_fit,
        lr_half_cov = g_fit
      )
    ),
    class = "codasim_calibration"
  )
}

# Interpolate a per-class parameter vector smoothly when a user overrides `taxa` in sim_calibrated()
.rescale_class_list = function(param_list, new_ntaxa, log_scale = FALSE) {
  if (!is.list(param_list) || length(param_list) != length(new_ntaxa)) {
    return(param_list)
  }
  out = vector("list", length(new_ntaxa))
  names(out) = names(param_list)
  for (k in seq_along(new_ntaxa)) {
    vk = param_list[[k]]
    nk = new_ntaxa[k]
    if (length(vk) <= 1L || length(vk) == nk) {
      out[[k]] = vk
    } else if (nk == 0L) {
      out[[k]] = numeric(0L)
    } else if (nk == 1L) {
      out[[k]] = stats::median(vk)
    } else {
      grid_in = seq(0, 1, length.out = length(vk))
      grid_out = seq(0, 1, length.out = nk)
      if (log_scale) {
        out[[k]] = exp(stats::approx(grid_in, log(vk), xout = grid_out, rule = 2)$y)
      } else {
        out[[k]] = stats::approx(grid_in, vk, xout = grid_out, rule = 2)$y
      }
    }
  }
  out
}

#' Simulate Microbiome Data from an Empirical Cohort Calibration
#'
#' Calls [sim_microbiome()] using the parameters estimated by [calibrate_cohort()], allowing any argument of
#' [sim_microbiome()] (such as `n`, `time`, `effect`, `effect_taxa`, `effect_size`, `covar`, `beta`, `transform`, or
#' `pseudocount`) to be overridden for study design and power calculations.
#'
#' @name sim_calibrated
#' @param calibration A `"codasim_calibration"` object returned by [calibrate_cohort()].
#' @param ... Optional named arguments passed to [sim_microbiome()] that override `calibration$params`.
#' @return A simulated microbiome dataset in the same list format as [sim_microbiome()].
#' @export
sim_calibrated = function(calibration, ...) {
  if (!inherits(calibration, "codasim_calibration") || !is.list(calibration$params)) {
    stop("calibration must be a 'codasim_calibration' object from calibrate_cohort()", call. = FALSE)
  }
  overrides = list(...)
  args = calibration$params
  for (nm in names(overrides)) {
    args[[nm]] = overrides[[nm]]
  }

  # Rescale per-class vector lists smoothly if `taxa` was overridden without custom `mean` or `presence`
  if ("taxa" %in% names(overrides) && overrides$taxa != calibration$params$taxa) {
    new_ntaxa = class_counts(args$taxa, args$prop)
    if (!("mean" %in% names(overrides)) && is.list(args$mean)) {
      args$mean = .rescale_class_list(args$mean, new_ntaxa, log_scale = TRUE)
    }
    if (!("presence" %in% names(overrides)) && is.list(args$presence)) {
      args$presence = .rescale_class_list(args$presence, new_ntaxa, log_scale = FALSE)
    }
  }

  do.call(sim_microbiome, args)
}

#' @noRd
#' @export
print.codasim_calibration = function(x, ...) {
  p = x$params
  d = x$diagnostics
  mode_lbl = if (d$longitudinal) {
    sprintf("Longitudinal (%d subjects, %d samples, median %d visits, step = %g)",
            d$n_subjects, d$n_samples, p$time, d$step)
  } else {
    sprintf("Cross-sectional (%d samples)", d$n_samples)
  }
  cat("codasim cohort calibration [resolution = \"", d$resolution, "\"]\n", sep = "")
  cat("  Design     : ", mode_lbl, "\n", sep = "")
  cat(sprintf(
    "  Taxa       : %d observed + %d unseen = %d latent (%.2f%% observed zeros)\n",
    d$n_observed_taxa, d$n_unseen_taxa, p$taxa, 100 * d$zero_prop
  ))
  cat(sprintf("  Depth      : median = %.0f reads, log-SD = %.3f\n", p$depth[1L], p$depth[2L]))
  cat(sprintf(
    "  Abundance  : sd_subject = %.3f, sd_ar = %.3f, rho = %.3f, shape = %.3f\n",
    p$sd_subject, p$sd_ar, p$rho, p$shape
  ))
  if (d$longitudinal) {
    cat(sprintf(
      "  Persistence: rho_presence = %.3f, subject_presence = %.3f\n",
      p$rho_presence, p$subject_presence
    ))
  }
  cat("\n  Classes:\n")
  print(x$class_summary, row.names = FALSE)
  invisible(x)
}
