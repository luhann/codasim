#' Simulation Setup
#'
#' Validates input arguments for [sim_microbiome()] before running the simulation.
#'
#' @name sim_setup
#' @param n Number of individuals in each simulated population.
#' @param taxa Number of microbial taxa to simulate.
#' @param prop Proportion of taxa in each abundance class (low, medium, high).
#' @param mean Baseline relative abundance for each abundance class or each taxon.
#' @param time Number of time points to simulate.
#' @param sd_subject Standard deviation of the persistent individual effect on the log scale.
#' @param sd_ar Standard deviation of the autocorrelated within-individual variation on the log scale.
#' @param rho Lag one autocorrelation of the within-individual variation in \eqn{[0, 1)}.
#' @param shape Shape parameter of the Gamma overdispersion distribution.
#' @param depth Length two vector giving the median read depth and log-scale standard deviation.
#' @param presence Probability that a taxon is present in a sample, given once, once per class, per taxon, or as a list.
#' @param rho_presence Lag one autocorrelation of within-individual presence in \eqn{[0, 1)}.
#' @param subject_presence Proportion of latent presence variance due to persistent between-individual differences in
#'   \eqn{[0, 1)}.
#' @param trend_taxa Indices of taxa that share a common temporal trend.
#' @param trend_size Log-scale size of the shared temporal trend for each taxon in `trend_taxa`.
#' @param effect Type of population difference: `"none"`, `"level"`, or `"shape"`.
#' @param effect_taxa Indices of taxa that differ between populations.
#' @param effect_size Log-scale size of the population difference.
#' @param effect_sign Optional vector of signs (`+1`/`-1`) for `effect_taxa`.
#' @param covar Optional `data.frame` of individual-level covariates (one row per simulated individual).
#' @param beta Optional numeric vector or matrix of log-scale regression coefficients matching `model.matrix` for
#'   `covar`.
#' @param covar_taxa Indices of taxa affected by `covar` and `beta`.
#' @param pseudocount Positive pseudocount added before log-ratio transformations.
sim_setup = function(
  n,
  taxa,
  prop,
  mean,
  time,
  sd_subject,
  sd_ar,
  rho,
  shape,
  depth,
  presence = 1,
  rho_presence = 0,
  subject_presence = 0,
  trend_taxa = NULL,
  trend_size = NULL,
  effect = "none",
  effect_taxa = NULL,
  effect_size = 0,
  effect_sign = NULL,
  covar = NULL,
  beta = NULL,
  covar_taxa = NULL,
  pseudocount = 1
) {
  if (!is.numeric(n) || anyNA(n) || length(n) < 1L || length(n) > 2L || any(n < 1)) {
    stop("n must contain 1 or 2 positive population sizes", call. = FALSE)
  }

  if (length(prop) < 1 || any(prop < 0) || sum(prop) <= 0) {
    stop("prop must contain non-negative proportions", call. = FALSE)
  }

  if (length(taxa) != 1 || taxa < 1) {
    stop("taxa must be a single positive integer", call. = FALSE)
  }

  ntaxa = class_counts(taxa, prop)
  total_taxa = sum(ntaxa)
  if (total_taxa < 1L) {
    stop("taxa and prop must yield at least one simulated taxon", call. = FALSE)
  }
  valid_idx = function(idx) {
    is.numeric(idx) &&
      !anyNA(idx) &&
      all(idx >= 1 & idx <= total_taxa & idx == as.integer(idx)) &&
      !anyDuplicated(idx)
  }

  if (!valid_per_taxon(mean, ntaxa, function(v) all(v > 0))) {
    stop(
      "mean must be positive with length 1, length(prop), taxa, or a list",
      call. = FALSE
    )
  }

  if (length(time) != 1 || time < 1) {
    stop("time must be a single positive integer", call. = FALSE)
  }

  if (sd_subject < 0 || sd_ar < 0) {
    stop("sd_subject and sd_ar must be non-negative", call. = FALSE)
  }

  if (length(rho) != 1 || rho < 0 || rho >= 1) {
    stop("rho should be a single value in [0, 1)", call. = FALSE)
  }

  if (!valid_per_taxon(shape, ntaxa, function(v) all(v > 0))) {
    stop(
      "shape must be positive with length 1, length(prop), taxa, or a list",
      call. = FALSE
    )
  }

  if (length(depth) != 2 || depth[1] <= 0 || depth[2] < 0) {
    stop(
      "depth must be c(median_reads, log_sd) with median_reads > 0 and log_sd >= 0",
      call. = FALSE
    )
  }

  if (!valid_per_taxon(presence, ntaxa, function(v) all(v > 0 & v <= 1))) {
    stop(
      "presence must be in (0, 1] with length 1, length(prop), taxa, or a list",
      call. = FALSE
    )
  }

  if (!valid_per_taxon(rho_presence, ntaxa, function(v) all(v >= 0 & v < 1))) {
    stop(
      "rho_presence must be in [0, 1) with length 1, length(prop), taxa, or a list",
      call. = FALSE
    )
  }

  if (!valid_per_taxon(subject_presence, ntaxa, function(v) all(v >= 0 & v < 1))) {
    stop(
      "subject_presence must be in [0, 1) with length 1, length(prop), taxa, or a list",
      call. = FALSE
    )
  }

  if (!is.null(trend_taxa) && !valid_idx(trend_taxa)) {
    stop("trend_taxa must contain unique integer indices in 1:taxa", call. = FALSE)
  }

  if (
    length(trend_taxa) != length(trend_size) ||
      (!is.null(trend_size) && (!is.numeric(trend_size) || anyNA(trend_size)))
  ) {
    stop(
      "trend_size needs one numeric value for each taxon in trend_taxa",
      call. = FALSE
    )
  }

  if (!is.null(effect_taxa) && !valid_idx(effect_taxa)) {
    stop("effect_taxa must contain unique integer indices in 1:taxa", call. = FALSE)
  }

  if (effect == "shape" && time < 2) {
    stop("effect = 'shape' requires at least 2 time points", call. = FALSE)
  }

  if (
    length(effect_taxa) > 0 &&
      (!is.numeric(effect_size) ||
        anyNA(effect_size) ||
        !(length(effect_size) %in% c(1, length(effect_taxa))))
  ) {
    stop(
      "effect_size must have length 1 or match length(effect_taxa)",
      call. = FALSE
    )
  }

  if (
    !is.null(effect_sign) &&
      (!is.numeric(effect_sign) ||
        anyNA(effect_sign) ||
        !all(effect_sign %in% c(-1, 1)))
  ) {
    stop("effect_sign must contain only -1 or 1", call. = FALSE)
  }

  if (xor(is.null(covar), is.null(beta))) {
    stop("covar and beta must both be supplied or both be NULL", call. = FALSE)
  }

  if (!is.null(covar)) {
    if (!is.data.frame(covar) || ncol(covar) < 1L || nrow(covar) != sum(n)) {
      stop("covar must be a non-empty data.frame with sum(n) rows", call. = FALSE)
    }
    if (
      !is.numeric(beta) ||
        length(dim(beta)) > 2L ||
        length(beta) < 1L ||
        anyNA(beta) ||
        !all(is.finite(beta))
    ) {
      stop("beta must be a finite numeric vector or matrix", call. = FALSE)
    }
  }

  if (!is.null(covar_taxa) && !valid_idx(covar_taxa)) {
    stop("covar_taxa must contain unique integer indices in 1:taxa", call. = FALSE)
  }

  if (length(pseudocount) != 1 || pseudocount <= 0) {
    stop("pseudocount must be a single positive number", call. = FALSE)
  }
}

class_counts = function(taxa, prop) {
  ntaxa = as.integer(round(taxa * (prop / sum(prop))))
  diff = as.integer(round(taxa)) - sum(ntaxa)
  if (diff != 0L) {
    idx = which.max(prop)
    ntaxa[idx] = max(0L, ntaxa[idx] + diff)
  }
  ntaxa
}

valid_per_taxon = function(x, ntaxa, ok) {
  if (is.list(x)) {
    if (length(x) != length(ntaxa)) {
      return(FALSE)
    }
    return(all(vapply(
      seq_along(ntaxa),
      function(k) {
        vk = x[[k]]
        is.numeric(vk) &&
          (length(vk) == 1L || length(vk) == ntaxa[k]) &&
          (length(vk) == 0L || (!anyNA(vk) && ok(vk)))
      },
      logical(1L)
    )))
  }
  is.numeric(x) &&
    !anyNA(x) &&
    length(x) %in% c(1L, length(ntaxa), sum(ntaxa)) &&
    ok(x)
}

#' Per Taxon Parameters
#'
#' Expands a parameter given once, once per abundance class, once per taxon, or as a per-class list to one value per
#' taxon.
#'
#' @name per_taxon
#' @param x The parameter values (numeric vector or per-class list).
#' @param ntaxa The number of taxa in each abundance class.
per_taxon = function(x, ntaxa) {
  if (is.list(x)) {
    return(as.numeric(unlist(Map(rep_len, x, ntaxa), use.names = FALSE)))
  }
  if (length(x) %in% c(1L, length(ntaxa))) {
    rep(rep_len(x, length(ntaxa)), ntaxa)
  } else {
    rep_len(x, sum(ntaxa))
  }
}

#' Transform Counts
#'
#' Centred log-ratio, isometric log-ratio (with a Helmert basis), or total sum scaling transformation of a count matrix.
#' A configurable pseudocount is added before log-ratio transformations.
#'
#' @name transform_counts
#' @param x Count matrix with samples in rows and taxa in columns.
#' @param transform One of `"clr"`, `"ilr"`, or `"tss"`.
#' @param pseudocount Positive pseudocount added to counts prior to log-ratio transformation.
transform_counts = function(x, transform, pseudocount = 1) {
  if (transform == "tss") {
    rs = rowSums(x)
    rs[rs == 0] = 1
    return(x / rs)
  }

  x = log(x + pseudocount)

  if (transform == "ilr") {
    d = ncol(x)
    m = d - 1L
    out = matrix(0, nrow = nrow(x), ncol = m)
    k = as.numeric(seq_len(m))
    inv_norm = 1 / sqrt(k * (k + 1))
    prefix = x[, 1L]
    for (j in seq_len(m)) {
      xj = x[, j + 1L]
      out[, j] = (j * xj - prefix) * inv_norm[j]
      prefix = prefix + xj
    }
    return(out)
  }

  x - rowMeans(x)
}

#' Simulate Longitudinal Compositional Microbiome Data
#'
#' Simulates cross-sectional or longitudinal microbiome sequencing data in which every individual has their own
#' latent log-abundance trajectory for each taxon:
#'
#' \deqn{\eta_{ijt} = \alpha_j + b_{ij} + u_{ijt} + m_j(t) + g_i \delta_j(t) + \mathbf{x}_i^\top \boldsymbol{\beta}_j}
#'
#' where \eqn{\alpha_j} is the log baseline abundance, \eqn{b_{ij}} is a persistent individual effect, \eqn{u_{ijt}}
#' is a stationary first-order autoregressive process within each individual, \eqn{m_j(t)} is an optional shared
#' temporal trend, \eqn{g_i \delta_j(t)} is an optional difference between populations (constant in level or varying
#' in trajectory shape), and \eqn{\mathbf{x}_i^\top\boldsymbol{\beta}_j} is an optional individual-level covariate
#' shift on selected taxa.
#' Overdispersed latent abundances are drawn as \eqn{\lambda_{ijt} = Z_{ijt} \exp(\eta_{ijt}) G_{ijt}} with
#' \eqn{G_{ijt} \sim \mathrm{Gamma}(\kappa, 1/\kappa)}, and sequencing read counts are drawn from a multinomial
#' distribution with sample-specific log-normal library depth independent of latent abundance.
#'
#' Optional taxon presence is governed by \eqn{Z_{ijt} = \mathbf{1}\{v_{ijt} > \Phi^{-1}(1 - \pi_j)\}}, where
#' \eqn{v_{ijt} = \sqrt{\tau_j^{(z)}}\, b_{ij}^{(z)} + \sqrt{1 - \tau_j^{(z)}}\, u_{ijt}^{(z)}} combines a persistent
#' individual carriage propensity \eqn{b_{ij}^{(z)} \sim \mathcal{N}(0, 1)} with a unit-variance stationary AR(1)
#' process \eqn{u_{ijt}^{(z)}} having lag-one autocorrelation \eqn{\rho_j^{(z)}}. This preserves exact marginal presence
#' probability \eqn{\Pr(Z_{ijt} = 1) = \pi_j} at every time point while inducing within-individual lag-\eqn{k} latent
#' correlation \eqn{\tau_j^{(z)} + (1 - \tau_j^{(z)})(\rho_j^{(z)})^k}. When `presence = 1` (the default), all taxa are
#' always present, no extra random numbers are drawn, and output is bit-identical to simulations without a presence
#' layer.
#'
#' @name sim_microbiome
#' @param n Integer vector giving the number of individuals in each population (length 1 or 2).
#' @param taxa Number of microbial taxa to simulate.
#' @param prop Proportion of taxa in each abundance class (optionally named).
#' @param mean Baseline relative abundance conditional on presence, given once, once per class, once per taxon, or as a
#'   per-class list.
#' @param time Number of time points to simulate.
#' @param sd_subject Standard deviation of the persistent individual effect on the log scale.
#' @param sd_ar Standard deviation of the autocorrelated within-individual variation on the log scale.
#' @param rho Lag one autocorrelation of the within-individual variation.
#' @param shape Shape parameter of the Gamma overdispersion distribution (mean 1).
#' @param depth Length two vector giving the median number of reads per sample and its log-scale standard deviation.
#' @param presence Marginal probability \eqn{\pi_j \in (0, 1]} that taxon \eqn{j} is present in a sample, given once,
#'   once per class, once per taxon, or as a per-class list. `1` (default) switches the presence layer off.
#' @param rho_presence Lag one autocorrelation \eqn{\rho_j^{(z)} \in [0, 1)} of within-individual presence, given once,
#'   once per class, once per taxon, or as a per-class list.
#' @param subject_presence Proportion \eqn{\tau_j^{(z)} \in [0, 1)} of latent presence variance due to persistent
#'   individual carriage differences, given once, once per class, once per taxon, or as a per-class list.
#' @param trend_taxa Indices of taxa that change over time in every individual.
#' @param trend_size Log-scale size of the shared temporal change for each taxon in `trend_taxa`.
#' @param effect Type of difference between populations: `"none"`, `"level"` (constant over time), or `"shape"`
#'   (a linear trajectory difference averaging to zero over time).
#' @param effect_taxa Indices of taxa that differ between populations.
#' @param effect_size Log-scale magnitude of the difference (scalar or vector matching `effect_taxa`). For `"shape"`
#'   this is the root mean square difference over time.
#' @param effect_sign Optional vector of signs (`+1`/`-1`) for `effect_taxa`. Defaults to alternating `+1, -1`.
#' @param covar Optional `data.frame` of individual-level covariates (one row per simulated individual).
#' @param beta Optional numeric vector of log-scale regression coefficients matching the columns of `model.matrix` for
#'   `covar` (applied uniformly across `covar_taxa`), or a `ncol(model.matrix(covar)) x length(covar_taxa)` numeric
#'   matrix giving taxon-specific coefficients for each taxon in `covar_taxa`.
#' @param covar_taxa Indices of taxa affected by `covar` and `beta`. Defaults to non-rare taxa (`presence >= 0.1`
#'   outside the lowest abundance class). Emits a warning if the net abundance-weighted covariate shift covers more than
#'   half of expected baseline abundance, as compositional closure will attenuate the observed shift.
#' @param transform Compositional transformation applied to simulated counts: `"clr"`, `"ilr"`, or `"tss"`.
#' @param pseudocount Positive pseudocount added to counts before log-ratio transformation.
#' @return A list with `count`, `compositional`, `group`, `class`, and `truth` (conditional log baseline abundance).
#'   When `time == 1`, `count` and `compositional` are matrices; when `time > 1`, they are lists of matrices (one per
#'   time point). When `covar` and `beta` are supplied, the list also includes `truth_covar` (the `sum(n) x taxa`
#'   matrix of individual log-scale covariate shifts \eqn{\mathbf{x}_i^\top \boldsymbol{\beta}_j}). When any
#'   `presence < 1`, the list also includes `present` (logical presence indicators \eqn{Z_{ijt}} distinguishing
#'   structural from sampling zeros) and `truth_presence` (\eqn{\pi_j}).
#' @export
sim_microbiome = function(
  n = 100,
  taxa = 500,
  prop = c(0.97, 0.02, 0.01),
  mean = c(0.5, 30, 20000),
  time = 1,
  sd_subject = 0.8,
  sd_ar = 2,
  rho = 0.6,
  shape = 1,
  depth = c(20900, 0.33),
  presence = 1,
  rho_presence = 0,
  subject_presence = 0,
  trend_taxa = NULL,
  trend_size = NULL,
  effect = c("none", "level", "shape"),
  effect_taxa = NULL,
  effect_size = 0,
  effect_sign = NULL,
  covar = NULL,
  beta = NULL,
  covar_taxa = NULL,
  transform = c("clr", "ilr", "tss"),
  pseudocount = 1
) {
  effect = match.arg(effect)
  transform = match.arg(transform)

  sim_setup(
    n = n,
    taxa = taxa,
    prop = prop,
    mean = mean,
    time = time,
    sd_subject = sd_subject,
    sd_ar = sd_ar,
    rho = rho,
    shape = shape,
    depth = depth,
    presence = presence,
    rho_presence = rho_presence,
    subject_presence = subject_presence,
    trend_taxa = trend_taxa,
    trend_size = trend_size,
    effect = effect,
    effect_taxa = effect_taxa,
    effect_size = effect_size,
    effect_sign = effect_sign,
    covar = covar,
    beta = beta,
    covar_taxa = covar_taxa,
    pseudocount = pseudocount
  )

  p = sum(n)
  group = rep(seq_along(n), times = n)

  ntaxa = class_counts(taxa, prop)
  class_names = if (!is.null(names(prop)) && all(nzchar(names(prop)))) {
    names(prop)
  } else if (length(ntaxa) == 3L) {
    c("low", "mid", "high")
  } else {
    paste0("class_", seq_along(ntaxa))
  }
  class = rep(class_names, times = ntaxa)
  taxa = sum(ntaxa)
  n_cells = p * taxa
  alpha = log(per_taxon(mean, ntaxa))
  pi_vec = per_taxon(presence, ntaxa)
  has_presence = any(pi_vec < 1)

  # order taxa high-to-low so multinomial sampling exhausts reads early
  ord = if (has_presence) {
    order(alpha + log(pi_vec), decreasing = TRUE)
  } else {
    order(alpha, decreasing = TRUE)
  }
  inv_ord = order(ord)

  shape_vec = per_taxon(shape, ntaxa)
  unit_shape = all(shape_vec == 1)
  if (!unit_shape) {
    if (length(shape) == 1L || all(shape_vec == shape_vec[1L])) {
      shape_arg = shape_vec[1L]
      scale_arg = 1 / shape_arg
    } else {
      shape_arg = rep(shape_vec, each = p)
      scale_arg = rep(1 / shape_vec, each = p)
    }
  }

  # shared temporal change rising quickly and levelling off in early life
  trend = matrix(0, nrow = taxa, ncol = time)
  has_trend = length(trend_taxa) > 0L && time > 1L
  if (has_trend) {
    curve = 1 - exp(-(seq_len(time) - 1) / 2.5)
    trend[trend_taxa, ] = outer(trend_size, curve - mean(curve))
  }

  # difference between populations (alternating sign by default)
  delta = matrix(0, nrow = taxa, ncol = time)
  has_effect = effect != "none" && length(effect_taxa) > 0L
  if (has_effect) {
    sign = if (is.null(effect_sign)) {
      rep(c(1, -1), length.out = length(effect_taxa))
    } else {
      rep_len(effect_sign, length(effect_taxa))
    }
    mag = rep_len(effect_size, length(effect_taxa))

    if (effect == "level") {
      delta[effect_taxa, ] = outer(sign * mag, rep(1, time))
    }

    if (effect == "shape") {
      centred = seq_len(time) - mean(seq_len(time))
      delta[effect_taxa, ] = outer(sign * mag, centred / sqrt(mean(centred^2)))
    }
  }

  # optional individual-level covariate shift on log scale for selected taxa
  has_covar = !is.null(covar)
  if (has_covar) {
    design = stats::model.matrix(
      stats::reformulate(colnames(covar), intercept = FALSE),
      data = covar
    )

    target_taxa = if (is.null(covar_taxa)) {
      cand = if (has_presence) {
        which(class != class_names[1L] & pi_vec >= 0.1)
      } else {
        integer(0L)
      }
      if (length(cand) > 0L && length(cand) < taxa) {
        cand
      } else {
        which(class != class_names[1L])
      }
    } else {
      as.integer(covar_taxa)
    }
    if (length(target_taxa) == 0L || length(target_taxa) == taxa) {
      stop(
        "covar_taxa must select a proper non-empty subset of taxa",
        call. = FALSE
      )
    }

    if (is.matrix(beta)) {
      if (nrow(beta) != ncol(design) || ncol(beta) != length(target_taxa)) {
        stop(
          "Matrix beta must have nrow == ncol(model.matrix(covar)) ",
          "and ncol == length(covar_taxa)",
          call. = FALSE
        )
      }
      beta_mat = beta
    } else {
      if (length(beta) != ncol(design)) {
        stop(
          "Length of beta does not match ncol in model.matrix(covar)",
          call. = FALSE
        )
      }
      beta_mat = matrix(beta, nrow = ncol(design), ncol = length(target_taxa))
    }

    base_wt = exp(alpha) * pi_vec
    row_max = apply(abs(beta_mat), 1L, max)
    nz = row_max > 0
    if (any(nz)) {
      unit_beta = beta_mat[nz, , drop = FALSE] / row_max[nz]
      net_share = abs(as.numeric(unit_beta %*% base_wt[target_taxa])) /
        sum(base_wt)
      if (any(net_share > 0.5)) {
        warning(
          "Net covariate shift covers >50% of baseline abundance ",
          "and will be attenuated by compositional closure; consider a ",
          "smaller subset in covar_taxa or balanced signs in beta",
          call. = FALSE
        )
      }
    }

    covar_shift = matrix(0, nrow = p, ncol = taxa)
    covar_shift[, target_taxa] = if (is.matrix(beta)) {
      design %*% beta
    } else {
      drop(design %*% beta)
    }
  }

  # expected log abundance of every taxon at every time point in each population
  truth = lapply(seq_along(n), function(g) alpha + trend + delta * (g == 2L))

  # persistent individual effect and stationary AR(1) within-individual process
  if (sd_subject == 0) {
    subject = matrix(0, nrow = p, ncol = taxa)
  } else {
    subject = stats::rnorm(n_cells, sd = sd_subject)
    dim(subject) = c(p, taxa)
  }

  ar_t = if (sd_ar == 0) numeric(n_cells) else stats::rnorm(n_cells, sd = sd_ar)
  ar_sd = sd_ar * sqrt(1 - rho^2)

  # optional latent presence layer: persistent carriage + stationary AR(1)
  if (has_presence) {
    threshold = rep(stats::qnorm(1 - pi_vec), each = p)
    rho_z = rep(per_taxon(rho_presence, ntaxa), each = p)
    innov_sd_z = sqrt(1 - rho_z^2)
    tau_z = rep(per_taxon(subject_presence, ntaxa), each = p)
    has_subj_z = any(tau_z > 0)
    if (has_subj_z) {
      wt_subj_z = sqrt(tau_z)
      wt_ar_z = sqrt(1 - tau_z)
      b_z = stats::rnorm(n_cells)
    }
    u_z = stats::rnorm(n_cells)
    present = vector(mode = "list", length = time)
  }

  timepoint = vector(mode = "list", length = time)
  log_depth0 = log(depth[1L])
  depth_sd = depth[2L]
  same_pop = length(n) == 1L || !has_effect || all(group != 2L)
  static_pop = !has_trend && (!has_effect || effect == "level")
  if (static_pop) {
    pop_mean_const = if (same_pop) {
      rep(truth[[1L]][, 1L], each = p)
    } else {
      do.call(rbind, lapply(truth, function(m) m[, 1L]))[group, , drop = FALSE]
    }
  }

  for (t in seq_len(time)) {
    if (t > 1L) {
      ar_t = if (ar_sd == 0) {
        rho * ar_t
      } else {
        rho * ar_t + stats::rnorm(n_cells, sd = ar_sd)
      }
    }

    pop_mean = if (static_pop) {
      pop_mean_const
    } else if (same_pop) {
      rep(truth[[1L]][, t], each = p)
    } else {
      do.call(rbind, lapply(truth, function(m) m[, t]))[group, , drop = FALSE]
    }

    eta = (subject + ar_t) + pop_mean
    if (has_covar) {
      eta = eta + covar_shift
    }

    # Gamma overdispersion around exp(eta); Gamma(1, 1) == Exp(1)
    gamma_draw = if (unit_shape) {
      stats::rexp(n_cells)
    } else {
      stats::rgamma(n_cells, shape = shape_arg, scale = scale_arg)
    }
    lambda = exp(eta) * gamma_draw

    if (has_presence) {
      if (t > 1L) {
        u_z = rho_z * u_z + innov_sd_z * stats::rnorm(n_cells)
      }
      v_t = if (has_subj_z) wt_subj_z * b_z + wt_ar_z * u_z else u_z
      z_t = v_t > threshold
      lambda = lambda * z_t
      present[[t]] = matrix(z_t, nrow = p, ncol = taxa)
    }

    # independent sample-specific sequencing depth, followed by multinomial sampling
    log_reads = if (depth_sd == 0) {
      rep(log_depth0, p)
    } else {
      stats::rnorm(p, mean = log_depth0, sd = depth_sd)
    }
    reads = as.integer(pmax(1L, round(exp(log_reads))))

    t_lambda = t(lambda[, ord, drop = FALSE])
    if (has_presence) {
      empty = colSums(t_lambda) == 0
      if (any(empty)) {
        warning(
          sum(empty),
          " sample(s) at time point ",
          t,
          " contain no present taxa and have zero reads",
          call. = FALSE
        )
      }
      counts_ord = matrix(
        unlist(
          lapply(seq_len(p), function(x) {
            if (empty[x]) {
              integer(taxa)
            } else {
              stats::rmultinom(1L, size = reads[x], prob = t_lambda[, x])
            }
          }),
          recursive = FALSE,
          use.names = FALSE
        ),
        nrow = p,
        ncol = taxa,
        byrow = TRUE
      )
    } else {
      counts_ord = matrix(
        unlist(
          lapply(seq_len(p), function(x) {
            stats::rmultinom(1L, size = reads[x], prob = t_lambda[, x])
          }),
          recursive = FALSE,
          use.names = FALSE
        ),
        nrow = p,
        ncol = taxa,
        byrow = TRUE
      )
    }
    timepoint[[t]] = counts_ord[, inv_ord, drop = FALSE]
  }

  if (time == 1) {
    out = timepoint[[1]]
    res = list(
      count = out,
      compositional = transform_counts(out, transform, pseudocount = pseudocount),
      group = group,
      class = class,
      truth = truth
    )
    if (has_covar) {
      res$truth_covar = covar_shift
    }
    if (has_presence) {
      res$present = present[[1]]
      res$truth_presence = pi_vec
    }
    return(res)
  }

  res = list(
    count = timepoint,
    compositional = lapply(
      timepoint,
      transform_counts,
      transform = transform,
      pseudocount = pseudocount
    ),
    group = group,
    class = class,
    truth = truth
  )
  if (has_covar) {
    res$truth_covar = covar_shift
  }
  if (has_presence) {
    res$present = present
    res$truth_presence = pi_vec
  }
  res
}

#' Simulate Longitudinal Microbiome Trajectories
#'
#' Convenience wrapper around [sim_microbiome()] using the default trajectory simulation settings calibrated to the
#' early-life nasopharyngeal microbiome (75 individuals in two populations, 100 taxa, 12 monthly time points).
#'
#' @name sim_trajectories
#' @inheritParams sim_microbiome
#' @export
sim_trajectories = function(
  n = c(50, 25),
  taxa = 100,
  prop = c(0.80, 0.15, 0.05),
  mean = c(0.5, 30, 20000),
  time = 12,
  sd_subject = 0.8,
  sd_ar = 2,
  rho = 0.6,
  shape = 1,
  depth = c(20900, 0.33),
  presence = 1,
  rho_presence = 0,
  subject_presence = 0,
  trend_taxa = NULL,
  trend_size = NULL,
  effect = c("none", "level", "shape"),
  effect_taxa = NULL,
  effect_size = 0,
  effect_sign = NULL,
  covar = NULL,
  beta = NULL,
  covar_taxa = NULL,
  transform = c("clr", "ilr", "tss"),
  pseudocount = 10
) {
  sim_microbiome(
    n = n,
    taxa = taxa,
    prop = prop,
    mean = mean,
    time = time,
    sd_subject = sd_subject,
    sd_ar = sd_ar,
    rho = rho,
    shape = shape,
    depth = depth,
    presence = presence,
    rho_presence = rho_presence,
    subject_presence = subject_presence,
    trend_taxa = trend_taxa,
    trend_size = trend_size,
    effect = effect,
    effect_taxa = effect_taxa,
    effect_size = effect_size,
    effect_sign = effect_sign,
    covar = covar,
    beta = beta,
    covar_taxa = covar_taxa,
    transform = transform,
    pseudocount = pseudocount
  )
}

#' Simulate a Longitudinal Microbiome Cohort
#'
#' Convenience wrapper around [sim_microbiome()] calibrated to the full prevalence, longitudinal persistence, and
#' conditional abundance structure of the early-life nasopharyngeal microbiome Healthy Cohort (102 individuals across 13
#' monthly visits, with 1860 latent taxa yielding roughly 1009 observed ASVs across transient, coloniser, common, and
#' core classes).
#'
#' @name sim_cohort
#' @inheritParams sim_microbiome
#' @export
sim_cohort = function(
  n = 102,
  taxa = 1860,
  prop = c(transient = 0.9242, coloniser = 0.0656, common = 0.0075, core = 0.0027),
  mean = list(36, 155, 460, c(12500, 2600, 1250, 1050, 950)),
  time = 13,
  sd_subject = 0.43,
  sd_ar = 0.84,
  rho = 0.68,
  shape = 0.76,
  depth = c(20900, 0.33),
  presence = list(0.00067, 0.022, 0.185, c(0.96, 0.81, 0.78, 0.59, 0.59)),
  rho_presence = 0.45,
  subject_presence = 0.34,
  trend_taxa = NULL,
  trend_size = NULL,
  effect = c("none", "level", "shape"),
  effect_taxa = NULL,
  effect_size = 0,
  effect_sign = NULL,
  covar = NULL,
  beta = NULL,
  covar_taxa = NULL,
  transform = c("clr", "ilr", "tss"),
  pseudocount = 1
) {
  ntaxa = class_counts(taxa, prop)
  n_core = ntaxa[length(ntaxa)]
  if (missing(mean) && n_core != 5L) {
    mean[[4L]] = if (n_core == 0L) {
      numeric(0L)
    } else if (n_core == 1L) {
      mean[[4L]][1L]
    } else {
      grid = seq(1, 5, length.out = n_core)
      exp(stats::approx(seq_len(5L), log(mean[[4L]]), xout = grid)$y)
    }
  }
  if (missing(presence) && n_core != 5L) {
    presence[[4L]] = if (n_core == 0L) {
      numeric(0L)
    } else if (n_core == 1L) {
      presence[[4L]][1L]
    } else {
      grid = seq(1, 5, length.out = n_core)
      stats::approx(seq_len(5L), presence[[4L]], xout = grid)$y
    }
  }

  sim_microbiome(
    n = n,
    taxa = taxa,
    prop = prop,
    mean = mean,
    time = time,
    sd_subject = sd_subject,
    sd_ar = sd_ar,
    rho = rho,
    shape = shape,
    depth = depth,
    presence = presence,
    rho_presence = rho_presence,
    subject_presence = subject_presence,
    trend_taxa = trend_taxa,
    trend_size = trend_size,
    effect = effect,
    effect_taxa = effect_taxa,
    effect_size = effect_size,
    effect_sign = effect_sign,
    covar = covar,
    beta = beta,
    covar_taxa = covar_taxa,
    transform = transform,
    pseudocount = pseudocount
  )
}
