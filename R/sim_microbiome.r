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
#' @param trend_taxa Indices of taxa that share a common temporal trend.
#' @param trend_size Log-scale size of the shared temporal trend for each taxon in `trend_taxa`.
#' @param effect Type of population difference: `"none"`, `"level"`, or `"shape"`.
#' @param effect_taxa Indices of taxa that differ between populations.
#' @param effect_size Log-scale size of the population difference.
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
  trend_taxa,
  trend_size,
  effect,
  effect_taxa,
  effect_size,
  pseudocount
) {
  if (length(n) < 1 || any(n < 1)) {
    stop("n must contain positive population sizes", call. = FALSE)
  }

  if (length(prop) < 1 || any(prop < 0) || sum(prop) <= 0) {
    stop("prop must contain non-negative proportions", call. = FALSE)
  }

  valid_mean = length(mean) %in% c(1, length(prop), taxa) && all(mean > 0)
  if (!valid_mean) {
    stop(
      "mean must be positive with length 1, length(prop), or equal to taxa",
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

  valid_shape = length(shape) %in% c(1, length(prop), taxa) && all(shape > 0)
  if (!valid_shape) {
    stop(
      "shape must be positive with length 1, length(prop), or equal to taxa",
      call. = FALSE
    )
  }

  if (length(depth) != 2 || depth[1] <= 0 || depth[2] < 0) {
    stop(
      "depth must be c(median_reads, log_sd) with median_reads > 0 and log_sd >= 0",
      call. = FALSE
    )
  }

  if (length(trend_taxa) != length(trend_size)) {
    stop("trend_size needs one value for each taxon in trend_taxa", call. = FALSE)
  }

  if (effect == "shape" && time < 2) {
    stop("effect = 'shape' requires at least 2 time points", call. = FALSE)
  }

  if (
    length(effect_taxa) > 0 &&
      !(length(effect_size) %in% c(1, length(effect_taxa)))
  ) {
    stop(
      "effect_size must have length 1 or match length(effect_taxa)",
      call. = FALSE
    )
  }

  if (length(pseudocount) != 1 || pseudocount <= 0) {
    stop("pseudocount must be a single positive number", call. = FALSE)
  }
}

#' Per Taxon Parameters
#'
#' Expands a parameter given once, once per abundance class, or once per taxon to one value per taxon.
#'
#' @name per_taxon
#' @param x The parameter values.
#' @param ntaxa The number of taxa in each abundance class.
per_taxon = function(x, ntaxa) {
  if (length(x) %in% c(1, length(ntaxa))) {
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
    return(x / rowSums(x))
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
#' \deqn{\eta_{ijt} = \alpha_j + b_{ij} + u_{ijt} + m_j(t) + g_i \delta_j(t) + (t - 1) \mathbf{x}_i^\top \boldsymbol{\beta}}
#'
#' where \eqn{\alpha_j} is the log baseline abundance, \eqn{b_{ij}} is a persistent individual effect, \eqn{u_{ijt}}
#' is a stationary first-order autoregressive process within each individual, \eqn{m_j(t)} is an optional shared
#' temporal trend, \eqn{g_i \delta_j(t)} is an optional difference between populations (constant in level or varying
#' in trajectory shape), and \eqn{(t - 1)\mathbf{x}_i^\top\boldsymbol{\beta}} is an optional covariate slope.
#' Overdispersed latent abundances are drawn as \eqn{\lambda_{ijt} = \exp(\eta_{ijt}) G_{ijt}} with
#' \eqn{G_{ijt} \sim \mathrm{Gamma}(\kappa, 1/\kappa)}, and sequencing read counts are drawn from a multinomial
#' distribution with sample-specific log-normal library depth independent of latent abundance.
#'
#' @name sim_microbiome
#' @param n Integer vector giving the number of individuals in each population (length 1 or 2).
#' @param taxa Number of microbial taxa to simulate.
#' @param prop Proportion of taxa in the low, medium, and high abundance classes.
#' @param mean Baseline relative abundance of each abundance class (or of each taxon).
#' @param time Number of time points to simulate.
#' @param sd_subject Standard deviation of the persistent individual effect on the log scale.
#' @param sd_ar Standard deviation of the autocorrelated within-individual variation on the log scale.
#' @param rho Lag one autocorrelation of the within-individual variation.
#' @param shape Shape parameter of the Gamma overdispersion distribution (mean 1).
#' @param depth Length two vector giving the median number of reads per sample and its log-scale standard deviation.
#' @param trend_taxa Indices of taxa that change over time in every individual.
#' @param trend_size Log-scale size of the shared temporal change for each taxon in `trend_taxa`.
#' @param effect Type of difference between populations: `"none"`, `"level"` (constant over time), or `"shape"`
#'   (a linear trajectory difference averaging to zero over time).
#' @param effect_taxa Indices of taxa that differ between populations.
#' @param effect_size Log-scale magnitude of the difference (scalar or vector matching `effect_taxa`). For `"shape"`
#'   this is the root mean square difference over time.
#' @param effect_sign Optional vector of signs (`+1`/`-1`) for `effect_taxa`. Defaults to alternating `+1, -1`.
#' @param beta Optional `data.frame` of individual-level covariates (one row per simulated individual).
#' @param covar Optional numeric vector of log-scale slopes per time point matching the columns of `model.matrix` for `beta`.
#' @param covar_taxa Indices of taxa affected by `beta` and `covar`. Defaults to the medium and high abundance taxa
#'   (applying an identical shift to all taxa cancels out under compositional closure).
#' @param transform Compositional transformation applied to simulated counts: `"clr"`, `"ilr"`, or `"tss"`.
#' @param pseudocount Positive pseudocount added to counts before log-ratio transformation.
#' @return A list with `count`, `compositional`, `group`, `class`, and `truth`. When `time == 1`, `count` and
#'   `compositional` are matrices; when `time > 1`, they are lists of matrices (one per time point).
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
  trend_taxa = NULL,
  trend_size = NULL,
  effect = c("none", "level", "shape"),
  effect_taxa = NULL,
  effect_size = 0,
  effect_sign = NULL,
  beta = NULL,
  covar = NULL,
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
    trend_taxa = trend_taxa,
    trend_size = trend_size,
    effect = effect,
    effect_taxa = effect_taxa,
    effect_size = effect_size,
    pseudocount = pseudocount
  )

  p = sum(n)
  group = rep(seq_along(n), times = n)

  ntaxa = round(taxa * prop)
  class_names = if (length(ntaxa) == 3L) {
    c("low", "mid", "high")
  } else {
    paste0("class_", seq_along(ntaxa))
  }
  class = rep(class_names, times = ntaxa)
  taxa = sum(ntaxa)
  n_cells = p * taxa
  alpha = log(per_taxon(mean, ntaxa))

  # order taxa from highest to lowest baseline abundance so multinomial sampling exhausts reads early
  ord = order(alpha, decreasing = TRUE)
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

  # optional individual-level covariate slope on log scale for selected taxa
  has_slope = !is.null(beta) && !is.null(covar)
  if (has_slope) {
    if (nrow(beta) != p) {
      stop("Number of rows in beta must equal sum(n)", call. = FALSE)
    }

    design = stats::model.matrix(
      stats::reformulate(colnames(beta), intercept = FALSE),
      data = beta
    )
    if (length(covar) != ncol(design)) {
      stop(
        "Length of covar does not match ncol in model.matrix(beta)",
        call. = FALSE
      )
    }

    target_taxa = if (is.null(covar_taxa)) {
      which(class != class_names[1L])
    } else {
      covar_taxa
    }
    if (length(target_taxa) == 0L || length(target_taxa) == taxa) {
      stop(
        "covar_taxa must select a proper non-empty subset of taxa",
        call. = FALSE
      )
    }

    slope = matrix(0, nrow = p, ncol = taxa)
    slope[, target_taxa] = drop(design %*% covar)
  }

  # expected log abundance of every taxon at every time point in each population
  truth = lapply(seq_along(n), function(g) alpha + trend + delta * (g == 2L))

  # persistent individual effect and streamed stationary AR(1) within-individual process
  if (sd_subject == 0) {
    subject = matrix(0, nrow = p, ncol = taxa)
  } else {
    subject = stats::rnorm(n_cells, sd = sd_subject)
    dim(subject) = c(p, taxa)
  }

  ar_t = if (sd_ar == 0) numeric(n_cells) else stats::rnorm(n_cells, sd = sd_ar)
  ar_sd = sd_ar * sqrt(1 - rho^2)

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
      ar_t = if (ar_sd == 0) rho * ar_t else rho * ar_t + stats::rnorm(n_cells, sd = ar_sd)
    }

    pop_mean = if (static_pop) {
      pop_mean_const
    } else if (same_pop) {
      rep(truth[[1L]][, t], each = p)
    } else {
      do.call(rbind, lapply(truth, function(m) m[, t]))[group, , drop = FALSE]
    }

    eta = (subject + ar_t) + pop_mean
    if (has_slope) {
      eta = eta + (t - 1) * slope
    }

    # Gamma overdispersion around the individual expected abundance exp(eta); Gamma(1, 1) == Exp(1)
    gamma_draw = if (unit_shape) {
      stats::rexp(n_cells)
    } else {
      stats::rgamma(n_cells, shape = shape_arg, scale = scale_arg)
    }
    lambda = exp(eta) * gamma_draw

    # independent sample-specific sequencing depth, followed by multinomial sampling
    log_reads = if (depth_sd == 0) rep(log_depth0, p) else stats::rnorm(p, mean = log_depth0, sd = depth_sd)
    reads = as.integer(pmax(1L, round(exp(log_reads))))

    t_lambda = t(lambda[, ord, drop = FALSE])
    counts_ord = matrix(
      unlist(
        lapply(seq_len(p), function(x) stats::rmultinom(1L, size = reads[x], prob = t_lambda[, x])),
        recursive = FALSE,
        use.names = FALSE
      ),
      nrow = p,
      ncol = taxa,
      byrow = TRUE
    )
    timepoint[[t]] = counts_ord[, inv_ord, drop = FALSE]
  }

  if (time == 1) {
    out = timepoint[[1]]
    return(list(
      count = out,
      compositional = transform_counts(out, transform, pseudocount = pseudocount),
      group = group,
      class = class,
      truth = truth
    ))
  }

  list(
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
  trend_taxa = NULL,
  trend_size = NULL,
  effect = c("none", "level", "shape"),
  effect_taxa = NULL,
  effect_size = 0,
  effect_sign = NULL,
  beta = NULL,
  covar = NULL,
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
    trend_taxa = trend_taxa,
    trend_size = trend_size,
    effect = effect,
    effect_taxa = effect_taxa,
    effect_size = effect_size,
    effect_sign = effect_sign,
    beta = beta,
    covar = covar,
    covar_taxa = covar_taxa,
    transform = transform,
    pseudocount = pseudocount
  )
}
