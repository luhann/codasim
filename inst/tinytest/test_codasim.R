set.seed(2026)

# dimensions ===========================================================================================================
x = sim_microbiome(n = 50, taxa = 100)
expect_equal(dim(x$count), c(50L, 100L))
expect_equal(unname(rowSums(x$compositional)), rep(0, 50))
expect_equal(dim(sim_microbiome(n = 10, taxa = 100, mean = seq_len(100))$count), c(10L, 100L))

long = sim_microbiome(n = c(20, 10), taxa = 100, time = 4, effect = "level", effect_taxa = 96:100, effect_size = 2)
expect_equal(length(long$count), 4L)
expect_true(all(vapply(long$count, function(m) identical(dim(m), c(30L, 100L)), logical(1))))
expect_equal(long$group, rep(c(1L, 2L), times = c(20L, 10L)))

# compositional sequencing depth =======================================================================================
# total read counts follow the specified depth distribution regardless of abundance shifts
d1 = rowSums(sim_microbiome(n = 500, taxa = 100, depth = c(20900, 0.33))$count)
d2 = rowSums(sim_microbiome(n = 500, taxa = 100, mean = c(5, 300, 200000), depth = c(20900, 0.33))$count)
expect_true(abs(median(d1) - 20900) / 20900 < 0.1)
expect_true(abs(median(d2) - 20900) / 20900 < 0.1)

# longitudinal dependence ==============================================================================================
lag_cor = function(rho) {
  y = sim_microbiome(n = 1000, taxa = 100, prop = c(0.80, 0.15, 0.05), time = 2, sd_subject = 0, rho = rho)$count
  mean(diag(cor(log1p(y[[1]][, 96:100]), log1p(y[[2]][, 96:100]))))
}
expect_true(lag_cor(0.6) > 0.3)
expect_true(abs(lag_cor(0)) < 0.1)

# marginal sparsity is stationary over time when no trend is specified
y = sim_microbiome(n = 1000, taxa = 100, time = 5)$count
expect_true(abs(mean(y[[1]] == 0) - mean(y[[5]] == 0)) < 0.02)

# population differences (level and shape) =============================================================================
y_lvl = sim_microbiome(
  n = c(500, 500),
  taxa = 100,
  prop = c(0.80, 0.15, 0.05),
  time = 4,
  effect = "level",
  effect_taxa = 100,
  effect_size = 2,
  effect_sign = 1
)
ratio = sapply(y_lvl$count, function(m) mean(log1p(m[501:1000, 100])) - mean(log1p(m[1:500, 100])))
expect_true(all(ratio > 0.5))

y_shp = sim_microbiome(
  n = c(500, 500),
  taxa = 100,
  prop = c(0.80, 0.15, 0.05),
  time = 6,
  effect = "shape",
  effect_taxa = 100,
  effect_size = 3,
  effect_sign = 1
)
diff_t1 = mean(log1p(y_shp$count[[1]][501:1000, 100])) - mean(log1p(y_shp$count[[1]][1:500, 100]))
diff_t6 = mean(log1p(y_shp$count[[6]][501:1000, 100])) - mean(log1p(y_shp$count[[6]][1:500, 100]))
expect_true(diff_t1 < -0.5 && diff_t6 > 0.5)

# covariates ===========================================================================================================
covariates = data.frame(grp = factor(rep(c("a", "b"), each = 200)), age = runif(400))
y_cov_t1 = sim_microbiome(
  n = 400,
  taxa = 100,
  prop = c(0.80, 0.15, 0.05),
  time = 1,
  covar = covariates["grp"],
  beta = c(0, 1.5),
  covar_taxa = 100
)
expect_true(mean(log1p(y_cov_t1$count[201:400, 100])) - mean(log1p(y_cov_t1$count[1:200, 100])) > 0.8)
expect_equal(dim(y_cov_t1$truth_covar), c(400L, 100L))
expect_equal(unique(y_cov_t1$truth_covar[201:400, 100]), 1.5)

y_cov = sim_microbiome(
  n = 400,
  taxa = 100,
  prop = c(0.80, 0.15, 0.05),
  time = 3,
  covar = covariates["grp"],
  beta = c(0, 1.5),
  covar_taxa = 100
)$count
expect_true(mean(log1p(y_cov[[1]][201:400, 100])) - mean(log1p(y_cov[[1]][1:200, 100])) > 0.8)
expect_true(mean(log1p(y_cov[[3]][201:400, 100])) - mean(log1p(y_cov[[3]][1:200, 100])) > 0.8)

expect_warning(
  sim_microbiome(n = 400, taxa = 100, time = 3, covar = covariates, beta = c(0, 0.5, 0.1)),
  "compositional closure"
)
expect_silent(
  sim_microbiome(n = 400, taxa = 100, time = 3, covar = covariates, beta = c(0, 0.5, 0.1), covar_taxa = 98:99)
)

# taxon-specific matrix beta: balanced shifts across >50% of baseline abundance do not warn
beta_bal = rbind(
  grpa = c(0, 0, 0, 0),
  grpb = c(1.2, -1.2, 1.2, -1.2),
  age = c(0.4, 0, -0.4, 0)
)
expect_silent(
  y_cov_bal <- sim_microbiome(
    n = 400,
    taxa = 100,
    prop = c(0.80, 0.15, 0.05),
    time = 1,
    covar = covariates,
    beta = beta_bal,
    covar_taxa = 97:100
  )
)
expect_equal(
  y_cov_bal$truth_covar[, 97:100],
  unname(model.matrix(~ 0 + grp + age, data = covariates) %*% beta_bal)
)
expect_true(mean(log1p(y_cov_bal$count[201:400, 97])) - mean(log1p(y_cov_bal$count[1:200, 97])) > 0.6)
expect_true(mean(log1p(y_cov_bal$count[201:400, 98])) - mean(log1p(y_cov_bal$count[1:200, 98])) < -0.6)

# net-imbalanced matrix beta covering >50% of baseline abundance still warns
expect_warning(
  sim_microbiome(
    n = 100,
    taxa = 100,
    prop = c(0.80, 0.15, 0.05),
    covar = data.frame(x = rnorm(100)),
    beta = matrix(c(1, 1, 1, 1), nrow = 1),
    covar_taxa = 97:100
  ),
  "compositional closure"
)
expect_error(
  sim_microbiome(n = 400, taxa = 100, covar = covariates, beta = matrix(0.5, nrow = 2, ncol = 2), covar_taxa = 99:100)
)
expect_error(
  sim_microbiome(n = 400, taxa = 100, covar = covariates, beta = matrix(0.5, nrow = 3, ncol = 3), covar_taxa = 99:100)
)
expect_error(
  sim_microbiome(n = 400, taxa = 100, covar = covariates, beta = array(0.5, dim = c(3, 2, 1)), covar_taxa = 99:100)
)
expect_error(sim_microbiome(n = 400, taxa = 100, covar = covariates))
expect_error(sim_microbiome(n = 400, taxa = 100, beta = c(0, 0.5, 0.1)))
expect_error(sim_microbiome(n = 10, taxa = 100, time = 2, covar = covariates, beta = c(0, 0.5, 0.1)))
expect_error(sim_microbiome(n = 400, taxa = 100, time = 2, covar = covariates, beta = c(0, 0.5, 0.1), covar_taxa = 1:100))
expect_error(sim_microbiome(n = 400, taxa = 100, covar = covariates, beta = c(0, 0.5, 0.1), covar_taxa = 101))
expect_error(sim_microbiome(n = c(10, 10, 10), taxa = 100))
expect_error(sim_microbiome(n = c(10, 10), taxa = 100, effect = "level", effect_taxa = 101, effect_size = 1))
expect_error(sim_microbiome(n = 10, taxa = 100, time = 3, trend_taxa = 0, trend_size = 1))

# transformations & sim_trajectories wrapper ===========================================================================
x = sim_microbiome(n = 20, taxa = 100, transform = "ilr", pseudocount = 10)
expect_equal(dim(x$compositional), c(20L, 99L))
expect_equal(unname(rowSums(sim_microbiome(n = 20, taxa = 100, transform = "tss")$compositional)), rep(1, 20))

# the ilr coordinates preserve the Aitchison distance of the clr coordinates
z = log(x$count + 10)
z = z - rowMeans(z)
expect_equal(as.vector(dist(x$compositional)), as.vector(dist(z)))

traj = sim_trajectories()
expect_equal(length(traj$count), 12L)
expect_equal(dim(traj$count[[1]]), c(75L, 100L))

# presence layer, per-class lists, and sim_cohort wrapper ==============================================================
expect_false("present" %in% names(x))
expect_false("present" %in% names(traj))

# marginal presence matches pi at t = 1 and t > 1, and lag-k persistence matches latent Gaussian orthant probability
bvn_cond = function(pi_val, r) {
  c_th = qnorm(1 - pi_val)
  s = sqrt(1 - r^2)
  integrate(function(v) dnorm(v) * pnorm((r * v - c_th) / s), lower = c_th, upper = Inf)$value / pi_val
}

pi_low = 0.04
rho_z = 0.60
tau_z = 0.30
s_pres = sim_microbiome(
  n = 1500,
  taxa = 50,
  prop = c(rare = 0.80, core = 0.20),
  mean = list(50, c(rep(2000, 9), 10000)),
  time = 7,
  presence = c(pi_low, 1),
  rho_presence = c(rho_z, 0),
  subject_presence = c(tau_z, 0)
)
expect_equal(unique(s_pres$class), c("rare", "core"))
expect_equal(s_pres$truth_presence, c(rep(pi_low, 40), rep(1, 10)))

rare_cols = s_pres$class == "rare"
z1 = s_pres$present[[1]][, rare_cols]
z2 = s_pres$present[[2]][, rare_cols]
z7 = s_pres$present[[7]][, rare_cols]
expect_true(abs(mean(z1) - pi_low) < 0.01)
expect_true(abs(mean(z7) - pi_low) < 0.01)

r_lag1 = tau_z + (1 - tau_z) * rho_z
r_lag6 = tau_z + (1 - tau_z) * (rho_z^6)
expect_true(abs(sum(z1 & z2) / sum(z1) - bvn_cond(pi_low, r_lag1)) < 0.03)
expect_true(abs(sum(z1 & z7) / sum(z1) - bvn_cond(pi_low, r_lag6)) < 0.03)

# absent cells are strictly structural zeros
expect_true(all(s_pres$count[[1]][!s_pres$present[[1]]] == 0L))

# rho_presence = 0 and subject_presence = 0 gives independent presence over time
s_iid = sim_microbiome(
  n = 1500,
  taxa = 50,
  prop = c(0.8, 0.2),
  mean = c(50, 5000),
  time = 2,
  presence = c(0.05, 1)
)
r_iid = s_iid$class == "class_1"
expect_true(abs(sum(s_iid$present[[1]][, r_iid] & s_iid$present[[2]][, r_iid]) / sum(s_iid$present[[1]][, r_iid]) - 0.05) < 0.02)

# non-exact taxa * prop rounding preserves requested taxa count, and covar_taxa defaults to non-rare classes
expect_equal(ncol(sim_microbiome(n = 5, taxa = 101, prop = c(0.33, 0.33, 0.34))$count), 101L)
cov_df = data.frame(x = rnorm(20))
expect_warning(
  s_cov_def <- sim_microbiome(
    n = 20,
    taxa = 100,
    prop = c(transient = 0.85, coloniser = 0.10, common = 0.03, core = 0.02),
    mean = c(20, 100, 400, 5000),
    presence = c(0.002, 0.03, 0.25, 0.85),
    time = 2,
    covar = cov_df,
    beta = 0.5
  ),
  "compositional closure"
)
expect_equal(which(s_cov_def$truth_covar[1, ] != 0), 96:100)

# empty-sample guard warns and avoids NaNs under all transformations
expect_warning(e_tss <- sim_microbiome(n = 150, taxa = 8, prop = 1, mean = 1, presence = 0.05, transform = "tss"))
expect_false(anyNA(e_tss$compositional))
expect_true(is.integer(e_tss$count))

# argument validation for presence parameters and per-class lists
expect_error(sim_microbiome(n = 5, presence = 0))
expect_error(sim_microbiome(n = 5, rho_presence = 1))
expect_error(sim_microbiome(n = 5, subject_presence = -0.1))
expect_error(sim_microbiome(n = 5, taxa = 20, prop = c(0.5, 0.5), mean = list(1, c(1, 2, 3))))

# sim_cohort wrapper works at default and custom taxa sizes
coh_small = sim_cohort(n = 15, taxa = 300, time = 3)
expect_equal(length(coh_small$count), 3L)
expect_equal(dim(coh_small$count[[1]]), c(15L, 300L))
expect_true(mean(coh_small$count[[1]] == 0) > 0.95)
