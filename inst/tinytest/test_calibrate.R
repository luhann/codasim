set.seed(2026)

# longitudinal parameter recovery & RNG preservation ===================================================================
syn = sim_cohort(n = 60, taxa = 1500, time = 8)
syn_mat = do.call(rbind, syn$count)
syn_subj = rep(seq_len(60L), times = 8L)
syn_time = rep(seq_len(8L), each = 60L)

set.seed(999)
seed_before = .Random.seed
cal_tax = calibrate_cohort(syn_mat, subject = syn_subj, time = syn_time, resolution = "taxon")
expect_equal(.Random.seed, seed_before)

expect_true(inherits(cal_tax, "codasim_calibration"))
expect_equal(cal_tax$params$n, 60L)
expect_equal(cal_tax$params$time, 8L)
expect_equal(length(cal_tax$class), cal_tax$params$taxa)
expect_true(cal_tax$params$taxa > cal_tax$diagnostics$n_observed_taxa)
expect_true(abs(cal_tax$params$depth[1L] - 20900) / 20900 < 0.12)
expect_true(abs(cal_tax$params$depth[2L] - 0.33) < 0.08)
expect_true(cal_tax$params$sd_ar > 0.4 && cal_tax$params$sd_ar < 1.4)
expect_true(cal_tax$params$rho > 0.3 && cal_tax$params$rho < 0.9)
expect_true(cal_tax$params$shape > 0.35 && cal_tax$params$shape < 1.6)
expect_true(cal_tax$params$rho_presence > 0.15 && cal_tax$params$rho_presence < 0.85)

# class resolution collapses non-core classes to scalars while keeping per-taxon core vector
cal_cls = calibrate_cohort(syn_mat, subject = syn_subj, time = syn_time, resolution = "class")
expect_equal(length(cal_cls$params$mean$transient), 1L)
expect_equal(length(cal_cls$params$presence$transient), 1L)
expect_true(length(cal_cls$params$mean$core) >= 1L)

# print method runs cleanly and returns invisibly
out_txt = capture.output({
  ret = print(cal_cls)
})
expect_true(any(grepl("codasim cohort calibration", out_txt)))
expect_true(inherits(ret, "codasim_calibration"))

# sim_calibrated reproduces cohort dimensions, supports overrides, and rescales when `taxa` is overridden ==============
sim1 = sim_calibrated(cal_tax, n = 20, time = 3)
expect_equal(length(sim1$count), 3L)
expect_equal(dim(sim1$count[[1L]]), c(20L, cal_tax$params$taxa))

core_idx = which(cal_tax$class == "core")
sim_da = sim_calibrated(
  cal_tax,
  n = c(30, 30),
  time = 1,
  effect = "level",
  effect_taxa = core_idx,
  effect_size = log(2),
  effect_sign = 1
)
expect_equal(dim(sim_da$count), c(60L, cal_tax$params$taxa))
expect_equal(sim_da$group, rep(c(1L, 2L), each = 30L))

sim_rescaled = sim_calibrated(cal_tax, n = 15, taxa = 1000, time = 2)
expect_equal(dim(sim_rescaled$count[[1L]]), c(15L, 1000L))

# metadata lookup, Date times, taxa_are_rows, inflate_rare = FALSE, and cross-sectional fallback =======================
dense = sim_microbiome(n = 40, taxa = 80, prop = c(0.6, 0.3, 0.1), mean = c(15, 200, 4000), time = 4)
dense_mat = do.call(rbind, dense$count)
n_obs_dense = sum(colSums(dense_mat) > 0)
meta_df = data.frame(
  pid = paste0("P", rep(seq_len(40L), times = 4L)),
  visit_date = format(as.Date("2026-01-01") + (rep(seq_len(4L), each = 40L) - 1L) * 30L, "%Y/%m/%d"),
  stringsAsFactors = FALSE
)
cal_meta = calibrate_cohort(
  t(dense_mat),
  subject = "pid",
  time = "visit_date",
  meta = meta_df,
  step = 30,
  taxa_are_rows = TRUE,
  inflate_rare = FALSE
)
expect_equal(cal_meta$params$taxa, n_obs_dense)
expect_equal(cal_meta$params$n, 40L)
expect_equal(cal_meta$params$time, 4L)

# cross-sectional table (no subject / time) and small-N adaptive rare-band censoring (n < 100)
cs_mat = dense$count[[1L]]
cal_cs = calibrate_cohort(cs_mat, inflate_rare = FALSE)
expect_false(cal_cs$diagnostics$longitudinal)
expect_equal(cal_cs$params$time, 1L)
expect_equal(cal_cs$params$rho_presence, 0)
expect_equal(cal_cs$params$subject_presence, 0)
sim_cs = sim_calibrated(cal_cs, n = 25)
expect_true(is.matrix(sim_cs$count))
expect_equal(nrow(sim_cs$count), 25L)

small_n_raw = sim_cohort(n = 25, taxa = 800, time = 1)$count
cal_small_n = calibrate_cohort(small_n_raw)
expect_true("transient" %in% cal_small_n$class_summary$class)
expect_true(cal_small_n$diagnostics$n_unseen_taxa > 0L)

# empty-sample warning and input validation ============================================================================
mat_with_zero_row = rbind(cs_mat, 0L)
expect_warning(calibrate_cohort(mat_with_zero_row, inflate_rare = FALSE), "empty sample")
expect_error(calibrate_cohort(matrix(-1, nrow = 4, ncol = 4)))
expect_error(calibrate_cohort(cs_mat, subject = 1:3))
expect_error(calibrate_cohort(cs_mat, step = -5))
expect_error(sim_calibrated(list(params = list())))
