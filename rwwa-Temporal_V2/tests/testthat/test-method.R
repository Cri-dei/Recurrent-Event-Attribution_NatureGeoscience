# Tests for the method: thresholds, logistic fits, probability ratios, bootstrap and ensembles
# make_synthetic() is defined in helper-synthetic.R

test_that("prob_k_in_n matches the binomial distribution and reduces to p for n = k = 1", {
  expect_equal(prob_k_in_n(0.2, n = 1, k = 1), 0.2)
  expect_equal(prob_k_in_n(0.2, n = 5, k = 1), 1 - 0.8^5)
  expect_equal(prob_k_in_n(0.2, n = 5, k = 2, exact = T), choose(5, 2) * 0.2^2 * 0.8^3)
  expect_error(prob_k_in_n(0.2, n = 5, k = 6))
})

test_that("stationary thresholds match direct quantiles", {
  df <- make_synthetic()

  m_tx <- fit_threshold(df, "tx", dist = "gev", rp = 5)
  p <- extRemes::fevd(df$tx, type = "GEV")$results$par
  q_ext <- extRemes::qevd(1 - 1/5, loc = p["location"], scale = p["scale"], shape = p["shape"])
  expect_equal(m_tx$threshold, unname(q_ext), tolerance = 0.02)

  # lower tail of a normal: MLE sd uses n, not n-1
  m_pe <- fit_threshold(df, "pe", dist = "norm", rp = 5, lower = T)
  sd_mle <- sqrt(mean((df$pe - mean(df$pe))^2))
  expect_equal(m_pe$threshold, qnorm(1/5, mean(df$pe), sd_mle), tolerance = 1e-3)
})

test_that("exceedances flags upper/lower tails and compound years correctly", {
  df <- make_synthetic()
  exc <- exceedances(df, varnm = c("tx", "pe"), dist = c("gev", "norm"), rp = 5, lower = c(F, T))
  thr <- attr(exc, "thresholds")

  expect_equal(attr(exc, "excnm"), c("exc_tx", "exc_pe", "exc_compound"))
  expect_equal(exc$exc_tx, as.integer(df$tx > thr["tx", "threshold"]))
  expect_equal(exc$exc_pe, as.integer(df$pe < thr["pe", "threshold"]))
  expect_equal(exc$exc_compound, exc$exc_tx * exc$exc_pe)
  expect_equal(thr["compound", "n_exc"], sum(exc$exc_compound))
})

test_that("temporal_ests is consistent with the binomial and Bernoulli ratios", {
  df <- make_synthetic()
  exc <- exceedances(df, varnm = c("tx", "pe"), dist = c("gev", "norm"), rp = 5, lower = c(F, T))
  mdl <- fit_logistic(exc, "exc_tx", covnm = "gmst")

  cov_f <- data.frame(gmst = 1.0)
  cov_cf <- data.frame(gmst = -0.2)
  ests <- temporal_ests(mdl, cov_f, cov_cf, n = 5, k = 1:4)

  expect_equal(unname(ests["PR_bern"]), unname(ests["p_f"] / ests["p_cf"]))
  P_f <- prob_k_in_n(ests[["p_f"]], n = 5, k = 1:4)
  P_cf <- prob_k_in_n(ests[["p_cf"]], n = 5, k = 1:4)
  expect_equal(unname(ests[paste0("PR_k", 1:4)]), P_f / P_cf)
  # warming increases the frequency of hot exceedances, more so for rarer recurrences
  expect_true(all(diff(ests[paste0("PR_k", 1:4)]) > 0))
})

test_that("multiple counterfactual climates are labelled by row name", {
  df <- make_synthetic()
  exc <- exceedances(df, varnm = "tx", dist = "gev", rp = 5)
  mdl <- fit_logistic(exc, "exc_tx")
  cov_cf <- data.frame(gmst = c(-0.2, 0.4), row.names = c("hist", "mid"))
  ests <- temporal_ests(mdl, data.frame(gmst = 1.0), cov_cf, n = 5, k = 2)
  expect_true(all(c("PR_k2_hist", "PR_k2_mid", "PR_bern_hist", "PR_bern_mid") %in% names(ests)))
})

test_that("temporal_boot_ci returns well-formed intervals", {
  df <- make_synthetic()
  cov_f <- df[df$year == 2018, "gmst", drop = F]
  cov_cf <- cov_f - 1.2
  res <- temporal_boot_ci(df, varnm = c("tx", "pe"), dist = c("gev", "norm"), rp = 5, lower = c(F, T),
                          cov_f = cov_f, cov_cf = cov_cf, n = 5, k = 1:4, nsamp = 50)

  expect_equal(colnames(res), c("est", "2.5%", "97.5%"))
  expect_equal(unname(res["n", 2]), 50)
  expect_true(all(c("tx:PR_k2", "pe:PR_k2", "compound:PR_k2", "tx:threshold") %in% rownames(res)))

  pr <- res[grepl("^tx:PR", rownames(res)), ]
  expect_true(all(pr[, "2.5%"] <= pr[, "97.5%"]))
  expect_true(all(pr[, "est"] > 1))
})

test_that("both bootstrap types run and share the point estimates", {
  df <- make_synthetic()
  cov_f <- df[df$year == 2018, "gmst", drop = F]
  run <- function(type, ...) {
    temporal_boot_ci(df, varnm = c("tx", "pe"), dist = c("gev", "norm"), rp = 5, lower = c(F, T),
                     cov_f = cov_f, cov_cf = cov_f - 1.2, n = 5, k = 1:4, nsamp = 30, boot_type = type, ...)
  }
  res <- lapply(setNames(nm = c("nonparametric", "parametric")), run)

  for (type in names(res)) {
    expect_equal(attr(res[[type]], "boot_type"), type)
    expect_equal(unname(res[[type]]["n", 2]), 30)
  }
  # parametric holds the thresholds fixed; nonparametric refits them on each resample
  thr_p <- res$parametric["tx:threshold", ]
  expect_equal(unname(thr_p[2:3]), rep(unname(thr_p[1]), 2))
  thr_np <- res$nonparametric["tx:threshold", ]
  expect_lt(unname(thr_np[2]), unname(thr_np[3]))
  expect_equal(res$parametric[, "est"], res$nonparametric[, "est"])
  expect_error(run("coefficients"))

  # point estimates match a direct fit to the binary dataset
  bin <- attr(res$parametric, "binary_data")
  m <- glm(exc_compound ~ gmst, data = bin, family = binomial)
  expect_equal(unname(res$parametric["compound:beta_gmst", "est"]), unname(coef(m)["gmst"]))
})

test_that("both bootstrap types vary the fitted logistic slope", {
  df <- make_synthetic()
  cov_f <- df[df$year == 2018, "gmst", drop = F]
  run <- function(type) temporal_boot_ci(df, varnm = "tx", dist = "gev", rp = 5, cov_f = cov_f, cov_cf = cov_f - 1.2,
                                         n = 5, k = 2, nsamp = 200, boot_type = type, return_sample = T)
  s_np <- run("nonparametric"); s_p <- run("parametric")
  expect_equal(dim(s_np), dim(s_p))
  # both vary the fitted slope across samples
  expect_gt(sd(s_np["tx:beta_gmst", ], na.rm = T), 0)
  expect_gt(sd(s_p["tx:beta_gmst", ], na.rm = T), 0)
})

test_that("temporal_ensemble summarises single-member and pooled estimates across members", {
  members <- setNames(lapply(1:6, function(s) make_synthetic(seed = s)), paste0("m", 1:6))
  ens <- temporal_ensemble(members, varnm = c("tx", "pe"), dist = c("gev", "norm"), rp = 5, lower = c(F, T),
                           ev_year = 2018, delta_cf = -1.2, n = 5, k = 1:4, ci = 0.9)

  expect_equal(dim(ens$single)[1], 6)
  expect_equal(colnames(ens$single_summary), c("median", "5%", "95%"))
  expect_true(all(c("compound:PR_k2", "tx:PR_bern") %in% rownames(ens$single_summary)))

  # each row is the single-dataset analysis of that member, at its own 2018 covariate
  cov_f1 <- members$m1[members$m1$year == 2018, "gmst", drop = F]
  est1 <- temporal_attr_ests(members$m1, varnm = c("tx", "pe"), dist = c("gev", "norm"), rp = 5, lower = c(F, T),
                             cov_f = cov_f1, cov_cf = cov_f1 - 1.2, n = 5, k = 1:4)
  expect_equal(ens$single["m1", names(est1)], est1)

  # pooled: one model per event, evaluated for every member
  expect_equal(names(ens$pooled_models), c("tx", "pe", "compound"))
  expect_equal(dim(ens$pooled)[1], 6)
  expect_length(unique(ens$pooled[, "tx:beta_gmst"]), 1)

  # several counterfactuals are labelled with the names of delta_cf
  ens2 <- temporal_ensemble(members[1:2], varnm = "tx", dist = "gev", rp = 5, ev_year = 2018,
                            delta_cf = c("hist" = -1.2, "2000" = -0.5), n = 5, k = 2, pooled = F)
  expect_true(all(c("tx:PR_k2_hist", "tx:PR_k2_2000") %in% colnames(ens2$single)))
  expect_null(ens2$pooled)
})

test_that("PR curves equal 1 at the reference", {
  members <- setNames(lapply(1:6, function(s) make_synthetic(seed = s)), paste0("m", 1:6))
  ens <- temporal_ensemble(members, varnm = c("tx", "pe"), dist = c("gev", "norm"), rp = 5, lower = c(F, T),
                           ev_year = 2018, delta_cf = -1.2, n = 5, k = 1:4)

  # evaluating at member 1's own reference gives ratios of exactly 1 for that member
  ref1 <- ens$covs$m1$cov_cf$gmst
  one <- temporal_ensemble(members["m1"], varnm = c("tx", "pe"), dist = c("gev", "norm"), rp = 5, lower = c(F, T),
                           ev_year = 2018, delta_cf = -1.2, n = 5, k = 1:4, pooled = F)
  cv1 <- temporal_pr_curves(one, n = 5, k = 1:4, cov_seq = ref1)
  expect_equal(cv1$median, rep(1, nrow(cv1)))

  cv <- temporal_pr_curves(ens, n = 5, k = 1:4)
  expect_setequal(unique(cv$curve), c(paste0("k", 1:4), "bern"))
  expect_setequal(unique(cv$type), c("single", "pooled"))
  expect_true(all(cv$lower <= cv$upper, na.rm = T))
  # warming above the reference increases hot exceedances, more so for larger k
  hot <- cv[cv$event == "tx" & cv$type == "single" & cv$cov == max(cv$cov), ]
  expect_true(all(diff(hot$median[match(paste0("k", 1:4), hot$curve)]) > 0))
})

test_that("ggplot logistic fits are built for all events", {
  skip_if_not_installed("ggplot2")
  members <- setNames(lapply(1:4, function(s) make_synthetic(seed = s)), paste0("m", 1:4))
  ens <- temporal_ensemble(members, varnm = c("tx", "pe"), dist = c("gev", "norm"), rp = 5, lower = c(F, T),
                           ev_year = 2018, delta_cf = -1.2, n = 5, k = 1:2)
  exc <- exceedances(make_synthetic(seed = 9), varnm = c("tx", "pe"), dist = c("gev", "norm"), rp = 5, lower = c(F, T))
  obs <- list(TX = fit_logistic(exc, "exc_tx"), PE = fit_logistic(exc, "exc_pe"), BIV = fit_logistic(exc, "exc_compound"))
  fits <- suppressMessages(plot_logistic_fits(ens, obs_mdls = obs, remove_problematic = F))
  expect_s3_class(fits$plot, "ggplot")
  expect_setequal(as.character(fits$slopes$type), c("PE", "TX", "BIV"))
  expect_setequal(levels(fits$median_curves$type), c("PE", "TX", "BIV"))
  pdf(NULL); expect_silent(print(fits$plot)); dev.off()
})

test_that("block bootstrap indices are valid", {
  set.seed(3)
  idx <- boot_index(70, block_length = 5)
  expect_length(idx, 70)
  expect_true(all(idx >= 1 & idx <= 70))
})

