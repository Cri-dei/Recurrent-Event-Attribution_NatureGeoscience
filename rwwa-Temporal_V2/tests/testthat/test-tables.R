# Tests for the result tables of the temporal attribution
# make_synthetic() is defined in helper-synthetic.R

make_members <- function(nmem = 4) {
  setNames(lapply(seq_len(nmem), function(i) make_synthetic(seed = 10 + i)), paste0("m", seq_len(nmem)))
}

test_that("format_sig follows the paper's precision rules", {
  expect_equal(format_sig(c(0.1923, 3.414, 27.53, 0.0029, 12345, 0, NA, Inf)),
               c("0.192", "3.41", "27.5", "2.90e-03", "1.23e+04", "0", "-", "Inf"))
})

test_that("temporal_attribution_table uses the Bernoulli row for k = 1 and binomial rows otherwise", {
  df <- make_synthetic()
  cov_f <- df[df$year == 2018, "gmst", drop = F]
  res <- temporal_boot_ci(df, varnm = c("tx", "pe"), dist = c("gev", "norm"), rp = 5, lower = c(F, T),
                          cov_f = cov_f, cov_cf = cov_f - 1.2, n = 5, k = 1:3, nsamp = 20, ci = 0.9,
                          boot_type = "parametric")
  labs <- c(pe = "P-E", tx = "TX90p", compound = "BIV")
  tbl <- temporal_attribution_table(res, labels = labs)

  expect_equal(nrow(tbl), 3 * 3)
  expect_equal(tbl$event[1:3], c("P-E", "TX90p", "BIV"))           # order of 'labels'
  expect_equal(unique(tbl$case), c("k = 1", "k \u2265 2", "k \u2265 3"))
  expect_true(all(c("pf", "pf_p5", "pf_p95", "pcf", "PR", "PR_p5", "PR_p95", "flag") %in% colnames(tbl)))

  r1 <- tbl[tbl$k == 1 & tbl$event == "TX90p", ]
  expect_equal(r1$PR, unname(res["tx:PR_bern", "est"]))
  expect_equal(r1$pf, unname(res["tx:p_f", "est"]))
  r2 <- tbl[tbl$k == 2 & tbl$event == "BIV", ]
  expect_equal(r2$PR, unname(res["compound:PR_k2", "est"]))
  expect_equal(r2$PR_p95, unname(res["compound:PR_k2", "95%"]))

  # without the Bernoulli convention, k = 1 is "at least 1 in n"
  tbl_b <- temporal_attribution_table(res, k1_bernoulli = F)
  expect_equal(tbl_b$PR[tbl_b$k == 1 & tbl_b$event == "tx"], unname(res["tx:PR_k1", "est"]))

  fmt <- format_attribution_table(tbl)
  expect_equal(colnames(fmt), c("k", "Index", "p_f", "p_cf", "PR"))
  expect_match(fmt$PR[1], "^[-0-9.e+Inf]+ \\[[-0-9.e+Inf]+\u2013[-0-9.e+Inf]+\\]$")
  expect_equal(colnames(format_attribution_table(tbl, style = "columns")), c("k", "Index", "p_f", "p_cf", "PR", "PR_p5", "PR_p95"))
})

test_that("ensemble summaries can be recomputed with another interval and are flagged below the floor", {
  ens <- temporal_ensemble(make_members(), varnm = c("tx", "pe"), dist = c("gev", "norm"), rp = 5, lower = c(F, T),
                           ev_year = 2018, delta_cf = -1.2, n = 5, k = 1:3, ci = 0.9)
  s90 <- temporal_ensemble_summary(ens, "single", ci = 0.9)
  expect_equal(s90, ens$single_summary)
  s50 <- temporal_ensemble_summary(ens, "pooled", ci = 0.5)
  expect_equal(colnames(s50), c("median", "25%", "75%"))

  tbl <- temporal_attribution_table(temporal_ensemble_summary(ens, "pooled"), pcf_floor = 1)
  expect_true(all(tbl$flag[!is.na(tbl$pcf)]))
  expect_match(format_attribution_table(tbl)$PR[1], "\u2020$")
})

test_that("logistic_coef_table reports one row per event", {
  df <- make_synthetic()
  exc <- exceedances(df, varnm = c("tx", "pe"), dist = c("gev", "norm"), rp = 5, lower = c(F, T))
  mdls <- list(tx = fit_logistic(exc, "exc_tx"), pe = fit_logistic(exc, "exc_pe"))
  ct <- logistic_coef_table(mdls, labels = c(tx = "TX90p"))
  expect_equal(ct$event, c("TX90p", "pe"))
  expect_equal(ct$beta_gmst[1], signif(unname(coef(mdls$tx)["gmst"]), 3))
  expect_equal(ct$n_years, c(70, 70))
})

test_that("the full pipeline produces and writes every table", {
  df <- make_synthetic()
  tabs <- temporal_attribution_tables(df, make_members(3), varnm = c("tx", "pe"), dist = c("gev", "norm"),
                                      lower = c(F, T), rp = c(5, 10), n = 5, k = 1:3, ev_year = 2018,
                                      delta_cf = -1.2, nsamp = 20, labels = c(pe = "P-E", tx = "TX90p", compound = "BIV"))
  expect_s3_class(tabs, "temporal_tables")
  expect_equal(names(tabs), c("RP5", "RP10"))
  expect_true(all(c("thresholds", "obs", "obs_logistic", "pooled", "single", "pooled_logistic") %in% names(tabs$RP5)))
  expect_output(print(tabs), "RP10")

  d <- file.path(tempdir(), "temporal_tables_test")
  files <- write_temporal_tables(tabs, d)
  expect_true(all(file.exists(files)))
  expect_true(file.exists(file.path(d, "Pooled_RP10.tex")))
  tex <- readLines(file.path(d, "Obs_RP5.tex"))
  expect_true(any(grepl("\\toprule", tex, fixed = T)))
  expect_false(any(grepl("\u2265|\u2013", tex)))
})

test_that("write_latex_table converts scientific notation and special symbols", {
  df <- data.frame(k = c("k = 1", "k = 1", "k \u2265 2"), Index = c("P-E", "BIV", "P-E"),
                   PR = c("2.90e-03 [1.00e-04\u20131.50e+04]", "Inf [3.41\u2013Inf]\u2020", "50%"))
  tex <- write_latex_table(df, group_col = "k")
  body <- tex[grepl("&", tex)]
  expect_true(any(grepl("$2.90 \\times 10^{-3}$", body, fixed = T)))
  expect_true(any(grepl("10^{4}$", body, fixed = T)))
  expect_true(any(grepl("$\\infty$", body, fixed = T)))
  expect_true(any(grepl("$^\\dagger$", body, fixed = T)))
  expect_true(any(grepl("50\\%", body, fixed = T)))
  expect_equal(sum(tex == "\\midrule"), 2)                 # after the header and between k groups
  expect_true(any(grepl("^ & BIV", body)))                 # repeated k shown once
})

test_that("a different return period per variable is supported", {
  df <- make_synthetic()
  tabs <- temporal_attribution_tables(df, varnm = c("tx", "pe"), dist = c("gev", "norm"), lower = c(F, T),
                                      rp = list(5, c(10, 5)), n = 5, k = 1:3, ev_year = 2018, delta_cf = -1.2,
                                      nsamp = 20, labels = c(pe = "P-E", tx = "TX90p", compound = "BIV"))
  expect_equal(names(tabs), c("RP5", "RP10_5"))
  th <- tabs$RP10_5$thresholds
  expect_equal(th$rp[1:2], c(10, 5))
  # TX90p threshold at 10 years is higher than at 5 years, P-E threshold unchanged
  expect_gt(th$threshold[1], tabs$RP5$thresholds$threshold[1])
  expect_equal(th$threshold[2], tabs$RP5$thresholds$threshold[2])
  expect_error(temporal_attribution_tables(df, varnm = c("tx", "pe"), dist = c("gev", "norm"), lower = c(F, T),
                                           rp = list(c(5, 10, 20)), n = 5, ev_year = 2018, delta_cf = -1.2, nsamp = 5))

  d <- file.path(tempdir(), "temporal_tables_mixed")
  write_temporal_tables(tabs, d, formats = "tex")
  tex <- readLines(file.path(d, "Obs_RP10_5.tex"))
  expect_true(any(grepl("TX90p 10 years, P-E 5 years", tex, fixed = T)))
})

test_that("rp_name and rp_caption", {
  expect_equal(rp_name(list(5, c(10, 5), c(5, 5))), c("RP5", "RP10_5", "RP5"))
  expect_equal(rp_caption(5, c("tx", "pe")), "5-year return period")
  expect_equal(rp_caption(c(10, 5), c("tx", "pe"), c(tx = "TX90p")), "Return periods: TX90p 10 years, pe 5 years")
})
