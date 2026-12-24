####################################################################################
# Single-event attribution (k = n = 1) for one growing season (Mi-Me), observations:
#   univariate  TX90p ~ GEV shift with GMST, P-E ~ Normal shift with GMST (lower tail), as in the paper
#               (1_Univariate_Attribution_NonStationay.R)
#   bivariate   t-copula on the non-stationary margins, joint return period of "TX90p >= event AND P-E <= event"
#               (2_Bivariate_Copula_Fit_Selection.R, Bivariate_PR_biv_Bootstrap.R)
# for the event years 2018, 2019, 2020, 2022; factual GMST of the event year, counterfactual GMST - 1.2 degC.
#
# Same inputs as the temporal attribution (Settings_Season.R): observations tx90p_pe_gmst_Mi<Mi>Me<Me>.csv
# (pipeline V13, paper GMST).
#
# Outputs (names end with _Mi<Mi>Me<Me>):
#   Tables/Univariate_attribution<tag>.csv/.tex   event, return period now and in the counterfactual, PR (90% CI)
#   Tables/Bivariate_attribution<tag>.csv/.tex    joint return periods and PR_biv (90% CI, bootstrap of years)
#   Tables/Copula_selection<tag>.csv              AIC of five copulas and PR_biv with each (sensitivity)
#   Plots/Univariate_trend_TX90p<tag>.png, Univariate_trend_PE<tag>.png, Univariate_covtrend_*<tag>.png
#
# Author: Cristina Deidda
####################################################################################

library(rwwa)       # fit_ns, boot_ci, map_to_u, joint_returnperiod, plot_trend, plot_covtrend
library(copula)

# ---- Season ----
Mi <- 4
Me <- 10

pkg_dir <- "C:/Users/Cristina/OneDrive - Vrije Universiteit Brussel/Documents/GitHub_Projects/CompoundAttribution/rwwa-Temporal_V2"
source(file.path(pkg_dir, "paper", "Settings_Season.R"))   # obs_file, tab_dir, fig_dir, out_file(), write_latex_table

# ---- Settings ----
years    <- c(2018, 2019, 2020, 2022)   # events
dT       <- -1.2                        # counterfactual: factual GMST - 1.2 degC
nsamp    <- 1000                        # bootstrap samples
ci_level <- 0.90                        # 5th-95th percentiles
set.seed(1234)

obs  <- read.csv(obs_file)
df_m <- data.frame(year = obs$year, PE = obs$pe, tx = obs$tx90p, gmst = obs$gmst)
df_m <- df_m[order(df_m$year), ]
rownames(df_m) <- df_m$year


# ==================================================================================
# 1. Univariate: non-stationary fits (shift with GMST)
# ==================================================================================

mdl_tx <- fit_ns("gev",  type = "shift", data = df_m, varnm = "tx", covnm = "gmst")
mdl_pe <- fit_ns("norm", type = "shift", data = df_m, varnm = "PE", covnm = "gmst", lower = TRUE)
print(rbind(aic = round(sapply(list(TX90p = mdl_tx, PE = mdl_pe), aic), 1)))

uni <- do.call(rbind, lapply(years, function(yr) {
  cov_f  <- df_m[df_m$year == yr, "gmst", drop = FALSE]
  cov_cf <- rbind("hist" = cov_f + dT)
  do.call(rbind, lapply(list(list("TX90p", mdl_tx, "tx"), list("P-E", mdl_pe, "PE")), function(m) {
    ev  <- df_m[df_m$year == yr, m[[3]]]
    res <- boot_ci(m[[2]], ev = ev, cov_f = cov_f, cov_cf = cov_cf, ci = ci_level, nsamp = nsamp)
    res <- as.data.frame(res)
    rp_cf <- 1 / map_to_u(m[[2]], ev, fixed_cov = cov_cf)
    get <- function(r) if (r %in% rownames(res)) unlist(res[r, 1:3]) else c(NA, NA, NA)
    data.frame(year = yr, index = m[[1]], event = ev,
               rp_now = get("return_period")[1], rp_now_lo = get("return_period")[2], rp_now_hi = get("return_period")[3],
               rp_cf = as.numeric(rp_cf),
               PR = get("PR_hist")[1], PR_lo = get("PR_hist")[2], PR_hi = get("PR_hist")[3],
               dI = get("dI_hist")[1], dI_lo = get("dI_hist")[2], dI_hi = get("dI_hist")[3])
  }))
}))
rownames(uni) <- NULL
write.csv(uni, out_file(tab_dir, "Univariate_attribution.csv"), row.names = FALSE)


# ==================================================================================
# 2. Bivariate: t-copula on the non-stationary margins (paper choice), bootstrap of years
# ==================================================================================

fit_joint <- function(data, family = "t") {
  m_tx <- fit_ns("gev",  type = "shift", data = data, varnm = "tx", covnm = "gmst")
  m_pe <- fit_ns("norm", type = "shift", data = data, varnm = "PE", covnm = "gmst", lower = TRUE)
  uv <- cbind(map_to_u(m_tx), map_to_u(m_pe))
  cop <- switch(family,
    t       = { f <- fitCopula(tCopula(), uv, hideWarnings = TRUE)
                tCopula(param = coef(f)["rho.1"], df = as.integer(round(coef(f)["df"])), df.fixed = TRUE) },
    normal  = normalCopula(coef(fitCopula(normalCopula(), uv, hideWarnings = TRUE))),
    frank   = frankCopula(coef(fitCopula(frankCopula(), uv, hideWarnings = TRUE))),
    gumbel  = gumbelCopula(coef(fitCopula(gumbelCopula(), uv, hideWarnings = TRUE))),
    clayton = claytonCopula(coef(fitCopula(claytonCopula(), uv, hideWarnings = TRUE))))
  list(mdl_x = m_tx, mdl_y = m_pe, copula = cop)
}

joint_rp <- function(jm, data = df_m) {
  t(sapply(years, function(yr) {
    cov_f <- data.frame(gmst = df_m$gmst[df_m$year == yr])      # factual GMST of the event year (original data)
    tx_ev <- df_m$tx[df_m$year == yr]; pe_ev <- df_m$PE[df_m$year == yr]
    rp_f  <- as.numeric(joint_returnperiod(jm, fixed_cov = cov_f,      ev_x = tx_ev, ev_y = pe_ev))
    rp_cf <- as.numeric(joint_returnperiod(jm, fixed_cov = cov_f + dT, ev_x = tx_ev, ev_y = pe_ev))
    c(rp_now = rp_f, rp_cf = rp_cf, PR = rp_cf / rp_f)
  }))
}

jm0 <- fit_joint(df_m, "t")
est <- joint_rp(jm0)

boot <- array(NA_real_, c(nsamp, length(years), 3))
i <- 0; nfail <- 0
while (i < nsamp && nfail < 10 * nsamp) {
  b <- df_m[sample.int(nrow(df_m), replace = TRUE), ]
  r <- tryCatch(joint_rp(fit_joint(b, "t")), error = function(e) NULL)
  if (is.null(r) || any(!is.finite(r))) { nfail <- nfail + 1 } else { i <- i + 1; boot[i, , ] <- r }
}
boot <- boot[seq_len(i), , , drop = FALSE]
a <- (1 - ci_level) / 2
q <- function(j, k) unname(stats::quantile(boot[, j, k], c(a, 1 - a), na.rm = TRUE))

biv <- do.call(rbind, lapply(seq_along(years), function(j) data.frame(
  year = years[j], tx_event = df_m$tx[df_m$year == years[j]], pe_event = df_m$PE[df_m$year == years[j]],
  rp_now = est[j, "rp_now"], rp_now_lo = q(j, 1)[1], rp_now_hi = q(j, 1)[2],
  rp_cf = est[j, "rp_cf"],
  PR = est[j, "PR"], PR_lo = q(j, 3)[1], PR_hi = q(j, 3)[2])))
rownames(biv) <- NULL
write.csv(biv, out_file(tab_dir, "Bivariate_attribution.csv"), row.names = FALSE)
message("Bivariate bootstrap: ", i, " of ", nsamp, " resamples succeeded")

# copula sensitivity: AIC and PR_biv with each family (point estimates)
uv0 <- cbind(map_to_u(mdl_tx), map_to_u(mdl_pe))
cop_sel <- do.call(rbind, lapply(c("t", "normal", "frank", "gumbel", "clayton"), function(fam) {
  fit <- tryCatch(switch(fam, t = fitCopula(tCopula(), uv0, hideWarnings = TRUE), normal = fitCopula(normalCopula(), uv0, hideWarnings = TRUE),
                         frank = fitCopula(frankCopula(), uv0, hideWarnings = TRUE), gumbel = fitCopula(gumbelCopula(), uv0, hideWarnings = TRUE),
                         clayton = fitCopula(claytonCopula(), uv0, hideWarnings = TRUE)), error = function(e) NULL)
  pr <- tryCatch(joint_rp(fit_joint(df_m, fam))[, "PR"], error = function(e) rep(NA, length(years)))
  data.frame(copula = fam, AIC = if (is.null(fit)) NA else round(AIC(fit), 2), t(setNames(round(pr, 2), paste0("PR_", years))))
}))
write.csv(cop_sel, out_file(tab_dir, "Copula_selection.csv"), row.names = FALSE)


# ==================================================================================
# 3. Tables (LaTeX) and figures
# ==================================================================================

f3 <- function(x) ifelse(is.na(x), "--", ifelse(abs(x) >= 1e4 | (abs(x) < 0.01 & x != 0), formatC(x, digits = 2, format = "e"), formatC(x, digits = 3, format = "fg")))
ci <- function(e, lo, hi) paste0(f3(e), " [", f3(lo), "--", f3(hi), "]")

uni_fmt <- data.frame("Year" = uni$year, "Index" = uni$index, "Event" = round(uni$event, 1),
                      "Return period now (yr)" = ci(uni$rp_now, uni$rp_now_lo, uni$rp_now_hi),
                      "Return period cf (yr)" = f3(uni$rp_cf),
                      "PR" = ci(uni$PR, uni$PR_lo, uni$PR_hi),
                      "Change in intensity" = ci(uni$dI, uni$dI_lo, uni$dI_hi), check.names = FALSE)
write_latex_table(uni_fmt, out_file(tab_dir, "Univariate_attribution.tex"), group_col = "Year", align = "llccccc",
  caption = paste0("Univariate attribution, observations, ", season_name, ": TX90p (GEV) and P$-$E (Normal, lower tail), location shifting with GMST. ",
                   "Return periods in the factual climate (GMST of the event year) and in the counterfactual climate (", dT, "$^\\circ$C), ",
                   "probability ratio and change in intensity (TX90p in days, P$-$E in mm); best estimate with 5th--95th percentiles (", nsamp, " bootstrap samples)."),
  label = "tab:univariate")

biv_fmt <- data.frame("Year" = biv$year, "TX90p (d)" = biv$tx_event, "P-E (mm)" = round(biv$pe_event, 1),
                      "Joint return period now (yr)" = ci(biv$rp_now, biv$rp_now_lo, biv$rp_now_hi),
                      "Joint return period cf (yr)" = f3(biv$rp_cf),
                      "PR biv" = ci(biv$PR, biv$PR_lo, biv$PR_hi), check.names = FALSE)
write_latex_table(biv_fmt, out_file(tab_dir, "Bivariate_attribution.tex"), align = "lccccc",
  caption = paste0("Bivariate attribution, observations, ", season_name, ": t-copula on the non-stationary margins; joint return period of ",
                   "TX90p at least and P$-$E at most the observed values, in the factual and counterfactual (", dT, "$^\\circ$C) climates, and PR$_{biv}$; ",
                   "5th--95th percentiles from resampling the years (margins and copula refitted, ", i, " samples)."),
  label = "tab:bivariate")

ev_pts <- function(var) for (yr in years) points(df_m[df_m$year == yr, c("year", var)] - c(0.5, 0), pch = 22, bg = "magenta", lwd = 2, cex = 1.2)
png(out_file(fig_dir, "Univariate_trend_TX90p.png"), width = 1200, height = 900, res = 150)
plot_trend(mdl_tx, ev_year = 2018, xlab = "", ylab = "TX90p [d]", rp = 10, add_loess = TRUE, legend = "topleft", main = paste0("TX90p ~ GMST, ", season_name))
ev_pts("tx"); dev.off()
png(out_file(fig_dir, "Univariate_trend_PE.png"), width = 1200, height = 900, res = 150)
plot_trend(mdl_pe, ev_year = 2018, xlab = "", ylab = "P-E [mm]", rp = 10, add_loess = TRUE, legend = "bottomleft", main = paste0("P-E ~ GMST, ", season_name))
ev_pts("PE"); dev.off()
png(out_file(fig_dir, "Univariate_covtrend_TX90p.png"), width = 1200, height = 900, res = 150)
plot_covtrend(mdl_tx, "gmst", rp = 10, add_loess = TRUE, legend = "topleft", ylab = "TX90p [d]", xlab = "GMST anomaly [\u00B0C]",
              ci_cov = data.frame(gmst = c(df_m$gmst[df_m$year == 2018], df_m$gmst[df_m$year == 2018] + dT)), main = "TX90p ~ GMST")
dev.off()
png(out_file(fig_dir, "Univariate_covtrend_PE.png"), width = 1200, height = 900, res = 150)
plot_covtrend(mdl_pe, "gmst", rp = 10, add_loess = TRUE, legend = "bottomleft", ylab = "P-E [mm]", xlab = "GMST anomaly [\u00B0C]",
              ci_cov = data.frame(gmst = c(df_m$gmst[df_m$year == 2018], df_m$gmst[df_m$year == 2018] + dT)), main = "P-E ~ GMST")
dev.off()

print(uni_fmt, row.names = FALSE)
print(biv_fmt, row.names = FALSE)
print(cop_sel, row.names = FALSE)
cat("\nTables in", tab_dir, "and figures in", fig_dir, "(names end with", out_tag, ")\n")
