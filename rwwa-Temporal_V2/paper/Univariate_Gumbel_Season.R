####################################################################################
# Univariate single-event attribution of TX90p with a non-stationary GUMBEL (= GEV with shape xi = 0)
#   location = mu0 + alpha * GMST, scale sigma constant (same "shift" model as rwwa fit_ns(type = "shift"))
# Not available in rwwa, so fitted here by maximum likelihood (optim).
#
# For each event year: return period in the factual climate (GMST of the year) and in the counterfactual
# climate (GMST - 1.2 degC), probability ratio PR and change in intensity (alpha * 1.2), with 5th-95th
# percentiles from a non-parametric bootstrap of the years (refit in each resample), as rwwa::boot_ci.
# The rwwa GEV (shape free) is fitted as well, for the AIC comparison.
#
# Outputs (names end with _Mi<Mi>Me<Me>):
#   Tables/Univariate_TX90p_Gumbel<tag>.csv / .tex
#
# Author: Cristina Deidda
####################################################################################

library(rwwa)

# ---- Season ----
Mi <- 4
Me <- 10

pkg_dir <- "C:/Users/Cristina/OneDrive - Vrije Universiteit Brussel/Documents/GitHub_Projects/CompoundAttribution/rwwa-Temporal_V2"
source(file.path(pkg_dir, "paper", "Settings_Season.R"))   # obs_file, tab_dir, out_file(), write_latex_table

years    <- c(2018, 2019, 2020, 2022)
dT       <- -1.2
nsamp    <- 1000
ci_level <- 0.90
set.seed(1234)

obs  <- read.csv(obs_file)
df_m <- data.frame(year = obs$year, tx = obs$tx90p, gmst = obs$gmst)
df_m <- df_m[order(df_m$year), ]


# ==================================================================================
# Gumbel shift model
# ==================================================================================

# density and survival function of the Gumbel (largest values)
dgumbel <- function(x, loc, scale, log = FALSE) {
  z <- (x - loc) / scale
  d <- -log(scale) - z - exp(-z)
  if (log) d else exp(d)
}
sgumbel <- function(x, loc, scale) 1 - exp(-exp(-(x - loc) / scale))   # P(X > x)

# maximum likelihood: par = (mu0, alpha, log sigma)
fit_gumbel_shift <- function(x, cov, start = NULL) {
  if (is.null(start)) start <- c(mean(x) - 0.45 * sd(x), 0, log(0.78 * sd(x)))
  nll <- function(p) -sum(dgumbel(x, p[1] + p[2] * cov, exp(p[3]), log = TRUE))
  fit <- optim(start, nll, method = "BFGS", control = list(maxit = 2000, reltol = 1e-12))
  if (fit$convergence != 0) fit <- optim(start, nll, method = "Nelder-Mead", control = list(maxit = 20000, reltol = 1e-12))
  list(par = c(mu0 = fit$par[1], alpha = fit$par[2], sigma = exp(fit$par[3])), nll = fit$value,
       aic = 2 * fit$value + 2 * 3, convergence = fit$convergence)
}

# attribution quantities for one event (magnitude ev, factual GMST g_f)
gumbel_attr <- function(par, ev, g_f, dT) {
  p_f  <- sgumbel(ev, par["mu0"] + par["alpha"] * g_f,        par["sigma"])
  p_cf <- sgumbel(ev, par["mu0"] + par["alpha"] * (g_f + dT), par["sigma"])
  c(rp_now = 1 / p_f, rp_cf = 1 / p_cf, PR = p_f / p_cf, dI = -par[["alpha"]] * dT)
}

fit0 <- fit_gumbel_shift(df_m$tx, df_m$gmst)
print(round(fit0$par, 3))

# comparison with the rwwa GEV (shape free)
mdl_gev <- fit_ns("gev", type = "shift", data = df_m, varnm = "tx", covnm = "gmst")
cat("AIC: Gumbel", round(fit0$aic, 1), " GEV", round(aic(mdl_gev), 1),
    "  (GEV shape:", round(mdl_gev$par["shape"], 3), ")\n")

est <- t(sapply(years, function(yr) gumbel_attr(fit0$par, df_m$tx[df_m$year == yr], df_m$gmst[df_m$year == yr], dT)))

# bootstrap: resample years, refit, recompute at the ORIGINAL event magnitudes and GMST
boot <- array(NA_real_, c(nsamp, length(years), 4))
for (b in seq_len(nsamp)) {
  i <- sample.int(nrow(df_m), replace = TRUE)
  f <- fit_gumbel_shift(df_m$tx[i], df_m$gmst[i], start = c(fit0$par[1], fit0$par[2], log(fit0$par[3])))
  boot[b, , ] <- t(sapply(years, function(yr) gumbel_attr(f$par, df_m$tx[df_m$year == yr], df_m$gmst[df_m$year == yr], dT)))
}
a <- (1 - ci_level) / 2
q <- function(j, k) unname(quantile(boot[, j, k], c(a, 1 - a), na.rm = TRUE))

res <- do.call(rbind, lapply(seq_along(years), function(j) data.frame(
  year = years[j], tx = df_m$tx[df_m$year == years[j]],
  rp_now = est[j, "rp_now"], rp_now_lo = q(j, 1)[1], rp_now_hi = q(j, 1)[2],
  rp_cf  = est[j, "rp_cf"],
  PR = est[j, "PR"], PR_lo = q(j, 3)[1], PR_hi = q(j, 3)[2],
  dI = est[j, "dI"], dI_lo = q(j, 4)[1], dI_hi = q(j, 4)[2])))
write.csv(res, out_file(tab_dir, "Univariate_TX90p_Gumbel.csv"), row.names = FALSE)

f2  <- function(x) formatC(x, digits = 2, format = "f")
fmt <- data.frame("Year" = res$year, "TX90p (d)" = res$tx,
                  "Return period now (yr)" = paste0(f2(res$rp_now), " [", f2(res$rp_now_lo), "--", f2(res$rp_now_hi), "]"),
                  "Return period cf (yr)" = f2(res$rp_cf),
                  "PR" = paste0(f2(res$PR), " [", f2(res$PR_lo), "--", f2(res$PR_hi), "]"),
                  "Change in intensity (d)" = paste0(f2(res$dI), " [", f2(res$dI_lo), "--", f2(res$dI_hi), "]"),
                  check.names = FALSE)
write_latex_table(fmt, out_file(tab_dir, "Univariate_TX90p_Gumbel.tex"), align = "lcccccc",
  caption = paste0("TX90p single-event attribution, ", season_name, ", non-stationary Gumbel (GEV with shape 0), location shifting with GMST. ",
                   "Factual climate: GMST of the event year; counterfactual: ", dT, "$^\\circ$C. 5th--95th percentiles from ", nsamp,
                   " bootstrap samples of the years."),
  label = "tab:univariate_gumbel")

print(fmt, row.names = FALSE)
