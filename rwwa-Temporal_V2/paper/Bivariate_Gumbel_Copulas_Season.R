####################################################################################
# Single-event attribution (univariate + bivariate) with a GUMBEL margin for TX90p, for one growing season
#
# Margins (non-stationary, location shifting with GMST, maximum likelihood):
#   TX90p  Gumbel   (= GEV with shape 0; the GEV shape is not significant and the Gumbel has lower AIC)
#   P-E    Normal   lower tail (as in the paper)
# Copulas on u = (P(TX90p >= x | GMST), P(P-E <= y | GMST)): joint hot-dry extremes = small u (lower-left corner)
#   Normal, t, Clayton, survival Gumbel (= Gumbel rotated 180 deg: tail dependence in the hot-dry corner),
#   Gumbel, Frank  -> AIC table and density contours
# Bivariate attribution: joint probability P(TX90p >= event AND P-E <= event) = C(u_tx, u_pe) in the factual
#   (GMST of the event year) and counterfactual (GMST - 1.2 degC) climate, PR_biv = C_f / C_cf
# Uncertainty: non-parametric bootstrap of the years; margins AND copula refitted in each resample,
#   probabilities recomputed at the original event magnitudes and GMST (as Bivariate_PR_biv_Bootstrap.R).
#
# Joint probabilities: closed forms for the Archimedean copulas, 1-D numerical integration for Normal and t
# (pCopula uses randomized multivariate integration with absolute error ~1e-3, too coarse for probabilities ~1e-4).
#
# Outputs (names end with _Mi<Mi>Me<Me>):
#   Tables/Copula_selection_Gumbel<tag>.csv        AIC and parameters of the six copulas, PR_biv point estimates
#   Tables/Bivariate_Gumbel_all<tag>.csv           PR_biv with 5-95% CI for every copula in boot_families
#   Tables/Single_event_Gumbel<tag>.csv / .tex     paper table: TX90p and P-E PR_uni, PR_biv (main_copula)
#   Plots/Copula_contours_Gumbel<tag>.png          density contours of the six copulas with the observed years
#
# Author: Cristina Deidda
####################################################################################

library(copula)

# ---- Season ----
Mi <- 4
Me <- 10

pkg_dir <- "C:/Users/Cristina/OneDrive - Vrije Universiteit Brussel/Documents/GitHub_Projects/CompoundAttribution/rwwa-Temporal_V2"
source(file.path(pkg_dir, "paper", "Settings_Season.R"))   # obs_file, tab_dir, fig_dir, out_file(), write_latex_table

# ---- Settings ----
years         <- c(2018, 2019, 2020, 2022)
dT            <- -1.2
nsamp         <- 1000                                   # bootstrap samples (300 for a quick look)
ci_level      <- 0.90
boot_families <- c("Normal", "Clayton", "Survival Gumbel", "t")   # copulas with bootstrap CI
main_copula   <- NULL                                   # copula for the paper table; NULL = lowest AIC among boot_families
set.seed(1234)

obs  <- read.csv(obs_file)
df_m <- data.frame(year = obs$year, tx = obs$tx90p, pe = obs$pe, gmst = obs$gmst)
df_m <- df_m[order(df_m$year), ]
ev   <- df_m[df_m$year %in% years, ]
ev   <- ev[match(years, ev$year), ]


# ==================================================================================
# 1. Margins
# ==================================================================================

dgumbel <- function(x, loc, scale, log = FALSE) { z <- (x - loc) / scale; d <- -log(scale) - z - exp(-z); if (log) d else exp(d) }
sgumbel <- function(x, loc, scale) -expm1(-exp(-(x - loc) / scale))            # P(X >= x)

fit_margins <- function(d, start = NULL) {
  nll_tx <- function(p) -sum(dgumbel(d$tx, p[1] + p[2] * d$gmst, exp(p[3]), log = TRUE))
  nll_pe <- function(p) -sum(dnorm(d$pe, p[1] + p[2] * d$gmst, exp(p[3]), log = TRUE))
  s_tx <- if (is.null(start)) c(mean(d$tx) - 0.45 * sd(d$tx), 0, log(0.78 * sd(d$tx))) else start$tx
  s_pe <- if (is.null(start)) c(mean(d$pe), 0, log(sd(d$pe))) else start$pe
  ftx <- optim(s_tx, nll_tx, method = "BFGS", control = list(maxit = 2000, reltol = 1e-12))
  fpe <- optim(s_pe, nll_pe, method = "BFGS", control = list(maxit = 2000, reltol = 1e-12))
  list(tx = ftx$par, pe = fpe$par, aic_tx = 2 * ftx$value + 6, aic_pe = 2 * fpe$value + 6)
}
clip <- function(u) pmin(pmax(u, 1e-12), 1 - 1e-12)
u_tx <- function(m, x, g) clip(sgumbel(x, m$tx[1] + m$tx[2] * g, exp(m$tx[3])))          # P(hotter)
u_pe <- function(m, y, g) clip(pnorm(y, m$pe[1] + m$pe[2] * g, exp(m$pe[3])))            # P(drier)


# ==================================================================================
# 2. Copulas
# ==================================================================================

families <- c("Normal", "t", "Clayton", "Survival Gumbel", "Gumbel", "Frank")

fit_copula <- function(fam, uv) {
  fc <- switch(fam,
    "Normal"          = fitCopula(normalCopula(), uv, method = "mpl"),
    "t"               = fitCopula(tCopula(), uv, method = "mpl"),
    "Clayton"         = fitCopula(claytonCopula(), uv, method = "mpl"),
    "Survival Gumbel" = fitCopula(rotCopula(gumbelCopula()), uv, method = "mpl"),
    "Gumbel"          = fitCopula(gumbelCopula(), uv, method = "mpl"),
    "Frank"           = fitCopula(frankCopula(), uv, method = "mpl"))
  list(fam = fam, copula = fc@copula, par = coef(fc), aic = -2 * fc@loglik + 2 * length(coef(fc)))
}

# joint probability C(u, v): exact for Archimedean, 1-D integral for Normal and t
joint_prob <- function(cf, u, v) {
  if (cf$fam == "Normal") {
    r <- cf$par[[1]]; x <- qnorm(u); y <- qnorm(v)
    return(integrate(function(s) dnorm(s) * pnorm((y - r * s) / sqrt(1 - r^2)), -Inf, x, rel.tol = 1e-10, abs.tol = 0)$value)
  }
  if (cf$fam == "t") {
    r <- cf$par[[1]]; nu <- cf$par[[2]]; x <- qt(u, nu); y <- qt(v, nu)
    f <- function(s) dt(s, nu) * pt((y - r * s) / sqrt((1 - r^2) * (nu + s^2) / (nu + 1)), nu + 1)
    return(integrate(f, -Inf, x, rel.tol = 1e-10, abs.tol = 0)$value)
  }
  as.numeric(pCopula(cbind(u, v), cf$copula))
}

# all quantities for the event years, given margins m and copula cf
attribution <- function(m, cf) {
  t(sapply(seq_len(nrow(ev)), function(j) {
    g_f <- ev$gmst[j]; g_cf <- g_f + dT
    ux_f <- u_tx(m, ev$tx[j], g_f); ux_cf <- u_tx(m, ev$tx[j], g_cf)
    uy_f <- u_pe(m, ev$pe[j], g_f); uy_cf <- u_pe(m, ev$pe[j], g_cf)
    out <- c(rp_tx = 1 / ux_f, PR_tx = ux_f / ux_cf, rp_pe = 1 / uy_f, PR_pe = uy_f / uy_cf, dI_tx = -m$tx[2] * dT, dI_pe = -m$pe[2] * dT)
    if (!is.null(cf)) {
      j_f <- joint_prob(cf, ux_f, uy_f); j_cf <- joint_prob(cf, ux_cf, uy_cf)
      out <- c(out, rp_biv = 1 / j_f, rp_biv_cf = 1 / j_cf, PR_biv = j_f / j_cf)
    }
    out
  }))
}

m0  <- fit_margins(df_m)
uv0 <- cbind(u_tx(m0, df_m$tx, df_m$gmst), u_pe(m0, df_m$pe, df_m$gmst))
cat("Kendall tau (u_tx, u_pe):", round(cor(uv0[, 1], uv0[, 2], method = "kendall"), 2), "\n")
cat("TX90p Gumbel: trend", round(m0$tx[2], 2), "d/degC, sigma", round(exp(m0$tx[3]), 2), "| P-E Normal: trend", round(m0$pe[2], 1), "mm/degC\n")

fits0 <- setNames(lapply(families, function(f) tryCatch(fit_copula(f, uv0), error = function(e) NULL)), families)
fits0 <- fits0[!sapply(fits0, is.null)]
sel <- do.call(rbind, lapply(fits0, function(cf) {
  a <- attribution(m0, cf)
  data.frame(copula = cf$fam, AIC = round(cf$aic, 2), parameters = paste(round(cf$par, 3), collapse = ", "),
             t(setNames(round(a[, "PR_biv"], 2), paste0("PR_biv_", years))), check.names = FALSE)
}))
sel <- sel[order(sel$AIC), ]
print(sel, row.names = FALSE)
write.csv(sel, out_file(tab_dir, "Copula_selection_Gumbel.csv"), row.names = FALSE)

if (is.null(main_copula)) main_copula <- sel$copula[sel$copula %in% boot_families][1]
cat("Copula for the paper table:", main_copula, "\n")


# ==================================================================================
# 3. Bootstrap: margins and copulas refitted, PR at the original events
# ==================================================================================

est  <- setNames(lapply(boot_families, function(f) attribution(m0, fits0[[f]])), boot_families)
boot <- setNames(lapply(boot_families, function(f) array(NA_real_, c(nsamp, length(years), ncol(est[[f]])),
                                                       dimnames = list(NULL, years, colnames(est[[f]])))), boot_families)
for (b in seq_len(nsamp)) {
  d  <- df_m[sample.int(nrow(df_m), replace = TRUE), ]
  m  <- tryCatch(fit_margins(d, start = list(tx = m0$tx, pe = m0$pe)), error = function(e) NULL)
  if (is.null(m)) next
  uv <- cbind(u_tx(m, d$tx, d$gmst), u_pe(m, d$pe, d$gmst))
  for (f in boot_families) {
    r <- tryCatch(attribution(m, fit_copula(f, uv)), error = function(e) NULL)
    if (!is.null(r) && all(is.finite(r))) boot[[f]][b, , ] <- r
  }
  if (b %% 100 == 0) message("bootstrap ", b, " / ", nsamp)
}
a  <- (1 - ci_level) / 2
ci <- function(f, k) t(apply(boot[[f]][, , k, drop = FALSE], 2, quantile, c(a, 1 - a), na.rm = TRUE))

all_biv <- do.call(rbind, lapply(boot_families, function(f) {
  q <- ci(f, "PR_biv")
  data.frame(copula = f, year = years, rp_biv_now = est[[f]][, "rp_biv"], rp_biv_cf = est[[f]][, "rp_biv_cf"],
             PR_biv = est[[f]][, "PR_biv"], PR_biv_lo = q[, 1], PR_biv_hi = q[, 2],
             n_boot = colSums(!is.na(boot[[f]][, , "PR_biv"])))
}))
write.csv(all_biv, out_file(tab_dir, "Bivariate_Gumbel_all.csv"), row.names = FALSE)

# paper table (univariate quantities from the bootstrap of the main copula: same resamples)
f <- main_copula; E <- est[[f]]
qtx <- ci(f, "PR_tx"); qpe <- ci(f, "PR_pe"); qbv <- ci(f, "PR_biv")
res <- data.frame(year = years, tx = ev$tx, pe = ev$pe,
                  rp_tx = E[, "rp_tx"], PR_tx = E[, "PR_tx"], PR_tx_lo = qtx[, 1], PR_tx_hi = qtx[, 2],
                  rp_pe = E[, "rp_pe"], PR_pe = E[, "PR_pe"], PR_pe_lo = qpe[, 1], PR_pe_hi = qpe[, 2],
                  rp_biv = E[, "rp_biv"], PR_biv = E[, "PR_biv"], PR_biv_lo = qbv[, 1], PR_biv_hi = qbv[, 2],
                  copula = f)
write.csv(res, out_file(tab_dir, "Single_event_Gumbel.csv"), row.names = FALSE)

f2  <- function(x) formatC(x, digits = 2, format = "f")
fci <- function(e, lo, hi) paste0(f2(e), " [", f2(lo), "--", f2(hi), "]")
tab <- data.frame("Year" = years, "TX90p (d)" = ev$tx, "PR uni TX90p" = fci(res$PR_tx, res$PR_tx_lo, res$PR_tx_hi),
                  "P-E (mm)" = f2(ev$pe), "PR uni P-E" = fci(res$PR_pe, res$PR_pe_lo, res$PR_pe_hi),
                  "PR biv" = fci(res$PR_biv, res$PR_biv_lo, res$PR_biv_hi), check.names = FALSE)
write_latex_table(tab, out_file(tab_dir, "Single_event_Gumbel.tex"), align = "lcccccc",
  caption = paste0("Single-event attribution, ", season_name, ": univariate probability ratios for TX90p (non-stationary Gumbel) and P$-$E ",
                   "(non-stationary Normal), and bivariate probability ratio for their joint occurrence (", main_copula, " copula). ",
                   "Factual climate: GMST of the event year; counterfactual: ", dT, "$^\\circ$C. Brackets: 5th--95th percentiles from ", nsamp,
                   " bootstrap samples of the years (margins and copula refitted)."),
  label = "tab:single_gumbel")
print(tab, row.names = FALSE)


# ==================================================================================
# 4. Copula density contours
# ==================================================================================

grid <- seq(0.005, 0.995, length.out = 120)
gg   <- as.matrix(expand.grid(grid, grid))
png(out_file(fig_dir, "Copula_contours_Gumbel.png"), width = 2100, height = 1400, res = 180)
par(mfrow = c(2, 3), mar = c(4, 4, 2.5, 1), mgp = c(2.3, 0.7, 0))
for (cf in fits0[sel$copula]) {
  z <- matrix(pmin(dCopula(gg, cf$copula), 20), length(grid))
  contour(grid, grid, z, levels = c(0.5, 0.75, 1, 1.5, 2, 3, 5, 8), col = "#2a78d6", labcex = 0.6,
          xlab = "u TX90p = P(hotter)", ylab = "u P-E = P(drier)", asp = 1, xlim = c(0, 1), ylim = c(0, 1),
          main = paste0(cf$fam, ": AIC ", round(cf$aic, 1)), font.main = 1, cex.main = 1)
  points(uv0, pch = 16, cex = 0.7, col = "grey55")
  iy <- match(years, df_m$year)
  points(uv0[iy, , drop = FALSE], pch = 16, cex = 1.1)
  text(uv0[iy, 1], uv0[iy, 2], years, pos = 4, cex = 0.7)
}
dev.off()
cat("\nTables in", tab_dir, "and figure in", fig_dir, "(names end with", out_tag, ")\n")
