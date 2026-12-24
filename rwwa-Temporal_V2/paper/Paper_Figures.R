###################################################################################
# Figures for: "New framework to attribute multivariate- and temporal-compounding
#               extremes to anthropogenic climate change" (Deidda et al.)
#
#   Figure 5  - Temporal attribution in observations (5-year return period):
#               index series, binary exceedance series and logistic fits, for
#               P-E, TX90p and BIV (compound hot-dry), panels a)-h)
#               (set fig5_biv_scatter <- TRUE for the old a)-i) layout with the scatter)
#   Figure 6  - CESM2-LENS2 single-member probability ratios,
#               a) 5-year and b) 10-year return-period thresholds
#   Figure 6 V2 - CESM2-LENS2 probability ratios vs. RETURN PERIOD (x-axis),
#               one panel per index, coloured by recurrence k, pooled median
#               +/- single-member IQR error bars (NEW - supervisor comment)
#   Figure 7  - CESM2-LENS2 probability ratio vs GMST anomaly,
#               a) 5-year and b) 10-year return-period thresholds
#   Figure S  - Logistic fits in CESM2-LENS2 (members, median, pooled) with observations,
#               a) 5-year and b) 10-year return-period thresholds
#
# Uses the temporal attribution package (rwwa-Temporal_V2/R). Season (Mi, Me) set below;
# all outputs in rwwa-Temporal_V2/Plots, file names ending _Mi<Mi>Me<Me>.
# Variable names in the data: tx90p, pe (and "compound" for the joint exceedance);
# labels in the figures: TX90p, P-E, BIV.
#
# Author: Cristina Deidda
###################################################################################

#library(rwwa)        # fit_ns(), eff_return_level() used by exceedances()
library(ncdf4)
library(ggplot2)
library(patchwork)   # combines panels and adds the a), b) labels; install.packages("patchwork") if missing

# ---- Season: same Mi, Me as the PreProcessing run (e.g. 4, 10 = April-October; 4, 8 = April-August) ----
Mi <- 4
Me <- 10

pkg_dir <- "C:/Users/Cristina/OneDrive - Vrije Universiteit Brussel/Documents/GitHub_Projects/CompoundAttribution/rwwa-Temporal_V2"
source(file.path(pkg_dir, "paper", "Settings_Season.R"))   # obs_file, model_dir, run_models, fig_dir/tab_dir/ens_dir; loads the functions


# ==================================================================================
# Settings
# ==================================================================================

rp_obs     <- 5            # return period for the observational figure (Figure 5)
rp_models  <- c(5, 10)     # return periods for panels a) and b) of Figures 6, 7 and S
rp_fig6_v2 <- c(2, 3, 5, 10)  # NEW: return periods shown on the x-axis of Figure 6 V2
n          <- 5            # years in the window
k_values   <- 1:4          # at least k exceedances in n years
y_event    <- 2018         # factual climate: smoothed GMST in this year
dT         <- -1.2         # counterfactual climate: factual GMST + dT
window_yrs <- c(2018, 2022)  # recent window highlighted in Figure 5
show_ar1         <- FALSE  # Figure 5 f-h: TRUE also draws the AR(1) curves (previous year extreme / not extreme)
fig5_biv_scatter <- FALSE  # Figure 5: FALSE = no TX90p vs P-E scatter (it duplicates Figure 4a), panels a)-h);
                           #           TRUE  = old 3 x 3 layout with the BIV scatter as panel c), panels a)-i)

k1_bernoulli <- TRUE       # Figure 6: k = 1 is the single-year (Bernoulli) PR, as in the paper
recompute    <- FALSE      # FALSE: reuse the saved ensemble results (.rds) if they exist

# Which return periods get the observations overlay in Figure S (black dash-dot
# line + rug ticks). Explicit list, independent of rp_obs/rp_models above, so
# there's no risk of the panel-vs-observations match silently breaking if those
# get edited later. The paper does not fit observations at the 10-year threshold
# (too few events), so only RP5 is included by default.
obs_rps_to_show <- c(5,10)

fig6_ylim    <- c(0.5, 1e12)
obs_rps_fig6 <- c(2, 3, 5)    # Figure 6 V2: return periods with observed PRs overlaid (RP10 not used in the paper: too few events)
obs_size     <- 1.8           # Figure 6 V2: size of the observation diamonds
obs_k_max    <- 3             # Figure 6 V2: observed PRs shown only for k <= obs_k_max
show_obs_ci  <- FALSE         # Figure 6 V2: TRUE also draws the observed 5-95% CI (very wide for k >= 3)
fig6_v2_ylim <- c(0.5, 1e10)   # NEW: same cap, used by Figure 6 V2
fig7_ylim    <- c(1e-2, 1e12)

# variable names in the data -> labels in the figures, and colours
lab_map    <- c(pe = "P-E", tx90p = "TX90p", compound = "BIV")
lab_levels <- c("P-E", "TX90p", "BIV")
ev_cols    <- c("P-E" = "#E69F00", "TX90p" = "#009E73", "BIV" = "#0072B2")

theme_paper <- theme_classic(base_size = 10) +
  theme(plot.title = element_text(size = 10, face = "bold"),
        strip.background = element_blank(),
        strip.text = element_text(face = "bold", size = 10),
        panel.spacing = unit(1, "lines"),
        legend.position = "bottom",
        plot.tag = element_text(face = "bold", size = 11))

log10_y <- function(breaks = 10^seq(-4, 16, by = 2)) {
  list(scale_y_log10(breaks = breaks, labels = scales::trans_format("log10", scales::math_format(10^.x))),
       annotation_logticks(sides = "l", size = 0.3,
                           short = unit(0.06, "cm"), mid = unit(0.12, "cm"), long = unit(0.18, "cm")))
}

# infinite ratios (no exceedance in the counterfactual climate) are kept at the top of the axis
cap_inf <- function(x) ifelse(is.infinite(x) & x > 0, 1e300, x)


# ==================================================================================
# 1. Data
# ==================================================================================

# ---- observations ----
df_m_obs <- read.csv(obs_file)
df_m_obs <- df_m_obs[order(df_m_obs$year), ]

cov_f_obs  <- df_m_obs[df_m_obs$year == y_event, "gmst", drop = FALSE]
cov_cf_obs <- cov_f_obs + dT

if (run_models) {   # CESM2-LENS2 indices for this season

# ---- CESM2-LENS2 members ----
list_variables <- c("TX90p_cmip6", "TX90p_smbb", "PE_cmip6", "PE_smbb", "TREFHT_anom_cmip6", "TREFHT_anom_smbb")

df_list <- read_model_variables(list_variables)   # this season's files (see Settings_Season.R)

TX90p_model_all <- merge(df_list[["TX90p_cmip6"]], df_list[["TX90p_smbb"]], by = "date", all = TRUE)
PE_model_all    <- merge(df_list[["PE_cmip6"]],    df_list[["PE_smbb"]],    by = "date", all = TRUE)
gmst_model_all  <- merge(df_list[["TREFHT_anom_cmip6"]], df_list[["TREFHT_anom_smbb"]], by = "date", all = TRUE)
years_model_all <- as.numeric(format(gmst_model_all$date, "%Y"))

gmst_model_smooth <- smooth_gmst(gmst_model_all)

idx <- years_model_all >= min(df_m_obs$year) & years_model_all <= max(df_m_obs$year)
TX90p_model <- TX90p_model_all[idx, ]
PE_model    <- PE_model_all[idx, ]
gmst_model  <- gmst_model_smooth[idx, ]
y_subset    <- years_model_all[idx]

tx_cols   <- setdiff(names(TX90p_model), "date")
pe_cols   <- setdiff(names(PE_model), "date")
gmst_cols <- setdiff(names(gmst_model), "date")
check_member_alignment(tx_cols, pe_cols, gmst_cols)

# one data.frame per member, with the same variable names as the observations
members <- lapply(seq_along(tx_cols), function(i) {
  data.frame(year  = y_subset,
             gmst  = gmst_model[[gmst_cols[i]]],
             tx90p = TX90p_model[[tx_cols[i]]],
             pe    = PE_model[[pe_cols[i]]])
})
names(members) <- paste0("m", seq_along(members))

}   # end if (run_models)

# ==================================================================================
# 2. Analyses (ensembles are saved, so the figures can be re-made quickly)
# ==================================================================================

run_ensemble <- function(rp) {
  f <- out_file(ens_dir, paste0("ens_RP", rp, ".rds"))
  if (!recompute && file.exists(f)) return(readRDS(f))
  ens <- temporal_ensemble(members, varnm = c("tx90p", "pe"), dist = c("gev", "norm"), rp = rp, lower = c(F, T),
                           covnm = "gmst", ev_year = y_event, delta_cf = dT, n = n, k = k_values, ci = 0.9)
  saveRDS(ens, f)
  ens
}

if (run_models) {
  ens_list    <- setNames(lapply(rp_models, run_ensemble), paste0("RP", rp_models))
  curves_list <- lapply(ens_list, function(e) temporal_pr_curves(e, n = n, k = k_values))   # relative to G_cf
}

# observed exceedances and logistic models (for Figure 5 and Figure S)
obs_fits <- setNames(lapply(unique(c(rp_obs, rp_models)), function(rp) {
  exc <- exceedances(df_m_obs, varnm = c("tx90p", "pe"), dist = c("gev", "norm"), rp = rp, lower = c(F, T))
  list(exc = exc,
       models = list(pe       = fit_logistic(exc, "exc_pe"),
                     tx90p    = fit_logistic(exc, "exc_tx90p"),
                     compound = fit_logistic(exc, "exc_compound")))
}), paste0("RP", unique(c(rp_obs, rp_models))))

attr(obs_fits[[paste0("RP", rp_obs)]]$exc, "thresholds")

# Sanity check: confirm the RP5 observed logistic models actually fit (non-NULL,
# with observed exceedances) before Figure S is built, so a missing black line
# has a clear printed cause instead of silently vanishing inside plot_logistic_fits().
for (rp in obs_rps_to_show) {
  mdls <- obs_fits[[paste0("RP", rp)]]$models
  for (ev in names(mdls)) {
    m <- mdls[[ev]]
    if (is.null(m)) {
      message(sprintf("RP%d %-8s: model MISSING", rp, ev))
    } else {
      n_exc <- sum(m$data[[m$excnm]] == 1, na.rm = TRUE)
      warn_flag <- if (length(m$fit_warnings) > 0) " (glm warnings)" else ""
      message(sprintf("RP%d %-8s: model OK, %d observed exceedances%s", rp, ev, n_exc, warn_flag))
    }
  }
}


# ==================================================================================
# FIGURE 5 - Temporal attribution in observations (5-year return period)
#   row 1: index series with the return level, exceedance years in colour
#          (BIV: TX90p vs P-E with both return levels, compound years in colour)
#   row 2: binary exceedance series
#   row 3: P(exceedance) vs GMST - logistic model with 90% CI, AR(1) variants,
#          annual probabilities in the factual and counterfactual climates
# ==================================================================================

exc_obs <- obs_fits[[paste0("RP", rp_obs)]]$exc
thr_obs <- attr(exc_obs, "thresholds")
G_f  <- cov_f_obs$gmst
G_cf <- cov_cf_obs$gmst

window_rect <- annotate("rect", xmin = window_yrs[1] - 0.5, xmax = window_yrs[2] + 0.5,
                        ymin = -Inf, ymax = Inf, fill = "grey85", alpha = 0.6)

# ---- row 1: index series ----
ts_panel <- function(var, ylab) {
  lab <- lab_map[[var]]
  th  <- thr_obs[var, "threshold"]
  d   <- data.frame(year = exc_obs$year, value = exc_obs[[var]], exc = exc_obs[[paste0("exc_", var)]] == 1)
  ggplot(d, aes(year, value)) +
    window_rect +
    geom_hline(yintercept = th, linetype = "dashed", colour = ev_cols[[lab]], linewidth = 0.6) +
    geom_line(colour = "grey60", linewidth = 0.35) +
    geom_point(data = d[!d$exc, ], colour = "grey40", size = 0.9) +
    geom_point(data = d[d$exc, ], colour = ev_cols[[lab]], size = 1.9) +
    annotate("label", x = min(d$year), y = th, label = sprintf("%d-yr return level = %.1f", rp_obs, th),
             hjust = 0, vjust = if (var == "pe") 1.3 else -0.3, size = 2.6, colour = ev_cols[[lab]],
             label.size = 0, fill = "white", alpha = 0.8) +
    labs(title = lab, x = NULL, y = ylab) +
    theme_paper
}

biv_scatter <- function() {
  th_tx <- thr_obs["tx90p", "threshold"]; th_pe <- thr_obs["pe", "threshold"]
  d <- data.frame(year = exc_obs$year, tx = exc_obs$tx90p, pe = exc_obs$pe, comp = exc_obs$exc_compound == 1)
  lab_years <- d[d$year %in% seq(window_yrs[1], window_yrs[2]) & d$comp, ]
  ggplot(d, aes(tx, pe)) +
    annotate("rect", xmin = th_tx, xmax = Inf, ymin = -Inf, ymax = th_pe, fill = ev_cols[["BIV"]], alpha = 0.08) +
    geom_vline(xintercept = th_tx, linetype = "dashed", colour = ev_cols[["TX90p"]], linewidth = 0.6) +
    geom_hline(yintercept = th_pe, linetype = "dashed", colour = ev_cols[["P-E"]], linewidth = 0.6) +
    geom_point(data = d[!d$comp, ], colour = "grey55", size = 1) +
    geom_point(data = d[d$comp, ], colour = ev_cols[["BIV"]], size = 2) +
    geom_text(data = lab_years, aes(label = year), vjust = -0.8, size = 2.7, colour = ev_cols[["BIV"]]) +
    labs(title = "BIV: hot-dry years",
         x = "TX90p (days)", y = "P-E (mm)") +
    theme_paper
}

# ---- row 2: binary series ----
bin_panel <- function(var) {
  lab <- lab_map[[var]]
  d <- data.frame(year = exc_obs$year, exc = exc_obs[[paste0("exc_", var)]])
  ggplot(d) +
    window_rect +
    geom_hline(yintercept = 0, colour = "grey40", linewidth = 0.3) +
    geom_segment(data = d[d$exc == 1, ], aes(x = year, xend = year, y = 0, yend = 1),
                 colour = ev_cols[[lab]], linewidth = 1.1) +
    scale_y_continuous(breaks = c(0, 1), limits = c(0, 1.05)) +
    # same x-axis for all three panels (and as the series in row 1): otherwise ggplot only
    # spans the years with an exceedance, which differ between P-E, TX90p and BIV
    scale_x_continuous(limits = range(exc_obs$year) + c(-0.5, 0.5)) +
    labs(title = sprintf("%s binary series", lab), x = "Year", y = "Exceedance") +
    theme_paper
}

# ---- row 3: logistic fits ----
logit_panel <- function(var) {
  lab <- lab_map[[var]]
  d <- data.frame(year = exc_obs$year, gmst = exc_obs$gmst, y = exc_obs[[paste0("exc_", var)]])
  d$lag <- c(NA, head(d$y, -1))

  m0 <- glm(y ~ gmst, family = binomial, data = d)           # model used in the paper
  m1 <- glm(y ~ gmst + lag, family = binomial, data = d)     # AR(1) variant, for comparison

  grid <- seq(min(c(d$gmst, G_cf), na.rm = TRUE), max(c(d$gmst, G_f), na.rm = TRUE), length.out = 200)
  pr <- predict(m0, newdata = data.frame(gmst = grid), type = "link", se.fit = TRUE)
  z  <- qnorm(0.95)
  cur <- data.frame(gmst = grid, p = plogis(pr$fit),
                    lo = plogis(pr$fit - z * pr$se.fit), hi = plogis(pr$fit + z * pr$se.fit))
  ar <- rbind(
    data.frame(gmst = grid, p = predict(m1, data.frame(gmst = grid, lag = 0), type = "response"),
               model = "AR(1): previous year not extreme"),
    data.frame(gmst = grid, p = predict(m1, data.frame(gmst = grid, lag = 1), type = "response"),
               model = "AR(1): previous year extreme"))

  p_f  <- plogis(predict(m0, data.frame(gmst = G_f)))
  p_cf <- plogis(predict(m0, data.frame(gmst = G_cf)))
  pts  <- data.frame(gmst = c(G_cf, G_f), p = c(p_cf, p_f))

  ggplot() +
    geom_vline(xintercept = G_cf, linetype = "dotted", colour = "grey30") +
    geom_vline(xintercept = G_f,  linetype = "dashed", colour = "grey30") +
    geom_ribbon(data = cur, aes(gmst, ymin = lo, ymax = hi), fill = ev_cols[[lab]], alpha = 0.2) +
    { if (show_ar1) geom_line(data = ar, aes(gmst, p, linetype = model), colour = "grey35", linewidth = 0.5) } +
    geom_line(data = cur, aes(gmst, p, linetype = "Logistic model (90% CI)"), colour = ev_cols[[lab]], linewidth = 1) +
    geom_point(data = d[!is.na(d$gmst), ], aes(gmst, y),
               position = position_jitter(height = 0.02, width = 0, seed = 1),
               colour = ev_cols[[lab]], alpha = 0.55, size = 1.1) +
    geom_point(data = pts, aes(gmst, p), shape = 21, fill = "white", colour = "black", size = 2) +
    annotate("text", x = G_f,  y = p_f,  label = sprintf("p[f] == '%.2f'", p_f),  parse = TRUE,
             hjust = 1.15, vjust = -0.4, size = 2.8) +
    annotate("text", x = G_cf, y = p_cf, label = sprintf("p[cf] == %.3f", p_cf), parse = TRUE,
             hjust = -0.15, vjust = -0.6, size = 2.8) +
    scale_linetype_manual(name = NULL,
                          values = c("Logistic model (90% CI)" = "solid",
                                     "AR(1): previous year not extreme" = "22",
                                     "AR(1): previous year extreme" = "dotted")) +
    guides(linetype = guide_legend(override.aes = list(colour = "grey30", fill = NA))) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(title = sprintf("%s: P(exceedance) vs GMST", lab), x = "GMST anomaly (\u00B0C)", y = "P(exceedance)") +
    theme_paper
}

if (fig5_biv_scatter) {
  # old layout (3 x 3, panels a-i): row 1 = P-E series | TX90p series | BIV scatter
  fig5 <- wrap_plots(
    ts_panel("pe", "P-E (mm)"), ts_panel("tx90p", "TX90p (days)"), biv_scatter(),
    bin_panel("pe"),            bin_panel("tx90p"),                 bin_panel("compound"),
    logit_panel("pe"),          logit_panel("tx90p"),               logit_panel("compound"),
    ncol = 3, byrow = TRUE)
} else {
  # new layout (panels a-h): the BIV scatter is dropped because it duplicates Figure 4a.
  # Each row is its own sub-figure, so row 1 has two wide panels and rows 2-3 three panels
  # of exactly the same width (a single 6-column grid made the middle panels wider).
  row1 <- ts_panel("pe", "P-E (mm)") | ts_panel("tx90p", "TX90p (days)")
  row2 <- bin_panel("pe")   | bin_panel("tx90p")   | bin_panel("compound")
  row3 <- logit_panel("pe") | logit_panel("tx90p") | logit_panel("compound")
  fig5 <- wrap_plots(row1, row2, row3, ncol = 1)
}

fig5 <- fig5 +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a", tag_suffix = ")") &
  theme(legend.position = "none")   # no legend: the caption explains the logistic fit and its 90% CI

fig5
ggsave(out_file(fig_dir, paste0("Figure5_obs_temporal_RP", rp_obs, ".png")), fig5, width = 11, height = 9, dpi = 600)
ggsave(out_file(fig_dir, paste0("Figure5_obs_temporal_RP", rp_obs, ".pdf")), fig5, width = 11, height = 9, device = cairo_pdf)


# ==================================================================================
if (run_models) {   # Figures 6, 6 V2, 7, S and their data need the models

# FIGURE 6 - Single-member probability ratios: median and IQR across members
#   (unchanged from Paper_Figures.R - kept for comparison / in case you want both)
# ==================================================================================

k_lab <- function(k) ifelse(k == 1 & k1_bernoulli, "k = 1", paste0("k \u2265 ", k))
pr_name <- function(k) ifelse(k == 1 & k1_bernoulli, "PR_bern", paste0("PR_k", k))

pr_member_summary <- function(mat) {
  do.call(rbind, lapply(names(lab_map), function(ev) {
    do.call(rbind, lapply(k_values, function(k) {
      x <- cap_inf(mat[, paste0(ev, ":", pr_name(k))])
      data.frame(event = lab_map[[ev]], k_label = k_lab(k),
                 median = median(x, na.rm = TRUE),
                 q05 = unname(quantile(x, 0.05, na.rm = TRUE)),
                 q25 = unname(quantile(x, 0.25, na.rm = TRUE)),
                 q75 = unname(quantile(x, 0.75, na.rm = TRUE)),
                 q95 = unname(quantile(x, 0.95, na.rm = TRUE)))
    }))
  }))
}

fig6_panel <- function(ens, rp) {
  d <- pr_member_summary(ens$single)
  d$event   <- factor(d$event, levels = lab_levels)
  d$k_label <- factor(d$k_label, levels = k_lab(k_values))
  ggplot(d, aes(event, median, colour = event)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey40") +
    geom_linerange(aes(ymin = q25, ymax = q75), linewidth = 1) +
    geom_point(size = 2.4) +
    facet_wrap(~ k_label, nrow = 1) +
    log10_y(10^seq(0, 16, by = 2)) +
    coord_cartesian(ylim = fig6_ylim) +
    scale_colour_manual(values = ev_cols, guide = "none") +
    labs(title = sprintf("%d-year return-period threshold", rp), x = NULL, y = "Probability ratio") +
    theme_paper
}

fig6 <- wrap_plots(lapply(seq_along(rp_models), function(i) fig6_panel(ens_list[[i]], rp_models[i])), ncol = 1) +
  plot_annotation(tag_levels = "a", tag_suffix = ")")

fig6
ggsave(out_file(fig_dir, "Figure6_PR_singlemembers_RP5_RP10.png"), fig6, width = 8.5, height = 7.5, dpi = 600)
ggsave(out_file(fig_dir, "Figure6_PR_singlemembers_RP5_RP10.pdf"), fig6, width = 8.5, height = 7.5, device = cairo_pdf)


# ==================================================================================
# FIGURE 6 V2 - NEW: probability ratio vs. RETURN PERIOD (x-axis), one panel per
#   index (a/b/c tags), coloured by recurrence threshold k. Error bars (both
#   versions) = single-member IQR, capped at fig6_v2_ylim; an arrow marks where
#   the true IQR upper bound runs off the plotted range (common for k>=3-4 at the
#   longer return periods, where few member-years resolve the counterfactual tail).
#   Two versions of the central point/line are produced, since both are useful:
#     - fig6_v2_pooled: pooled-fit median (consistent with Table 4's "Pooled" column)
#     - fig6_v2_single: single-member median (same distribution as the IQR itself,
#       consistent with Table 4's "Single members" column)
# ==================================================================================

# run (or load cached) ensembles for all four return periods; RP5/RP10 reuse the
# .rds files already saved by the block above, RP2/RP3 are computed fresh
ens_fig6_v2 <- setNames(lapply(rp_fig6_v2, run_ensemble), paste0("RP", rp_fig6_v2))

# long-format table: one row per (RP, index, k), with the pooled median (the
# point/line) and the single-member IQR (the error bars) -- same quantities as
# the "Pooled" and "Single members" columns of Table 4 / Tables S8-S10, just
# gathered across all four thresholds instead of one table per threshold
fig6_v2_data <- do.call(rbind, lapply(seq_along(rp_fig6_v2), function(i) {
  rp    <- rp_fig6_v2[i]
  ens   <- ens_fig6_v2[[i]]
  d_sgl <- pr_member_summary(ens$single)                 # median + q25/q75 across members
  d_pld <- pr_member_summary(ens$pooled)[, c("event", "k_label", "median")]  # pooled-model median
  names(d_pld)[names(d_pld) == "median"] <- "pooled_median"
  d <- merge(d_sgl, d_pld, by = c("event", "k_label"))
  d$RP <- rp
  d
}))

fig6_v2_data$event   <- factor(fig6_v2_data$event, levels = lab_levels)
fig6_v2_data$k_label <- factor(fig6_v2_data$k_label, levels = k_lab(k_values))

# observed PRs (best estimate and 5-95% CI) from Paper_Tables.R: Tables/Obs_RP<T>_raw_<tag>.csv
fig6_v2_obs <- do.call(rbind, lapply(obs_rps_fig6, function(rp) {
  f <- out_file(tab_dir, paste0("Obs_RP", rp, "_raw.csv"))
  if (!file.exists(f)) { message("Observed PRs not found (run Paper_Tables.R): ", f); return(NULL) }
  d <- read.csv(f, fileEncoding = "UTF-8")
  d[d$k > obs_k_max, c("PR", "PR_p5", "PR_p95")] <- NA   # hidden, but the rows are kept so the diamonds stay aligned with the model points
  data.frame(RP = rp, event = d$event, k_label = k_lab(d$k), obs = d$PR, obs_lo = d$PR_p5, obs_hi = d$PR_p95)
}))
fig6_v2_obs$event   <- factor(fig6_v2_obs$event, levels = lab_levels)
fig6_v2_obs$k_label <- factor(fig6_v2_obs$k_label, levels = k_lab(k_values))
fig6_v2_obs$obs_lo  <- pmax(fig6_v2_obs$obs_lo, fig6_v2_ylim[1])
fig6_v2_obs$obs_hi  <- pmin(fig6_v2_obs$obs_hi, fig6_v2_ylim[2])

dodge <- position_dodge(width = 0.12)   # small offset so the 4 k-lines don't overlap at each RP

# a)/b)/c) panel tags, as facet strip labels (facet_wrap panels aren't patchwork
# sub-plots, so plot_annotation(tag_levels=...) doesn't reach them - this is the
# equivalent for a single faceted ggplot)
fig6_v2_panel_tags <- setNames(paste0(letters[seq_along(lab_levels)], ") ", lab_levels), lab_levels)

# builds the Figure 6 V2 plot:
#   centre_col   = "median" (single-member median) or "pooled_median" (pooled-fit median)
#   centre_label = text used in the y-axis label
#   band         = "iqr" (25th-75th percentile of the members), "p90" (5th-95th percentile) or
#                  "both" (box-plot style: thick IQR bar + thin 5th-95th percentile whisker)
#   obs          = TRUE adds the observed PRs (diamonds, RP in obs_rps_fig6)
# Bars are capped at the plot limit; an arrow marks where the upper bound runs off the plot.
make_fig6_v2 <- function(centre_col = "median", centre_label = "single-member median", band = "iqr", obs = FALSE) {
  d <- fig6_v2_data
  lo <- if (band == "iqr") d$q25 else d$q05
  hi <- if (band == "iqr") d$q75 else d$q95
  d$lo_c    <- pmax(lo, fig6_v2_ylim[1])
  d$hi_c    <- pmin(hi, fig6_v2_ylim[2])
  d$q25_c   <- pmax(d$q25, fig6_v2_ylim[1])
  d$q75_c   <- pmin(d$q75, fig6_v2_ylim[2])
  d$clipped <- hi > fig6_v2_ylim[2]
  band_lab  <- switch(band, iqr = "single-member median and IQR", p90 = "single-member median and 5\u201395%",
                      both = "single-member median, IQR and 5\u201395%")

  ggplot(d, aes(RP, .data[[centre_col]], colour = k_label, group = k_label)) +
    geom_hline(yintercept = 1, linetype = "dashed", colour = "grey50") +
    { if (band == "both")
        list(geom_linerange(aes(ymin = lo_c, ymax = hi_c), linewidth = 0.35, position = dodge, alpha = 0.8),
             geom_linerange(aes(ymin = q25_c, ymax = q75_c), linewidth = 1.6, position = dodge, alpha = 0.6))
      else geom_errorbar(aes(ymin = lo_c, ymax = hi_c), width = 0.08, linewidth = 0.6,
                         position = dodge, alpha = 0.85) } +
    geom_line(position = dodge, linewidth = 0.9) +
    geom_point(aes(shape = "CESM2-LENS2"), position = dodge, size = 2.2) +
    { if (obs && show_obs_ci) geom_errorbar(data = fig6_v2_obs, aes(RP, ymin = obs_lo, ymax = obs_hi, group = k_label),
                                            inherit.aes = FALSE, colour = "grey30", linetype = "dotted",
                                            width = 0.05, linewidth = 0.4, position = dodge) } +
    { if (obs) geom_point(data = fig6_v2_obs, aes(RP, obs, fill = k_label, group = k_label, shape = "Observations"),
                          inherit.aes = FALSE, colour = "black", size = obs_size, stroke = 0.45, position = dodge, na.rm = TRUE,
                          show.legend = c(colour = FALSE, fill = FALSE, shape = TRUE)) } +
    geom_point(data = subset(d, clipped), aes(RP, fig6_v2_ylim[2] * 0.5), shape = 17, size = 1.8,
               position = dodge, show.legend = FALSE) +   # triangle: upper bound beyond the plotted range
    facet_wrap(~ event, nrow = 1, labeller = as_labeller(fig6_v2_panel_tags)) +
    scale_x_log10(breaks = rp_fig6_v2) +
    log10_y(10^seq(0, 12, by = 2)) +
    coord_cartesian(ylim = fig6_v2_ylim) +
    scale_colour_viridis_d(option = "magma", end = 0.75, name = sprintf("Recurrence (k in n = %d yr)", n)) +
    scale_fill_viridis_d(option = "magma", end = 0.75, guide = "none", drop = FALSE) +   # same colours as the lines
    guides(colour = guide_legend(override.aes = list(shape = 16))) +
    scale_shape_manual(name = NULL, values = c("CESM2-LENS2" = 16, "Observations" = 23),
                       guide = if (obs) guide_legend(override.aes = list(colour = "black", fill = "grey70", size = 2.2)) else "none") +
    labs(x = "Return period (years)",
         y = sprintf("Probability ratio\n(%s)", if (centre_col == "median") band_lab else paste(centre_label, "\u00B1", band_lab))) +
    theme_paper +
    theme(plot.caption = element_text(size = 7, hjust = 0.5, face = "italic", colour = "grey40"),
          axis.text.y = element_text(size = 7),
          axis.text.x = element_text(size = 8),
          strip.text = element_text(face = "bold", size = 11, hjust = 0))
}

save_fig6_v2 <- function(p, name) {
  ggsave(out_file(fig_dir, paste0(name, ".png")), p, width = 9.5, height = 4, dpi = 600)
  ggsave(out_file(fig_dir, paste0(name, ".pdf")), p, width = 9.5, height = 4, device = cairo_pdf)
}

# ---- 1) models only: single-member median +/- IQR ----
fig6_models <- make_fig6_v2(band = "iqr", obs = FALSE)
fig6_models
save_fig6_v2(fig6_models, "Figure6_PR_vs_RP_models_IQR")

# ---- 2) models + observations: single-member median +/- IQR, observed PRs as diamonds ----
fig6_models_obs <- make_fig6_v2(band = "iqr", obs = TRUE)
fig6_models_obs
save_fig6_v2(fig6_models_obs, "Figure6_PR_vs_RP_models_IQR_obs")

# ---- 3) models + observations: single-member median, thick bar = IQR, thin line = 5-95th percentile ----
fig6_models_obs_p90 <- make_fig6_v2(band = "both", obs = TRUE)
fig6_models_obs_p90
save_fig6_v2(fig6_models_obs_p90, "Figure6_PR_vs_RP_models_5-95_obs")

# (pooled-fit median instead of the single-member median: make_fig6_v2("pooled_median", "pooled median", ...))

write.csv(fig6_v2_data, out_file(fig_dir, "Figure6_V2_data.csv"), row.names = FALSE)


# ==================================================================================
# FIGURE 7 - Probability ratio vs GMST anomaly, relative to the counterfactual climate
#   colours: at least k exceedances in n years; solid = median of single members
#   (shading: IQR); dashed = pooled fit; black dash-dot = single-year (Bernoulli) ratio
# ==================================================================================

fig7_panel <- function(curves, rp) {
  cv <- curves
  # x-axis as warming relative to the pre-industrial counterfactual: the GMST grid is relative to 1951-1980,
  # so subtract the median counterfactual GMST of the members (G_cf = G_2018 - 1.2, about -0.25).
  # Then PR = 1 at 0 and the present day (2018) is at 1.2.
  g_ref  <- attr(curves, "cov_ref")
  cv$cov <- cv$cov - g_ref
  cv$event  <- factor(lab_map[cv$event], levels = lab_levels)
  cv$median <- ifelse(is.finite(cv$median) & cv$median > 0, cv$median, NA)
  cv$lower  <- pmax(cap_inf(cv$lower), 1e-300)
  cv$upper  <- cap_inf(cv$upper)

  kc <- cv[cv$curve != "bern", ]
  kc$k_label <- factor(paste0("k \u2265 ", sub("^k", "", kc$curve)), levels = paste0("k \u2265 ", k_values))
  single <- kc[kc$type == "single", ]
  pooled <- kc[kc$type == "pooled", ]
  bern   <- cv[cv$curve == "bern" & cv$type == "single", ]

  ggplot() +
    geom_hline(yintercept = 1, linetype = "dotted", colour = "grey40") +
    geom_vline(xintercept = attr(curves, "cov_f") - g_ref, linetype = "dashed", colour = "grey70", linewidth = 0.4) +
    geom_vline(xintercept = 0, linetype = "dotted", colour = "grey70", linewidth = 0.4) +
    geom_ribbon(data = single, aes(cov, ymin = lower, ymax = upper, fill = k_label), alpha = 0.18) +
    geom_ribbon(data = bern, aes(cov, ymin = lower, ymax = upper), fill = "grey30", alpha = 0.12) +
    geom_line(data = single, aes(cov, median, colour = k_label, linetype = "Single members (median, IQR)"), linewidth = 0.9) +
    geom_line(data = pooled, aes(cov, median, colour = k_label, linetype = "Pooled fit"), linewidth = 0.9) +
    geom_line(data = bern, aes(cov, median, linetype = "Single year (Bernoulli)"), colour = "black", linewidth = 0.8) +
    facet_wrap(~ event, nrow = 1) +
    log10_y(10^seq(-2, 16, by = 2)) +
    coord_cartesian(ylim = fig7_ylim) +
    scale_colour_viridis_d(option = "plasma", end = 0.85, name = sprintf("At least k in %d years", n)) +
    scale_fill_viridis_d(option = "plasma", end = 0.85, name = sprintf("At least k in %d years", n)) +
    scale_linetype_manual(name = NULL,
                          values = c("Single members (median, IQR)" = "solid",
                                     "Pooled fit" = "dashed",
                                     "Single year (Bernoulli)" = "dotdash")) +
    labs(title = sprintf("%d-year return-period threshold", rp),
         x = "GMST anomaly relative to counterfactual (\u00B0C)", y = "Probability ratio") +
    theme_paper
}

fig7 <- wrap_plots(lapply(seq_along(rp_models), function(i) fig7_panel(curves_list[[i]], rp_models[i])), ncol = 1) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a", tag_suffix = ")") &
  theme(legend.position = "bottom", legend.box = "vertical")

fig7
ggsave(out_file(fig_dir, "Figure7_PR_vs_GMST_RP5_RP10.png"), fig7, width = 8.5, height = 8, dpi = 600)
ggsave(out_file(fig_dir, "Figure7_PR_vs_GMST_RP5_RP10.pdf"), fig7, width = 8.5, height = 8, device = cairo_pdf)


# ==================================================================================
# FIGURE S - Logistic fits in CESM2-LENS2 (members, median, pooled) and observations
# ==================================================================================

figS_panel <- function(i) {
  rp  <- rp_models[i]
  obs <- if (rp %in% obs_rps_to_show) obs_fits[[paste0("RP", rp)]]$models else NULL
  fits <- suppressMessages(plot_logistic_fits(ens_list[[i]], obs_mdls = obs, title = sprintf("%d-year return-period threshold", rp)))
  suppressMessages(
    fits$plot +
      facet_wrap(~ type, nrow = 1, scales = "free_y",
                 labeller = as_labeller(c(PE = "P-E", TX = "TX90p", BIV = "BIV"))) +
      labs(subtitle = NULL) +
      theme_paper
  )
}

figS <- wrap_plots(lapply(seq_along(rp_models), figS_panel), ncol = 1) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a", tag_suffix = ")") &
  theme(legend.position = "bottom")

figS
ggsave(out_file(fig_dir, "FigureS_LogisticFits_RP5_RP10.png"), figS, width = 10, height = 8, dpi = 600)


# ==================================================================================
# Data behind the figures
# ==================================================================================

for (i in seq_along(rp_models)) {
  write.csv(pr_member_summary(ens_list[[i]]$single),
            out_file(fig_dir, paste0("Figure6_data_RP", rp_models[i], ".csv")), row.names = FALSE)
  write.csv(curves_list[[i]], out_file(fig_dir, paste0("Figure7_data_RP", rp_models[i], ".csv")), row.names = FALSE)
}

}   # end if (run_models)

