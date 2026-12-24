###################################################################################
# Supplementary material figures for: "New framework to attribute multivariate-
#               and temporal-compounding extremes to anthropogenic climate change"
#               (Deidda et al.)
#
#   Figure S_PR   - CESM2-LENS2 probability ratio vs GMST anomaly,
#                    panels a)-d) for return periods 2, 3, 5, 10 years
#   Figure S_Logit- Logistic fits in CESM2-LENS2 (members, median, pooled),
#                    with observations overlaid (obs_rps_to_show),
#                    panels a)-d) for return periods 2, 3, 5, 10 years
#   Figure S8      - violin plots of the probability ratios (single members, pooled, observations),
#                    panels a)-d) for return periods 2, 3, 5, 10 (single file)
#   Figure S_obs  - Temporal attribution in observations (Figure 5 style: index
#                    series, binary exceedance series, logistic fit vs GMST),
#                    one figure per return period in rp_fig5_extra (RP2, RP3
#                    by default)
#
# Figure 7 / Figure S of Paper_Figures.R for rp_models = c(2, 3, 5, 10).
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
library(patchwork)   # combines panels and adds the a), b), c), d) labels

# ---- Season: same Mi, Me as the PreProcessing run (e.g. 4, 10 = April-October; 4, 8 = April-August) ----
Mi <- 4
Me <- 10

pkg_dir <- "C:/Users/Cristina/OneDrive - Vrije Universiteit Brussel/Documents/GitHub_Projects/CompoundAttribution/rwwa-Temporal_V2"
source(file.path(pkg_dir, "paper", "Settings_Season.R"))   # obs_file, model_dir, run_models, fig_dir/tab_dir/ens_dir; loads the functions

fig_dir<-"C:/Users/Cristina/OneDrive - Vrije Universiteit Brussel/Documents/GitHub_Projects/CompoundAttribution/rwwa-Temporal_V2/Plots/SupplementaryV2"

# ==================================================================================
# Settings
# ==================================================================================

rp_models  <- c(2, 3, 5, 10)   # return periods for panels a), b), c), d)
n          <- 5                # years in the window
k_values   <- 1:4               # at least k exceedances in n years
y_event    <- 2018              # factual climate: smoothed GMST in this year
dT         <- -1.2              # counterfactual climate: factual GMST + dT
window_yrs <- c(2018, 2022)     # recent window highlighted in the observations figures
show_ar1_S <- FALSE         # Figure-5-style SI panels: TRUE also draws the AR(1) curves
rp_fig5_extra <- c(2, 3)        # extra return periods to make the Figure-5-style (observations) panel set for

k1_bernoulli <- TRUE       # k = 1 is the single-year (Bernoulli) PR, as in the paper
recompute    <- FALSE      # FALSE: reuse the saved ensemble results (.rds) if they exist

# Which return periods get the observations overlay in the logistic-fits figure
# (black dash-dot line + rug ticks). Explicit list, so there's no risk of the
# panel-vs-observations match silently breaking. The paper does not fit
# observations at return periods beyond 5 years (too few events), so only RP5
# is included by default -- extend if you've checked the fit is reliable for
# RP2/RP3 too.
obs_rps_to_show <- c(2, 3, 5, 10)   # observations overlaid in every panel (RP10: few observed events, see the printed check)

fig7_ylim <- c(1e-2, 1e12)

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
       annotation_logticks(sides = "l", linewidth = 0.3))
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
# 2. Analyses (ensembles are saved per return period, so re-runs are quick)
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

# observed exceedances and logistic models. Computed for every return period any
# section of this script needs (the observations overlay in the logistic-fits
# figure, plus the Figure-5-style observations panel sets below) -- not just
# obs_rps_to_show, so obs_fits$RP2 / obs_fits$RP3 are always available even if
# obs_rps_to_show is left at its default of just RP5.
obs_rp_list <- sort(unique(c(obs_rps_to_show, rp_fig5_extra)))
obs_fits <- setNames(lapply(obs_rp_list, function(rp) {
  exc <- exceedances(df_m_obs, varnm = c("tx90p", "pe"), dist = c("gev", "norm"), rp = rp, lower = c(F, T))
  list(exc = exc,
       models = list(pe       = fit_logistic(exc, "exc_pe"),
                     tx90p    = fit_logistic(exc, "exc_tx90p"),
                     compound = fit_logistic(exc, "exc_compound")))
}), paste0("RP", obs_rp_list))

# Sanity check: confirm the observed logistic models actually fit (non-NULL,
# with observed exceedances), so a missing black line has a clear printed
# cause instead of silently vanishing inside plot_logistic_fits().
for (rp in obs_rp_list) {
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
if (run_models) {   # Figures S_PR and S_Logit need the models

# FIGURE S_PR - Probability ratio vs GMST anomaly, relative to the counterfactual
#   climate, for RP = 2, 3, 5, 10 (panels a-d). Same style as Figure 7:
#   colours = at least k exceedances in n years; solid = median of single members
#   (shading: IQR); dashed = pooled fit; black dash-dot = single-year (Bernoulli) ratio
# ==================================================================================

fig_pr_panel <- function(curves, rp) {
  cv <- curves
  cv$event  <- factor(lab_map[cv$event], levels = lab_levels)
  cv$median <- ifelse(is.finite(cv$median) & cv$median > 0, cv$median, NA)
  cv$lower  <- pmax(cap_inf(cv$lower), 1e-300)
  cv$upper  <- cap_inf(cv$upper)
  # x-axis relative to the counterfactual climate (as Figure 5 in the main text): 0 = counterfactual, 1.2 = 2018
  g_ref  <- attr(curves, "cov_ref")
  cv$cov <- cv$cov - g_ref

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

figS_PR <- wrap_plots(lapply(seq_along(rp_models), function(i) fig_pr_panel(curves_list[[i]], rp_models[i])), ncol = 1) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a", tag_suffix = ")") &
  theme(legend.position = "bottom", legend.box = "vertical")

figS_PR
ggsave(out_file(fig_dir, "FigureS_PR_vs_GMST_RP2_RP3_RP5_RP10.png"), figS_PR, width = 8.5, height = 15, dpi = 600)
ggsave(out_file(fig_dir, "FigureS_PR_vs_GMST_RP2_RP3_RP5_RP10.pdf"), figS_PR, width = 8.5, height = 15, device = cairo_pdf)


# ==================================================================================
# FIGURE S_Logit - Logistic fits in CESM2-LENS2 (members, median, pooled), with
#   observations overlaid where available (obs_rps_to_show), for RP = 2, 3, 5, 10
# ==================================================================================

figS_logit_panel <- function(i) {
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

figS_Logit <- wrap_plots(lapply(seq_along(rp_models), figS_logit_panel), ncol = 1) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a", tag_suffix = ")") &
  theme(legend.position = "bottom")

figS_Logit
ggsave(out_file(fig_dir, "FigureS_LogisticFits_RP2_RP3_RP5_RP10.png"), figS_Logit, width = 10, height = 15, dpi = 600)
ggsave(out_file(fig_dir, "FigureS_LogisticFits_RP2_RP3_RP5_RP10.pdf"), figS_Logit, width = 10, height = 15, device = cairo_pdf)

}   # end if (run_models)

# ==================================================================================
# FIGURE S_obs - Temporal attribution in observations (Figure 5 style), for the
#   extra return periods in rp_fig5_extra (RP2, RP3 by default). Generalized from
#   the FIGURE 5 section of Paper_Figures.R (which is fixed to RP5): one figure
#   per return period, each with its own a)-i) panel tags, same 3x3 layout
#   (index series / binary series / logistic fit, for P-E, TX90p, BIV).
# ==================================================================================

make_fig5_for_rp <- function(rp) {

  exc_obs <- obs_fits[[paste0("RP", rp)]]$exc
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
      annotate("label", x = min(d$year), y = th, label = sprintf("%d-yr return level = %.1f", rp, th),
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
      labs(title = sprintf("BIV: hot-dry years (%d exceedances)", sum(d$comp)),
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
      scale_x_continuous(limits = range(exc_obs$year) + c(-0.5, 0.5)) +   # same x-axis in all three panels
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
      { if (show_ar1_S) geom_line(data = ar, aes(gmst, p, linetype = model), colour = "grey35", linewidth = 0.5) } +
      geom_line(data = cur, aes(gmst, p, linetype = "Logistic model (90% CI)"), colour = ev_cols[[lab]], linewidth = 1) +
      geom_point(data = d[!is.na(d$gmst), ], aes(gmst, y),
                 position = position_jitter(height = 0.02, width = 0, seed = 1),
                 colour = ev_cols[[lab]], alpha = 0.55, size = 1.1) +
      geom_point(data = pts, aes(gmst, p), shape = 21, fill = "white", colour = "black", size = 2) +
      annotate("text", x = G_f,  y = p_f,  label = sprintf("p[f] == '%.2f'", p_f),  parse = TRUE,
               hjust = 1.15, vjust = -0.4, size = 2.8) +
      annotate("text", x = G_cf, y = p_cf, label = sprintf("p[cf] == %.3f", p_cf), parse = TRUE,
               hjust = -0.15, vjust = -0.6, size = 2.8) +
      guides(linetype = guide_legend(override.aes = list(colour = "grey30", fill = NA))) +
      scale_linetype_manual(name = NULL,
                            values = c("Logistic model (90% CI)" = "solid",
                                       "AR(1): previous year not extreme" = "22",
                                       "AR(1): previous year extreme" = "dotted")) +
      coord_cartesian(ylim = c(0, 1)) +
      labs(title = sprintf("%s: P(exceedance) vs GMST", lab), x = "GMST anomaly (°C)", y = "P(exceedance)") +
      theme_paper
  }

  # same layout as Figure 5 in the main text: no BIV scatter (it is in Figure 2a), panels a)-h)
  row1 <- ts_panel("pe", "P-E (mm)") | ts_panel("tx90p", "TX90p (days)")
  row2 <- bin_panel("pe")   | bin_panel("tx90p")   | bin_panel("compound")
  row3 <- logit_panel("pe") | logit_panel("tx90p") | logit_panel("compound")
  wrap_plots(row1, row2, row3, ncol = 1) +
    plot_layout(guides = "collect") +
    plot_annotation(tag_levels = "a", tag_suffix = ")") &
    theme(legend.position = "none")   # no legend: the caption explains the logistic fit and its 90% CI
}

for (rp in rp_fig5_extra) {
  fig <- make_fig5_for_rp(rp)
  print(fig)
  ggsave(out_file(fig_dir, sprintf("FigureS_obs_temporal_RP%d.png", rp)), fig, width = 11, height = 9, dpi = 600)
  ggsave(out_file(fig_dir, sprintf("FigureS_obs_temporal_RP%d.pdf", rp)), fig, width = 11, height = 9, device = cairo_pdf)
}


if (run_models) {   # data behind the model figures

# ==================================================================================
# Data behind the figures
# ==================================================================================

k_lab   <- function(k) ifelse(k == 1 & k1_bernoulli, "k = 1", paste0("k \u2265 ", k))
pr_name <- function(k) ifelse(k == 1 & k1_bernoulli, "PR_bern", paste0("PR_k", k))

pr_member_summary <- function(mat) {
  do.call(rbind, lapply(names(lab_map), function(ev) {
    do.call(rbind, lapply(k_values, function(k) {
      x <- cap_inf(mat[, paste0(ev, ":", pr_name(k))])
      data.frame(event = lab_map[[ev]], k_label = k_lab(k),
                 median = median(x, na.rm = TRUE),
                 q25 = unname(quantile(x, 0.25, na.rm = TRUE)),
                 q75 = unname(quantile(x, 0.75, na.rm = TRUE)))
    }))
  }))
}

for (i in seq_along(rp_models)) {
  write.csv(pr_member_summary(ens_list[[i]]$single),
            out_file(fig_dir, paste0("FigureS_PR_member_summary_RP", rp_models[i], ".csv")), row.names = FALSE)
  write.csv(curves_list[[i]], out_file(fig_dir, paste0("FigureS_PR_vs_GMST_data_RP", rp_models[i], ".csv")), row.names = FALSE)
}

# ==================================================================================
# FIGURE S8 - Distribution of probability ratios in CESM2-LENS2 for the return periods in rp_models
#   (2, 3, 5, 10 years), one panel per return period (a-d), in a single file:
#     FigureS_Violin_RP2_RP3_RP5_RP10   single members (violins), pooled fit and observations (points, 5-95% bars)
#   Uses the cached ensembles (ens_list, same as Figures 6-7 and the tables) and the observational
#   parametric bootstrap (1000 samples, cached in ens_dir as obs_boot_RP<T>).
#   save_lineplots = TRUE also saves the median/IQR line plots per return period (not in the SI).
# ==================================================================================

show_obs_ci <- TRUE            # error bars of the observational bootstrap interval
ylim_box    <- c(0.5, 1e10)    # y range of the violin plots
k_levels    <- k_lab(k_values)
save_lineplots <- FALSE        # TRUE: also the line plots (median and IQR) per return period

# event names taken from each result: "tx..." -> TX, "pe..." -> PE, "compound" -> BIV
make_event_map <- function(nms) {
  ev  <- setdiff(unique(sub(":.*", "", nms)), "n")
  lab <- ifelse(grepl("^tx", ev, ignore.case = TRUE), "TX",
                ifelse(grepl("^pe", ev, ignore.case = TRUE), "PE",
                       ifelse(ev == "compound", "BIV", NA)))
  setNames(lab[!is.na(lab)], ev[!is.na(lab)])
}

obs_boot <- function(rp) {
  f <- out_file(ens_dir, paste0("obs_boot_RP", rp, ".rds"))
  if (!recompute && file.exists(f)) return(readRDS(f))
  set.seed(1234)
  res <- temporal_boot_ci(df_m_obs, varnm = c("tx90p", "pe"), dist = c("gev", "norm"), rp = rp, lower = c(F, T),
                          covnm = "gmst", cov_f = cov_f_obs, cov_cf = cov_cf_obs, n = n, k = k_values,
                          boot_type = "parametric", nsamp = 1000, ci = 0.9)
  saveRDS(res, f)
  res
}

pr_long_members <- function(mat, dataset_name) {
  emap <- make_event_map(colnames(mat))
  do.call(rbind, lapply(names(emap), function(ev) {
    do.call(rbind, lapply(k_values, function(k) {
      data.frame(type = emap[[ev]], k = k, k_label = k_lab(k), value = mat[, paste0(ev, ":", pr_name(k))],
                 dataset = dataset_name, row.names = NULL, stringsAsFactors = FALSE)
    }))
  }))
}

pr_long_obs <- function(res, dataset_name = "Observations") {
  emap <- make_event_map(rownames(res))
  do.call(rbind, lapply(names(emap), function(ev) {
    do.call(rbind, lapply(k_values, function(k) {
      rnm <- paste0(ev, ":", pr_name(k))
      data.frame(type = emap[[ev]], k = k, k_label = k_lab(k),
                 value = res[rnm, 1], lower = res[rnm, 2], upper = res[rnm, 3],
                 dataset = dataset_name, row.names = NULL, stringsAsFactors = FALSE)
    }))
  }))
}

set_factors <- function(df) {
  df$type    <- factor(df$type, levels = c("PE", "TX", "BIV"))
  df$k_label <- factor(df$k_label, levels = k_levels)
  df
}

violin_panels <- list()
for (i in seq_along(rp_models)) {
  rp     <- rp_models[i]
  ens    <- ens_list[[i]]
  df_obs <- set_factors(pr_long_obs(obs_boot(rp)))
  df_sin <- set_factors(pr_long_members(ens$single, "Single simulations"))
  df_poo <- set_factors(pr_long_members(ens$pooled, "Pooled"))

  p_violin <- plot_PR_multi(df_sin, df_poo, df_obs, plot_type = "violin", ylim = ylim_box)
  if (show_obs_ci) p_violin <- p_violin +
    geom_errorbar(data = df_obs, aes(x = type, ymin = lower, ymax = upper), inherit.aes = FALSE, width = 0.15, colour = "blue")
  violin_panels[[i]] <- p_violin + labs(title = sprintf("%d-year return-period threshold", rp))

  if (save_lineplots) {
    ggsave(out_file(fig_dir, sprintf("Lineplot_smooth_PBbin_more_RP%d_singlemodels.png", rp)),
           plot_PR_summary(df_sin, y_limits = c(0.5, 1e10)), width = 8.5, height = 4.2, dpi = 600)
    ggsave(out_file(fig_dir, sprintf("Lineplot_smooth_PBbin_more_RP%d_pool.png", rp)),
           plot_PR_summary(df_poo, y_limits = c(0.5, 1e10)), width = 8.5, height = 4.2, dpi = 600)
  }
  write.csv(rbind(df_sin, df_poo, transform(df_obs, lower = NULL, upper = NULL)),
            out_file(fig_dir, sprintf("FigureS_violin_data_RP%d.csv", rp)), row.names = FALSE)
}

# one figure, panels a)-d), one legend at the bottom
figS_violin <- wrap_plots(violin_panels, ncol = 1) +
  plot_layout(guides = "collect") +
  plot_annotation(tag_levels = "a", tag_suffix = ")") &
  theme(legend.position = "bottom",
        plot.title = element_text(size = 11, face = "bold"),
        plot.tag   = element_text(size = 12, face = "bold"))

figS_violin
fname <- paste0("FigureS_Violin_RP", paste(rp_models, collapse = "_RP"))
ggsave(out_file(fig_dir, paste0(fname, ".png")), figS_violin, width = 8.5, height = 4 * length(rp_models), dpi = 600)
ggsave(out_file(fig_dir, paste0(fname, ".pdf")), figS_violin, width = 8.5, height = 4 * length(rp_models), device = cairo_pdf)
message("Figure S8 saved: ", out_file(fig_dir, paste0(fname, ".png")))

###################################################################################
# END
###################################################################################

}   # end if (run_models)
