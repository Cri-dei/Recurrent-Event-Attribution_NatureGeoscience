####################### Compound Attribution ######################################
####################### Temporal Attribution with rwwa ############################
# Observations: bootstrap confidence intervals (temporal_boot_ci)
# Models (CESM2-LENS2): spread across members + pooled fit (temporal_ensemble)
# rwwa-Temporal_V2: season (Mi, Me) and return period per variable set at the top;
#   observations from the PreProcessing pipeline (V10/V11): tx90p_pe_gmst<season_tag>.csv
#   results in rwwa-Temporal_V2/Analysis, file names ending _Mi<Mi>Me<Me>
# Author: Cristina Deidda
###################################################################################

#library(rwwa)       # fit_ns, eff_return_level, synthesis, ...
library(ncdf4)

# ------------------------------------------------------------------------------
# Season and files
# ------------------------------------------------------------------------------

Mi <- 4; Me <- 10        # growing season of the indices (first and last month): same as the PreProcessing run

pkg_dir <- "C:/Users/Cristina/OneDrive - Vrije Universiteit Brussel/Documents/GitHub_Projects/CompoundAttribution/rwwa-Temporal_V2"
source(file.path(pkg_dir, "paper", "Settings_Season.R"))   # obs_file, model_dir, run_models, ana_dir; loads the functions
# run_models is TRUE only if the CESM2-LENS2 indices of this season exist (Final variables/CESM2-LENS2<season_tag>);
# set it to FALSE here to run the observations only

outp_dir <- ana_dir     # all results of this script: rwwa-Temporal_V2/Analysis (names end _Mi<Mi>Me<Me>)
plot_dir<-"C:/Users/Cristina/OneDrive - Vrije Universiteit Brussel/Documents/GitHub_Projects/CompoundAttribution/rwwa-Temporal_V2/Plots"
table_dir<-"C:/Users/Cristina/OneDrive - Vrije Universiteit Brussel/Documents/GitHub_Projects/CompoundAttribution/rwwa-Temporal_V2/Tables"
  
# ------------------------------------------------------------------------------
# Settings
# ------------------------------------------------------------------------------

rp_tx <- 2             # return period of the TX90p threshold
rp_pe <- 2             # return period of the P-E threshold
ret_period <- c(rp_tx, rp_pe)                 # one per variable, in the order of varnm = c("tx90p", "pe")
rp_tag <- if (rp_tx == rp_pe) paste0("RP", rp_tx) else paste0("RP", rp_tx, "_", rp_pe)   # file names: RP10, or RP10_5 (TX90p 10, P-E 5)

n          <- 5         # years in the window
k_values   <- 1:4       # at least k exceedances in n years
y_event    <- 2018      # factual climate: smoothed GMST in this year
dT         <- -1.2      # counterfactual climate: factual GMST + dT
ci_level   <- 0.90      # width of the intervals

# Figures (section 4)
show_obs_ci <- TRUE                 # error bars of the observational bootstrap interval
ylim_box    <- c(0.5, 1e10)         # y range of the box/violin plots

# event names taken from each result: "tx..." -> TX, "pe..." -> PE, "compound" -> BIV (used in sections 3 and 4)
make_event_map <- function(nms) {
  ev  <- setdiff(unique(sub(":.*", "", nms)), "n")
  lab <- ifelse(grepl("^tx", ev, ignore.case = TRUE), "TX",
                ifelse(grepl("^pe", ev, ignore.case = TRUE), "PE",
                       ifelse(ev == "compound", "BIV", NA)))
  setNames(lab[!is.na(lab)], ev[!is.na(lab)])
}

# Figures (section 4)
show_obs_ci <- TRUE                 # error bars of the observational bootstrap interval
ylim_box    <- c(0.5, 1e10)         # y range of the box/violin plots

# event names taken from each result: "tx..." -> TX, "pe..." -> PE, "compound" -> BIV (used in sections 3 and 4)
make_event_map <- function(nms) {
  ev  <- setdiff(unique(sub(":.*", "", nms)), "n")
  lab <- ifelse(grepl("^tx", ev, ignore.case = TRUE), "TX",
                ifelse(grepl("^pe", ev, ignore.case = TRUE), "PE",
                       ifelse(ev == "compound", "BIV", NA)))
  setNames(lab[!is.na(lab)], ev[!is.na(lab)])
}


###################################################################################
################################ 1. OBSERVATIONS ##################################
###################################################################################

# data.frame with one row per year: year, gmst (smoothed), tx90p, pe
if (!file.exists(obs_file)) stop("Observation file not found: ", obs_file, "\nRun the PreProcessing pipeline with Mi, Me = ", Mi, ", ", Me)
df_m_obs <- read.csv(obs_file)
cat("Observations:", basename(obs_file), "-", nrow(df_m_obs), "years,", min(df_m_obs$year), "-", max(df_m_obs$year), "\n")

# factual and counterfactual climates
cov_f  <- df_m_obs[df_m_obs$year == y_event, "gmst", drop = FALSE]
cov_cf <- cov_f + dT

# ---- thresholds and exceedances (to check the number of events) ----
exc_obs <- exceedances(df_m_obs, varnm = c("tx90p", "pe"), dist = c("gev", "norm"), rp = ret_period, lower = c(F, T))
print(attr(exc_obs, "thresholds"))     # thresholds and number of exceedances (few events -> unstable logistic fits)
cat("Compound years:", exc_obs$year[exc_obs$exc_compound == 1], "\n")
write.csv(attr(exc_obs, "thresholds"), out_file(outp_dir, paste0("Thresholds_obs_", rp_tag, ".csv")), row.names = FALSE)
write.csv(exc_obs, out_file(outp_dir, paste0("Exceedances_obs_", rp_tag, ".csv")), row.names = FALSE)

# ---- logistic fits ----
mdl_tx   <- fit_logistic(exc_obs, "exc_tx90p")
mdl_pe   <- fit_logistic(exc_obs, "exc_pe")
mdl_comp <- fit_logistic(exc_obs, "exc_compound")

png(out_file(outp_dir, paste0("Obs_LogisticFit_", rp_tag, ".png")), width = 2400, height = 800, res = 200)
par(mfrow = c(1, 3), mar = c(4, 4, 2.5, 1))
plot_logistic_fit(mdl_pe,   cov_f, cov_cf, main = "pe");      mtext("a)", side = 3, adj = 0, line = 0.5)
plot_logistic_fit(mdl_tx,   cov_f, cov_cf, main = "tx90p");    mtext("b)", side = 3, adj = 0, line = 0.5)
plot_logistic_fit(mdl_comp, cov_f, cov_cf, main = "Compound"); mtext("c)", side = 3, adj = 0, line = 0.5)
dev.off()

# ---- probability ratios with bootstrap confidence intervals ----
#   "nonparametric": resample years of the original data, refit thresholds, exceedances and logistic models
#   "parametric":    simulate exceedances from the fitted Bernoulli probabilities (thresholds fixed), refit the logistic models

res_obs_np <- temporal_boot_ci(df_m_obs, varnm = c("tx90p", "pe"), dist = c("gev", "norm"), rp = ret_period, lower = c(F, T),
                               covnm = "gmst", cov_f = cov_f, cov_cf = cov_cf, n = n, k = k_values,
                               boot_type = "nonparametric", nsamp = 1000, ci = ci_level)

res_obs_par <- temporal_boot_ci(df_m_obs, varnm = c("tx90p", "pe"), dist = c("gev", "norm"), rp = ret_period, lower = c(F, T),
                                covnm = "gmst", cov_f = cov_f, cov_cf = cov_cf, n = n, k = k_values,
                                boot_type = "parametric", nsamp = 1000, ci = ci_level)

# tables of probability ratios and of Bernoulli/binomial probabilities, for each event and k
pr_obs_np    <- temporal_pr_table(res_obs_np)
pr_obs_par   <- temporal_pr_table(res_obs_par)
prob_obs_np  <- temporal_prob_table(res_obs_np)
prob_obs_par <- temporal_prob_table(res_obs_par)

pr_obs_par
prob_obs_par

write.csv(pr_obs_np,    out_file(table_dir, paste0("PR_obs_nonparametric_", rp_tag, ".csv")), row.names = FALSE)
write.csv(pr_obs_par,   out_file(table_dir, paste0("PR_obs_parametric_", rp_tag, ".csv")), row.names = FALSE)
write.csv(prob_obs_np,  out_file(table_dir, paste0("Prob_obs_nonparametric_", rp_tag, ".csv")), row.names = FALSE)
write.csv(prob_obs_par, out_file(table_dir, paste0("Prob_obs_parametric_", rp_tag, ".csv")), row.names = FALSE)

# bootstrap used in the comparison with the models below
res_obs <- res_obs_par


###################################################################################
############################ 2. MODELS (CESM2-LENS2) ##############################
###################################################################################

if (run_models) {

list_variables <- c("TX90p_cmip6", "TX90p_smbb",
                    "PE_cmip6", "PE_smbb",
                    "TREFHT_anom_cmip6", "TREFHT_anom_smbb")

# this season's files: TX90p_cmip6_Mi4Me8.nc ... (or TX90p_cmip6.nc in CESM2-LENS2_Mi4Me8), found in Settings_Season.R
df_list <- read_model_variables(list_variables)

# merge CMIP6 and SMBB experiments
TX90p_model_all <- merge(df_list[["TX90p_cmip6"]], df_list[["TX90p_smbb"]], by = "date", all = TRUE)
PE_model_all    <- merge(df_list[["PE_cmip6"]], df_list[["PE_smbb"]], by = "date", all = TRUE)
gmst_model_all  <- merge(df_list[["TREFHT_anom_cmip6"]], df_list[["TREFHT_anom_smbb"]], by = "date", all = TRUE)
years_model_all <- as.numeric(format(gmst_model_all$date, "%Y"))

gmst_model_smooth <- smooth_gmst(gmst_model_all)

idx <- years_model_all >= 1953 & years_model_all <= 2022
TX90p_model <- TX90p_model_all[idx, ]
PE_model    <- PE_model_all[idx, ]
gmst_model  <- gmst_model_smooth[idx, ]
y_subset    <- years_model_all[idx]

tx_cols   <- setdiff(names(TX90p_model), "date")
pe_cols   <- setdiff(names(PE_model), "date")
gmst_cols <- setdiff(names(gmst_model), "date")
check_member_alignment(tx_cols, pe_cols, gmst_cols)

# one data.frame per member, with the same column names as the observations
members <- lapply(seq_along(tx_cols), function(i) {
  data.frame(year = y_subset,
             gmst = gmst_model[[gmst_cols[i]]],
             tx   = TX90p_model[[tx_cols[i]]],
             PE   = PE_model[[pe_cols[i]]])
})
names(members) <- paste0("m", seq_along(members))

# ---- single simulations + pooled ----
# each member's factual climate is its own smoothed GMST in y_event; counterfactual is that + dT
ens <- temporal_ensemble(members, varnm = c("tx", "PE"), dist = c("gev", "norm"), rp = ret_period, lower = c(F, T),
                         covnm = "gmst", ev_year = y_event, delta_cf = dT, n = n, k = k_values, ci = ci_level)

ens$single_summary[grepl("PR", rownames(ens$single_summary)), ]   # single simulations: median and interval
ens$pooled_summary[grepl("PR", rownames(ens$pooled_summary)), ]   # pooled model

write.csv(ens$single,         out_file(table_dir, paste0("PR_single_models_", rp_tag, ".csv")))
write.csv(ens$single_summary, out_file(table_dir, paste0("summary_single_models_", rp_tag, ".csv")))
write.csv(ens$pooled_summary, out_file(table_dir, paste0("summary_pooled_models_", rp_tag, ".csv")))

# ---- logistic fits: single members, their median, pooled fit, and observations ----

# (a) coloured ggplot version: one panel per event, PE / TX / BIV colours
library(ggplot2)
fits <- plot_logistic_fits(ens, obs_mdls = list(PE = mdl_pe, TX = mdl_tx, BIV = mdl_comp))
fits$plot
fits$slopes
ggsave(out_file(plot_dir, paste0("LogisticFit_models_obs_colour_", rp_tag, ".png")), fits$plot, width = 10, height = 4.5, dpi = 600)
write.csv(fits$slopes, out_file(outp_dir, paste0("LogisticFit_slopes_", rp_tag, ".csv")), row.names = FALSE)

# (b) base-R version: grey members, black median, red pooled, blue observations
png(out_file(outp_dir, paste0("LogisticFit_models_obs_", rp_tag, ".png")), width = 2400, height = 850, res = 200)
par(mfrow = c(1, 3), mar = c(4, 4.5, 2.5, 1))
plot_ensemble_logistic(ens, "PE",       obs_mdl = mdl_pe,   main = "P-E")
mtext("a)", side = 3, adj = 0, line = 0.5)
plot_ensemble_logistic(ens, "tx",       obs_mdl = mdl_tx,   main = "TX90p",    legend_pos = NA)
mtext("b)", side = 3, adj = 0, line = 0.5)
plot_ensemble_logistic(ens, "compound", obs_mdl = mdl_comp, main = "Compound", legend_pos = NA)
mtext("c)", side = 3, adj = 0, line = 0.5)
dev.off()

# ---- probability ratio as a function of GMST anomaly ----
curves <- temporal_pr_curves(ens, n = n, k = k_values)   # relative to y_event GMST + dT

png(out_file(plot_dir, paste0("PR_GMST_", rp_tag, "_past_limited.png")), width = 2400, height = 900, res = 200)
par(mfrow = c(1, 3), mar = c(4, 4.5, 2.5, 1))
plot_pr_curves(curves, "PE",       main = "P-E",      ylim = c(1e-2, 1e10))
mtext("a)", side = 3, adj = 0, line = 0.5)
plot_pr_curves(curves, "tx",       main = "TX90p",    ylim = c(1e-2, 1e10), legend_pos = NA)
mtext("b)", side = 3, adj = 0, line = 0.5)
plot_pr_curves(curves, "compound", main = "Compound", ylim = c(1e-2, 1e10), legend_pos = NA)
mtext("c)", side = 3, adj = 0, line = 0.5)
dev.off()

}   # end if (run_models)


###################################################################################
######################## 3. OBSERVATIONS vs MODELS ################################
###################################################################################

if (run_models) {

# compare, for each event and k, the observed estimate and interval with the model ensemble
emap_obs <- make_event_map(rownames(res_obs))               # e.g. tx90p -> TX, pe -> PE, compound -> BIV
emap_mod <- make_event_map(rownames(ens$single_summary))    # e.g. tx -> TX, PE -> PE, compound -> BIV

compare <- do.call(rbind, lapply(c("PE", "TX", "BIV"), function(lab) {
  ev_obs <- names(emap_obs)[emap_obs == lab]
  ev_mod <- names(emap_mod)[emap_mod == lab]
  do.call(rbind, lapply(c("PR_bern", paste0("PR_k", k_values)), function(q) {
    r_obs <- paste0(ev_obs, ":", q)
    r_mod <- paste0(ev_mod, ":", q)
    data.frame(event = lab, quantity = q,
               obs_est     = res_obs[r_obs, 1], obs_lower = res_obs[r_obs, 2], obs_upper = res_obs[r_obs, 3],
               mod_median  = ens$single_summary[r_mod, 1],
               mod_lower   = ens$single_summary[r_mod, 2],
               mod_upper   = ens$single_summary[r_mod, 3],
               pool_median = ens$pooled_summary[r_mod, 1],
               row.names = NULL)
  }))
}))
compare

write.csv(compare, out_file(table_dir, paste0("PR_obs_vs_models_", rp_tag, ".csv")), row.names = FALSE)

# WWA synthesis of observations and model, e.g. compound event, at least 2 in 5 years
# rwwa::synthesis() estimates the spread between models (chi2 / (n_models - 1)), so it needs at least two
# models: with CESM2-LENS2 only it fails ("missing value where TRUE/FALSE needed"). Skipped with a message.
syn <- tryCatch(
  synthesis(obs_in    = temporal_synthesis_input(list("Obs" = res_obs), "compound", "PR_k2"),
            models_in = temporal_synthesis_input(list("CESM2-LENS2" = ens$single_summary), "compound", "PR_k2"),
            synth_type = "PR"),
  error = function(e) { message("Synthesis skipped: rwwa::synthesis() needs at least two models (", conditionMessage(e), ")"); NULL })
if (!is.null(syn)) syn$df


###################################################################################
################## 4. BOXPLOTS AND VIOLIN PLOTS: OBS vs MODELS ####################
###################################################################################
# Same figures as in 3_Temporal_Attrib_Obs_Model.R, using plot_PR_multi() and
# plot_PR_single() from Compound_Attr_function.R (sourced at the top).
# Convention of select_PR(): k = 1 uses the single-year (Bernoulli) PR,
# k >= 2 uses the PR of "at least k exceedances in n years".

library(ggplot2)

k1_bernoulli <- TRUE
k_lab    <- function(k) ifelse(k == 1 & k1_bernoulli, "k = 1", paste0("k \u2265 ", k))
k_levels <- k_lab(k_values)
pr_name  <- function(k) ifelse(k == 1 & k1_bernoulli, "PR_bern", paste0("PR_k", k))

pr_long_members <- function(mat, dataset_name) {
  emap <- make_event_map(colnames(mat))
  do.call(rbind, lapply(names(emap), function(ev) {
    do.call(rbind, lapply(k_values, function(k) {
      cn <- paste0(ev, ":", pr_name(k))
      data.frame(type = emap[[ev]], k = k, k_label = k_lab(k), value = mat[, cn],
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

df_singlemodels <- set_factors(pr_long_members(ens$single, "Single simulations"))
df_pool         <- set_factors(pr_long_members(ens$pooled, "Pooled"))
df_obs          <- set_factors(pr_long_obs(res_obs))

# error bars of the observational bootstrap interval
add_obs_ci <- function(p) {
  if (!show_obs_ci) return(p)
  p + geom_errorbar(data = df_obs, aes(x = type, ymin = lower, ymax = upper),
                    inherit.aes = FALSE, width = 0.15, colour = "blue")
}

# ---- single simulations (distribution) + pooled and observations (points) ----
p_violin <- add_obs_ci(plot_PR_multi(df_singlemodels, df_pool, df_obs, plot_type = "violin",  ylim = ylim_box))
p_box    <- add_obs_ci(plot_PR_multi(df_singlemodels, df_pool, df_obs, plot_type = "boxplot", ylim = ylim_box))

p_violin
ggsave(out_file(plot_dir, paste0("Violinplot_smooth_PBbin_more_", rp_tag, ".png")), p_violin, width = 8.5, height = 4.2, dpi = 600)
ggsave(out_file(plot_dir, paste0("Boxplot_smooth_PBbin_more_", rp_tag, ".png")),    p_box,    width = 8.5, height = 4.2, dpi = 600)

# ---- single simulations only, with observations ----
p_single_box    <- add_obs_ci(plot_PR_single(df_models = df_singlemodels, df_obs = df_obs, plot_type = "boxplot", ylim = ylim_box))
p_single_violin <- add_obs_ci(plot_PR_single(df_models = df_singlemodels, df_obs = df_obs, plot_type = "violin",  ylim = ylim_box))

ggsave(out_file(plot_dir, paste0("SingleModels_boxplot_smooth_PBbin_more_", rp_tag, ".png")), p_single_box,    width = 8.5, height = 4.2, dpi = 600)
ggsave(out_file(plot_dir, paste0("SingleModels_violin_smooth_PBbin_more_", rp_tag, ".png")),  p_single_violin, width = 8.5, height = 4.2, dpi = 600)

# ---- pooled model only (one value per member's reference GMST), with observations ----
p_pool_box    <- add_obs_ci(plot_PR_single(df_models = df_pool, df_obs = df_obs, plot_type = "boxplot", ylim = c(0.5, 1e10)))
p_pool_violin <- add_obs_ci(plot_PR_single(df_models = df_pool, df_obs = df_obs, plot_type = "violin",  ylim = c(0.5, 1e10)))

ggsave(out_file(plot_dir, paste0("Pool_boxplot_smooth_PBbin_more_", rp_tag, ".png")), p_pool_box,    width = 8.5, height = 4.2, dpi = 600)
ggsave(out_file(plot_dir, paste0("Pool_violin_smooth_PBbin_more_", rp_tag, ".png")),  p_pool_violin, width = 8.5, height = 4.2, dpi = 600)

# ---- median and IQR across members (line plots) ----
p_line_single <- plot_PR_summary(df_singlemodels, y_limits = c(0.5, 1e10))
p_line_pool   <- plot_PR_summary(df_pool,         y_limits = c(0.5, 1e10))

ggsave(out_file(plot_dir, paste0("Lineplot_smooth_PBbin_more_", rp_tag, "_singlemodels.png")), p_line_single, width = 8.5, height = 4.2, dpi = 600)
ggsave(out_file(plot_dir, paste0("Lineplot_smooth_PBbin_more_", rp_tag, "_pool.png")),         p_line_pool,   width = 8.5, height = 4.2, dpi = 600)

# data behind the figures
write.csv(df_singlemodels, out_file(outp_dir, paste0("PR_plotdata_single_", rp_tag, ".csv")), row.names = FALSE)
write.csv(df_pool,         out_file(outp_dir, paste0("PR_plotdata_pooled_", rp_tag, ".csv")), row.names = FALSE)
write.csv(df_obs,          out_file(outp_dir, paste0("PR_plotdata_obs_", rp_tag, ".csv")),    row.names = FALSE)

}   # end if (run_models): sections 3-4
