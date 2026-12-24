####################################################################################
# Results report for one growing season (Mi-Me), ready for Overleaf, and AR(1) check
#
#   1. AR(1) check of the logistic model (autocorrelation of the exceedances):
#        model of the paper   logit P(y_t = 1) = b0 + b1 GMST_t
#        AR(1) variant        logit P(y_t = 1) = b0 + b1 GMST_t + b2 y_{t-1}
#      for the observations and for every CESM2-LENS2 member (and the pooled members), for each return period.
#      No autocorrelation: b2 not significant (Wald and likelihood-ratio test), AIC not lower with the lag,
#      lag-1 autocorrelation of the residuals within +-1.96/sqrt(n), and as many consecutive exceedance years
#      as expected from the model without lag.
#      Tables: Tables/AR1_obs<tag>.csv/.tex, Tables/AR1_models<tag>.csv/.tex
#
#   2. LaTeX report Report/<Mi..Me..>/Results<tag>.tex with all tables (Tables/) and figures (Plots/ and
#      the PreProcessing maps) of this season, figures copied to Report/<Mi..Me..>/figures.
#      Overleaf: zip the folder Report/<Mi..Me..> (right click > Send to > Compressed folder),
#      then New Project > Upload Project.
#
# Run AFTER Paper_Figures.R, Paper_Figures_Supplementary.R and Paper_Tables.R for the same season
# (it uses their tables, figures and cached ensembles).
#
# Author: Cristina Deidda
####################################################################################

library(ncdf4)

# ---- Season: same Mi, Me as the other scripts ----
Mi <- 4
Me <- 10

pkg_dir <- "C:/Users/Cristina/OneDrive - Vrije Universiteit Brussel/Documents/GitHub_Projects/CompoundAttribution/rwwa-Temporal_V2"
source(file.path(pkg_dir, "paper", "Settings_Season.R"))   # obs_file, run_models, tab_dir, fig_dir, ens_dir, out_tag, out_file()


# ==================================================================================
# Settings (same as Paper_Tables.R)
# ==================================================================================

varnm    <- c("tx90p", "pe")
dist     <- c("gev", "norm")
lower    <- c(FALSE, TRUE)
rp_list  <- list(2, 3, 5, 10)      # c(10, 5): TX90p 10 years, P-E 5 years
n_window <- 5
ev_year  <- 2018
delta_cf <- -1.2
labels   <- c(pe = "P-E", tx90p = "TX90p", compound = "BIV")

rp_map        <- 10      # return period of the PreProcessing scatter/maps figure (Figure 4) to include
include_single <- FALSE  # TRUE: also the single-member tables (Single_RP*.tex)

pre_plot_dir <- file.path(proj_dir, "PreProcessing", "Output", "Plots")          # PreProcessing figures
report_dir   <- file.path(pkg_dir, "Report", sub("^_", "", out_tag))             # e.g. Report/Mi4Me8
dir.create(file.path(report_dir, "figures"), showWarnings = FALSE, recursive = TRUE)

rp_names <- rp_name(rp_list)                  # "RP2", ..., "RP10_5"
rp_text  <- function(r) if (length(unique(r)) == 1) paste0(r[1], " yr") else paste0("TX90p ", r[1], " yr, P-E ", r[2], " yr")


# ==================================================================================
# 1. AR(1) check
# ==================================================================================

# binary series y and previous year's value (only when the previous year is in the data)
add_lag <- function(d, ycol, member = NA) {
  d <- d[order(d$year), ]
  data.frame(member = member, year = d$year, gmst = d$gmst, y = d[[ycol]],
             lag = d[[ycol]][match(d$year - 1, d$year)])
}

# logistic model with and without the AR(1) term, on the same years
fit_ar1 <- function(d) {
  d <- d[stats::complete.cases(d[, c("y", "lag", "gmst")]), ]
  nn <- nrow(d)
  warn <- character(0)
  fit <- function(f) withCallingHandlers(stats::glm(f, family = stats::binomial, data = d),
                                         warning = function(w) { warn <<- c(warn, conditionMessage(w)); invokeRestart("muffleWarning") })
  m0 <- fit(y ~ gmst)
  m1 <- fit(y ~ gmst + lag)
  co <- summary(m1)$coefficients
  has_lag <- "lag" %in% rownames(co)
  r0  <- stats::residuals(m0, type = "pearson")
  p0  <- stats::fitted(m0)
  key  <- paste(d$member, d$year)
  prev <- match(paste(d$member, d$year - 1), key)                       # row of the previous year, same member
  data.frame(
    n_years    = nn,
    n_exc      = sum(d$y),
    beta_gmst  = unname(stats::coef(m0)["gmst"]),
    beta_gmst_ar = unname(stats::coef(m1)["gmst"]),
    beta_lag   = if (has_lag) co["lag", 1] else NA,
    se_lag     = if (has_lag) co["lag", 2] else NA,
    p_lag      = if (has_lag) co["lag", 4] else NA,
    p_lrt      = stats::anova(m0, m1, test = "Chisq")[2, "Pr(>Chi)"],
    dAIC       = stats::AIC(m1) - stats::AIC(m0),                       # < -2: the lag improves the model
    acf1       = if (nn > 3) stats::cor(r0[!is.na(prev)], r0[prev[!is.na(prev)]]) else NA,
    acf_bound  = 1.96 / sqrt(nn),
    pairs_obs  = sum(d$y[!is.na(prev)] == 1 & d$y[prev[!is.na(prev)]] == 1),   # consecutive exceedance years
    pairs_exp  = sum(p0[!is.na(prev)] * p0[prev[!is.na(prev)]]),        # expected without autocorrelation
    warnings   = paste(unique(warn), collapse = "; ")
  )
}

obs <- read.csv(obs_file)
obs <- obs[order(obs$year), ]

ar_obs <- do.call(rbind, lapply(seq_along(rp_list), function(i) {
  exc <- exceedances(obs, varnm = varnm, dist = dist, rp = rp_list[[i]], lower = lower)
  do.call(rbind, lapply(names(labels), function(ev) {
    cbind(rp = rp_names[i], rp_label = rp_text(rp_list[[i]]), index = labels[[ev]],
          fit_ar1(add_lag(exc, paste0("exc_", ev))),
          years = paste(exc$year[exc[[paste0("exc_", ev)]] == 1 & exc$year >= 2000], collapse = " "))
  }))
}))

ar_mod <- NULL
n_members <- NA
if (run_models) {
  ar_mod <- do.call(rbind, lapply(seq_along(rp_list), function(i) {
    f <- out_file(ens_dir, paste0("ens_", rp_names[i], ".rds"))
    if (!file.exists(f)) { message("No cached ensemble ", basename(f), ": run Paper_Tables.R first"); return(NULL) }
    ens <- readRDS(f)
    n_members <<- length(ens$member_models)
    do.call(rbind, lapply(names(labels), function(ev) {
      dl <- lapply(names(ens$member_models), function(mn) {
        m <- ens$member_models[[mn]][[ev]]
        add_lag(m$data, m$excnm, member = mn)
      })
      per_member <- do.call(rbind, lapply(dl, function(d) suppressWarnings(fit_ar1(d))))
      pooled <- fit_ar1(do.call(rbind, dl))                    # lag computed within each member
      data.frame(rp = rp_names[i], rp_label = rp_text(rp_list[[i]]), index = labels[[ev]],
                 n_members      = nrow(per_member),
                 pooled_beta_lag = pooled$beta_lag, pooled_se_lag = pooled$se_lag,
                 pooled_p_lag   = pooled$p_lag, pooled_dAIC = pooled$dAIC,
                 pooled_pairs_obs = pooled$pairs_obs, pooled_pairs_exp = pooled$pairs_exp,
                 members_p05    = 100 * mean(per_member$p_lrt < 0.05, na.rm = TRUE),
                 beta_lag_median = stats::median(per_member$beta_lag, na.rm = TRUE),
                 beta_lag_q25   = unname(stats::quantile(per_member$beta_lag, 0.25, na.rm = TRUE)),
                 beta_lag_q75   = unname(stats::quantile(per_member$beta_lag, 0.75, na.rm = TRUE)),
                 acf1_median    = stats::median(per_member$acf1, na.rm = TRUE),
                 members_acf_out = 100 * mean(abs(per_member$acf1) > per_member$acf_bound, na.rm = TRUE))
    }))
  }))
}

# ---- formatted tables ----
f2 <- function(x, d = 2) ifelse(is.na(x), "--", formatC(x, digits = d, format = "f"))
fp <- function(p) ifelse(is.na(p), "--", ifelse(p < 0.001, "<0.001", formatC(p, digits = 3, format = "f")))

ar_obs_fmt <- data.frame(
  "Return period" = ar_obs$rp_label, "Index" = ar_obs$index, "Exc." = ar_obs$n_exc,
  "b GMST" = f2(ar_obs$beta_gmst), "b GMST (AR)" = f2(ar_obs$beta_gmst_ar),
  "b lag (SE)" = paste0(f2(ar_obs$beta_lag), " (", f2(ar_obs$se_lag), ")"),
  "p Wald" = fp(ar_obs$p_lag), "p LRT" = fp(ar_obs$p_lrt), "dAIC" = f2(ar_obs$dAIC, 1),
  "ACF1" = paste0(f2(ar_obs$acf1), " (", f2(ar_obs$acf_bound), ")"),
  "Pairs obs/exp" = paste0(ar_obs$pairs_obs, " / ", f2(ar_obs$pairs_exp, 1)),
  check.names = FALSE)
write.csv(ar_obs, out_file(tab_dir, "AR1_obs.csv"), row.names = FALSE)
cap_ar_obs <- paste0("AR(1) check of the logistic model, observations (", min(obs$year), "--", max(obs$year), "). ",
                     "b GMST: GMST coefficient of the model of the paper; b GMST (AR) and b lag: coefficients of the model with the ",
                     "previous year's exceedance as extra predictor; p Wald and p LRT: p-values of the lag term (Wald and likelihood-ratio test); ",
                     "dAIC: AIC(AR) $-$ AIC(paper), values below $-2$ favour the AR(1) model; ACF1: lag-1 autocorrelation of the Pearson ",
                     "residuals of the model of the paper (in brackets the 95\\% bound $1.96/\\sqrt{n}$); Pairs: consecutive exceedance years, ",
                     "observed and expected without autocorrelation.")
tex_ar_obs <- write_latex_table(ar_obs_fmt, out_file(tab_dir, "AR1_obs.tex"), caption = cap_ar_obs,
                                label = "tab:ar1_obs", group_col = "Return period", align = paste0("ll", strrep("c", 9)))

tex_ar_mod <- NULL
if (!is.null(ar_mod)) {
  ar_mod_fmt <- data.frame(
    "Return period" = ar_mod$rp_label, "Index" = ar_mod$index,
    "Pooled b lag (SE)" = paste0(f2(ar_mod$pooled_beta_lag), " (", f2(ar_mod$pooled_se_lag), ")"),
    "Pooled p" = fp(ar_mod$pooled_p_lag), "Pooled dAIC" = f2(ar_mod$pooled_dAIC, 1),
    "Pairs obs/exp" = paste0(ar_mod$pooled_pairs_obs, " / ", f2(ar_mod$pooled_pairs_exp, 0)),
    "Members p<0.05 (%)" = f2(ar_mod$members_p05, 0),
    "Members b lag" = paste0(f2(ar_mod$beta_lag_median), " [", f2(ar_mod$beta_lag_q25), ", ", f2(ar_mod$beta_lag_q75), "]"),
    "Median ACF1" = f2(ar_mod$acf1_median),
    "Members ACF1 out (%)" = f2(ar_mod$members_acf_out, 0),
    check.names = FALSE)
  write.csv(ar_mod, out_file(tab_dir, "AR1_models.csv"), row.names = FALSE)
  cap_ar_mod <- paste0("AR(1) check of the logistic model, CESM2-LENS2 (", n_members, " members, same years as the observations). ",
                       "Pooled: all members in one model, previous year taken within each member. Members p$<$0.05: share of members ",
                       "with a significant lag term (likelihood-ratio test; about 5\\% expected by chance without autocorrelation); ",
                       "Members b lag: median [interquartile range] of the lag coefficient; Members ACF1 out: share of members with ",
                       "residual lag-1 autocorrelation outside $\\pm 1.96/\\sqrt{n}$ (about 5\\% expected by chance).")
  tex_ar_mod <- write_latex_table(ar_mod_fmt, out_file(tab_dir, "AR1_models.tex"), caption = cap_ar_mod,
                                  label = "tab:ar1_models", group_col = "Return period", align = paste0("ll", strrep("c", 8)))
}

print(ar_obs_fmt, row.names = FALSE)
if (!is.null(ar_mod)) print(ar_mod_fmt, row.names = FALSE)


# ==================================================================================
# 2. LaTeX report
# ==================================================================================

# table environment -> smaller font, never wider than the page
fit_table <- function(lines) {
  lines <- sub("^\\\\centering$", "\\\\centering\\\\footnotesize", lines)
  lines <- sub("^\\\\begin\\{tabular\\}", "\\\\begin{adjustbox}{max width=\\\\textwidth}\n\\\\begin{tabular}", lines)
  sub("^\\\\end\\{tabular\\}$", "\\\\end{tabular}\n\\\\end{adjustbox}", lines)
}
read_tex <- function(name) {
  f <- out_file(tab_dir, name)
  if (!file.exists(f)) { message("Not found (skipped): ", basename(f)); return(NULL) }
  fit_table(readLines(f, encoding = "UTF-8", warn = FALSE))
}
read_tab <- function(name) {
  f <- out_file(tab_dir, name)
  if (file.exists(f)) read.csv(f, check.names = FALSE) else NULL
}

# ---- thresholds and logistic coefficients: one table each, all return periods ----
thr <- do.call(rbind, lapply(seq_along(rp_list), function(i) {
  t <- read_tab(paste0("Thresholds_", rp_names[i], ".csv"))
  if (is.null(t)) return(NULL)
  a <- ar_obs[ar_obs$rp == rp_names[i], ]
  data.frame("Return period" = rp_text(rp_list[[i]]), "Index" = labels[t$varnm],
             "Return period used (yr)" = ifelse(is.na(t$rp_used), "--", t$rp_used),
             "Return level" = ifelse(is.na(t$threshold), "--", f2(t$threshold, 1)),
             "Exceedances" = t$n_exc,
             "Exceedance years since 2000" = a$years[match(labels[t$varnm], a$index)],
             check.names = FALSE)
}))
tex_thr <- fit_table(write_latex_table(thr, caption = paste0(
  "Stationary return levels (GEV for TX90p, upper tail; Normal for P$-$E, lower tail) and observed exceedances. ",
  "TX90p in days, P$-$E in mm over the growing season; BIV: both indices beyond their levels."),
  label = "tab:thresholds", group_col = "Return period", align = "llcccl"))

coef_rows <- function(prefix, src) do.call(rbind, lapply(seq_along(rp_list), function(i) {
  t <- read_tab(paste0(prefix, rp_names[i], ".csv"))
  if (is.null(t)) return(NULL)
  data.frame("Data" = src, "Return period" = rp_text(rp_list[[i]]), "Index" = t$event, "Exc." = t$n_exc, "Years" = t$n_years,
             "b0 (SE)" = paste0(f2(t$beta0), " (", f2(t$se_beta0), ")"),
             "b GMST (SE)" = paste0(f2(t$beta_gmst), " (", f2(t$se_beta_gmst), ")"),
             "p" = fp(t$p_value), check.names = FALSE)
}))
coefs <- rbind(coef_rows("Logistic_obs_", "Observations"), if (run_models) coef_rows("Logistic_pooled_", "CESM2-LENS2 pooled"))
coefs$Group <- paste(coefs$Data, coefs$`Return period`)
tex_coef <- fit_table(write_latex_table(coefs[, c("Group", "Index", "Exc.", "Years", "b0 (SE)", "b GMST (SE)", "p")],
  caption = "Logistic regression of the annual exceedance on the smoothed GMST anomaly: logit $P = b_0 + b_1\\,$GMST. p: p-value of $b_1$.",
  label = "tab:logistic", group_col = "Group", align = "llccccc"))

# ---- figures: first match of each pattern, PDF if available ----
find_figs <- function(dir, regex) {
  if (!dir.exists(dir)) return(character(0))
  f <- list.files(dir, pattern = paste0(regex, "\\.(pdf|png)$"))
  stems <- unique(sub("\\.(pdf|png)$", "", f))
  sapply(stems, function(s) if (paste0(s, ".pdf") %in% f) file.path(dir, paste0(s, ".pdf")) else file.path(dir, paste0(s, ".png")))
}
rx <- function(x) gsub("([.])", "\\\\\\1", x)
tg <- rx(out_tag); st <- rx(season_tag)

fig_specs <- list(
  list(pre_plot_dir, paste0("^Figure3_cumulative_PE", st),
       "Cumulative P$-$E over the growing season (PreProcessing pipeline)."),
  list(pre_plot_dir, paste0("^Figure4_scatter_maps", st, "_RP", rp_map),
       sprintf("TX90p against P$-$E with the %d-year return levels, and maps of the most extreme years (PreProcessing pipeline).", rp_map)),
  list(fig_dir, paste0("^Figure5_obs_temporal_RP[0-9]+", tg),
       "Temporal attribution in the observations: index series with the return levels, binary exceedance series and logistic fit against GMST (90\\% CI), with the AR(1) variants (previous year extreme / not extreme)."),
  list(fig_dir, paste0("^FigureS_obs_temporal_RP[0-9]+", tg),
       "As the observational temporal attribution figure, for another return period."),
  list(fig_dir, paste0("^Figure6_PR_singlemembers_.*", tg),
       "CESM2-LENS2: probability ratio of at least $k$ exceedances in 5 years (single members: median and 5th--95th percentiles)."),
  list(fig_dir, paste0("^Figure6_V2_PR_vs_RP_.*", tg),
       "CESM2-LENS2: probability ratio against the return period of the threshold."),
  list(fig_dir, paste0("^Figure7_PR_vs_GMST_.*", tg),
       "CESM2-LENS2: probability ratio against the GMST anomaly, relative to the counterfactual climate."),
  list(fig_dir, paste0("^FigureS_PR_vs_GMST_.*", tg),
       "CESM2-LENS2: probability ratio against the GMST anomaly for all return periods."),
  list(fig_dir, paste0("^FigureS_LogisticFits_.*", tg),
       "Logistic fits P(exceedance) against GMST: single members, median of the members, pooled fit and observations (black dash-dot line, ticks: observed exceedance years).")
)

fig_block <- function(path, caption) {
  rp_in <- trimws(gsub("_", " ", regmatches(basename(path), regexpr("RP[0-9_RP]+", basename(path)))))
  dest <- file.path(report_dir, "figures", basename(path))
  file.copy(path, dest, overwrite = TRUE)
  c("\\begin{figure}[p]", "\\centering",
    paste0("\\includegraphics[width=\\textwidth,height=0.82\\textheight,keepaspectratio]{figures/", basename(path), "}"),
    paste0("\\caption{", caption, if (length(rp_in)) paste0(" (", rp_in, ")") else "", "}"),
    "\\end{figure}", "")
}
figs_tex <- unlist(lapply(fig_specs, function(s) {
  ff <- find_figs(s[[1]], s[[2]])
  if (!length(ff)) message("No figure for pattern ", s[[2]])
  unlist(lapply(ff, fig_block, caption = s[[3]]))
}))

# ---- short automatic summary of the AR(1) check ----
sig_obs <- ar_obs[!is.na(ar_obs$p_lrt) & ar_obs$p_lrt < 0.05, ]
txt_obs <- if (nrow(sig_obs) == 0) {
  sprintf("In the observations, the AR(1) term is not significant at the 5\\%% level for any index and return period (smallest likelihood-ratio p-value: %s), and the residual lag-1 autocorrelation is within the 95\\%% bounds in %d of %d cases.",
          fp(min(ar_obs$p_lrt, na.rm = TRUE)), sum(abs(ar_obs$acf1) <= ar_obs$acf_bound, na.rm = TRUE), nrow(ar_obs))
} else {
  sprintf("In the observations, the AR(1) term is significant at the 5\\%% level for: %s.",
          paste0(sig_obs$index, " (", sig_obs$rp_label, ", p = ", fp(sig_obs$p_lrt), ")", collapse = "; "))
}
txt_mod <- if (!is.null(ar_mod)) sprintf(
  "In CESM2-LENS2, the share of members with a significant lag term ranges from %s\\%% to %s\\%% (about 5\\%% expected by chance), and the median lag coefficient across members ranges from %s to %s.",
  f2(min(ar_mod$members_p05), 0), f2(max(ar_mod$members_p05), 0), f2(min(ar_mod$beta_lag_median)), f2(max(ar_mod$beta_lag_median))) else ""

# ---- document ----
section_tables <- function(title, names) {
  tt <- lapply(names, read_tex)
  tt <- tt[!sapply(tt, is.null)]
  if (!length(tt)) return(NULL)
  c(paste0("\\section{", title, "}"), unlist(lapply(tt, function(x) c(x, ""))), "\\FloatBarrier", "\\clearpage", "")
}

doc <- c(
  "\\documentclass[11pt,a4paper]{article}",
  "\\usepackage[margin=2cm]{geometry}",
  "\\usepackage[T1]{fontenc}",
  "\\usepackage{booktabs,graphicx,adjustbox,placeins,caption,amsmath}",
  "\\usepackage[hidelinks]{hyperref}",
  "\\captionsetup{font=small}",
  "\\setcounter{topnumber}{4}\\setcounter{totalnumber}{6}\\renewcommand{\\topfraction}{0.9}\\renewcommand{\\textfraction}{0.05}",
  paste0("\\title{Temporal and compound attribution, growing season ", season_name, "}"),
  paste0("\\author{Cristina Deidda}"),
  paste0("\\date{Results generated ", format(Sys.Date(), "%d %B %Y"), "}"),
  "\\begin{document}", "\\maketitle", "",
  "\\section*{Settings}",
  "\\begin{itemize}",
  paste0("\\item Growing season: ", season_name, " (months ", Mi, "--", Me, "); indices TX90p (days) and P$-$E (mm) summed over the season."),
  paste0("\\item Observations: ", min(obs$year), "--", max(obs$year), " (RMI; E from ERA5-Land); models: CESM2-LENS2",
         if (!is.na(n_members)) paste0(", ", n_members, " members (CMIP6 and SMBB forcing), same years") else "", "."),
  paste0("\\item Thresholds: stationary GEV (TX90p, upper tail) and Normal (P$-$E, lower tail) return levels; ",
         "event if the return period is $\\geq$ the chosen return period.", ""),
  paste0("\\item Temporal attribution: logistic regression of the exceedances on the 4-year smoothed GMST anomaly; factual climate GMST of ",
         ev_year, ", counterfactual ", delta_cf, "$^\\circ$C; at least $k$ exceedances in ", n_window, " years."),
  "\\end{itemize}",
  "\\tableofcontents", "\\clearpage", "",
  "\\section{Thresholds and logistic models}", tex_thr, "", tex_coef, "\\FloatBarrier", "\\clearpage", "",
  section_tables("Observations: temporal attribution", paste0("Obs_", rp_names, ".tex")),
  if (run_models) section_tables("CESM2-LENS2: pooled logistic fit", paste0("Pooled_", rp_names, ".tex")),
  if (run_models && include_single) section_tables("CESM2-LENS2: single members", paste0("Single_", rp_names, ".tex")),
  "\\section{Autocorrelation check: logistic model with AR(1) term}",
  "The model of the paper, $\\mathrm{logit}\\,P(y_t = 1) = b_0 + b_1\\,\\mathrm{GMST}_t$, assumes that, given GMST, the exceedances of different years are independent. To check this, the model is refitted with the previous year's exceedance as additional predictor, $\\mathrm{logit}\\,P(y_t = 1) = b_0 + b_1\\,\\mathrm{GMST}_t + b_2\\,y_{t-1}$. No autocorrelation means $b_2$ not significantly different from zero, no gain in AIC, residual lag-1 autocorrelation within the 95\\% bounds, and as many consecutive exceedance years as expected from the model of the paper.",
  "", txt_obs, txt_mod, "",
  fit_table(tex_ar_obs), "", if (!is.null(tex_ar_mod)) fit_table(tex_ar_mod), "\\FloatBarrier", "\\clearpage", "",
  "\\section{Figures}", figs_tex,
  "\\end{document}")

main_tex <- file.path(report_dir, paste0("Results", out_tag, ".tex"))
writeLines(doc, main_tex, useBytes = TRUE)
cat("\nReport:", main_tex, "\nFigures copied to:", file.path(report_dir, "figures"),
    "\nOverleaf: zip the folder", report_dir, "and upload it (New Project > Upload Project).\n")
