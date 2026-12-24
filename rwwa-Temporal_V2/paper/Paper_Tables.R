####################################################################################
# Tables for: "New framework to attribute multivariate- and temporal-compounding
#              extremes to anthropogenic climate change" (Deidda et al.)
#
# Temporal attribution of recurrent P-E, TX90p and compound (BIV) extremes:
# probability of at least k exceedances of the T-year return level in n = 5 years,
# in the factual (2018) and counterfactual (2018 GMST - 1.2 degC) climates.
#
# For each return period in `rp_list` the script writes to `outp_dir`:
#   Obs_RP<T>       observations: estimate + parametric-bootstrap 5-95% CI   (Table 4, S8)
#   Pooled_RP<T>    CESM2-LENS2 pooled logistic fit: median [5-95%] across
#                   members, dagger where p_cf < 1/(members x years)           (Table 5, S9)
#   Single_RP<T>    CESM2-LENS2 single-member fits: median [5-95%]             (S10)
#   Thresholds_RP<T>, Logistic_obs_RP<T>, Logistic_pooled_RP<T>               (S4-S6)
# each as  *_raw.csv (full precision), *.csv (formatted) and *.tex (LaTeX, booktabs).
#
# All the analysis is done by the package (rwwaTemporal/R): this script only
# sets the options and reads the data. The CESM2-LENS2 ensembles are cached in
# `ens_dir` (the same files used by Paper_Figures.R), so tables and figures come
# from identical fits; set recompute = TRUE to refit them.
#
# Season (Mi, Me) set below; all tables in rwwa-Temporal_V2/Tables, file names ending _Mi<Mi>Me<Me>.
#
# Author: Cristina Deidda
####################################################################################

#library(rwwa)        # fit_ns(), eff_return_level()
library(ncdf4)

# ---- Season: same Mi, Me as the PreProcessing run (e.g. 4, 10 = April-October; 4, 8 = April-August) ----
Mi <- 4
Me <- 10

pkg_dir <- "C:/Users/Cristina/OneDrive - Vrije Universiteit Brussel/Documents/GitHub_Projects/CompoundAttribution/rwwa-Temporal_V2"
source(file.path(pkg_dir, "paper", "Settings_Season.R"))   # obs_file, model_dir, run_models, tab_dir, ens_dir; loads the functions
outp_dir <- tab_dir                                        # rwwa-Temporal_V2/Tables, file names ending _Mi<Mi>Me<Me>


# ==================================================================================
# Settings
# ==================================================================================

settings <- list(
  varnm     = c("tx90p", "pe"),     # column names in observations and members
  dist      = c("gev", "norm"),     # stationary distributions for the thresholds
  lower     = c(FALSE, TRUE),       # P-E: dry extremes in the lower tail
  rp        = list(2, 3, 5, 10),     # same return period for both variables (main text: 5 and 10)
#                   c(10, 5)),       # one per variable, in the order of varnm: TX90p 10 years, P-E 5 years -> "RP10_5"
  n         = 5,                    # years in the window
  k         = 1:4,                  # at least k exceedances in n years
  ev_year   = 2018,                 # factual climate: smoothed GMST in this year
  delta_cf  = -1.2,                 # counterfactual climate: factual GMST + delta_cf
  ci        = 0.90,                 # 5th-95th percentiles
  boot_type = "parametric",         # observations: Bernoulli simulation from the fitted logistic model
  nsamp     = 1000,                 # bootstrap samples
  seed      = 1234,                 # reproducible bootstrap
  labels    = c(pe = "P-E", tx90p = "TX90p", compound = "BIV")   # names in the tables, in this order
)
recompute <- FALSE                  # FALSE: reuse the cached ensembles (ens_RP<T>.rds) when available


# ==================================================================================
# 1. Data
# ==================================================================================

obs <- read.csv(obs_file)
obs <- obs[order(obs$year), ]

# CESM2-LENS2: one data.frame per member, same column names as the observations
load_cesm2_members <- function(model_dir, years) {
  vars <- c("TX90p_cmip6", "TX90p_smbb", "PE_cmip6", "PE_smbb", "TREFHT_anom_cmip6", "TREFHT_anom_smbb")
  dl <- read_model_variables(vars)                # this season's files (see Settings_Season.R)

  tx   <- merge(dl[["TX90p_cmip6"]], dl[["TX90p_smbb"]], by = "date", all = TRUE)
  pe   <- merge(dl[["PE_cmip6"]], dl[["PE_smbb"]], by = "date", all = TRUE)
  gmst <- smooth_gmst(merge(dl[["TREFHT_anom_cmip6"]], dl[["TREFHT_anom_smbb"]], by = "date", all = TRUE))
  yrs  <- as.numeric(format(gmst$date, "%Y"))

  idx <- yrs >= min(years) & yrs <= max(years)
  tx_cols <- setdiff(names(tx), "date"); pe_cols <- setdiff(names(pe), "date"); g_cols <- setdiff(names(gmst), "date")
  check_member_alignment(tx_cols, pe_cols, g_cols)

  # [[ ]] gives plain vectors (gmst is a tibble after smooth_gmst: gmst[idx, col] would keep the file column name)
  members <- lapply(seq_along(tx_cols), function(i) {
    data.frame(year = yrs[idx], gmst = gmst[[g_cols[i]]][idx], tx90p = tx[[tx_cols[i]]][idx], pe = pe[[pe_cols[i]]][idx])
  })
  setNames(members, paste0("m", seq_along(members)))
}

members <- if (run_models) load_cesm2_members(model_dir, years = obs$year) else NULL   # NULL: observations only


# ==================================================================================
# 2. Ensembles (cached, shared with Paper_Figures.R)
# ==================================================================================

ens_list <- list()
for (rp in if (run_models) settings$rp else list()) {
  nm <- if (length(unique(rp)) == 1) paste0("RP", rp[1]) else paste0("RP", paste(rp, collapse = "_"))   # "RP5" or "RP10_5"
  f <- out_file(ens_dir, paste0("ens_", nm, ".rds"))
  if (!recompute && file.exists(f)) {
    ens_list[[nm]] <- readRDS(f)
  } else {
    message("Fitting the ensemble for ", nm)
    ens <- temporal_ensemble(members, varnm = settings$varnm, dist = settings$dist, rp = rp, lower = settings$lower,
                             ev_year = settings$ev_year, delta_cf = settings$delta_cf,
                             n = settings$n, k = settings$k, ci = settings$ci)
    saveRDS(ens, f)
    ens_list[[nm]] <- ens
  }
}


# ==================================================================================
# 3. Tables
# ==================================================================================

tabs <- do.call(temporal_attribution_tables,
                c(list(obs = obs, members = members, ens_list = ens_list), settings))

tabs                                         # prints the formatted observation and pooled tables
write_temporal_tables(tabs, outp_dir, suffix = out_tag)        # CSV + LaTeX

# single tables, e.g. for a quick look
format_attribution_table(tabs$RP5$obs)       # Table 4
if (run_models) format_attribution_table(tabs$RP10$pooled)   # Table 5
tabs$RP5$obs_logistic                        # logistic coefficients, observations
tabs$RP5$thresholds                          # stationary return levels and number of exceedances

# mixed return periods: TX90p 10 years, P-E 5 years (compound = both beyond their own level)
format_attribution_table(tabs$RP10_5$obs)
tabs$RP10_5$thresholds
