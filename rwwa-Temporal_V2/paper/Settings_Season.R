####################################################################################
# Season settings shared by all scripts of rwwa-Temporal_V2:
#   paper/Paper_Figures.R, paper/Paper_Figures_Supplementary.R, paper/Paper_Tables.R
#   inst/examples/Temporal_Attribution_Obs_Models.R
#
# Each script sets Mi, Me (first and last month of the growing season) and pkg_dir at
# the top, then sources this file, which defines:
#   obs_file    observations written by the PreProcessing pipeline (V10/V11) for Mi-Me
#   model_dir   CESM2-LENS2 indices for Mi-Me, and run_models (TRUE if they exist)
#   fig_dir, tab_dir, ana_dir   rwwa-Temporal_V2/Plots, Tables, Analysis (cache: Analysis/Ensemble_cache)
#   out_file()  adds _Mi<Mi>Me<Me>_strict to every output name
# and loads the package functions (rwwa-Temporal_V2/R) and Compound_Attr_function.R.
#
# File conventions: every season has the tag _Mi<Mi>Me<Me>, also April-October (pipeline V13, notebooks var V8 / TX90p V4):
#   observations  PreProcessing/Output/Final variables/tx90p_pe_gmst_Mi4Me10.csv
#   models        Final variables/CESM2-LENS2/TX90p_cmip6_Mi4Me10.nc, ...
# Untagged files (tx90p_pe_gmst.csv, TX90p_cmip6.nc, ...) are no longer read: the untagged observations were overwritten
# by another season, and the untagged model TX90p was computed over the whole year.
#
# Author: Cristina Deidda
####################################################################################

if (!exists("Mi") || !exists("Me")) stop("Set Mi and Me before sourcing Settings_Season.R")
if (!exists("pkg_dir")) stop("Set pkg_dir (the rwwa-Temporal_V2 folder) before sourcing Settings_Season.R")

# Event selection: a year is an exceedance if its return period is >= the chosen return period.

proj_dir    <- dirname(pkg_dir)                                     # .../CompoundAttribution
season_tag  <- paste0("_Mi", Mi, "Me", Me)
season_name <- paste0(month.name[Mi], "-", month.name[Me])

# ---- observations (PreProcessing output) ----
obs_file <- file.path(proj_dir, "PreProcessing", "Output", "Final variables", paste0("tx90p_pe_gmst", season_tag, ".csv"))
if (!file.exists(obs_file)) {
  stop("Observations not found: ", obs_file, "\nRun 1_Pipeline_Paper_Figures_Maps_V13 with Mi, Me = ", Mi, ", ", Me)
}

# ---- tag added to every output file name, e.g. "_Mi4Me8" (and "_strict" for the strict selection) ----
out_tag <- paste0("_Mi", Mi, "Me", Me, "_strict")

# ---- models (CESM2-LENS2): indices computed for the same season ----
# Files TX90p_cmip6_Mi4Me8.nc, ... (tag of the season) in Final variables/CESM2-LENS2_Mi4Me8/ or Final variables/CESM2-LENS2/
model_bases <- c("TX90p_cmip6", "TX90p_smbb", "PE_cmip6", "PE_smbb", "TREFHT_anom_cmip6", "TREFHT_anom_smbb")
model_tag   <- paste0("_Mi", Mi, "Me", Me)
find_models <- function() {
  dirs <- unique(c(file.path(proj_dir, "Final variables", paste0("CESM2-LENS2", season_tag)),
                   file.path(proj_dir, "Final variables", "CESM2-LENS2")))
  for (i in seq_along(dirs)) {
    tagged <- paste0(model_bases, model_tag)
    if (all(file.exists(file.path(dirs[i], paste0(tagged, ".nc"))))) return(list(dir = dirs[i], stems = setNames(tagged, model_bases)))
  }
  NULL
}
models     <- find_models()
run_models <- !is.null(models)
model_dir  <- if (run_models) models$dir else NA
if (!run_models) {
  message("No CESM2-LENS2 indices for ", season_name, " (", paste0(model_bases[1], model_tag, ".nc"), " ...).\n",
          "Only the observational results are made; the model sections are skipped.")
}

# read the model indices of this season; the list is named with the plain names (TX90p_cmip6, ...) whatever the file names
read_model_variables <- function(bases = model_bases) {
  old_wd <- setwd(models$dir)
  on.exit(setwd(old_wd))
  dl <- read_nc_variables(unname(models$stems[bases]))
  names(dl) <- bases
  dl
}

# ---- outputs: folders inside rwwa-Temporal_V2, every file name ends with out_tag ----
fig_dir <- file.path(pkg_dir, "Plots")                     # paper figures (Paper_Figures.R, Paper_Figures_Supplementary.R)
tab_dir <- file.path(pkg_dir, "Tables")                    # paper tables, csv + LaTeX (Paper_Tables.R)
ana_dir <- file.path(pkg_dir, "Analysis")                  # full analysis (inst/examples/Temporal_Attribution_Obs_Models.R)
ens_dir <- file.path(pkg_dir, "Analysis", "Ensemble_cache")  # saved CESM2-LENS2 fits (ens_RP<T>_Mi<Mi>Me<Me>.rds)
for (d in c(fig_dir, tab_dir, ana_dir, ens_dir)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
res_dir <- pkg_dir

# out_file(dir, "Figure5_RP5.png") -> dir/Figure5_RP5_Mi4Me8.png
out_file <- function(dir, name) {
  file.path(dir, sub("(\\.[A-Za-z0-9]+)$", paste0(out_tag, "\\1"), name))
}

# ---- functions ----
source(file.path(proj_dir, "Compound_Attr_function.R"))     # read_nc_variables, smooth_gmst, check_member_alignment, plot_PR_multi, ...
for (f in list.files(file.path(pkg_dir, "R"), pattern = "\\.R$", full.names = TRUE)) source(f)
# rwwa::synthesis() calls rbind.fill() without plyr::, so plyr must be visible. Defined here (not library(plyr))
# so that plyr does not mask the dplyr functions used in Compound_Attr_function.R
rbind.fill <- plyr::rbind.fill

cat("Season:      ", season_name, " (Mi = ", Mi, ", Me = ", Me, ")\n",
    "Observations:", obs_file, "\n",
    "Models:      ", if (run_models) paste0(model_dir, " (", models$stems[1], ".nc, ...)") else "not available for this season", "\n",
    "Selection:   ", "return period >= rp", "\n",
    "Outputs:     ", fig_dir, ",", tab_dir, ",", ana_dir, " (file names end with ", out_tag, ")\n", sep = " ")
