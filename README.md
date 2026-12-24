# Attribution of recurrent and compound extremes — code

Code for Deidda et al., *Growing influence of climate change on recurrent and multivariate compound extremes* (submitted to Nature Geoscience).

All paper results use the growing season April–October (`Mi = 4`, `Me = 10`) and a year is an exceedance if its return period is ≥ the chosen return period.

## Structure

```
Compound_Attr_function.R          shared helper functions (read_nc_variables, smooth_gmst, ...), sourced by Settings_Season.R

PreProcessing/
  1_Pipeline_Paper_Figures_Maps.py  observations: RMI precipitation/Tmax + ERA5-Land evapotranspiration -> growing-season
                                    TX90p and P-E (tx90p_pe_gmst_Mi4Me10.csv); Fig. 2 (cumulative P-E) and Fig. 3 (scatter + maps)
  Functions_opt.py                  helper functions for the pipeline

ClimateModels/                      CESM2-LENS2 pre-processing (Jupyter notebooks)
  Global_mean_SurfaceTemp_clean_V2.ipynb   GMST of each member
  2_CESM2LENS2_var_Process_clean_V8.ipynb  P, actual evapotranspiration, P-E for the growing season
  3_TX90p_Process_clean_V4.ipynb           TX90p for the growing season

rwwa-Temporal_V2/                   R package rwwaTemporal (recurrent-event attribution) and paper scripts
  R/                                package functions (thresholds, logistic fits, binomial/Markov probabilities,
                                    bootstrap, ensemble fits, tables, plots)
  tests/                            unit tests (testthat)
  inst/examples/Temporal_Attribution_Obs_Models.R   full recurrent-event analysis, observations and CESM2-LENS2
  paper/
    Settings_Season.R               shared settings: season, input/output folders; sourced by every script below
    Univariate_Bivariate_Season.R   single-event attribution (GEV / Normal margins, t-copula; copula comparison)
    Univariate_Gumbel_Season.R      sensitivity: Gumbel margins
    Bivariate_Gumbel_Copulas_Season.R  sensitivity: bivariate with Gumbel margins
    Paper_Tables.R                  tables of the paper and Supplementary Information
    Paper_Figures.R                 main figures (Fig. 4 observed recurrent attribution, Fig. 5 PR vs return period)
    Paper_Figures_Supplementary.R   Supplementary figures (logistic fits, PR vs GMST, violins, 2-/3-year thresholds)
    Results_Report.R                summary of all numbers quoted in the text
```

## Order to run

1. `PreProcessing/1_Pipeline_Paper_Figures_Maps.py` (observations; writes `PreProcessing/Output/Final variables/tx90p_pe_gmst_Mi4Me10.csv`)
2. `ClimateModels/*.ipynb` (CESM2-LENS2 indices; writes `Final variables/CESM2-LENS2/*_Mi4Me10.nc`)
3. `rwwa-Temporal_V2/paper/Univariate_Bivariate_Season.R` (single-event attribution)
4. `rwwa-Temporal_V2/inst/examples/Temporal_Attribution_Obs_Models.R` (recurrent-event attribution; caches the ensemble fits)
5. `rwwa-Temporal_V2/paper/Paper_Tables.R`, `Paper_Figures.R`, `Paper_Figures_Supplementary.R`, `Results_Report.R`

## Paths

The scripts use absolute paths: set `pkg_dir` at the top of each R script (the `rwwa-Temporal_V2` folder) and `base_dir` in the Python pipeline (the `PreProcessing` folder). `Settings_Season.R` expects `Compound_Attr_function.R`, `PreProcessing/` and `Final variables/` one level above `pkg_dir`.

## Data

Input data are not included (see the Data availability statement of the paper):
- RMI gridded daily precipitation and maximum temperature for Belgium: https://data-portal.climatecentre.be/
- ERA5-Land actual evapotranspiration: Copernicus Climate Data Store, https://cds.climate.copernicus.eu/
- CESM2 Large Ensemble (CESM2-LENS2): NSF NCAR, https://doi.org/10.26024/kgmp-c556
- GISTEMP v4 global mean surface temperature, via the KNMI Climate Explorer

## Dependencies

R: `rwwa` (World Weather Attribution, https://github.com/WorldWeatherAttribution/rwwa), `copula`, `extRemes`, `fitdistrplus`, `ncdf4`, `ggplot2`, `patchwork`, `scales`, `dplyr`, `tidyr`, `plyr`, `rlang`, `testthat`.
Python: `xarray`, `xclim`, `numpy`, `pandas`, `scipy`, `matplotlib`, `shapely`, `geopandas`, `rioxarray`.

Author: Cristina Deidda (cristina.deidda@vub.be)
