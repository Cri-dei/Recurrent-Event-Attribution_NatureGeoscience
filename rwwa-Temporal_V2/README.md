# rwwaTemporal

Temporal attribution of recurrent and compound extremes, as an extension of [rwwa](https://github.com/WorldWeatherAttribution/rwwa).

The question it answers: how much has climate change altered the probability of **at least k exceedances of the T-year event in n years**? It does this for single variables and for compound events, using observations or a large ensemble. The method is described in Deidda et al., *New framework to attribute multivariate- and temporal-compounding extremes to anthropogenic climate change*.

## Method

1. **Exceedances:** fit a stationary distribution to each variable with `rwwa::fit_ns`. Its T-year return level is a fixed threshold, and the series becomes 0/1. A compound (BIV) exceedance is a year in which all variables exceed their thresholds.
2. **Logistic model:** logit p = β0 + β1 · GMST (smoothed).
3. **Probability ratio:** PR(k, n) = P(X ≥ k | n, p_f) / P(X ≥ k | n, p_cf), with X ~ Binomial(n, p).
   - The factual climate is GMST in the event year. The counterfactual is that value plus `delta_cf`.
   - k = 1 is reported as the single-year (Bernoulli) ratio p_f / p_cf.
4. **Uncertainty:**
   - **Observations:** parametric bootstrap (Bernoulli simulation from the fitted logistic model, thresholds fixed) or nonparametric bootstrap (years resampled, thresholds refitted).
   - **Large ensembles:** median and spread across members, for each member's own fit and for a fit to all members pooled.

## Version 2: running for a growing season (Mi, Me)

Version 2 runs the analysis and the paper outputs for any growing season, and keeps the results of each season in their own folder.

**Set the season** at the top of each script (the same `Mi`, `Me` as the PreProcessing run):

```r
Mi <- 4
Me <- 8
```

`paper/Settings_Season.R`, sourced by every script, then sets the files and folders:

| | April-October (`Mi = 4, Me = 10`) | Other seasons, e.g. `Mi = 4, Me = 8` |
|---|---|---|
| Observations | `PreProcessing/Output/Final variables/tx90p_pe_gmst.csv` | `.../tx90p_pe_gmst_Mi4Me8.csv` |
| CESM2-LENS2 | `Final variables/CESM2-LENS2` | `Final variables/CESM2-LENS2_Mi4Me8` |
| Results | `FinalPlots/rwwa-Temporal_V2/Results_Mi4_Me10` | `FinalPlots/rwwa-Temporal_V2/Results_Mi4_Me8` |

If the CESM2-LENS2 folder of the season doesn't exist, `run_models` is `FALSE` and only the observational results are made.

**Scripts** (all results go to `Results_Mi<Mi>_Me<Me>`):

| Script | Output sub-folder | Contents |
|---|---|---|
| `paper/Paper_Figures.R` | `Figures` | Figure 5 (observations), Figures 6, 6 V2, 7 and S (models) |
| `paper/Paper_Figures_Supplementary.R` | `Figures` | Supplementary figures for RP2, RP3, RP5 and RP10 |
| `paper/Paper_Tables.R` | `Tables` | Tables 4-5 and supplementary tables (csv + LaTeX) |
| `inst/examples/Temporal_Attribution_Obs_Models.R` | `Analysis` | Full analysis: bootstrap tables, logistic fits, PR curves, observations vs models, synthesis, box and violin plots |

The CESM2-LENS2 fits are cached in `Ensemble_cache` and shared by the figures and tables of the same season.

`R/analysis_helpers.R` restores the table and base-R plot functions used by the analysis script
(`temporal_pr_table`, `temporal_prob_table`, `plot_logistic_fit`, `plot_ensemble_logistic`, `plot_pr_curves`,
`temporal_synthesis_input`, `temporal_pr`).

## Folder

| Path | Contents |
|---|---|
| `R/thresholds.R` | `exceedances()`, `fit_threshold()` |
| `R/logistic.R` | `fit_logistic()`, `exc_prob()`, `prob_k_in_n()`, `temporal_ests()` |
| `R/bootstrap.R` | `temporal_boot_ci()` |
| `R/ensemble.R` | `temporal_ensemble()`, `temporal_ensemble_summary()`, `temporal_pr_curves()` |
| `R/plots.R` | `plot_logistic_fits()` (ggplot2) |
| `R/tables.R` | `temporal_attribution_tables()`, `temporal_attribution_table()`, `format_attribution_table()`, `logistic_coef_table()`, `write_temporal_tables()`, `write_latex_table()` |
| `tests/` | testthat tests on synthetic data |
| `paper/Paper_Tables.R` | Paper tables (Tables 4–5 and supplementary) as CSV and LaTeX |
| `paper/Paper_Figures.R` | Figures 5–7 and the logistic-fit figure (RP5, RP10) |
| `paper/Paper_Figures_Supplementary.R` | The same figures for RP2, RP3, RP5 and RP10 |

The paper scripts share the cached ensemble fits (`ens_RP<T>.rds`), so tables and figures come from identical fits.

## Use

There are two ways to load the package:

- **Source the files**, as the paper scripts do:
  ```r
  library(rwwa)
  for (f in list.files("rwwaTemporal/R", full.names = TRUE)) source(f)
  ```
- **Install it as a package:** `devtools::install("rwwaTemporal")`, then `library(rwwaTemporal)`.

The data format:

- `obs` is a data.frame with columns `year`, `gmst` and the variables (here `tx90p` and `pe`).
- `members` is a list of data.frames with the same columns, one per ensemble member.

```r
tabs <- temporal_attribution_tables(
  obs, members,
  varnm = c("tx90p", "pe"), dist = c("gev", "norm"), lower = c(FALSE, TRUE),
  rp = c(5, 10), n = 5, k = 1:4, ev_year = 2018, delta_cf = -1.2,
  ci = 0.9, boot_type = "parametric", nsamp = 1000, seed = 1234,
  labels = c(pe = "P-E", tx90p = "TX90p", compound = "BIV"))

tabs                                     # formatted tables: observations and pooled ensemble
format_attribution_table(tabs$RP5$obs)   # one table
write_temporal_tables(tabs, "tables")    # every table as *_raw.csv, *.csv and *.tex
```

`rp` can also be a list, to use a different return period for each variable, in the order of `varnm`. For example, `rp = list(5, c(10, 5))` gives the analysis at 5 years for both variables (`tabs$RP5`) and at 10 years for TX90p and 5 years for P-E (`tabs$RP10_5`). The compound event is then a year in which each variable exceeds its own level.

For each return period, `tabs$RP<T>` (or `tabs$RP<T1>_<T2>`) contains the following tables.

| Element | Contents |
|---|---|
| `obs` | Estimate from the fit to the observed data, with bootstrap percentiles |
| `pooled` | Median and percentiles across members of the pooled fit, evaluated at each member's own event-year GMST. † marks p_cf < 1/(members × years). |
| `single` | Median and percentiles across members of each member's own fit |
| `thresholds` | Stationary return levels and number of exceedances in the observations |
| `obs_logistic`, `pooled_logistic` | Logistic coefficients, standard errors, slope p-value, AIC and fit warnings |

## Merging into rwwa

1. Copy `R/*.R` (except `rwwaTemporal-package.R`) into rwwa's `R/` and `tests/testthat/*` into its tests.
2. Add the exports from `NAMESPACE`.
3. Add `utils` to Imports, and `ggplot2` and `grid` to Suggests.
4. Run `roxygen2::document()` and `devtools::test()`.

## Assumptions

- **Independent years:** years in the n-year window are treated as independent, with a constant p.
- **Few exceedances:** with few exceedances, which is common for compound events at long return periods, the logistic fit can show quasi-separation. Very large ratios with wide intervals result. Check `fit_logistic()$fit_warnings`; the `warnings` column of the logistic tables also reports them.
- **Extrapolation:** a counterfactual GMST outside the observed range means the counterfactual probability is an extrapolation of the logistic tail.
