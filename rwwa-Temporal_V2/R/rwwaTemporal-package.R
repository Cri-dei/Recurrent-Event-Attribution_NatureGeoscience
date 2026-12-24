#' rwwaTemporal: temporal attribution of recurrent and compound extremes
#'
#' Workflow:
#' \enumerate{
#'   \item \code{\link{exceedances}}: stationary T-year return levels and binary (and compound) exceedances
#'   \item \code{\link{fit_logistic}}: logistic regression of each exceedance series on smoothed GMST
#'   \item \code{\link{temporal_ests}}: probabilities and probability ratios of at least k exceedances in n years
#'   \item \code{\link{temporal_boot_ci}} (observations, bootstrap) or \code{\link{temporal_ensemble}} (large ensembles)
#'   \item \code{\link{temporal_attribution_table}} or, for everything at once, \code{\link{temporal_attribution_tables}}
#'         and \code{\link{write_temporal_tables}}
#' }
#'
#' @keywords internal
"_PACKAGE"

# columns used inside ggplot2::aes() in plot_logistic_fits()
utils::globalVariables(c("gmst", "p", "member", "type", "outcome"))
