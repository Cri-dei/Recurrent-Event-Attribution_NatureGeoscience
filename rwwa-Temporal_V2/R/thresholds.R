# THRESHOLDS AND EXCEEDANCES
#
# Step 1: fit a stationary distribution to each variable, take its T-year return level as a fixed threshold, and
# convert the series to binary exceedances (a compound exceedance occurs when all variables exceed in the same year)
#
# Author: Cristina Deidda (Vrije Universiteit Brussel)

################################################################################################################################
#' Fit a stationary distribution to a series and estimate the value with a given return period
#'
#' @param data Data.frame with named columns containing a 'year' column and the variable of interest
#' @param varnm String identifying the variable (must be a column name in 'data')
#' @param dist String defining the parametric form to be fitted: 'gev', 'gumbel', 'norm' or 'norm_logt' (as in 'fit_ns')
#' @param rp Scalar: return period (in years) defining the threshold
#' @param lower Boolean: is the event of interest in the lower tail of the distribution (e.g. drought indices)? Default is F (upper tail)
#' @param method String defining the method to be used by 'optim' to maximise the log-likelihood: default is 'BFGS'
#'
#' @return List of attributes & parameters of the stationary model, as returned by 'fit_ns', with additional elements 'threshold' (the 'rp'-year return level, on the scale used for fitting) and 'rp'
#'
#' @details The threshold is deliberately estimated from a stationary fit, so that it is a fixed value over the whole period: any change in the frequency of exceedances is then attributed to the covariate in the logistic model fitted by 'fit_logistic'.
#'
#' A year is an exceedance when its return period is equal to or higher than 'rp', i.e. when the index exceeds the rp-year return level.
#'
#' @keywords internal
#' @export
#'
fit_threshold <- function(data, varnm, dist, rp, lower = F, method = "BFGS") {

  if(!"year" %in% colnames(data)) stop("'data' must contain a 'year' column")
  if(rp <= 1) stop("Return period 'rp' must be greater than 1")

  mdl <- fit_ns(dist = dist, type = "shift", data = data, varnm = varnm, covnm = NA, lower = lower, method = method)
  if(is.null(mdl)) stop("Could not fit '", dist, "' distribution to ", varnm)

  # stationary model: the return level is the same for every value of the dummy covariate
  # event selection: return period >= rp, i.e. the rp-year return level
  mdl[["threshold"]] <- unname(eff_return_level(mdl, rp = rp, fixed_cov = data.frame("const" = 1))[1])
  mdl[["rp_used"]] <- rp
  mdl[["rp"]] <- rp
  mdl[["method"]] <- method

  return(mdl)
}

################################################################################################################################
#' Convert one or more series to binary exceedances of a fixed return level, and identify compound exceedances
#'
#' @param data Data.frame with named columns containing a 'year' column, the variables of interest and any covariates (e.g. 'gmst')
#' @param varnm String or vector of strings identifying the variables (must be column names in 'data')
#' @param dist String or vector of strings (one per variable) defining the distribution used to set each threshold: 'gev', 'gumbel', 'norm' or 'norm_logt'
#' @param rp Scalar or vector (one per variable): return period defining the threshold for each variable
#' @param lower Boolean or vector of booleans (one per variable): is the event in the lower tail of the variable? Default is F
#' @param compound Boolean: if more than one variable is given, add a column flagging years in which all variables exceed their thresholds? Default is T
#' @param method String defining the method to be used by 'optim' when fitting the distributions: default is 'BFGS'
#'
#' @return Copy of 'data' with one binary (0/1) column 'exc_<varnm>' per variable and, if requested, 'exc_compound'. Attributes: 'excnm' (names of the exceedance columns), 'thresholds' (data.frame with the fitted thresholds and number of exceedances), and 'threshold_models' (list of the fitted stationary models)
#'
#' @examples
#' \dontrun{
#' exc <- exceedances(df, varnm = c("tx90p", "pe"), dist = c("gev", "norm"), rp = 5, lower = c(F, T))
#' attr(exc, "thresholds")
#' }
#'
#' @export
#'
exceedances <- function(data, varnm, dist, rp, lower = F, compound = T, method = "BFGS") {

  nv <- length(varnm)
  dist <- rep_len(dist, nv)
  rp <- rep_len(rp, nv)
  lower <- rep_len(lower, nv)

  if(!"year" %in% colnames(data)) stop("'data' must contain a 'year' column")
  missing_vars <- varnm[!varnm %in% colnames(data)]
  if(length(missing_vars) > 0) stop("Variables not found in 'data': ", paste(missing_vars, collapse = ", "))

  # distributions can't be fitted with missing values
  complete <- stats::complete.cases(data[, varnm, drop = F])
  if(!all(complete)) {
    cat(sum(!complete), "rows with missing values removed\n")
    data <- data[complete, , drop = F]
  }

  mdls <- setNames(lapply(seq_len(nv), function(i) {
    fit_threshold(data, varnm = varnm[i], dist = dist[i], rp = rp[i], lower = lower[i], method = method)
  }), varnm)

  # compare on the scale used for fitting (log scale for 'norm_logt'), so the comparison matches the threshold
  excnm <- paste0("exc_", varnm)
  for (i in seq_len(nv)) {
    m <- mdls[[i]]
    data[[excnm[i]]] <- as.integer(if(lower[i]) m$x < m$threshold else m$x > m$threshold)
  }

  if(compound & nv > 1) {
    data[["exc_compound"]] <- as.integer(rowSums(data[, excnm, drop = F]) == nv)
    excnm <- c(excnm, "exc_compound")
  }

  thresholds <- data.frame("varnm" = varnm, "dist" = dist, "rp" = rp,
                           "rp_used" = sapply(mdls, function(m) m$rp_used), "lower" = lower,
                           "threshold" = sapply(mdls, function(m) if(m$dist == "norm_logt") exp(m$threshold) else m$threshold),
                           "n_exc" = colSums(data[, paste0("exc_", varnm), drop = F]),
                           row.names = varnm)
  if(compound & nv > 1) {
    thresholds <- plyr::rbind.fill(thresholds, data.frame("varnm" = "compound", "n_exc" = sum(data$exc_compound)))
    rownames(thresholds) <- c(varnm, "compound")
  }

  attr(data, "excnm") <- excnm
  attr(data, "thresholds") <- thresholds
  attr(data, "threshold_models") <- mdls
  return(data)
}
