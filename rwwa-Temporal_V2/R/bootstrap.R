# UNCERTAINTY FOR OBSERVATIONS
#
# Steps 1-3 with a nonparametric (resampled years) or parametric (Bernoulli simulation) bootstrap
#
# Author: Cristina Deidda (Vrije Universiteit Brussel)

################################################################################################################################
#' Support function: bootstrap row indices, either for independent years or for moving blocks of consecutive years
#'
#' @param nobs Integer: number of rows in the data
#' @param block_length Integer: length of the moving blocks. Default is 1 (ordinary bootstrap)
#'
#' @return Vector of row indices of length 'nobs'
#'
#' @keywords internal
#' @export
#'
boot_index <- function(nobs, block_length = 1) {
  if(block_length <= 1) return(sample.int(nobs, nobs, replace = T))
  if(block_length >= nobs) stop("block_length must be smaller than the number of years")
  nblocks <- ceiling(nobs / block_length)
  starts <- sample.int(nobs - block_length + 1, nblocks, replace = T)
  unlist(lapply(starts, function(s) s:(s + block_length - 1)))[1:nobs]
}

################################################################################################################################
#' Support function: thresholds, exceedances, logistic models and probability ratios for every event in one dataset
#'
#' @param data Data.frame with a 'year' column, the variables of interest and the covariate(s)
#' @param varnm,dist,rp,lower,compound,method As in 'exceedances'
#' @param covnm String or vector of strings identifying the covariate(s) of the logistic model
#' @param cov_f,cov_cf,n,k,exact As in 'temporal_ests'
#' @param verbose Boolean: print any warnings from the logistic fits? Default is F
#' @param exc (Optional) output of 'exceedances' for 'data', if already computed
#'
#' @return Named vector of results, named '<event>:<quantity>'
#'
#' @keywords internal
#' @export
#'
temporal_attr_ests <- function(data, varnm, dist, rp, lower = F, covnm = "gmst", cov_f, cov_cf, n, k = 1:n, exact = F,
                               compound = T, method = "BFGS", verbose = F, exc = NULL) {
  if(is.null(exc)) exc <- exceedances(data, varnm = varnm, dist = dist, rp = rp, lower = lower, compound = compound, method = method)
  thr <- attr(exc, "thresholds")
  events <- sub("^exc_", "", attr(exc, "excnm"))
  unlist(lapply(events, function(ev) {
    mdl <- suppressWarnings(fit_logistic(exc, excnm = paste0("exc_", ev), covnm = covnm))
    if(verbose & length(mdl$fit_warnings) > 0) {
      cat("Logistic fit for '", ev, "' (", mdl$n_exc, " exceedances): ", paste(mdl$fit_warnings, collapse = "; "), "\n", sep = "")
    }
    ests <- temporal_ests(mdl, cov_f, cov_cf, n = n, k = k, exact = exact)
    if(ev %in% varnm) ests <- c("threshold" = thr[ev, "threshold"], ests)
    setNames(ests, paste0(ev, ":", names(ests)))
  }))
}

################################################################################################################################
#' Temporal attribution of recurrent single and compound events, with bootstrapped confidence intervals
#'
#' @param data Data.frame with named columns containing a 'year' column, the variables of interest and the covariate(s)
#' @param varnm String or vector of strings identifying the variables (must be column names in 'data')
#' @param dist String or vector of strings (one per variable): distribution used to set each threshold ('gev', 'gumbel', 'norm' or 'norm_logt')
#' @param rp Scalar or vector (one per variable): return period defining each threshold
#' @param lower Boolean or vector (one per variable): is the event in the lower tail of the variable? Default is F
#' @param covnm String or vector of strings identifying the covariate(s) of the logistic model. Default is 'gmst'
#' @param cov_f Data.frame with one row containing named covariates defining the factual climate
#' @param cov_cf Data.frame with one or more rows containing named covariates defining the counterfactual climate(s)
#' @param n Integer: number of years in the window
#' @param k Vector of integers: numbers of exceedances to evaluate. Default is 1:n
#' @param exact Boolean: probability of exactly k exceedances (T) or at least k (F)? Default is F
#' @param compound Boolean: if more than one variable is given, also analyse the compound event? Default is T
#' @param seed Scalar: seed used to initialise the random sample
#' @param nsamp Scalar: number of bootstrap samples. Default is 500
#' @param ci Scalar from 0 to 1 defining width of confidence interval. Default is 0.95
#' @param boot_type String: 'nonparametric' (default) or 'parametric' (see Details)
#' @param block_length Integer: length of blocks of consecutive years resampled together in the nonparametric bootstrap (moving-block bootstrap). Default is 1 (years resampled independently, as in 'boot_ci'). Ignored for the parametric bootstrap
#' @param return_sample Boolean: return confidence interval (F) or full bootstrap sample (T)? Default is F
#' @param method String defining the method used by 'optim' when fitting the threshold distributions
#'
#' @return Matrix with one row per quantity, named '<event>:<quantity>' (e.g. 'compound:PR_k2', 'tx90p:p_f'), and columns giving the best estimate (from the models fitted to the original data) and the percentiles of the central confidence interval; quantities are those returned by 'temporal_ests', plus the threshold of each variable. The last row contains the number of observations, the number of bootstrap samples and the number of failed samples. If 'return_sample' is T, the matrix of bootstrapped values is returned instead.
#'
#' @details The thresholds are first estimated from stationary fits to the original data, the series are converted to a binary dataset of exceedances (one column per variable and one for the compound event) together with the covariates, and the logistic (non-stationary) model of each event is fitted to it. These give the best estimates. The bootstrap then works as follows:
#'
#' Nonparametric bootstrap:
#' 1. resample the years (rows) of the original data with replacement, so that the values of all variables and the covariates in each year stay together;
#' 2. refit the stationary distributions and thresholds, recompute the exceedances, and refit the logistic model of each event on the resampled data;
#' 3. recompute the probability ratios.
#' The intervals therefore include the uncertainty in the thresholds as well as in the logistic models, as in 'boot_ci'.
#'
#' Parametric bootstrap:
#' 1. estimate the annual (Bernoulli) exceedance probability of each year from the logistic model fitted to the original binary dataset;
#' 2. generate a new exceedance series by sampling from a Bernoulli distribution with these probabilities, separately for each event;
#' 3. refit the logistic model on the simulated series;
#' 4. recompute the probability ratios.
#' The thresholds are held at their original values, so these intervals do not include threshold uncertainty.
#'
#' For a large ensemble of climate model simulations, use 'temporal_ensemble' instead: it estimates the uncertainty from the spread across members.
#'
#' Samples in which a ratio is undefined (no exceedances in either climate) give NaN and are ignored when computing the quantiles; ratios with no exceedances in the counterfactual climate give Inf, which is retained, as in 'boot_ci'.
#'
#' @examples
#' \dontrun{
#' cov_f  <- df[df$year == 2018, "gmst", drop = F]
#' cov_cf <- cov_f - 1.2
#' res_np <- temporal_boot_ci(df, varnm = c("tx90p", "pe"), dist = c("gev", "norm"), rp = 5, lower = c(F, T),
#'                            cov_f = cov_f, cov_cf = cov_cf, n = 5, k = 1:4, boot_type = "nonparametric")
#' res_p  <- temporal_boot_ci(df, varnm = c("tx90p", "pe"), dist = c("gev", "norm"), rp = 5, lower = c(F, T),
#'                            cov_f = cov_f, cov_cf = cov_cf, n = 5, k = 1:4, boot_type = "parametric")
#' }
#'
#' @export
#'
temporal_boot_ci <- function(data, varnm, dist, rp, lower = F, covnm = "gmst", cov_f, cov_cf, n, k = 1:n, exact = F,
                             compound = T, seed = 42, nsamp = 500, ci = 0.95,
                             boot_type = c("nonparametric", "parametric"),
                             block_length = 1, return_sample = F, method = "BFGS") {

  alpha <- 1 - ci
  boot_type <- match.arg(boot_type)
  if(block_length > 1 & boot_type == "parametric") cat("block_length is only used by the nonparametric bootstrap\n")

  # sort by year so that moving blocks contain consecutive years; drop extraneous covariates
  data <- data[order(data$year), , drop = F]
  data <- data[stats::complete.cases(data[, c(varnm, covnm), drop = F]), , drop = F]
  cov_f <- cov_f[1, covnm, drop = F]
  cov_cf <- cov_cf[, covnm, drop = F]

  # thresholds and binary dataset of exceedances, estimated once from the original data
  exc0 <- exceedances(data, varnm = varnm, dist = dist, rp = rp, lower = lower, compound = compound, method = method)
  thr0 <- attr(exc0, "thresholds")
  excnm <- attr(exc0, "excnm")
  events <- sub("^exc_", "", excnm)
  bin0 <- data.frame(exc0[, c("year", covnm, excnm), drop = F])

  # logistic models fitted to the original binary dataset
  fit_all <- function(bin) setNames(lapply(excnm, function(e) suppressWarnings(fit_logistic(bin, excnm = e, covnm = covnm))), events)
  mdls0 <- fit_all(bin0)

  for (ev in events) {
    if(length(mdls0[[ev]]$fit_warnings) > 0) {
      cat("Logistic fit for '", ev, "' (", mdls0[[ev]]$n_exc, " exceedances): ", paste(mdls0[[ev]]$fit_warnings, collapse = "; "), "\n", sep = "")
    }
  }

  # quantities of interest for one set of logistic models
  ests_from_models <- function(mdls) {
    unlist(lapply(events, function(ev) {
      ests <- temporal_ests(mdls[[ev]], cov_f, cov_cf, n = n, k = k, exact = exact)
      if(ev %in% varnm) ests <- c("threshold" = thr0[ev, "threshold"], ests)
      setNames(ests, paste0(ev, ":", names(ests)))
    }))
  }
  obs_res <- ests_from_models(mdls0)

  # fitted Bernoulli probabilities of each year, for the parametric bootstrap
  p_hat <- lapply(mdls0, function(m) unname(stats::predict(m, newdata = bin0, type = "response")))

  # one bootstrap sample of all quantities
  draw_sample <- function() {
    if(boot_type == "nonparametric") {
      # resample years of the original data, then refit thresholds, exceedances and logistic models
      data_b <- data[boot_index(nrow(data), block_length), , drop = F]
      temporal_attr_ests(data_b, varnm = varnm, dist = dist, rp = rp, lower = lower, covnm = covnm, cov_f = cov_f, cov_cf = cov_cf,
                         n = n, k = k, exact = exact, compound = compound, method = method)
    } else {
      # simulate new exceedance series from the fitted Bernoulli probabilities, thresholds fixed
      bin_b <- bin0
      for (ev in events) bin_b[[paste0("exc_", ev)]] <- stats::rbinom(nrow(bin0), size = 1, prob = p_hat[[ev]])
      ests_from_models(fit_all(bin_b))
    }
  }

  set.seed(seed)
  boot_res <- matrix(NA, nrow = length(obs_res), ncol = nsamp, dimnames = list(names(obs_res), NULL))
  i <- 0      # successful samples
  nfailed <- 0
  while(i < nsamp & nfailed < 10 * nsamp) {
    b_res <- tryCatch(suppressWarnings(draw_sample()), error = function(cond) NULL)
    if(is.null(b_res) || !all(names(obs_res) %in% names(b_res))) {
      nfailed <- nfailed + 1
    } else {
      i <- i + 1
      boot_res[, i] <- b_res[names(obs_res)]
    }
  }
  if(i < nsamp) {
    warning("Only ", i, " of ", nsamp, " bootstrap samples succeeded")
    boot_res <- boot_res[, seq_len(i), drop = F]
  }

  if(return_sample) {
    attr(boot_res, "boot_type") <- boot_type
    return(boot_res)
  }

  boot_qq <- t(apply(boot_res, 1, stats::quantile, c(alpha / 2, 1 - (alpha / 2)), na.rm = T))
  res <- rbind(cbind("est" = obs_res, boot_qq),
               "n" = c(nrow(data), i, nfailed))   # number of obs/samples/failures, as in 'boot_ci'
  attr(res, "boot_type") <- boot_type
  attr(res, "logistic_models") <- mdls0
  attr(res, "binary_data") <- bin0
  return(res)
}
