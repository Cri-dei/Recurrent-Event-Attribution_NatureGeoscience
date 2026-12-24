# LOGISTIC MODEL AND PROBABILITY RATIOS
#
# Steps 2-3: logistic regression of each exceedance series on the covariate (smoothed GMST), annual exceedance
# probability in the factual and counterfactual climates, and probability of at least k exceedances in n years
#
# Author: Cristina Deidda (Vrije Universiteit Brussel)

################################################################################################################################
#' Fit a logistic regression of a binary exceedance series on one or more covariates
#'
#' @param data Data.frame containing the exceedance column and covariates, e.g. as returned by 'exceedances'
#' @param excnm String identifying the binary exceedance column (e.g. 'exc_compound')
#' @param covnm String or vector of strings identifying the covariates (must be column names in 'data'). Default is 'gmst'
#'
#' @return Fitted 'glm' object (binomial family, logit link), with additional elements 'excnm', 'covnm', 'n_exc' (number of exceedances) and 'fit_warnings' (any warnings raised during fitting, e.g. separation)
#'
#' @details With very few exceedances (as is common for compound events at long return periods), or if all exceedances fall above some covariate value, the logistic model can suffer from (quasi-)separation: the slope estimate becomes very large and the fitted probabilities approach 0 or 1. Such warnings are stored in 'fit_warnings' rather than printed, so that they don't flood the output when bootstrapping; check them before interpreting the results.
#'
#' @export
#'
fit_logistic <- function(data, excnm, covnm = "gmst") {

  missing_cols <- c(excnm, covnm)[!c(excnm, covnm) %in% colnames(data)]
  if(length(missing_cols) > 0) stop("Columns not found in 'data': ", paste(missing_cols, collapse = ", "))

  n_exc <- sum(data[[excnm]], na.rm = T)
  if(n_exc == 0) warning("No exceedances in '", excnm, "': exceedance probability will be estimated as zero")
  if(n_exc == sum(!is.na(data[[excnm]]))) warning("Every year is an exceedance in '", excnm, "'")

  fml <- stats::as.formula(paste(excnm, "~", paste(covnm, collapse = " + ")))

  fit_warnings <- character(0)
  mdl <- withCallingHandlers(
    stats::glm(fml, data = data, family = stats::binomial(link = "logit")),
    warning = function(w) {
      fit_warnings <<- c(fit_warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    })

  mdl[["excnm"]] <- excnm
  mdl[["covnm"]] <- covnm
  mdl[["n_exc"]] <- n_exc
  mdl[["fit_warnings"]] <- unique(fit_warnings)

  return(mdl)
}

################################################################################################################################
#' Annual exceedance probability under a fitted logistic model for given covariates
#'
#' @param mdl Fitted logistic model, as returned by 'fit_logistic'
#' @param fixed_cov Data.frame containing named values of the covariate(s)
#'
#' @return Vector of annual exceedance probabilities, one per row of 'fixed_cov'
#'
#' @export
#'
exc_prob <- function(mdl, fixed_cov) {
  missing_cov <- mdl$covnm[!mdl$covnm %in% colnames(fixed_cov)]
  if(length(missing_cov) > 0) stop("Covariates missing from 'fixed_cov': ", paste(missing_cov, collapse = ", "))
  unname(stats::predict(mdl, newdata = fixed_cov[, mdl$covnm, drop = F], type = "response"))
}

################################################################################################################################
#' Support function: probability of at least k (or exactly k) events in n independent years with annual probability p
#'
#' @param p Vector of annual exceedance probabilities
#' @param n Integer: number of years in the window
#' @param k Integer: number of events
#' @param exact Boolean: probability of exactly k events (T) or at least k events (F)? Default is F
#'
#' @return Vector of probabilities
#'
#' @keywords internal
#' @export
#'
prob_k_in_n <- function(p, n, k, exact = F) {
  if(any(k < 1 | k > n)) stop("k must satisfy 1 <= k <= n")
  if(exact) {
    stats::dbinom(k, size = n, prob = p)
  } else {
    stats::pbinom(k - 1, size = n, prob = p, lower.tail = F)
  }
}

################################################################################################################################
#' Get best estimates of the logistic model parameters, exceedance probabilities and probability ratios for a range of k
#'
#' @param mdl Fitted logistic model, as returned by 'fit_logistic'
#' @param cov_f Data.frame with one row containing named covariates defining the factual climate
#' @param cov_cf Data.frame with one or more rows containing named covariates defining the counterfactual climate(s). If more than one row is given, results are labelled with the row names
#' @param n Integer: number of years in the window
#' @param k Vector of integers: numbers of exceedances to evaluate. Default is 1:n
#' @param exact Boolean: probability of exactly k exceedances (T) or at least k (F)? Default is F
#'
#' @return Named vector containing the logistic coefficients; the number of exceedances; the annual exceedance probabilities and single-year probability ratio ('p_f', 'p_cf', 'PR_bern'); and, for each k, the probability of the recurrent event in each climate ('P_f_k', 'P_cf_k') and their ratio ('PR_k')
#'
#' @export
#'
temporal_ests <- function(mdl, cov_f, cov_cf, n, k = 1:n, exact = F) {

  if(nrow(cov_f) > 1) {
    print("cov_f has more than one row: only first row will be used as factual covariates")
    cov_f <- cov_f[1, , drop = F]
  }

  p_f <- exc_prob(mdl, cov_f)
  P_f <- prob_k_in_n(p_f, n, k, exact)

  res <- c(setNames(stats::coef(mdl), c("beta0", paste0("beta_", mdl$covnm))),
           "n_exc" = mdl$n_exc,
           "p_f" = p_f,
           setNames(P_f, paste0("P_f_k", k)))

  sfx <- if(nrow(cov_cf) == 1) "" else paste0("_", rownames(cov_cf))
  for (j in seq_len(nrow(cov_cf))) {
    p_cf <- exc_prob(mdl, cov_cf[j, , drop = F])
    P_cf <- prob_k_in_n(p_cf, n, k, exact)
    res <- c(res,
             setNames(p_cf, paste0("p_cf", sfx[j])),
             setNames(p_f / p_cf, paste0("PR_bern", sfx[j])),
             setNames(P_cf, paste0("P_cf_k", k, sfx[j])),
             setNames(P_f / P_cf, paste0("PR_k", k, sfx[j])))
  }
  return(res)
}
