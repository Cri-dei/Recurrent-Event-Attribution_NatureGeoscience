# LARGE ENSEMBLES
#
# Steps 1-3 for every member, plus a pooled logistic fit; uncertainty from the spread across members
#
# Author: Cristina Deidda (Vrije Universiteit Brussel)

################################################################################################################################
#' Temporal attribution of recurrent single and compound events in a large ensemble, with uncertainty from the spread across members
#'
#' @param members List of data.frames, one per ensemble member, each with a 'year' column, the variables of interest and the covariate(s). List names are used as member names
#' @param varnm String or vector of strings identifying the variables (must be column names in each member's data)
#' @param dist String or vector of strings (one per variable): distribution used to set each threshold ('gev', 'gumbel', 'norm' or 'norm_logt')
#' @param rp Scalar or vector (one per variable): return period defining each threshold
#' @param lower Boolean or vector (one per variable): is the event in the lower tail of the variable? Default is F
#' @param covnm String or vector of strings identifying the covariate(s) of the logistic model. Default is 'gmst'
#' @param cov_f (Optional) data.frame with one row defining the factual climate, used for every member
#' @param cov_cf (Optional) data.frame with one or more rows defining the counterfactual climate(s), used for every member
#' @param ev_year (Optional) integer: year whose covariate values define each member's own factual climate (e.g. 2018). Use with 'delta_cf' instead of 'cov_f' and 'cov_cf'
#' @param delta_cf (Optional) scalar or named vector: change(s) added to each member's factual covariates to define its counterfactual climate(s), e.g. -1.2 or c("hist" = -1.2, "2000" = -0.5)
#' @param n Integer: number of years in the window
#' @param k Vector of integers: numbers of exceedances to evaluate. Default is 1:n
#' @param exact Boolean: probability of exactly k exceedances (T) or at least k (F)? Default is F
#' @param compound Boolean: if more than one variable is given, also analyse the compound event? Default is T
#' @param ci Scalar from 0 to 1 defining width of the interval across members. Default is 0.95
#' @param pooled Boolean: also fit one logistic model per event to the exceedances of all members pooled together? Default is T
#' @param method String defining the method used by 'optim' when fitting the threshold distributions
#'
#' @return List containing:
#'   'single': matrix with one row per member and one column per quantity ('<event>:<quantity>', as in 'temporal_boot_ci');
#'   'single_summary': median and central 'ci' interval of each quantity across members;
#'   'pooled', 'pooled_summary', 'pooled_models': the same for the pooled logistic model, evaluated at each member's own factual and counterfactual covariates (NULL if 'pooled' is F);
#'   'member_models': the logistic model of each event for each member; 'covs': each member's factual and counterfactual covariates; 'covnm': the covariate names. These are used by 'temporal_pr_curves'
#'
#' @details Each member is treated separately: thresholds are fitted to that member's own data, its series are converted to exceedances and a logistic model is fitted per event, as in 'temporal_boot_ci'. The members are independent realisations of the same forced climate, so the spread of the estimates across members measures the sampling uncertainty of a single realisation, with no bootstrap needed.
#'
#' The pooled estimate uses the exceedances from all members (each defined by its member's own thresholds) to fit a single logistic model per event. That model is evaluated at each member's factual and counterfactual covariates; the median and spread across members are reported.
#'
#' With 'ev_year' and 'delta_cf', each member's factual climate is its own covariate value in 'ev_year', which accounts for differences in forced warming between members.
#'
#' The summary matrices have the same layout as the output of 'temporal_boot_ci', so both can be passed to 'temporal_attribution_table'. Use 'temporal_ensemble_summary' to recompute them with another interval.
#'
#' @examples
#' \dontrun{
#' # one data.frame per member: year, smoothed gmst, tx90p, pe
#' members <- lapply(seq_along(tx_cols), function(i) {
#'   data.frame(year = y_subset, gmst = gmst_model[[gmst_cols[i]]],
#'              tx90p = TX90p_model[[tx_cols[i]]], pe = PE_model[[pe_cols[i]]])
#' })
#' ens <- temporal_ensemble(members, varnm = c("tx90p", "pe"), dist = c("gev", "norm"), rp = 10, lower = c(F, T),
#'                          ev_year = 2018, delta_cf = -1.2, n = 5, k = 1:4)
#' ens$single_summary[grepl("PR", rownames(ens$single_summary)), ]
#' }
#'
#' @export
#'
temporal_ensemble <- function(members, varnm, dist, rp, lower = F, covnm = "gmst",
                              cov_f = NULL, cov_cf = NULL, ev_year = NULL, delta_cf = NULL,
                              n, k = 1:n, exact = F, compound = T, ci = 0.95, pooled = T, method = "BFGS") {

  if(is.data.frame(members) || !is.list(members)) stop("'members' must be a list of data.frames, one per ensemble member")
  if(is.null(names(members))) names(members) <- paste0("m", seq_along(members))
  alpha <- 1 - ci

  # factual and counterfactual covariates for one member
  get_covs <- function(df) {
    if(!is.null(ev_year)) {
      if(is.null(delta_cf)) stop("'delta_cf' must be given with 'ev_year'")
      c_f <- df[df$year == ev_year, covnm, drop = F]
      if(nrow(c_f) != 1) stop("'ev_year' must appear exactly once in each member's data")
      c_cf <- do.call("rbind", lapply(delta_cf, function(d) c_f + d))
      if(length(delta_cf) > 1) {
        rownames(c_cf) <- if(is.null(names(delta_cf))) paste0("cf", seq_along(delta_cf)) else names(delta_cf)
      }
    } else {
      if(is.null(cov_f) || is.null(cov_cf)) stop("Provide either 'cov_f' and 'cov_cf', or 'ev_year' and 'delta_cf'")
      c_f <- cov_f[1, covnm, drop = F]
      c_cf <- cov_cf[, covnm, drop = F]
    }
    if(anyNA(c_f)) stop("Missing covariate values in the factual climate")
    list(cov_f = c_f, cov_cf = c_cf)
  }

  # steps 1-3 for every member
  member_res <- lapply(names(members), function(m) {
    df <- members[[m]]
    df <- df[stats::complete.cases(df[, c(varnm, covnm), drop = F]), , drop = F]
    covs <- get_covs(df)
    exc <- exceedances(df, varnm = varnm, dist = dist, rp = rp, lower = lower, compound = compound, method = method)
    ests <- temporal_attr_ests(df, varnm = varnm, dist = dist, rp = rp, lower = lower, covnm = covnm,
                               cov_f = covs$cov_f, cov_cf = covs$cov_cf, n = n, k = k, exact = exact,
                               compound = compound, method = method, exc = exc)
    excnm <- attr(exc, "excnm")
    mdls <- setNames(lapply(excnm, function(e) suppressWarnings(fit_logistic(exc, excnm = e, covnm = covnm))), sub("^exc_", "", excnm))
    list(ests = ests, covs = covs, models = mdls, exc = data.frame(exc[, c("year", covnm, excnm), drop = F]))
  })
  names(member_res) <- names(members)

  qnm <- names(member_res[[1]]$ests)
  single <- t(sapply(member_res, function(r) r$ests[qnm]))
  rownames(single) <- names(members)

  summarise_members <- function(mat) {
    t(apply(mat, 2, function(x) c("median" = stats::median(x, na.rm = T), stats::quantile(x, c(alpha / 2, 1 - alpha / 2), na.rm = T))))
  }

  res <- list(single = single, single_summary = summarise_members(single),
              pooled = NULL, pooled_summary = NULL, pooled_models = NULL,
              member_models = lapply(member_res, function(r) r$models),
              covs = lapply(member_res, function(r) r$covs),
              covnm = covnm)

  # pooled logistic model, evaluated at each member's own covariates
  if(pooled) {
    exc_pool <- do.call("rbind", lapply(names(member_res), function(m) cbind("member" = m, member_res[[m]]$exc)))
    excnm <- grep("^exc_", colnames(exc_pool), value = T)
    pool_mdls <- setNames(lapply(excnm, function(e) suppressWarnings(fit_logistic(exc_pool, excnm = e, covnm = covnm))),
                          sub("^exc_", "", excnm))
    for (ev in names(pool_mdls)) {
      if(length(pool_mdls[[ev]]$fit_warnings) > 0) cat("Pooled logistic fit for '", ev, "': ", paste(pool_mdls[[ev]]$fit_warnings, collapse = "; "), "\n", sep = "")
    }

    pooled_mat <- t(sapply(member_res, function(r) {
      unlist(lapply(names(pool_mdls), function(ev) {
        ests <- temporal_ests(pool_mdls[[ev]], r$covs$cov_f, r$covs$cov_cf, n = n, k = k, exact = exact)
        setNames(ests, paste0(ev, ":", names(ests)))
      }))
    }))
    rownames(pooled_mat) <- names(members)

    res$pooled <- pooled_mat
    res$pooled_summary <- summarise_members(pooled_mat)
    res$pooled_models <- pool_mdls
  }

  return(res)
}

################################################################################################################################
#' Median and central interval of every quantity across ensemble members
#'
#' @param ens Output of 'temporal_ensemble'
#' @param type String: 'pooled' (pooled logistic model evaluated at each member's covariates; default) or 'single' (each member's own logistic models)
#' @param ci Scalar from 0 to 1 defining width of the interval across members. Default is 0.9 (5th-95th percentiles)
#'
#' @return Matrix with one row per quantity, named '<event>:<quantity>' as in 'temporal_boot_ci', and columns 'median' and the two percentiles
#'
#' @details Computed from the member-by-quantity matrices stored in 'ens', so the interval can be changed without re-running 'temporal_ensemble' (e.g. when it has been saved to disk).
#'
#' @export
#'
temporal_ensemble_summary <- function(ens, type = c("pooled", "single"), ci = 0.9) {
  type <- match.arg(type)
  mat <- ens[[type]]
  if(is.null(mat)) stop("No '", type, "' results in 'ens'", if(type == "pooled") ": run 'temporal_ensemble' with pooled = T" else "")
  alpha <- 1 - ci
  t(apply(mat, 2, function(x) c("median" = stats::median(x, na.rm = T),
                                stats::quantile(x, c(alpha / 2, 1 - alpha / 2), na.rm = T))))
}

################################################################################################################################
#' Probability ratios of recurrent events as a function of the covariate (e.g. GMST anomaly), across ensemble members
#'
#' @param ens Output of 'temporal_ensemble'
#' @param n Integer: number of years in the window
#' @param k Vector of integers: numbers of exceedances to evaluate. Default is 1:n
#' @param exact Boolean: probability of exactly k exceedances (T) or at least k (F)? Default is F
#' @param ref String: reference climate in the denominator of the ratio, 'counterfactual' (default; e.g. 2018 GMST - 1.2C) or 'factual' (e.g. 2018 GMST)
#' @param cf_row Integer or string: which row of the counterfactual covariates to use as reference, if several were given. Default is 1
#' @param cov_seq (Optional) vector of covariate values at which to evaluate the ratios. Default is 100 values spanning the covariate range of all members
#' @param ci Scalar from 0 to 1 defining width of the interval across members. Default is 0.5 (interquartile range)
#' @param bernoulli Boolean: also compute the single-year ratio p(cov) / p(ref), which doesn't depend on k? Default is T
#'
#' @return Data.frame with columns 'event', 'type' ('single' for the median and interval across members' own logistic models; 'pooled' for the pooled logistic model evaluated against each member's reference), 'curve' ('k1', 'k2', ..., and 'bern'), 'cov' (covariate value), 'median', 'lower' and 'upper'. Attributes 'covnm', 'n', 'exact', 'ref', 'cov_ref' and 'cov_f' (median reference and factual covariate across members) are used when plotting the curves
#'
#' @details For each member, the ratio at covariate value x is P(at least k in n | p(x)) / P(at least k in n | p(ref)), where p is the member's fitted annual exceedance probability and ref is the member's own reference covariate. A ratio above 1 at a given x means the recurrent event is more likely at that warming level than in the reference climate; the ratio equals 1 at the reference.
#'
#' @export
#'
temporal_pr_curves <- function(ens, n, k = 1:n, exact = F, ref = c("counterfactual", "factual"), cf_row = 1,
                               cov_seq = NULL, ci = 0.5, bernoulli = T) {

  ref <- match.arg(ref)
  if(is.null(ens$member_models)) stop("'ens' must be the output of 'temporal_ensemble'")
  covnm <- ens$covnm
  if(length(covnm) > 1) stop("Curves can only be drawn against a single covariate")
  alpha <- 1 - ci

  if(is.null(cov_seq)) {
    all_cov <- unlist(lapply(ens$member_models, function(mm) mm[[1]]$data[[covnm]]))
    cov_seq <- seq(min(all_cov, na.rm = T), max(all_cov, na.rm = T), length.out = 100)
  }
  grid <- setNames(data.frame(cov_seq), covnm)
  events <- names(ens$member_models[[1]])
  ref_cov <- lapply(ens$covs, function(cv) if(ref == "factual") cv$cov_f else cv$cov_cf[cf_row, , drop = F])

  # matrix of ratios (grid x curves) for one logistic model and one reference
  ratios <- function(mdl, ref_c) {
    p_g <- exc_prob(mdl, grid)
    p_r <- exc_prob(mdl, ref_c)
    out <- matrix(sapply(k, function(kk) prob_k_in_n(p_g, n, kk, exact) / prob_k_in_n(p_r, n, kk, exact)),
                  nrow = length(cov_seq), dimnames = list(NULL, paste0("k", k)))
    if(bernoulli) out <- cbind(out, "bern" = p_g / p_r)
    out
  }

  # median and interval across members, for each curve
  summarise_curves <- function(mats, type, ev) {
    arr <- array(unlist(mats), dim = c(nrow(mats[[1]]), ncol(mats[[1]]), length(mats)))
    do.call("rbind", lapply(seq_len(ncol(mats[[1]])), function(j) {
      x <- matrix(arr[, j, ], nrow = length(cov_seq))
      data.frame("event" = ev, "type" = type, "curve" = colnames(mats[[1]])[j], "cov" = cov_seq,
                 "median" = apply(x, 1, stats::median, na.rm = T),
                 "lower" = apply(x, 1, stats::quantile, alpha / 2, na.rm = T),
                 "upper" = apply(x, 1, stats::quantile, 1 - alpha / 2, na.rm = T),
                 stringsAsFactors = F)
    }))
  }

  res <- do.call("rbind", lapply(events, function(ev) {
    single <- lapply(names(ens$member_models), function(m) ratios(ens$member_models[[m]][[ev]], ref_cov[[m]]))
    out <- summarise_curves(single, "single", ev)
    if(!is.null(ens$pooled_models)) {
      pooled <- lapply(names(ref_cov), function(m) ratios(ens$pooled_models[[ev]], ref_cov[[m]]))
      out <- rbind(out, summarise_curves(pooled, "pooled", ev))
    }
    out
  }))
  rownames(res) <- NULL

  attr(res, "covnm") <- covnm
  attr(res, "n") <- n
  attr(res, "exact") <- exact
  attr(res, "ref") <- ref
  attr(res, "cov_ref") <- stats::median(sapply(ref_cov, function(x) x[[covnm]]))
  attr(res, "cov_f") <- stats::median(sapply(ens$covs, function(cv) cv$cov_f[[covnm]]))
  return(res)
}
