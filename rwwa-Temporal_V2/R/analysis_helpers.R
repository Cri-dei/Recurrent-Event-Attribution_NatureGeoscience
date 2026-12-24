# ANALYSIS HELPERS (tables and base-R plots used by inst/examples/Temporal_Attribution_Obs_Models.R)
#
# Restored from the earlier version of the package (rwwa-temporal/R/temporal-attribution.R), unchanged.
# They work on the outputs of temporal_boot_ci(), temporal_ensemble() and temporal_pr_curves(), whose structure
# is the same in both versions.
#
# Author: Cristina Deidda (Vrije Universiteit Brussel)

################################################################################################################################
#' Estimate the probability ratio of a recurrent event: the factor-change in the probability of at least k (or exactly k) exceedances in n years between the counterfactual and factual climates
#'
#' @param mdl Fitted logistic model, as returned by 'fit_logistic'
#' @param cov_f Data.frame with one row containing named covariates defining the factual climate
#' @param cov_cf Data.frame with one row containing named covariates defining the counterfactual climate
#' @param n Integer: number of years in the window. Default is 1 (single-year probability ratio)
#' @param k Integer or vector of integers: number of exceedances. Default is 1
#' @param exact Boolean: probability of exactly k exceedances (T) or at least k (F)? Default is F
#'
#' @return Vector of probability ratios, one per value of k
#'
#' @details The annual exceedance probability is held fixed at its value for the given covariates throughout the n-year window, and years are treated as independent, so the number of exceedances follows a Binomial(n, p) distribution. With n = 1 and k = 1 this reduces to the usual single-year probability ratio p_f / p_cf.
#'
#' @export
#'
temporal_pr <- function(mdl, cov_f, cov_cf, n = 1, k = 1, exact = F) {
  p_f <- exc_prob(mdl, cov_f[1, , drop = F])
  p_cf <- exc_prob(mdl, cov_cf[1, , drop = F])
  setNames(prob_k_in_n(p_f, n, k, exact) / prob_k_in_n(p_cf, n, k, exact), paste0("PR_k", k))
}


################################################################################################################################
#' Table of probability ratios for each event and k, from the output of 'temporal_boot_ci'
#'
#' @param res Output of 'temporal_boot_ci'
#' @param bern Boolean: add the single-year (Bernoulli) probability ratio as the first row of each event? Default is F
#' @param digits Integer: number of decimal places. Default is 3
#'
#' @return Data.frame with columns 'event', 'case' ('Bernoulli (1 year)', 'k >= 1', 'k >= 2', ...), the best estimate 'est' and the percentiles of the confidence interval
#'
#' @export
#'
temporal_pr_table <- function(res, bern = F, digits = 3) {
  rn <- rownames(res)
  events <- unique(sub(":.*", "", rn[rn != "n"]))
  out <- do.call("rbind", lapply(events, function(ev) {
    ks <- as.integer(sub(".*PR_k", "", grep(paste0("^", ev, ":PR_k[0-9]+$"), rn, value = T)))
    rows <- c(if(bern) paste0(ev, ":PR_bern"), paste0(ev, ":PR_k", ks))
    data.frame("event" = ev,
               "case" = c(if(bern) "Bernoulli (1 year)", paste0("k \u2265 ", ks)),
               res[rows, 1:3, drop = F],
               row.names = NULL, check.names = F, stringsAsFactors = F)
  }))
  num_cols <- sapply(out, is.numeric)
  out[num_cols] <- round(out[num_cols], digits)
  out
}


################################################################################################################################
#' Table of Bernoulli and binomial probabilities in the factual and counterfactual climates, and their probability ratio, from the output of 'temporal_boot_ci'
#'
#' @param res Output of 'temporal_boot_ci'
#' @param digits Integer: number of decimal places. Default is 3
#' @param wide Boolean: return one row per event and case, with the factual probability, counterfactual probability and probability ratio side by side (T), instead of one row per quantity with the confidence interval (F)? Default is F
#'
#' @return Data.frame with, for each event, the annual (Bernoulli) exceedance probability once, followed by the binomial probability of at least k (or exactly k) exceedances in n years for each k. For each case it gives the probability in the factual climate ('P_factual'), in the counterfactual climate ('P_counterfactual') and their ratio ('PR'), with the best estimate and the percentiles of the confidence interval
#'
#' @export
#'
temporal_prob_table <- function(res, digits = 3, wide = F) {
  rn <- rownames(res)
  events <- unique(sub(":.*", "", rn[rn != "n"]))
  qnames <- c("P_factual", "P_counterfactual", "PR")
  out <- do.call("rbind", lapply(events, function(ev) {
    ks <- as.integer(sub(".*_k", "", grep(paste0("^", ev, ":P_f_k[0-9]+$"), rn, value = T)))
    bern <- data.frame("event" = ev, "case" = "Bernoulli (1 year)", "quantity" = qnames,
                       res[paste0(ev, c(":p_f", ":p_cf", ":PR_bern")), 1:3, drop = F],
                       row.names = NULL, check.names = F, stringsAsFactors = F)
    binom <- do.call("rbind", lapply(ks, function(kk) {
      data.frame("event" = ev, "case" = paste0("k \u2265 ", kk), "quantity" = qnames,
                 res[paste0(ev, c(":P_f_k", ":P_cf_k", ":PR_k"), kk), 1:3, drop = F],
                 row.names = NULL, check.names = F, stringsAsFactors = F)
    }))
    rbind(bern, binom)
  }))
  num_cols <- sapply(out, is.numeric)
  out[num_cols] <- round(out[num_cols], digits)

  if(wide) {
    cases <- unique(out[, c("event", "case")])
    out <- data.frame(cases,
                      sapply(qnames, function(q) out$est[out$quantity == q]),
                      row.names = NULL, check.names = F, stringsAsFactors = F)
  }
  out
}


################################################################################################################################
#' Plot probability ratios of recurrent events against the covariate (e.g. GMST anomaly) for one event
#'
#' @param curves Output of 'temporal_pr_curves'
#' @param event String: event to plot, i.e. a variable name or 'compound'
#' @param k (Optional) vector of integers: which k to plot. Default is all k in 'curves'
#' @param show_pooled Boolean: add the pooled-model median as dashed lines? Default is T
#' @param show_bernoulli Boolean: add the single-year (Bernoulli) ratio as a black line with its interval? Default is T
#' @param show_ribbon Boolean: shade the interval across members? Default is T
#' @param show_ref Boolean: mark the median reference and factual covariates with vertical dotted lines? Default is T
#' @param ylim (Optional) y-axis limits. Default spans all plotted values
#' @param cols (Optional) vector of colours, one per k
#' @param xlab,ylab,main Axis labels and title. Defaults are the covariate name, 'Probability ratio' and the event name
#' @param legend_pos Position of the legend (as in 'legend'), or NA for no legend. Default is 'topleft'
#' @param ... Other graphical parameters passed to 'plot'
#'
#' @return Plot with a logarithmic y axis showing, for each k, the median ratio across members (solid) with its interval (shaded), the pooled-model median (dashed) and the Bernoulli ratio (black)
#'
#' @examples
#' \dontrun{
#' curves <- temporal_pr_curves(ens, n = 5, k = 1:4)
#' par(mfrow = c(1, 3))
#' for (ev in c("pe", "tx90p", "compound")) plot_pr_curves(curves, ev, ylim = c(1e-2, 1e10), legend_pos = if(ev == "pe") "topleft" else NA)
#' }
#'
#' @export
#'
plot_pr_curves <- function(curves, event, k, show_pooled = T, show_bernoulli = T, show_ribbon = T, show_ref = T,
                           ylim, cols, xlab, ylab = "Probability ratio", main, legend_pos = "topleft", ...) {

  df <- curves[curves$event == event, , drop = F]
  if(nrow(df) == 0) stop("Event '", event, "' not found in 'curves'")

  kcurves <- setdiff(unique(df$curve), "bern")
  if(!missing(k)) kcurves <- intersect(paste0("k", k), kcurves)
  kvals <- as.integer(sub("^k", "", kcurves))
  if(missing(cols)) cols <- c("#E69F00", "#56B4E9", "#009E73", "#0072B2", "#D55E00", "#CC79A7")
  cols <- setNames(rep_len(cols, length(kcurves)), kcurves)

  covnm <- attr(curves, "covnm")
  if(missing(xlab)) xlab <- if(covnm == "gmst") "GMST anomaly (\u00b0C)" else covnm
  if(missing(main)) main <- event

  show_bernoulli <- show_bernoulli & "bern" %in% df$curve
  show_pooled <- show_pooled & "pooled" %in% df$type
  shown <- df[df$curve %in% c(kcurves, if(show_bernoulli) "bern") & (df$type == "single" | (show_pooled & df$type == "pooled")), ]
  if(missing(ylim)) {
    v <- c(shown$median, if(show_ribbon) c(shown$lower[shown$type == "single"], shown$upper[shown$type == "single"]), 1)
    ylim <- range(v[is.finite(v) & v > 0])
  }

  plot(NA, xlim = range(df$cov), ylim = ylim, log = "y", yaxt = "n", xlab = xlab, ylab = ylab, main = main, ...)
  ex <- seq(floor(log10(ylim[1])), ceiling(log10(ylim[2])))
  if(length(ex) > 9) ex <- ex[ex %% ceiling(length(ex) / 8) == 0]
  axis(2, at = 10^ex, labels = parse(text = paste0("10^", ex)), las = 1)
  abline(h = 1, lty = 3, col = "grey40")
  if(show_ref) abline(v = c(attr(curves, "cov_ref"), attr(curves, "cov_f")), lty = 3, col = "grey60")

  # values outside the plotting range (including Inf) are clipped so that the shading stays continuous
  clip <- function(y) pmin(pmax(y, ylim[1] / 10), ylim[2] * 10)
  ribbon <- function(sub, col) {
    ok <- !is.na(sub$lower) & !is.na(sub$upper)
    if(any(ok)) polygon(c(sub$cov[ok], rev(sub$cov[ok])), clip(c(sub$lower[ok], rev(sub$upper[ok]))), col = adjustcolor(col, 0.18), border = NA)
  }
  curve_line <- function(sub, col, lty, lwd) {
    y <- sub$median
    y[!is.finite(y) | y <= 0] <- NA
    lines(sub$cov, y, col = col, lty = lty, lwd = lwd)
  }
  sel <- function(type, curve) { s <- df[df$type == type & df$curve == curve, ]; s[order(s$cov), ] }

  if(show_ribbon) {
    for (kc in kcurves) ribbon(sel("single", kc), cols[kc])
    if(show_bernoulli) ribbon(sel("single", "bern"), "grey30")
  }
  for (kc in kcurves) {
    curve_line(sel("single", kc), cols[kc], lty = 1, lwd = 2)
    if(show_pooled) curve_line(sel("pooled", kc), cols[kc], lty = 2, lwd = 2)
  }
  if(show_bernoulli) curve_line(sel("single", "bern"), "black", lty = 6, lwd = 1.5)

  if(!is.na(legend_pos)) {
    klab <- paste0("k ", if(isTRUE(attr(curves, "exact"))) "= " else "\u2265 ", kvals)
    leg <- c(klab, "Single (median)", if(show_pooled) "Pooled", if(show_bernoulli) "Bernoulli")
    legend(legend_pos, legend = leg, bty = "n", cex = 0.8, lwd = 2,
           col = c(cols, "grey30", if(show_pooled) "grey30", if(show_bernoulli) "black"),
           lty = c(rep(1, length(kcurves)), 1, if(show_pooled) 2, if(show_bernoulli) 6))
  }
}


################################################################################################################################
#' Plot the logistic fits of one event for every ensemble member, their median, and the pooled fit
#'
#' @param ens Output of 'temporal_ensemble'
#' @param event String: event to plot, i.e. a variable name or 'compound' (as named in 'ens')
#' @param obs_mdl (Optional) logistic model fitted to observations, as returned by 'fit_logistic', added as a dashed line with its exceedances as points
#' @param cov_seq (Optional) vector of covariate values at which to draw the curves. Default is 200 values spanning the covariate range of all members (and observations)
#' @param show_members Boolean: draw the fitted curve of each member? Default is T
#' @param show_median Boolean: draw the median of the members' curves? Default is T
#' @param show_pooled Boolean: draw the fit of the pooled logistic model (if available)? Default is T
#' @param show_binned Boolean: add the observed frequency of exceedances in all members pooled, in bins of the covariate? Default is T
#' @param nbins Integer: number of covariate bins (equal numbers of member-years) for 'show_binned'. Default is 10
#' @param show_ref Boolean: mark the median factual and counterfactual covariates across members with vertical dotted lines? Default is T
#' @param ylim (Optional) y-axis limits. Default is from 0 to just above the highest plotted probability
#' @param xlab,ylab,main Axis labels and title. Defaults are the covariate name, 'Annual exceedance probability' and the event name
#' @param legend_pos Position of the legend (as in 'legend'), or NA for no legend. Default is 'topleft'
#' @param col_members,col_median,col_pooled,col_obs Colours of the member curves, their median, the pooled fit and the observations
#' @param ... Other graphical parameters passed to 'plot'
#'
#' @return Plot of the annual exceedance probability against the covariate
#'
#' @examples
#' \dontrun{
#' ens <- temporal_ensemble(members, varnm = c("tx", "PE"), dist = c("gev", "norm"), rp = 10, lower = c(F, T),
#'                          ev_year = 2018, delta_cf = -1.2, n = 5, k = 1:4)
#' par(mfrow = c(1, 3))
#' plot_ensemble_logistic(ens, "PE", main = "P-E")
#' plot_ensemble_logistic(ens, "tx", main = "TX90p", legend_pos = NA)
#' plot_ensemble_logistic(ens, "compound", main = "Compound", legend_pos = NA)
#' }
#'
#' @export
#'
plot_ensemble_logistic <- function(ens, event, obs_mdl = NULL, cov_seq = NULL,
                                   show_members = T, show_median = T, show_pooled = T, show_binned = T, nbins = 10,
                                   show_ref = T, ylim, xlab, ylab = "Annual exceedance probability", main, legend_pos = "topleft",
                                   col_members = "grey75", col_median = "black", col_pooled = "firebrick", col_obs = "blue", ...) {

  if(is.null(ens$member_models)) stop("'ens' must be the output of 'temporal_ensemble'")
  if(!event %in% names(ens$member_models[[1]])) {
    stop("Event '", event, "' not found; available events: ", paste(names(ens$member_models[[1]]), collapse = ", "))
  }
  covnm <- ens$covnm[1]
  if(missing(xlab)) xlab <- if(covnm == "gmst") "GMST anomaly (\u00b0C)" else covnm
  if(missing(main)) main <- event

  mdls <- lapply(ens$member_models, function(mm) mm[[event]])
  excnm <- mdls[[1]]$excnm

  # covariate and exceedances of all members pooled
  all_x <- unlist(lapply(mdls, function(m) m$data[[covnm]]))
  all_y <- unlist(lapply(mdls, function(m) m$data[[excnm]]))

  if(is.null(cov_seq)) {
    xr <- range(c(all_x, if(!is.null(obs_mdl)) obs_mdl$data[[covnm]]), na.rm = T)
    cov_seq <- seq(xr[1], xr[2], length.out = 200)
  }
  grid <- setNames(data.frame(cov_seq), covnm)

  member_p <- sapply(mdls, function(m) exc_prob(m, grid))
  member_p <- matrix(member_p, nrow = length(cov_seq))
  median_p <- apply(member_p, 1, stats::median, na.rm = T)
  pooled_p <- if(show_pooled & !is.null(ens$pooled_models)) exc_prob(ens$pooled_models[[event]], grid) else NULL
  obs_p <- if(!is.null(obs_mdl)) exc_prob(obs_mdl, grid) else NULL

  # observed frequency of exceedances in bins of the covariate, all members pooled
  binned <- NULL
  if(show_binned) {
    ok <- !is.na(all_x) & !is.na(all_y)
    brks <- unique(stats::quantile(all_x[ok], seq(0, 1, length.out = nbins + 1)))
    bin <- cut(all_x[ok], brks, include.lowest = T)
    binned <- data.frame("x" = tapply(all_x[ok], bin, mean), "p" = tapply(all_y[ok], bin, mean))
  }

  if(missing(ylim)) {
    top <- max(c(if(show_members) member_p, median_p, pooled_p, obs_p, if(!is.null(binned)) binned$p), na.rm = T)
    ylim <- c(0, min(1, top * 1.1))
  }

  plot(NA, xlim = range(cov_seq), ylim = ylim, xlab = xlab, ylab = ylab, main = main, ...)

  if(show_ref) {
    abline(v = stats::median(sapply(ens$covs, function(cv) cv$cov_cf[1, covnm])), lty = 3, col = "grey40")
    abline(v = stats::median(sapply(ens$covs, function(cv) cv$cov_f[1, covnm])), lty = 3, col = "grey40")
  }
  if(show_members) matlines(cov_seq, member_p, lty = 1, lwd = 0.7, col = adjustcolor(col_members, 0.6))
  if(!is.null(binned)) points(binned$x, binned$p, pch = 21, bg = "white", col = "grey30", cex = 1.1)
  if(show_median) lines(cov_seq, median_p, col = col_median, lwd = 2.5)
  if(!is.null(pooled_p)) lines(cov_seq, pooled_p, col = col_pooled, lwd = 2.5, lty = 2)
  if(!is.null(obs_p)) {
    lines(cov_seq, obs_p, col = col_obs, lwd = 2, lty = 4)
    ox <- obs_mdl$data[[covnm]][obs_mdl$data[[obs_mdl$excnm]] == 1]
    rug(ox, side = 3, col = col_obs, lwd = 1.5)
  }

  if(!is.na(legend_pos)) {
    leg <- c(if(show_members) "Single members", if(show_median) "Median of members", if(!is.null(pooled_p)) "Pooled fit",
             if(!is.null(binned)) "Binned frequency (all members)", if(!is.null(obs_p)) "Observations (fit, exceedances)")
    legend(legend_pos, legend = leg, bty = "n", cex = 0.8,
           col = c(if(show_members) col_members, if(show_median) col_median, if(!is.null(pooled_p)) col_pooled,
                   if(!is.null(binned)) "grey30", if(!is.null(obs_p)) col_obs),
           lty = c(if(show_members) 1, if(show_median) 1, if(!is.null(pooled_p)) 2, if(!is.null(binned)) NA, if(!is.null(obs_p)) 4),
           lwd = c(if(show_members) 1, if(show_median) 2.5, if(!is.null(pooled_p)) 2.5, if(!is.null(binned)) NA, if(!is.null(obs_p)) 2),
           pch = c(if(show_members) NA, if(show_median) NA, if(!is.null(pooled_p)) NA, if(!is.null(binned)) 21, if(!is.null(obs_p)) NA))
  }
}


################################################################################################################################
#' Extract results for one event and quantity from one or more outputs of 'temporal_boot_ci', in the format required by 'synthesis'
#'
#' @param res Output of 'temporal_boot_ci', or a named list of such outputs (one per dataset/model)
#' @param event String: event name, i.e. a variable name or 'compound'
#' @param quantity String: quantity of interest, e.g. 'PR_k2' or 'PR_bern'. Default is 'PR_k1'
#'
#' @return Data.frame with columns 'est', 'lower' and 'upper' and one row per dataset
#'
#' @export
#'
temporal_synthesis_input <- function(res, event, quantity = "PR_k1") {
  if(!is.list(res)) res <- list("dataset" = res)
  rnm <- paste0(event, ":", quantity)
  out <- do.call("rbind", lapply(res, function(r) {
    if(!rnm %in% rownames(r)) stop("'", rnm, "' not found in results")
    setNames(as.data.frame(t(r[rnm, 1:3])), c("est", "lower", "upper"))
  }))
  rownames(out) <- names(res)
  return(out)
}


################################################################################################################################
#' Plot a fitted logistic model of exceedance probability against a covariate
#'
#' @param mdl Fitted logistic model, as returned by 'fit_logistic' (only the first covariate is plotted)
#' @param cov_f (Optional) data.frame with one row containing the factual covariate, marked with a red line
#' @param cov_cf (Optional) data.frame containing the counterfactual covariate(s), marked with blue lines
#' @param xlab String: x-axis label
#' @param ylab String: y-axis label
#' @param main String: plot title
#' @param col Colour of the fitted curve
#' @param ... Other graphical parameters passed to 'plot'
#'
#' @return Plot of the binary exceedances (points) and fitted annual exceedance probability (curve)
#'
#' @export
#'
plot_logistic_fit <- function(mdl, cov_f, cov_cf, xlab, ylab = "Annual exceedance probability", main = "", col = "firebrick", ...) {

  cnm <- mdl$covnm[1]
  if(length(mdl$covnm) > 1) cat("Only the first covariate,", cnm, "is plotted; other covariates are held at their mean\n")
  if(missing(xlab)) xlab <- cnm

  x <- mdl$data[[cnm]]
  xrange <- range(c(x, if(!missing(cov_f)) cov_f[[cnm]], if(!missing(cov_cf)) cov_cf[[cnm]]), na.rm = T)
  xs <- seq(xrange[1], xrange[2], length.out = 200)

  newdata <- data.frame(xs)
  colnames(newdata) <- cnm
  for (onm in mdl$covnm[-1]) newdata[[onm]] <- mean(mdl$data[[onm]], na.rm = T)

  plot(x, mdl$data[[mdl$excnm]], pch = 20, col = adjustcolor("black", 0.4), ylim = c(0, 1), xlim = xrange,
       xlab = xlab, ylab = ylab, main = main, ...)
  lines(xs, exc_prob(mdl, newdata), col = col, lwd = 2)
  if(!missing(cov_f)) abline(v = cov_f[1, cnm], col = "red", lty = 2)
  if(!missing(cov_cf)) abline(v = cov_cf[, cnm], col = "blue", lty = 2)
}


