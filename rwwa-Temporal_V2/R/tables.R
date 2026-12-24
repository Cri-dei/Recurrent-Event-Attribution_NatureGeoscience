# RESULT TABLES
#
# Publication tables from the observations and ensemble results, a wrapper that runs the whole analysis for several
# return periods, and writers for CSV and LaTeX
#
# Author: Cristina Deidda (Vrije Universiteit Brussel)

################################################################################################################################
#' Support function: map event names to the labels used in tables and figures
#'
#' @param events Vector of event names, as used in the results (e.g. 'pe', 'tx90p', 'compound')
#' @param labels Named vector of labels, names being event names. Matching is exact first, then case-insensitive. Events without a label keep their own name
#'
#' @return Named vector of labels, one per event
#'
#' @keywords internal
#' @export
#'
temporal_event_labels <- function(events, labels = NULL) {
  out <- setNames(events, events)
  if(is.null(labels)) return(out)
  for (ev in events) {
    if(ev %in% names(labels)) {
      out[ev] <- labels[[ev]]
    } else if(tolower(ev) %in% tolower(names(labels))) {
      out[ev] <- labels[[match(tolower(ev), tolower(names(labels)))]]
    }
  }
  out
}

################################################################################################################################
#' Support function: format a number with a precision that suits its size, as in the paper tables
#'
#' @param x Numeric vector
#' @param na String used for missing values. Default is '-'
#'
#' @return Character vector: scientific notation with 2 decimals below 0.001 or from 1000 upwards, 3 decimals below 1, 2 decimals below 10 and 1 decimal otherwise (e.g. '0.192', '3.41', '27.5', '2.90e-03')
#'
#' @keywords internal
#' @export
#'
format_sig <- function(x, na = "-") {
  vapply(x, function(v) {
    if(is.na(v)) return(na)
    if(is.infinite(v)) return(if(v > 0) "Inf" else "-Inf")
    av <- abs(v)
    if(av == 0) "0"
    else if(av >= 1000 || av < 0.001) formatC(v, format = "e", digits = 2)
    else if(av >= 10) formatC(v, format = "f", digits = 1)
    else if(av >= 1) formatC(v, format = "f", digits = 2)
    else formatC(v, format = "f", digits = 3)
  }, character(1))
}

################################################################################################################################
#' Table of exceedance probabilities and probability ratios of recurrent events, one row per k and event
#'
#' @param res Matrix with rows named '<event>:<quantity>' and three columns (central value, lower and upper percentile): the output of 'temporal_boot_ci' or of 'temporal_ensemble_summary'
#' @param k (Optional) vector of integers: which k to include. Default is every k in 'res'
#' @param k1_bernoulli Boolean: report the single-year (Bernoulli) probabilities and ratio in the k = 1 row, instead of the probability of at least one exceedance in n years? Default is T, as in the paper
#' @param labels (Optional) named vector of event labels, e.g. c(pe = 'P-E', tx90p = 'TX90p', compound = 'Compound'). Its order sets the order of the events in the table
#' @param pcf_floor (Optional) scalar: counterfactual probabilities below this value are flagged in column 'flag', e.g. 1 / (number of member-years) for a pooled ensemble fit, below which the counterfactual probability is not resolved by the data
#'
#' @return Data.frame with columns 'k', 'case' ('k = 1' or 'k >= k'), 'event', and for each of 'pf' (factual probability), 'pcf' (counterfactual probability) and 'PR' (probability ratio) the central value and the two percentiles (e.g. 'PR', 'PR_p5', 'PR_p95'), plus 'flag'. Attributes 'central' ('est' or 'median') and 'percentiles'
#'
#' @details For observations ('temporal_boot_ci') the central value is the estimate from the models fitted to the observed data and the interval comes from the bootstrap; for an ensemble ('temporal_ensemble_summary') it is the median across members and the interval is the spread across members.
#'
#' @examples
#' \dontrun{
#' res_obs <- temporal_boot_ci(df, varnm = c("tx90p", "pe"), dist = c("gev", "norm"), rp = 5, lower = c(F, T),
#'                             cov_f = cov_f, cov_cf = cov_cf, n = 5, k = 1:4, boot_type = "parametric", ci = 0.9)
#' tbl <- temporal_attribution_table(res_obs, labels = c(pe = "P-E", tx90p = "TX90p", compound = "Compound"))
#' format_attribution_table(tbl)
#' }
#'
#' @export
#'
temporal_attribution_table <- function(res, k = NULL, k1_bernoulli = T, labels = NULL, pcf_floor = NULL) {

  rn <- rownames(res)
  if(is.null(rn) || ncol(res) < 3) stop("'res' must have rows named '<event>:<quantity>' and three columns (central value, lower, upper)")
  events <- unique(sub(":.*", "", rn[grepl(":", rn)]))
  if(!is.null(labels)) {
    lab_all <- temporal_event_labels(events, labels)
    ord <- match(labels, lab_all)
    events <- c(events[ord[!is.na(ord)]], setdiff(events, events[ord[!is.na(ord)]]))
  }
  lab <- temporal_event_labels(events, labels)

  if(is.null(k)) k <- sort(unique(as.integer(sub(".*:PR_k", "", grep(":PR_k[0-9]+$", rn, value = T)))))
  if(length(k) == 0) stop("No 'PR_k' rows found in 'res'")

  pct <- colnames(res)[2:3]
  sfx <- paste0("_p", sub("%$", "", pct))      # "5%" -> "_p5"
  central <- colnames(res)[1]

  # central value and percentiles of one quantity
  get3 <- function(rnm) if(rnm %in% rn) as.numeric(res[rnm, 1:3]) else rep(NA_real_, 3)

  rows <- lapply(k, function(kk) {
    bern <- kk == 1 & k1_bernoulli
    q <- if(bern) c("p_f", "p_cf", "PR_bern") else paste0(c("P_f_k", "P_cf_k", "PR_k"), kk)
    do.call("rbind", lapply(events, function(ev) {
      v <- lapply(q, function(qq) get3(paste0(ev, ":", qq)))
      row <- data.frame("k" = kk, "case" = if(bern) "k = 1" else paste0("k \u2265 ", kk), "event" = unname(lab[ev]),
                        stringsAsFactors = F)
      for (j in 1:3) {
        nm <- c("pf", "pcf", "PR")[j]
        row[[nm]] <- v[[j]][1]
        row[[paste0(nm, sfx[1])]] <- v[[j]][2]
        row[[paste0(nm, sfx[2])]] <- v[[j]][3]
      }
      row
    }))
  })
  out <- do.call("rbind", rows)
  out$flag <- if(is.null(pcf_floor)) F else !is.na(out$pcf) & out$pcf < pcf_floor
  rownames(out) <- NULL
  attr(out, "central") <- central
  attr(out, "percentiles") <- pct
  attr(out, "pcf_floor") <- pcf_floor
  out
}

################################################################################################################################
#' Format a table from 'temporal_attribution_table' for publication
#'
#' @param tbl Output of 'temporal_attribution_table'
#' @param style String: 'bracket' (default; every quantity as 'value [lower-upper]') or 'columns' (p_f, p_cf and PR as values, followed by the two percentiles of PR in their own columns)
#' @param flag_symbol String appended to the probability ratio of flagged rows. Default is a dagger
#' @param sep String between the lower and upper percentile. Default is an en dash
#'
#' @return Data.frame of character columns: 'k', 'Index' and the formatted values
#'
#' @export
#'
format_attribution_table <- function(tbl, style = c("bracket", "columns"), flag_symbol = "\u2020", sep = "\u2013") {
  style <- match.arg(style)
  sfx <- sub("^PR", "", grep("^PR_p", colnames(tbl), value = T))   # e.g. "_p5", "_p95"
  if(length(sfx) != 2) stop("'tbl' must be the output of 'temporal_attribution_table'")
  flag <- ifelse(tbl$flag, flag_symbol, "")

  br <- function(nm) paste0(format_sig(tbl[[nm]]), " [", format_sig(tbl[[paste0(nm, sfx[1])]]), sep,
                            format_sig(tbl[[paste0(nm, sfx[2])]]), "]")
  out <- data.frame("k" = tbl$case, "Index" = tbl$event, stringsAsFactors = F)
  if(style == "bracket") {
    out$p_f <- br("pf")
    out$p_cf <- br("pcf")
    out$PR <- paste0(br("PR"), flag)
  } else {
    out$p_f <- format_sig(tbl$pf)
    out$p_cf <- format_sig(tbl$pcf)
    out$PR <- paste0(format_sig(tbl$PR), flag)
    out[[paste0("PR", sfx[1])]] <- format_sig(tbl[[paste0("PR", sfx[1])]])
    out[[paste0("PR", sfx[2])]] <- format_sig(tbl[[paste0("PR", sfx[2])]])
  }
  out
}

################################################################################################################################
#' Table of the fitted logistic models: coefficients, standard errors, significance of the slope and goodness of fit
#'
#' @param mdls Named list of logistic models (from 'fit_logistic'), e.g. attr(res, 'logistic_models') for the output of 'temporal_boot_ci', or ens$pooled_models for the output of 'temporal_ensemble'
#' @param labels (Optional) named vector of event labels, as in 'temporal_attribution_table'
#' @param digits Integer: number of significant digits. Default is 3
#'
#' @return Data.frame with one row per event: number of years and of exceedances, intercept and slope(s) with standard errors, p-value of the first slope (Wald test), AIC, and any warnings raised when fitting (e.g. separation)
#'
#' @export
#'
logistic_coef_table <- function(mdls, labels = NULL, digits = 3) {
  lab <- temporal_event_labels(names(mdls), labels)
  out <- do.call("rbind", lapply(names(mdls), function(ev) {
    m <- mdls[[ev]]
    cf <- summary(m)$coefficients
    cnm <- c("beta0", paste0("beta_", m$covnm))
    row <- data.frame("event" = unname(lab[ev]), "n_years" = nrow(m$data), "n_exc" = m$n_exc, stringsAsFactors = F)
    for (j in seq_along(cnm)) {
      row[[cnm[j]]] <- signif(cf[j, "Estimate"], digits)
      row[[paste0("se_", cnm[j])]] <- signif(cf[j, "Std. Error"], digits)
    }
    row[["p_value"]] <- signif(cf[2, "Pr(>|z|)"], digits)
    row[["AIC"]] <- round(stats::AIC(m), 1)
    row[["warnings"]] <- paste(m$fit_warnings, collapse = "; ")
    row
  }))
  rownames(out) <- NULL
  out
}

################################################################################################################################
#' Temporal attribution of recurrent single and compound events in observations and a large ensemble, for several return periods, with all result tables
#'
#' @param obs Data.frame of observations with a 'year' column, the variables of interest and the covariate(s)
#' @param members (Optional) list of data.frames, one per ensemble member, with the same column names as 'obs'
#' @param varnm Vector of strings identifying the variables (column names of 'obs' and of each member)
#' @param dist Vector of strings (one per variable): distribution used to set each threshold ('gev', 'gumbel', 'norm' or 'norm_logt')
#' @param lower Vector of booleans (one per variable): is the event in the lower tail of the variable?
#' @param rp Return periods: the whole analysis is repeated for each element. A numeric vector uses the same return period for all variables (e.g. c(5, 10)); a list can also give one return period per variable, in the order of 'varnm' (e.g. list(5, c(10, 5)): TX90p 10 years and P-E 5 years). Results are named 'RP<rp>' or, for mixed return periods, 'RP<rp1>_<rp2>' (e.g. 'RP10_5')
#' @param n Integer: number of years in the window
#' @param k Vector of integers: numbers of exceedances to evaluate. Default is 1:(n - 1)
#' @param ev_year Integer: year whose covariate value defines the factual climate (for the observations and, separately, for each member)
#' @param delta_cf Scalar: change added to the factual covariate to define the counterfactual climate (e.g. -1.2)
#' @param covnm String identifying the covariate. Default is 'gmst'
#' @param ci Scalar from 0 to 1: width of the bootstrap intervals and of the intervals across members. Default is 0.9 (5th-95th percentiles)
#' @param boot_type String: bootstrap for the observations, 'parametric' (default) or 'nonparametric' (see 'temporal_boot_ci')
#' @param nsamp Integer: number of bootstrap samples. Default is 1000
#' @param seed Integer: seed for the bootstrap, so that results are reproducible. Default is 1234
#' @param k1_bernoulli,labels As in 'temporal_attribution_table'
#' @param ens_list (Optional) named list of precomputed outputs of 'temporal_ensemble', named as the results ('RP<rp>' or 'RP<rp1>_<rp2>', e.g. read from disk); return periods missing from the list are computed
#' @param compound Boolean: also analyse the compound event? Default is T
#'
#' @return Object of class 'temporal_tables': a list with one element per return period (named 'RP<rp>', or 'RP<rp1>_<rp2>' for mixed return periods), each a list of
#'   'thresholds' (thresholds and number of exceedances in the observations),
#'   'obs' (table of observations, from 'temporal_attribution_table'), 'obs_logistic' (logistic fits to the observations),
#'   'pooled' and 'single' (tables of the ensemble: pooled fit and single members, median and spread across members),
#'   'pooled_logistic' (pooled logistic fits), and the raw results 'res_obs' and 'ens'.
#'   Attribute 'settings' holds the arguments used.
#'
#' @details In the pooled table, counterfactual probabilities below 1 / (number of member-years) are flagged, since they are smaller than the data can resolve.
#'
#' @examples
#' \dontrun{
#' tabs <- temporal_attribution_tables(obs, members, varnm = c("tx90p", "pe"), dist = c("gev", "norm"),
#'                                     lower = c(F, T), rp = c(5, 10), n = 5, k = 1:4, ev_year = 2018, delta_cf = -1.2)
#' tabs
#' write_temporal_tables(tabs, "tables")
#' }
#'
#' @export
#'
temporal_attribution_tables <- function(obs, members = NULL, varnm, dist, lower = F, rp, n, k = 1:(n - 1),
                                        ev_year, delta_cf, covnm = "gmst", ci = 0.9,
                                        boot_type = c("parametric", "nonparametric"), nsamp = 1000, seed = 1234,
                                        k1_bernoulli = T, labels = NULL, ens_list = NULL, compound = T) {

  boot_type <- match.arg(boot_type)
  obs <- obs[order(obs$year), , drop = F]
  cov_f <- obs[obs$year == ev_year, covnm, drop = F]
  if(nrow(cov_f) != 1) stop("'ev_year' must appear exactly once in 'obs'")
  cov_cf <- cov_f + delta_cf

  rp_list <- if(is.list(rp)) rp else as.list(rp)
  for (r in rp_list) if(!length(r) %in% c(1, length(varnm))) stop("Each element of 'rp' must have length 1 or length(varnm)")
  rp_names <- rp_name(rp_list)

  results <- lapply(seq_along(rp_list), function(i) {
    r <- rp_list[[i]]
    message("Return period ", paste(r, collapse = "/"), " years: observations (", boot_type, " bootstrap, ", nsamp, " samples)")
    res_obs <- temporal_boot_ci(obs, varnm = varnm, dist = dist, rp = r, lower = lower, covnm = covnm,
                                cov_f = cov_f, cov_cf = cov_cf, n = n, k = k, compound = compound,
                                seed = seed, nsamp = nsamp, ci = ci, boot_type = boot_type)
    exc <- exceedances(obs, varnm = varnm, dist = dist, rp = r, lower = lower, compound = compound)
    out <- list(thresholds = attr(exc, "thresholds"),
                obs = temporal_attribution_table(res_obs, k = k, k1_bernoulli = k1_bernoulli, labels = labels),
                obs_logistic = logistic_coef_table(attr(res_obs, "logistic_models"), labels = labels),
                res_obs = res_obs)

    if(!is.null(members)) {
      ens <- ens_list[[rp_names[i]]]
      if(is.null(ens)) {
        message("Return period ", paste(r, collapse = "/"), " years: ensemble of ", length(members), " members")
        ens <- temporal_ensemble(members, varnm = varnm, dist = dist, rp = r, lower = lower, covnm = covnm,
                                 ev_year = ev_year, delta_cf = delta_cf, n = n, k = k, compound = compound, ci = ci)
      }
      n_member_years <- nrow(ens$pooled_models[[1]]$data)
      out$pooled <- temporal_attribution_table(temporal_ensemble_summary(ens, "pooled", ci), k = k,
                                               k1_bernoulli = k1_bernoulli, labels = labels, pcf_floor = 1 / n_member_years)
      out$single <- temporal_attribution_table(temporal_ensemble_summary(ens, "single", ci), k = k,
                                               k1_bernoulli = k1_bernoulli, labels = labels)
      out$pooled_logistic <- logistic_coef_table(ens$pooled_models, labels = labels)
      out$ens <- ens
    }
    out
  })
  names(results) <- rp_names

  attr(results, "settings") <- list(varnm = varnm, dist = dist, lower = lower, rp = rp_list, n = n, k = k, ev_year = ev_year,
                                    delta_cf = delta_cf, covnm = covnm, ci = ci, boot_type = boot_type, nsamp = nsamp,
                                    seed = seed, k1_bernoulli = k1_bernoulli, labels = labels,
                                    cov_f = cov_f[[covnm]], n_members = length(members))
  class(results) <- c("temporal_tables", "list")
  results
}

################################################################################################################################
#' Print the formatted tables of a 'temporal_tables' object
#'
#' @param x Output of 'temporal_attribution_tables'
#' @param ... Not used
#'
#' @export
#'
print.temporal_tables <- function(x, ...) {
  s <- attr(x, "settings")
  cat("Temporal attribution: at least k exceedances in", s$n, "years; factual climate:", s$covnm, "in", s$ev_year,
      paste0("(", round(s$cov_f, 2), "); counterfactual: ", s$delta_cf, "\n"))
  cat("Intervals: ", round(100 * (1 - s$ci) / 2, 1), "th-", round(100 * (1 + s$ci) / 2, 1), "th percentiles (observations: ", s$boot_type,
      " bootstrap, ", s$nsamp, " samples", if(s$n_members > 0) paste0("; ensemble: spread across ", s$n_members, " members"), ")\n", sep = "")
  for (r in names(x)) {
    cat("\n====", r, "====\n")
    cat("\nObservations\n"); print(format_attribution_table(x[[r]]$obs), row.names = F)
    if(!is.null(x[[r]]$pooled)) {
      cat("\nEnsemble, pooled fit (median across members)\n"); print(format_attribution_table(x[[r]]$pooled), row.names = F)
    }
  }
  invisible(x)
}

################################################################################################################################
#' Write every table of a 'temporal_tables' object to disk
#'
#' @param tabs Output of 'temporal_attribution_tables'
#' @param dir String: output directory (created if needed)
#' @param formats Vector of strings: any of 'csv' (numeric tables at full precision, and formatted tables) and 'tex' (formatted LaTeX tables). Default is both
#' @param style Style of the formatted tables, as in 'format_attribution_table'. Default is 'bracket'
#' @param prefix String added at the start of every file name. Default is ''
#' @param suffix String added at the end of every file name, before the extension (e.g. '_Mi4Me8'). Default is ''
#'
#' @return Invisibly, the paths of the files written. For each return period: 'Obs_RP<rp>', 'Pooled_RP<rp>' and 'Single_RP<rp>' (as '_raw.csv', '.csv' and '.tex'), 'Thresholds_RP<rp>.csv', 'Logistic_obs_RP<rp>.csv' and 'Logistic_pooled_RP<rp>.csv'
#'
#' @export
#'
write_temporal_tables <- function(tabs, dir, formats = c("csv", "tex"), style = "bracket", prefix = "", suffix = "") {
  dir.create(dir, showWarnings = F, recursive = T)
  s <- attr(tabs, "settings")
  ci_txt <- paste0(round(100 * (1 - s$ci) / 2, 1), "th--", round(100 * (1 + s$ci) / 2, 1), "th percentiles")
  files <- character(0)
  # file name: prefix + name + suffix before the extension (e.g. suffix = "_Mi4Me8": Obs_RP5_Mi4Me8.csv)
  f <- function(...) {
    nm <- sub("(\\.[A-Za-z0-9]+)$", paste0(suffix, "\\1"), paste0(prefix, ...))
    p <- file.path(dir, nm); files <<- c(files, p); p
  }
  wcsv <- function(df, ...) utils::write.csv(df, f(...), row.names = F, fileEncoding = "UTF-8")

  captions <- list(
    obs = paste0("Observations: probability of at least $k$ exceedances in ", s$n, " years in the factual ($p_f$) and counterfactual ($p_{cf}$) climates, and probability ratio (PR); ",
                 "best estimate with ", ci_txt, " of a ", s$boot_type, " bootstrap (", s$nsamp, " samples). $k = 1$: single-year (Bernoulli) probabilities."),
    pooled = paste0("Ensemble, pooled logistic fit: median across members with ", ci_txt, ". $\\dagger$: $p_{cf}$ below 1/(number of member-years)."),
    single = paste0("Ensemble, single-member logistic fits: median across members with ", ci_txt, "."))

  rp_list <- if(is.list(s$rp)) s$rp else as.list(s$rp)
  names(rp_list) <- rp_name(rp_list)
  for (r in names(tabs)) {
    x <- tabs[[r]]
    rp_txt <- rp_caption(rp_list[[r]], s$varnm, s$labels)
    if("csv" %in% formats) {
      wcsv(x$thresholds, "Thresholds_", r, ".csv")
      wcsv(x$obs_logistic, "Logistic_obs_", r, ".csv")
      if(!is.null(x$pooled_logistic)) wcsv(x$pooled_logistic, "Logistic_pooled_", r, ".csv")
    }
    for (tb in intersect(c("obs", "pooled", "single"), names(x))) {
      nm <- paste0(c(obs = "Obs", pooled = "Pooled", single = "Single")[[tb]], "_", r)
      fmt <- format_attribution_table(x[[tb]], style = style)
      if("csv" %in% formats) {
        wcsv(x[[tb]], nm, "_raw.csv")
        wcsv(fmt, nm, ".csv")
      }
      if("tex" %in% formats) {
        write_latex_table(fmt, f(nm, ".tex"), caption = paste0(rp_txt, ". ", captions[[tb]]),
                          label = paste0("tab:", tolower(nm)), group_col = "k")
      }
    }
  }
  message("Tables written to ", normalizePath(dir))
  invisible(files)
}

################################################################################################################################
#' Write a data.frame as a LaTeX table (booktabs)
#'
#' @param df Data.frame of values (character or numeric)
#' @param file String: output file; if NULL the LaTeX code is only returned
#' @param caption,label (Optional) strings: table caption and label
#' @param align (Optional) string of column alignments, e.g. 'llccc'. Default is left for the first two columns and centred otherwise
#' @param group_col (Optional) string: column whose repeated values are shown only once, with a rule between groups (e.g. 'k')
#'
#' @return Invisibly, the LaTeX code. Requires \\usepackage{booktabs} in the document
#'
#' @details Numbers in scientific notation (e.g. '2.90e-03') are written as $2.90 \\times 10^{-3}$; '≥', '†', en dashes and 'Inf' are converted to their LaTeX equivalents and special characters are escaped.
#'
#' @export
#'
write_latex_table <- function(df, file = NULL, caption = NULL, label = NULL, align = NULL, group_col = NULL) {
  tex <- function(x) {
    x <- as.character(x)
    x[is.na(x)] <- "--"
    x <- gsub("([&%#_])", "\\\\\\1", x, perl = T)
    x <- gsub("([0-9.]+)e([+-])0*([0-9]+)", "$\\1 \\\\times 10^{\\2\\3}$", x, perl = T)
    x <- gsub("{+", "{", x, fixed = T)
    x <- gsub("-Inf\\b", "$-\\\\infty$", x, perl = T)
    x <- gsub("\\bInf\\b", "$\\\\infty$", x, perl = T)
    x <- gsub("\u2265", "$\\\\geq$", x, fixed = F)
    x <- gsub("\u2020", "$^\\\\dagger$", x)
    x <- gsub("\u2013", "--", x)
    # column headers of the formatted tables (underscores already escaped above)
    x <- gsub("^p\\\\_cf$", "$p_{cf}$", x, perl = T)
    x <- gsub("^p\\\\_f$", "$p_f$", x, perl = T)
    x <- gsub("^PR\\\\_p([0-9.]+)$", "PR \\1\\\\%", x, perl = T)
    x
  }
  if(is.null(align)) align <- paste0(strrep("l", min(2, ncol(df))), strrep("c", max(0, ncol(df) - 2)))

  body <- df
  if(!is.null(group_col)) {
    g <- as.character(body[[group_col]])
    body[[group_col]][c(F, g[-1] == g[-length(g)])] <- ""
  }
  body[] <- lapply(body, tex)
  lines <- apply(body, 1, function(r) paste0(paste(r, collapse = " & "), " \\\\"))
  if(!is.null(group_col)) {
    new_group <- which(c(F, g[-1] != g[-length(g)]))
    for (i in rev(new_group)) lines <- append(lines, "\\midrule", after = i - 1)
  }

  out <- c("\\begin{table}[ht]", "\\centering",
           if(!is.null(caption)) paste0("\\caption{", caption, "}"),
           if(!is.null(label)) paste0("\\label{", label, "}"),
           paste0("\\begin{tabular}{", align, "}"), "\\toprule",
           paste0(paste(tex(colnames(df)), collapse = " & "), " \\\\"), "\\midrule",
           lines, "\\bottomrule", "\\end{tabular}", "\\end{table}")
  if(!is.null(file)) writeLines(out, file, useBytes = T)
  invisible(out)
}

################################################################################################################################
#' Names of the results for a list of return periods: 'RP5' for one return period, 'RP10_5' for one per variable
#'
#' @param rp_list List of return periods (each of length 1 or one per variable)
#' @return Vector of strings
#' @keywords internal
#'
rp_name <- function(rp_list) {
  sapply(rp_list, function(r) if(length(unique(r)) == 1) paste0("RP", r[1]) else paste0("RP", paste(r, collapse = "_")))
}

################################################################################################################################
#' Caption text for a return period: '5-year return period' or 'Return periods: TX90p 10 years, P-E 5 years'
#'
#' @param r Return period(s) (length 1 or one per variable)
#' @param varnm Vector of variable names
#' @param labels Optional named vector of labels for the variables
#' @return String
#' @keywords internal
#'
rp_caption <- function(r, varnm, labels = NULL) {
  if(length(unique(r)) == 1) return(paste0(r[1], "-year return period"))
  lab <- if(!is.null(labels)) ifelse(varnm %in% names(labels), labels[varnm], varnm) else varnm
  paste0("Return periods: ", paste0(lab, " ", r, " years", collapse = ", "))
}
