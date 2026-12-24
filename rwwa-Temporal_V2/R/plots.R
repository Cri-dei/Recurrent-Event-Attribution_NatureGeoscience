# PLOTS
#
# Author: Cristina Deidda (Vrije Universiteit Brussel)

################################################################################################################################
#' Plot the logistic fits of all events for an ensemble (ggplot version), with single members, their median, the pooled fit and observations
#'
#' @param ens Output of 'temporal_ensemble'
#' @param obs_mdls (Optional) named list of logistic models fitted to observations ('fit_logistic'); names can be event names (e.g. 'tx', 'PE', 'compound', 'tx90p', 'pe') or labels ('TX', 'PE', 'BIV')
#' @param show_members,show_median,show_pooled Booleans: draw each member's curve, the median of the members' curves, and the pooled fit? Default is T
#' @param show_points Boolean: add the jittered 0/1 outcomes of all member-years (sets the y axis to 0-1)? Default is F
#' @param remove_problematic Boolean: leave out member fits that raised glm warnings (e.g. quasi-separation) or did not converge? Default is T
#' @param ref_line_mode String: 'summary' (median factual and counterfactual covariate across members, with shaded member range) or 'none'
#' @param free_y Boolean: give each event panel its own y range? Default is T
#' @param ylim (Optional) common y-axis limits
#' @param title String: plot title
#' @param ngrid Integer: number of covariate values at which the curves are drawn. Default is 200
#'
#' @return List with 'plot' (ggplot object, one panel per event: PE, TX, BIV), the curves used ('member_curves', 'median_curves', 'pooled_curves', 'obs_curves') and 'slopes' (logistic slopes of the pooled, member and observed fits)
#'
#' @details Requires the ggplot2 package. Events are labelled PE, TX and BIV (compound) and coloured orange, green and blue.
#'
#' @examples
#' \dontrun{
#' fits <- plot_logistic_fits(ens, obs_mdls = list(PE = mdl_pe, TX = mdl_tx, BIV = mdl_comp))
#' fits$plot
#' fits$slopes
#' }
#'
#' @export
#'
plot_logistic_fits <- function(
    ens,
    obs_mdls = NULL,
    show_members = TRUE,
    show_median = TRUE,
    show_pooled = TRUE,
    show_points = FALSE,
    remove_problematic = TRUE,
    ref_line_mode = c("summary", "none"),
    free_y = TRUE,
    ylim = NULL,
    title = "Logistic fits: single members, pooled and observations",
    ngrid = 200
) {

  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("plot_logistic_fits() needs the ggplot2 package")
  ref_line_mode <- match.arg(ref_line_mode)

  if (is.null(ens$member_models)) stop("'ens' must be the output of temporal_ensemble()")

  type_cols <- c(PE = "#E69F00", TX = "#009E73", BIV = "#0072B2")
  covnm <- ens$covnm[1]

  # event names -> PE / TX / BIV
  to_type <- function(ev) {
    ifelse(grepl("^tx", ev, ignore.case = TRUE), "TX",
    ifelse(grepl("^pe", ev, ignore.case = TRUE), "PE",
    ifelse(tolower(ev) %in% c("compound", "biv"), "BIV", NA)))
  }

  events <- names(ens$member_models[[1]])
  types  <- to_type(events)
  events <- events[!is.na(types)]
  types  <- types[!is.na(types)]

  # ---------------------------------------------------------------------------
  # 1. Common GMST grid
  # ---------------------------------------------------------------------------
  all_cov <- unlist(lapply(ens$member_models, function(mm) mm[[1]]$data[[covnm]]))
  if (!is.null(obs_mdls)) all_cov <- c(all_cov, unlist(lapply(obs_mdls, function(m) m$data[[covnm]])))
  grid <- seq(min(all_cov, na.rm = TRUE), max(all_cov, na.rm = TRUE), length.out = ngrid)
  newd <- stats::setNames(data.frame(grid), covnm)
  pred <- function(m) unname(stats::predict(m, newdata = newd, type = "response"))

  # ---------------------------------------------------------------------------
  # 2. Member curves (with flag for fits that raised glm warnings, e.g. separation)
  # ---------------------------------------------------------------------------
  member_curves <- do.call(rbind, lapply(seq_along(events), function(j) {
    do.call(rbind, lapply(names(ens$member_models), function(mn) {
      m <- ens$member_models[[mn]][[events[j]]]
      data.frame(member = mn, type = types[j], gmst = grid, p = pred(m),
                 problematic = length(m$fit_warnings) > 0 || !m$converged,
                 stringsAsFactors = FALSE)
    }))
  }))

  n_prob <- tapply(member_curves$problematic[member_curves$gmst == grid[1]],
                   member_curves$type[member_curves$gmst == grid[1]], sum)
  message("Member fits with glm warnings (e.g. quasi-separation): ",
          paste(names(n_prob), n_prob, sep = " = ", collapse = ", "),
          " out of ", length(ens$member_models), " members",
          if (remove_problematic) " (removed from the plot and the median)" else "")

  if (remove_problematic) member_curves <- member_curves[!member_curves$problematic, ]

  # ---------------------------------------------------------------------------
  # 3. Median of the members, pooled fit, observations
  # ---------------------------------------------------------------------------
  median_curves <- stats::aggregate(p ~ type + gmst, data = member_curves, FUN = stats::median)

  pooled_curves <- NULL
  if (show_pooled && !is.null(ens$pooled_models)) {
    pooled_curves <- do.call(rbind, lapply(seq_along(events), function(j) {
      data.frame(type = types[j], gmst = grid, p = pred(ens$pooled_models[[events[j]]]))
    }))
  }

  obs_curves <- NULL
  obs_events <- NULL
  if (!is.null(obs_mdls)) {
    obs_types <- to_type(names(obs_mdls))
    obs_curves <- do.call(rbind, lapply(seq_along(obs_mdls), function(j) {
      data.frame(type = obs_types[j], gmst = grid, p = pred(obs_mdls[[j]]))
    }))
    obs_events <- do.call(rbind, lapply(seq_along(obs_mdls), function(j) {
      m <- obs_mdls[[j]]
      x <- m$data[[covnm]][m$data[[m$excnm]] == 1]
      if (length(x) == 0) return(NULL)
      data.frame(type = obs_types[j], gmst = x)
    }))
  }

  # binary outcomes of all members (optional, as in plot_pooled_logistic_fit)
  points_long <- NULL
  if (show_points) {
    points_long <- do.call(rbind, lapply(seq_along(events), function(j) {
      do.call(rbind, lapply(ens$member_models, function(mm) {
        m <- mm[[events[j]]]
        data.frame(type = types[j], gmst = m$data[[covnm]], outcome = m$data[[m$excnm]])
      }))
    }))
  }

  # ---------------------------------------------------------------------------
  # 4. Reference GMST: median present / past across members, and their range
  # ---------------------------------------------------------------------------
  present <- sapply(ens$covs, function(cv) cv$cov_f[1, covnm])
  past    <- sapply(ens$covs, function(cv) cv$cov_cf[1, covnm])

  # ---------------------------------------------------------------------------
  # 5. Slopes (change in log-odds per 1 degC)
  # ---------------------------------------------------------------------------
  slopes <- do.call(rbind, lapply(seq_along(events), function(j) {
    member_b <- sapply(ens$member_models, function(mm) stats::coef(mm[[events[j]]])[covnm])
    pm <- if (!is.null(ens$pooled_models)) ens$pooled_models[[events[j]]] else NULL
    om <- if (!is.null(obs_mdls)) obs_mdls[to_type(names(obs_mdls)) == types[j]] else list()
    data.frame(
      type = types[j],
      slope_pooled    = if (!is.null(pm)) unname(stats::coef(pm)[covnm]) else NA,
      se_pooled       = if (!is.null(pm)) summary(pm)$coefficients[covnm, "Std. Error"] else NA,
      slope_members_median = stats::median(member_b, na.rm = TRUE),
      slope_members_q25    = unname(stats::quantile(member_b, 0.25, na.rm = TRUE)),
      slope_members_q75    = unname(stats::quantile(member_b, 0.75, na.rm = TRUE)),
      slope_obs = if (length(om) > 0) unname(stats::coef(om[[1]])[covnm]) else NA,
      se_obs    = if (length(om) > 0) summary(om[[1]])$coefficients[covnm, "Std. Error"] else NA
    )
  }))
  rownames(slopes) <- NULL

  # ---------------------------------------------------------------------------
  # 6. Plot
  # ---------------------------------------------------------------------------
  fix_type <- function(df) { if (!is.null(df)) df$type <- factor(df$type, levels = c("PE", "TX", "BIV")); df }
  member_curves <- fix_type(member_curves); median_curves <- fix_type(median_curves)
  pooled_curves <- fix_type(pooled_curves); obs_curves <- fix_type(obs_curves)
  obs_events <- fix_type(obs_events); points_long <- fix_type(points_long)

  curve_types <- c("Single members", "Median of members", "Pooled fit", "Observations")
  lt_values <- c("Single members" = "solid", "Median of members" = "solid",
                 "Pooled fit" = "dashed", "Observations" = "dotdash")
  lw_values <- c("Single members" = 0.4, "Median of members" = 1.3, "Pooled fit" = 1.1, "Observations" = 1)

  p <- ggplot2::ggplot()

  if (ref_line_mode == "summary") {
    p <- p +
      ggplot2::annotate("rect", xmin = min(past), xmax = max(past), ymin = -Inf, ymax = Inf, fill = "grey50", alpha = 0.08) +
      ggplot2::annotate("rect", xmin = min(present), xmax = max(present), ymin = -Inf, ymax = Inf, fill = "grey50", alpha = 0.08) +
      ggplot2::geom_vline(xintercept = stats::median(past), linetype = "dotted", colour = "black", alpha = 0.7) +
      ggplot2::geom_vline(xintercept = stats::median(present), linetype = "dashed", colour = "black", alpha = 0.7)
  }

  if (!is.null(points_long)) {
    p <- p + ggplot2::geom_jitter(data = points_long, ggplot2::aes(x = gmst, y = outcome, colour = type),
                         height = 0.03, width = 0, alpha = 0.05, size = 0.8)
  }

  if (show_members) {
    p <- p + ggplot2::geom_line(data = member_curves,
                       ggplot2::aes(x = gmst, y = p, group = member, colour = type, linetype = "Single members"),
                       alpha = 0.25, linewidth = lw_values[["Single members"]])
  }
  if (show_median) {
    p <- p + ggplot2::geom_line(data = median_curves,
                       ggplot2::aes(x = gmst, y = p, colour = type, linetype = "Median of members"),
                       linewidth = lw_values[["Median of members"]])
  }
  if (!is.null(pooled_curves)) {
    p <- p + ggplot2::geom_line(data = pooled_curves,
                       ggplot2::aes(x = gmst, y = p, colour = type, linetype = "Pooled fit"),
                       linewidth = lw_values[["Pooled fit"]])
  }
  if (!is.null(obs_curves)) {
    p <- p + ggplot2::geom_line(data = obs_curves,
                       ggplot2::aes(x = gmst, y = p, linetype = "Observations"),
                       colour = "black", linewidth = lw_values[["Observations"]])
    if (!is.null(obs_events)) {
      p <- p + ggplot2::geom_rug(data = obs_events, ggplot2::aes(x = gmst), sides = "t",
                        colour = "black", linewidth = 0.6, length = grid::unit(0.04, "npc"))
    }
  }

  shown <- c(if (show_members) "Single members", if (show_median) "Median of members",
             if (!is.null(pooled_curves)) "Pooled fit", if (!is.null(obs_curves)) "Observations")

  p <- p +
    ggplot2::facet_wrap(~ type, nrow = 1, scales = if (free_y && is.null(ylim) && !show_points) "free_y" else "fixed") +
    ggplot2::scale_colour_manual(values = type_cols, guide = "none") +
    ggplot2::scale_linetype_manual(values = lt_values[shown], breaks = shown, name = NULL) +
    ggplot2::guides(linetype = ggplot2::guide_legend(override.aes = list(colour = "grey30", linewidth = unname(lw_values[shown]),
                                                       alpha = 1))) +
    ggplot2::labs(
      x = "GMST anomaly (\u00b0C)", y = "P(exceedance)", title = title,
      subtitle = if (ref_line_mode == "summary")
        "dashed = median present GMST, dotted = median past GMST, shading = member range; ticks = observed exceedance years"
        else NULL
    ) +
    ggplot2::theme_classic(base_size = 11) +
    ggplot2::theme(strip.text = ggplot2::element_text(face = "bold", size = 11),
          legend.position = "bottom",
          panel.spacing = grid::unit(1.2, "lines"))

  if (!is.null(ylim)) {
    p <- p + ggplot2::coord_cartesian(ylim = ylim)
  } else if (show_points) {
    p <- p + ggplot2::coord_cartesian(ylim = c(0, 1.05))
  } else {
    p <- p + ggplot2::expand_limits(y = 0)
  }

  list(plot = p, member_curves = member_curves, median_curves = median_curves,
       pooled_curves = pooled_curves, obs_curves = obs_curves, slopes = slopes)
}
