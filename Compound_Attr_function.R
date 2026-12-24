### Functions for temporal compound attribution ###
######## Creator: Cristina Deidda #################
############### Update: 18/08/2026 #################
####### Revision: consistent GMST smoothing for obs & models ####
####################################################


library(extRemes)
library(fitdistrplus)
library(dplyr)
library(tidyr)


compute_exceedances <- function(tx, pe, gmst, years, return_period) {


  # 1. Fit distributions (only on subset)
  gev_fit <- fevd(tx, type = "GEV")
  params <- gev_fit$results$par

  mdl_norm <- fitdist(pe, "norm", method = "mle")

  # 2. Thresholds
  prob_exceed <- 1 - 1 / return_period
  prob_lower_tail <- 1 / return_period

  gev_quantile <- qevd(prob_exceed,
                       loc = params["location"],
                       scale = params["scale"],
                       shape = params["shape"],
                       type = "GEV")

  norm_quantile <- qnorm(prob_lower_tail,
                         mean = mdl_norm$estimate["mean"],
                         sd = mdl_norm$estimate["sd"])

  # 3. Binary exceedances
  tx_exc_bin <- ifelse(tx > gev_quantile, 1, 0)
  pe_exc_bin <- ifelse(pe < norm_quantile, 1, 0)
  biv_exc_bin <- ifelse(tx_exc_bin == 1 & pe_exc_bin == 1, 1, 0)


  # 4. Counts
  data.frame(
    years=years,
    gmst=gmst,
    tx_bin= tx_exc_bin,
    pe_bin= pe_exc_bin,
    biv_bin= biv_exc_bin
  )
}



# Single model simulations

calc_PR_ratio <- function(k,n,data_bin_sel, y_selected){

  # ------------------------------------------
  # 2. Fit models
  # ------------------------------------------
  model_PE  <- glm(pe_bin  ~ gmst, data = data_bin_sel, family = binomial)
  model_TX  <- glm(tx_bin  ~ gmst, data = data_bin_sel, family = binomial)
  model_BIV <- glm(biv_bin ~ gmst, data = data_bin_sel, family = binomial)

  # ------------------------------------------
  # 3. Predictions
  # ------------------------------------------
  get_p <- function(model, gmst_val) {
    predict(model, newdata = data.frame(gmst = gmst_val), type = "response")
  }

  yy=which(data_bin_sel$years==y_selected)

  gmst_present=data_bin_sel$gmst[yy]
  gmst_past=gmst_present - 1.2


  # Bernoulli probabilities
  p_PE_pres  <- get_p(model_PE,  gmst_present)
  p_PE_past  <- get_p(model_PE,  gmst_past)

  p_TX_pres  <- get_p(model_TX,  gmst_present)
  p_TX_past  <- get_p(model_TX,  gmst_past)

  p_BIV_pres <- get_p(model_BIV, gmst_present)
  p_BIV_past <- get_p(model_BIV, gmst_past)

  # ------------------------------------------
  # 4. Binomial probabilities
  # ------------------------------------------
  pbin_calc <- function(p) {
    list(
      exact = dbinom(k, size = n, prob = p),
      more  = pbinom(k - 1, size = n, prob = p, lower.tail = FALSE)
    )
  }

  PE_pres_bin  <- pbin_calc(p_PE_pres)
  PE_past_bin  <- pbin_calc(p_PE_past)

  TX_pres_bin  <- pbin_calc(p_TX_pres)
  TX_past_bin  <- pbin_calc(p_TX_past)

  BIV_pres_bin <- pbin_calc(p_BIV_pres)
  BIV_past_bin <- pbin_calc(p_BIV_past)

  # ------------------------------------------
  # 5. Collect results
  # ------------------------------------------
  PB_concatenate= data.frame(

    #Bernoulli PE
    p_bern_PE_pres=p_PE_pres,
    p_bern_PE_past=p_PE_past,

    #Bernoulli TX90
    p_bern_TX_pres=p_TX_pres,
    p_bern_TX_past=p_TX_past,

    #Bernoulli TX90
    p_bern_BIV_pres=p_BIV_pres,
    p_bern_BIV_past=p_BIV_past,

    # Bernoulli
    PR_PE  = p_PE_pres  / p_PE_past,
    # Binomial exact
    PR_bin_PE  = PE_pres_bin$exact  / PE_past_bin$exact,
    # Binomial more than k
    PR_bin_more_PE  = PE_pres_bin$more  / PE_past_bin$more,

    # Bernoulli
    PR_TX  = p_TX_pres  / p_TX_past,
    # Binomial exact
    PR_bin_TX  = TX_pres_bin$exact  / TX_past_bin$exact,
    # Binomial more than k
    PR_bin_more_TX  = TX_pres_bin$more  / TX_past_bin$more,


    PR_BIV = p_BIV_pres / p_BIV_past,
    PR_bin_BIV = BIV_pres_bin$exact / BIV_past_bin$exact,
    PR_bin_more_BIV = BIV_pres_bin$more / BIV_past_bin$more,


    n = n,
    k = k
  )

  return(PB_concatenate)

}

## SUmmary function


summarise_allsim <- function(data, CI = c(0.05, 0.95)) {

  data %>%
    group_by(k) %>%
    summarise(
      across(
        where(is.numeric) & !any_of(c("k", "n")),
        list(
          Median = ~ median(.x, na.rm = TRUE),
          CI_low = ~ quantile(.x, CI[1], na.rm = TRUE),
          CI_high = ~ quantile(.x, CI[2], na.rm = TRUE)
        ),
        .names = "{.col}_{.fn}"
      ),
      n = first(n),
      .groups = "drop"
    ) %>%
    pivot_longer(
      cols = -c(k, n),
      names_to = c("Variable", "Statistic"),
      names_pattern = "^(.*)_(Median|CI_low|CI_high)$"
    ) %>%
    pivot_wider(
      names_from = Variable,
      values_from = value
    ) %>%
    mutate(
      Statistic = factor(
        Statistic,
        levels = c("Median", "CI_low", "CI_high"),
        labels = c(
          "Median",
          paste0("CI_", CI[1] * 100),
          paste0("CI_", CI[2] * 100)
        )
      )
    ) %>%
    arrange(k, Statistic)
}


############################### Smoothing GMST (generic) ####################################
#
# NOTE ON THIS REVISION
# ----------------------
# The original script smoothed the MODEL GMST (a 4-year window: 2 years
# lag + current year + 1 year lead) before it was used as the predictor in
# calc_PR_ratio(), but the OBSERVATIONAL gmst (df_m_obs$gmst, built
# straight from gmst.csv) was left unsmoothed/raw.
#
# calc_PR_ratio() reads a single value of `gmst` at y_selected (2018) to
# stand in for "present-day forced warming level", then subtracts 1.2C to
# get the "past" (counterfactual) level. If that predictor is a smoothed,
# low-variability forced-trend estimate for the models but a raw,
# noisy single-year value for observations, the obs "present" GMST can sit
# above or below where the smooth trend actually is in 2018 (e.g. if 2018
# was an anomalously warm/cool year in the raw obs series). That shifts
# the predicted exceedance probability p, and hence the derived PR /
# binomial-more-than-k probabilities, in a way that has nothing to do with
# a genuine model-obs discrepancy -- it's an apples-to-oranges comparison
# of the predictor itself. This is a very plausible reason why the obs
# point can look reasonable at one return period (where the resulting
# probabilities happen to still land inside the model spread) and land
# outside the model CI at a different return period (where the same
# predictor shift pushes the exceedance probability further from the
# model ensemble's smooth-trend estimate).
#
# Fix: use the exact same "lag2, lag1, current, lead1" 4-year smoother for
# BOTH the model GMST and the observational GMST, so `gmst_present` /
# `gmst_past` represent the same kind of quantity (a smoothed estimate of
# the forced trend) in both branches of the analysis.
#
# `smooth_series()` below is the generic engine (works on any data frame
# with a `year` column and one or more numeric series). `smooth_gmst()` is
# kept as a thin wrapper around it so the model-ensemble code above does
# not need to change.

smooth_series <- function(df, value_cols, year_col = "year") {

  df <- df[order(df[[year_col]]), ]

  first_year <- min(df[[year_col]], na.rm = TRUE)
  last_year  <- max(df[[year_col]], na.rm = TRUE)

  # Add one extra year so lead(x, 1) is defined for the final real year
  # (mirrors the original smooth_gmst behaviour)
  df_smooth <- df[, c(year_col, value_cols), drop = FALSE] %>%
    tidyr::complete(!!rlang::sym(year_col) := seq(first_year, last_year + 1)) %>%
    dplyr::arrange(.data[[year_col]])

  for (col in value_cols) {

    x <- df_smooth[[col]]

    df_smooth[[col]] <- rowMeans(
      cbind(
        dplyr::lag(x, 2),
        dplyr::lag(x, 1),
        x,
        dplyr::lead(x, 1)
      ),
      na.rm = TRUE
    )

    # Remove the first two years, which don't have a full window
    df_smooth[[col]][df_smooth[[year_col]] < first_year + 2] <- NA
  }

  # Remove the artificial extra year added above
  df_smooth <- df_smooth[df_smooth[[year_col]] <= last_year, ]

  return(df_smooth)
}


smooth_gmst <- function(gmst_model_all) {


  gmst_model_tmp <- gmst_model_all %>%
    mutate(
      date = as.Date(date),
      year = as.integer(format(date, "%Y"))
    ) %>%
    arrange(year)

  # Ensemble member columns
  gmst_columns <- grep(
    "^TREFHT_anom_",
    names(gmst_model_tmp),
    value = TRUE
  )

  gmst_model_smooth <- smooth_series(gmst_model_tmp, gmst_columns, year_col = "year")

  gmst_model_smooth <- gmst_model_smooth %>%
    dplyr::mutate(
      date = as.Date(paste0(year, "-12-31"))
    ) %>%
    dplyr::select(
      date,
      dplyr::everything(),
      -year
    )

  return(gmst_model_smooth)
}


############################### Ensemble-member alignment check ####################################
#
# compute_exceedances() is called once per ensemble member by pulling
# tx_cols[i], pe_cols[i], gmst_cols[i] with the SAME index i. That is only
# correct if the three column vectors line up member-for-member (same
# count, same order -- e.g. i-th entry of each is really the same
# CESM2-LENS2 realisation). If the cmip6/smbb experiments ever have a
# different number of saved members for one variable than another, this
# silently pairs the wrong realisations together. This helper makes that
# assumption explicit and fails loudly instead of silently.

check_member_alignment <- function(tx_cols, pe_cols, gmst_cols) {

  strip_prefix <- function(x) sub("^[A-Za-z0-9]+(_anom)?_", "", x)

  tx_id   <- strip_prefix(tx_cols)
  pe_id   <- strip_prefix(pe_cols)
  gmst_id <- strip_prefix(gmst_cols)

  if (length(tx_id) != length(pe_id) || length(tx_id) != length(gmst_id)) {
    stop(
      "Ensemble member count mismatch: tx=", length(tx_id),
      " pe=", length(pe_id), " gmst=", length(gmst_id),
      ". compute_exceedances() would pair up the wrong members -- fix the input data before proceeding."
    )
  }

  if (!identical(tx_id, pe_id) || !identical(tx_id, gmst_id)) {
    stop(
      "Ensemble member order/labels don't match across tx/pe/gmst. ",
      "Re-check column ordering before pairing members by index."
    )
  }

  invisible(TRUE)
}


###### Reading variables ############

read_nc_variables <- function(list_variables) {

  # Initialize empty list
  df_list <- list()

  for (variable in list_variables) {

    # Open file
    nc <- nc_open(paste0(variable, ".nc"))

    varname <- "__xarray_dataarray_variable__"

    # Extract data
    var <- ncvar_get(nc, varname)

    # Time handling
    time_raw   <- ncvar_get(nc, "time")
    time_units <- ncatt_get(nc, "time", "units")$value
    origin     <- sub("days since ", "", time_units)
    time       <- as.Date(time_raw, origin = origin)

    nc_close(nc)

    # Build dataframe
    df <- data.frame(date = time, var)

    # Optional: rename columns to avoid all being X1, X2, ...
    colnames(df)[-1] <- paste0(
      variable,
      "_m",
      seq_len(ncol(df) - 1)
    )

    # Store in list
    df_list[[variable]] <- df
  }

  return(df_list)
}

#########################################################################################

select_PR <- function(df) {
  
  df %>%
    transmute(
      k = k,
      
      PR_PE = ifelse(
        k == 1,
        PR_PE,
        PR_bin_more_PE
      ),
      
      PR_TX = ifelse(
        k == 1,
        PR_TX,
        PR_bin_more_TX
      ),
      
      PR_BIV = ifelse(
        k == 1,
        PR_BIV,
        PR_bin_more_BIV
      )
    )
}

##########################################################################################

prepare_PR_long <- function(df, dataset_name) {
  
  df %>%
    pivot_longer(
      cols = c(PR_PE, PR_TX, PR_BIV),
      names_to = "type",
      values_to = "value"
    ) %>%
    mutate(
      type = recode(
        type,
        PR_PE  = "PE",
        PR_TX  = "TX",
        PR_BIV = "BIV"
      ),
      
      type = factor(
        type,
        levels = c("PE", "TX", "BIV")
      ),
      
      dataset = dataset_name,
      
      k_label = if_else(
        k == 1,
        "k = 1",
        paste0("k \u2265 ", k)
      ),
      
      k_label = factor(
        k_label,
        levels = c(
          "k = 1",
          "k \u2265 2",
          "k \u2265 3",
          "k \u2265 4"
        )
      )
    )
}

###################### Function plot: boxplot and violin ###########################

plot_PR_multi <- function(
    df_violin,
    df_pool,
    df_obs,
    plot_type = c("violin", "boxplot"),
    ylim = c(0.5, 1e16)
) {
  
  library(ggplot2)
  
  # Select plot type
  plot_type <- match.arg(plot_type)
  
  
  # ==========================================================================
  # Base plot
  # ==========================================================================
  
  p <- ggplot(
    df_violin,
    aes(
      x = type,
      y = value,
      fill = type
    )
  )
  
  
  # ==========================================================================
  # Distribution of individual model simulations
  # ==========================================================================
  
  if (plot_type == "violin") {
    
    # Violin showing the full distribution
    p <- p +
      geom_violin(
        trim = FALSE,
        alpha = 0.7,
        width = 0.8,
        scale = "width",
        na.rm = TRUE
      ) +
      
      # Small boxplot inside the violin:
      # median and interquartile range
      geom_boxplot(
        width = 0.10,
        fill = "white",
        outlier.shape = NA,
        alpha = 0.8,
        na.rm = TRUE
      )
    
  } else if (plot_type == "boxplot") {
    
    # Standard boxplot showing median and IQR
    p <- p +
      geom_boxplot(
        width = 0.55,
        alpha = 0.7,
        outlier.shape = NA,
        na.rm = TRUE
      )
  }
  
  
  # ==========================================================================
  # Add pooled and observational estimates
  # ==========================================================================
  
  p <- p +
    
    # Pooled-model estimate
    geom_point(
      data = df_pool,
      aes(
        x = type,
        y = value,
        colour = dataset,
        shape = dataset
      ),
      size = 3,
      inherit.aes = FALSE
    ) +
    
    # Observational estimate
    geom_point(
      data = df_obs,
      aes(
        x = type,
        y = value,
        colour = dataset,
        shape = dataset
      ),
      size = 3,
      inherit.aes = FALSE
    ) +
    
    
    # ==========================================================================
  # Facets
  # ==========================================================================
  
  facet_wrap(
    ~ k_label,
    nrow = 1
  ) +
    
    
    # ==========================================================================
  # Y axis
  # ==========================================================================
  
  scale_y_log10() +
    
    coord_cartesian(
      ylim = ylim
    ) +
    
    # PR = 1: no change between present and counterfactual climate
    geom_hline(
      yintercept = 1,
      linetype = "dashed"
    ) +
    
    
    # ==========================================================================
  # Pooled and observational estimates
  # ==========================================================================
  
  scale_colour_manual(
    values = c(
      Pooled = "red",
      Observations = "blue"
    )
  ) +
    
    scale_shape_manual(
      values = c(
        Pooled = 18,
        Observations = 17
      )
    ) +
    
    
    # ==========================================================================
  # Labels and theme
  # ==========================================================================
  
  labs(
    x = "",
    y = "Probability Ratio",
    fill = "Event",
    colour = "",
    shape = ""
  ) +
    
    theme_classic() +
    
    theme(
      strip.text = element_text(
        face = "bold",
        size = 11
      ),
      legend.position = "right"
    )
  
  
  # Return plot
  return(p)
}

####################################################################################

plot_PR_summary <- function(
    plot_df,
    y_breaks = 10^seq(0, 16, by = 2),
    point_size = 1.2,
    y_limits=NULL,
    base_size = 11,
    show_legend = FALSE
) {
  
  library(ggplot2)
  library(grid)
  
  p <- ggplot(
    plot_df,
    aes(
      x = type,
      y = value,
      color = type
    )
  ) +
    
    # Median and interquartile range across individual models
    stat_summary(
      fun.data = function(x) {
        data.frame(
          y = median(x, na.rm = TRUE),
          ymin = quantile(x, 0.25, na.rm = TRUE),
          ymax = quantile(x, 0.75, na.rm = TRUE)
        )
      },
      geom = "pointrange",
      linewidth = point_size
    ) +
    
    # One panel for each temporal-event definition
    facet_wrap(
      ~ k_label,
      nrow = 1
    ) +
    
    # PR = 1 reference line
    geom_hline(
      yintercept = 1,
      linetype = "dashed",
      color = "grey40"
    ) +
    
    # Logarithmic y-axis
    scale_y_log10(
      breaks = y_breaks,
      labels = scales::trans_format(
        "log10",
        scales::math_format(10^.x)
      )
    ) +
    
    # Add logarithmic tick marks
    annotation_logticks(
      sides = "l"
    ) +
    
    # Colours for the three event definitions
    scale_color_manual(
      values = c(
        "PE"  = "#E69F00",
        "TX"  = "#009E73",
        "BIV" = "#0072B2"
      )
    ) +
    
    labs(
      x = NULL,
      y = "Probability ratio",
      color = NULL
    ) +
    
    theme_classic(
      base_size = base_size
    ) +
    
    theme(
      legend.position = if (show_legend) "right" else "none",
      
      strip.background = element_blank(),
      
      strip.text = element_text(
        face = "bold",
        size = 11
      ),
      
      panel.spacing = unit(
        1.2,
        "lines"
      )
    )
  
  if (!is.null(y_limits)) {
    p <- p + coord_cartesian(ylim = y_limits)
  }
  
  return(p)
}

#################  PLOT one dataframe - obs ##############################################

plot_PR_single <- function(
    df_models,
    df_obs,
    plot_type = c("violin", "boxplot"),
    ylim = c(0.5, 1e16),
    obs_color = "blue",
    obs_shape = 17,
    obs_size = 3
) {
  
  library(ggplot2)
  
  # Choose between violin and boxplot
  plot_type <- match.arg(plot_type)
  
  
  # ==========================================================================
  # Base plot
  # ==========================================================================
  
  p <- ggplot(
    df_models,
    aes(
      x = type,
      y = value,
      fill = type
    )
  )
  
  
  # ==========================================================================
  # Distribution of model simulations
  # ==========================================================================
  
  if (plot_type == "violin") {
    
    p <- p +
      
      # Violin distribution
      geom_violin(
        trim = FALSE,
        alpha = 0.7,
        width = 0.8,
        scale = "width",
        na.rm = TRUE
      ) +
      
      # Small boxplot showing median and IQR
      geom_boxplot(
        width = 0.10,
        fill = "white",
        outlier.shape = NA,
        alpha = 0.8,
        na.rm = TRUE
      )
    
  } else if (plot_type == "boxplot") {
    
    p <- p +
      
      # Boxplot distribution
      geom_boxplot(
        width = 0.55,
        alpha = 0.7,
        outlier.shape = NA,
        na.rm = TRUE
      )
  }
  
  
  # ==========================================================================
  # Add observations
  # ==========================================================================
  
  p <- p +
    
    geom_point(
      data = df_obs,
      aes(
        x = type,
        y = value
      ),
      colour = obs_color,
      shape = obs_shape,
      size = obs_size,
      inherit.aes = FALSE
    ) +
    
    
    # ==========================================================================
  # Facets
  # ==========================================================================
  
  facet_wrap(
    ~ k_label,
    nrow = 1
  ) +
    
    
    # ==========================================================================
  # Y axis
  # ==========================================================================
  
  scale_y_log10() +
    
    coord_cartesian(
      ylim = ylim
    ) +
    
    # PR = 1 reference
    geom_hline(
      yintercept = 1,
      linetype = "dashed"
    ) +
    
    
    # ==========================================================================
  # Theme and labels
  # ==========================================================================
  
  theme_classic() +
    
    labs(
      x = "",
      y = "Probability Ratio",
      fill = "Event"
    ) +
    
    theme(
      strip.text = element_text(
        face = "bold",
        size = 11
      ),
      legend.position = "right"
    )
  
  
  return(p)
}

#################### Results for different GMST ################################

calc_results_gmst <- function(ref = c("present", "past")) {
  
  ref <- match.arg(ref)
  
  lapply(seq_along(tx_cols), function(i) {
    
    df_bin <- compute_exceedances(
      tx   = TX90p_model[[tx_cols[i]]],
      pe   = PE_model[[pe_cols[i]]],
      gmst = gmst_model[[gmst_cols[i]]],
      years = y_subset,
      return_period = ret_period
    )
    
    model_PE  <- glm(pe_bin  ~ gmst, data = df_bin, family = binomial)
    model_TX  <- glm(tx_bin  ~ gmst, data = df_bin, family = binomial)
    model_BIV <- glm(biv_bin ~ gmst, data = df_bin, family = binomial)
    
    get_p <- function(model, gmst_val) {
      predict(model, newdata = data.frame(gmst = gmst_val), type = "response")
    }
    
    yy <- which(df_bin$years == y_selected)
    
    gmst_present <- df_bin$gmst[yy]
    gmst_past    <- gmst_present - 1.2
    
    gmst_ref <- if (ref == "present") gmst_present else gmst_past
    
    lapply(k_values, function(k) {
      
      pbin_more <- function(p) {
        pbinom(k - 1, size = n, prob = p, lower.tail = FALSE)
      }
      
      p_PE_ref  <- get_p(model_PE,  gmst_ref)
      p_TX_ref  <- get_p(model_TX,  gmst_ref)
      p_BIV_ref <- get_p(model_BIV, gmst_ref)
      
      p_PE_fut  <- get_p(model_PE,  gmst_seq)
      p_TX_fut  <- get_p(model_TX,  gmst_seq)
      p_BIV_fut <- get_p(model_BIV, gmst_seq)
      
      data.frame(
        member = i,
        ref = ref,
        gmst_ref = gmst_ref,
        gmst = gmst_seq,
        k = k,
        PE  = pbin_more(p_PE_fut)  / pbin_more(p_PE_ref),
        TX  = pbin_more(p_TX_fut)  / pbin_more(p_TX_ref),
        BIV = pbin_more(p_BIV_fut) / pbin_more(p_BIV_ref)
      )
    }) |> bind_rows()
    
  }) |> bind_rows()
}


# =============================================================================
# run_PR_vs_gmst_analysis()
#
# Wraps the "PR as a function of GMST" workflow into one function. Takes the
# per-member binary data you've ALREADY built with compute_exceedances()
# (Binary_df_model) -- fits the logistic models, evaluates PR_bin_more
# ("at least k in n years") across a GMST grid relative to the PAST
# reference (2018 - 1.2), summarises across members (median + IQR ribbon),
# and adds two optional overlays:
#   - a dashed "Pooled" line (if df_bin_pool_model is supplied): same shared
#     curve + convention as your pooled tables
#   - a dotted black "Bernoulli" line (single-year p_pres/p_past, no
#     binomial n involved at all -- k-independent by construction, so it's
#     drawn once per panel, not once per k)
#
# k_values defaults to 1:4 (n=5), matching the rest of your tables.
#
# Args:
#   Binary_df_model : list of per-member binary data frames (years, gmst,
#                      tx_bin, pe_bin, biv_bin), i.e. what compute_exceedances()
#                      returns -- the list you already build before
#                      bind_rows()-ing it into df_bin_pool_model
#   y_selected      : reference year for "present" (e.g. 2018)
#   n               : binomial trial size (n years per block)
#   df_bin_pool_model : OPTIONAL pooled binary data frame (years, gmst,
#                        tx_bin, pe_bin, biv_bin, member). NULL skips the
#                        pooled overlay.
#   k_values        : which k thresholds to evaluate (default 1:4)
#   ref             : "past" (default), "present", or "both"
#   show_bernoulli  : add the Bernoulli overlay (default TRUE)
#   y_limits        : y-axis limits for the "_limited" plot version
#                      (default c(1e-2, 1e10); set NULL to skip making it)
#   out_dir         : if not NULL, saves the requested PNGs there
#   width, height, dpi : passed to ggsave()
#
# Returns (invisibly) a list with:
#   $results, $summary                    -- single-model (by ref)
#   $pooled_results, $pooled_summary       -- pooled (by ref, NULL if not requested)
#   $bernoulli_results, $bernoulli_summary -- Bernoulli (by ref, NULL if not requested)
#   $plots -- named list of ggplot objects (e.g. $past_all, $past_limited)
# =============================================================================

run_PR_vs_gmst_analysis <- function(
    Binary_df_model,
    y_selected, n,
    df_bin_pool_model = NULL,
    k_values = 1:4,
    ref = c("past", "present", "both"),
    show_bernoulli = TRUE,
    y_limits = c(1e-2, 1e10),
    out_dir  = NULL,
    width = 10, height = 5, dpi = 600
) {
  
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
  
  ref <- match.arg(ref)
  refs_to_run <- if (ref == "both") c("past", "present") else ref
  
  all_gmst <- unlist(lapply(Binary_df_model, function(df) df$gmst))
  gmst_seq <- seq(min(all_gmst, na.rm = TRUE), max(all_gmst, na.rm = TRUE), length.out = 100)
  
  # ---------------------------------------------------------------------
  # Single-model: per-member PR curves ("at least k in n") relative to ref
  # ---------------------------------------------------------------------
  calc_results_gmst <- function(this_ref) {
    
    lapply(seq_along(Binary_df_model), function(i) {
      
      df_bin <- Binary_df_model[[i]]
      
      model_PE  <- glm(pe_bin  ~ gmst, data = df_bin, family = binomial)
      model_TX  <- glm(tx_bin  ~ gmst, data = df_bin, family = binomial)
      model_BIV <- glm(biv_bin ~ gmst, data = df_bin, family = binomial)
      
      get_p <- function(model, gmst_val) {
        predict(model, newdata = data.frame(gmst = gmst_val), type = "response")
      }
      
      yy <- which(df_bin$years == y_selected)
      gmst_present <- df_bin$gmst[yy]
      gmst_past    <- gmst_present - 1.2
      gmst_ref <- if (this_ref == "present") gmst_present else gmst_past
      
      lapply(k_values, function(k) {
        pbin_more <- function(p) pbinom(k - 1, size = n, prob = p, lower.tail = FALSE)
        
        p_PE_ref  <- get_p(model_PE,  gmst_ref)
        p_TX_ref  <- get_p(model_TX,  gmst_ref)
        p_BIV_ref <- get_p(model_BIV, gmst_ref)
        
        p_PE_fut  <- get_p(model_PE,  gmst_seq)
        p_TX_fut  <- get_p(model_TX,  gmst_seq)
        p_BIV_fut <- get_p(model_BIV, gmst_seq)
        
        data.frame(
          member = i, ref = this_ref, gmst_ref = gmst_ref, gmst = gmst_seq, k = k,
          PE  = pbin_more(p_PE_fut)  / pbin_more(p_PE_ref),
          TX  = pbin_more(p_TX_fut)  / pbin_more(p_TX_ref),
          BIV = pbin_more(p_BIV_fut) / pbin_more(p_BIV_ref)
        )
      }) |> bind_rows()
    }) |> bind_rows()
  }
  
  summarise_gmst <- function(results_gmst) {
    results_gmst %>%
      pivot_longer(cols = c(PE, TX, BIV), names_to = "type", values_to = "PR") %>%
      mutate(
        type = factor(type, levels = c("PE", "TX", "BIV")),
        k_label = factor(paste0("k ≥ ", k), levels = paste0("k ≥ ", k_values))
      ) %>%
      group_by(gmst, k_label, type, ref) %>%
      summarise(
        PR_median = median(PR, na.rm = TRUE),
        PR_q25 = quantile(PR, 0.25, na.rm = TRUE),
        PR_q75 = quantile(PR, 0.75, na.rm = TRUE),
        .groups = "drop"
      )
  }
  
  # ---------------------------------------------------------------------
  # Pooled: ONE shared curve, evaluated at each member's own reference
  # (same convention as your pooled PR tables), median across members.
  # ---------------------------------------------------------------------
  calc_pooled_gmst <- function(this_ref) {
    if (is.null(df_bin_pool_model)) return(NULL)
    
    model_PE_pool  <- glm(pe_bin  ~ gmst, data = df_bin_pool_model, family = binomial)
    model_TX_pool  <- glm(tx_bin  ~ gmst, data = df_bin_pool_model, family = binomial)
    model_BIV_pool <- glm(biv_bin ~ gmst, data = df_bin_pool_model, family = binomial)
    
    get_p <- function(model, gmst_val) {
      predict(model, newdata = data.frame(gmst = gmst_val), type = "response")
    }
    
    ref_by_member <- df_bin_pool_model %>%
      filter(years == y_selected) %>%
      distinct(member, gmst_present = gmst) %>%
      mutate(gmst_past = gmst_present - 1.2)
    
    lapply(seq_len(nrow(ref_by_member)), function(m) {
      gmst_ref <- if (this_ref == "present") ref_by_member$gmst_present[m] else ref_by_member$gmst_past[m]
      
      lapply(k_values, function(k) {
        pbin_more <- function(p) pbinom(k - 1, size = n, prob = p, lower.tail = FALSE)
        
        p_PE_ref  <- get_p(model_PE_pool,  gmst_ref)
        p_TX_ref  <- get_p(model_TX_pool,  gmst_ref)
        p_BIV_ref <- get_p(model_BIV_pool, gmst_ref)
        
        p_PE_fut  <- get_p(model_PE_pool,  gmst_seq)
        p_TX_fut  <- get_p(model_TX_pool,  gmst_seq)
        p_BIV_fut <- get_p(model_BIV_pool, gmst_seq)
        
        data.frame(
          member = ref_by_member$member[m], ref = this_ref,
          gmst_ref = gmst_ref, gmst = gmst_seq, k = k,
          PE  = pbin_more(p_PE_fut)  / pbin_more(p_PE_ref),
          TX  = pbin_more(p_TX_fut)  / pbin_more(p_TX_ref),
          BIV = pbin_more(p_BIV_fut) / pbin_more(p_BIV_ref)
        )
      }) |> bind_rows()
    }) |> bind_rows()
  }
  
  summarise_pooled <- function(results_pool) {
    if (is.null(results_pool)) return(NULL)
    results_pool %>%
      pivot_longer(cols = c(PE, TX, BIV), names_to = "type", values_to = "PR") %>%
      mutate(
        type = factor(type, levels = c("PE", "TX", "BIV")),
        k_label = factor(paste0("k ≥ ", k), levels = paste0("k ≥ ", k_values))
      ) %>%
      group_by(gmst, k_label, type, ref) %>%
      summarise(PR_median = median(PR, na.rm = TRUE), .groups = "drop")
  }
  
  # ---------------------------------------------------------------------
  # Bernoulli: single-year p_pres/p_past ratio -- NO binomial n, and
  # therefore NO k dependence. One curve per member per type; summarised
  # across members (median + IQR) just like the single-model "at least k"
  # curves, but with no k_label grouping since it isn't a function of k.
  # ---------------------------------------------------------------------
  calc_bernoulli_gmst <- function(this_ref) {
    if (!show_bernoulli) return(NULL)
    
    lapply(seq_along(Binary_df_model), function(i) {
      
      df_bin <- Binary_df_model[[i]]
      
      model_PE  <- glm(pe_bin  ~ gmst, data = df_bin, family = binomial)
      model_TX  <- glm(tx_bin  ~ gmst, data = df_bin, family = binomial)
      model_BIV <- glm(biv_bin ~ gmst, data = df_bin, family = binomial)
      
      get_p <- function(model, gmst_val) {
        predict(model, newdata = data.frame(gmst = gmst_val), type = "response")
      }
      
      yy <- which(df_bin$years == y_selected)
      gmst_present <- df_bin$gmst[yy]
      gmst_past    <- gmst_present - 1.2
      gmst_ref <- if (this_ref == "present") gmst_present else gmst_past
      
      p_PE_ref  <- get_p(model_PE,  gmst_ref)
      p_TX_ref  <- get_p(model_TX,  gmst_ref)
      p_BIV_ref <- get_p(model_BIV, gmst_ref)
      
      p_PE_fut  <- get_p(model_PE,  gmst_seq)
      p_TX_fut  <- get_p(model_TX,  gmst_seq)
      p_BIV_fut <- get_p(model_BIV, gmst_seq)
      
      data.frame(
        member = i, ref = this_ref, gmst_ref = gmst_ref, gmst = gmst_seq,
        PE  = p_PE_fut  / p_PE_ref,
        TX  = p_TX_fut  / p_TX_ref,
        BIV = p_BIV_fut / p_BIV_ref
      )
    }) |> bind_rows()
  }
  
  summarise_bernoulli <- function(results_bern) {
    if (is.null(results_bern)) return(NULL)
    results_bern %>%
      pivot_longer(cols = c(PE, TX, BIV), names_to = "type", values_to = "PR") %>%
      mutate(type = factor(type, levels = c("PE", "TX", "BIV"))) %>%
      group_by(gmst, type, ref) %>%
      summarise(
        PR_median = median(PR, na.rm = TRUE),
        PR_q25 = quantile(PR, 0.25, na.rm = TRUE),
        PR_q75 = quantile(PR, 0.75, na.rm = TRUE),
        .groups = "drop"
      )
  }
  
  # ---------------------------------------------------------------------
  # Plot builder:
  #   solid, colored by k_label   = single-model median/IQR ("at least k")
  #   dashed, colored by k_label  = pooled median
  #   dotted, black               = Bernoulli median/IQR (k-independent)
  # ---------------------------------------------------------------------
  make_pr_gmst_plot <- function(plot_summary, pooled_summary_df = NULL,
                                bernoulli_summary_df = NULL,
                                title_text, ylims = NULL) {
    
    plot_summary$model_type <- "Single (median)"
    
    p <- ggplot(
      plot_summary,
      aes(x = gmst, y = PR_median, color = k_label)
    ) +
      geom_ribbon(aes(ymin = PR_q25, ymax = PR_q75, fill = k_label), alpha = 0.18, color = NA) +
      geom_line(aes(linetype = model_type), linewidth = 1.1)
    
    if (!is.null(pooled_summary_df)) {
      pooled_summary_df$model_type <- "Pooled"
      p <- p + geom_line(
        data = pooled_summary_df,
        aes(x = gmst, y = PR_median, color = k_label, linetype = model_type),
        linewidth = 1.1,
        inherit.aes = FALSE
      )
    }
    
    if (!is.null(bernoulli_summary_df)) {
      bernoulli_summary_df$model_type <- "Bernoulli"
      p <- p +
        geom_ribbon(
          data = bernoulli_summary_df,
          aes(x = gmst, ymin = PR_q25, ymax = PR_q75),
          fill = "grey30", alpha = 0.12, inherit.aes = FALSE
        ) +
        geom_line(
          data = bernoulli_summary_df,
          aes(x = gmst, y = PR_median, linetype = model_type),
          color = "black", linewidth = 1,
          inherit.aes = FALSE
        )
    }
    
    p <- p +
      facet_wrap(~ type, nrow = 1) +
      geom_hline(yintercept = 1, linetype = "dotted", color = "grey40") +
      scale_y_log10(
        breaks = 10^seq(-4, 12, by = 2),
        labels = scales::trans_format("log10", scales::math_format(10^.x))
      ) +
      annotation_logticks(sides = "l") +
      scale_linetype_manual(values = c(
        "Single (median)" = "solid",
        "Pooled"          = "dashed",
        "Bernoulli"       = "twodash"
      )) +
      labs(
        x = "GMST anomaly (°C)",
        y = expression("Probability ratio"),
        color = "Threshold (bin, more)", fill = "Threshold (bin, more)", linetype = "Model",
        title = title_text
      ) +
      theme_classic(base_size = 13) +
      theme(
        plot.title = element_text(face = "bold"),
        strip.text = element_text(face = "bold", size = 14),
        legend.position = "bottom",
        panel.spacing = unit(1.3, "lines")
      )
    
    if (!is.null(ylims)) p <- p + coord_cartesian(ylim = ylims)
    
    p
  }
  
  # ---------------------------------------------------------------------
  # Run everything requested
  # ---------------------------------------------------------------------
  results <- list(); summary <- list()
  pooled_results <- list(); pooled_summary <- list()
  bernoulli_results <- list(); bernoulli_summary <- list()
  plots <- list()
  
  title_map <- c(
    past    = paste0("Probability ratio relative to past climate, n = ", n),
    present = paste0("Probability ratio relative to present climate, n = ", n)
  )
  
  for (this_ref in refs_to_run) {
    results[[this_ref]] <- calc_results_gmst(this_ref)
    summary[[this_ref]] <- summarise_gmst(results[[this_ref]])
    
    pooled_results[[this_ref]] <- calc_pooled_gmst(this_ref)
    pooled_summary[[this_ref]] <- summarise_pooled(pooled_results[[this_ref]])
    
    bernoulli_results[[this_ref]] <- calc_bernoulli_gmst(this_ref)
    bernoulli_summary[[this_ref]] <- summarise_bernoulli(bernoulli_results[[this_ref]])
    
    plots[[paste0(this_ref, "_all")]] <- make_pr_gmst_plot(
      summary[[this_ref]], pooled_summary[[this_ref]], bernoulli_summary[[this_ref]],
      title_map[[this_ref]]
    )
    
    if (!is.null(y_limits)) {
      plots[[paste0(this_ref, "_limited")]] <- make_pr_gmst_plot(
        summary[[this_ref]], pooled_summary[[this_ref]], bernoulli_summary[[this_ref]],
        title_map[[this_ref]], ylims = y_limits
      )
    }
  }
  
  if (!is.null(out_dir)) {
    for (nm in names(plots)) {
      ggsave(
        file.path(out_dir, paste0("PR_GMST_RP",ret_period,'_', nm, ".png")),
        plots[[nm]], width = width, height = height, dpi = dpi
      )
    }
  }
  
  invisible(list(
    results = results, summary = summary,
    pooled_results = pooled_results, pooled_summary = pooled_summary,
    bernoulli_results = bernoulli_results, bernoulli_summary = bernoulli_summary,
    plots = plots
  ))
}

#############################################################################################################

# =============================================================================
# run_PR_vs_gmst_analysis()
#
# Wraps the "PR as a function of GMST" workflow (0_ClimateModels_
# differentK_GMST.R) into one function: fits the per-member logistic models,
# evaluates PR_bin_more across a GMST grid relative to the PAST reference
# (2018 - 1.2, the same counterfactual used throughout the rest of the
# analysis), summarises across members, and builds the plots.
#
# Only computes the "past" reference by default -- the "present" reference
# answers a different, forward-looking question (how much would risk grow
# from TODAY with further warming) that isn't part of the past-vs-present
# attribution framing used everywhere else in this analysis. Pass
# ref = "both" if you ever want the present-referenced version back too.
#
# Fixes vs the original script:
#   - no more duplicated calc_results_gmst() calls
#   - `n` is an explicit argument instead of an undeclared global
#   - everything the calculation needs is passed in explicitly
#
# Args:
#   tx_cols, pe_cols, gmst_cols : column-name vectors for each ensemble member
#   TX90p_model, PE_model, gmst_model : model data frames (already subset to
#                                        your analysis years)
#   y_subset      : vector of years matching the rows of the model data frames
#   ret_period    : return period used to define exceedance thresholds
#   y_selected    : reference year for "present" (e.g. 2018)
#   n             : binomial trial size (n years per block)
#   k_values      : which k thresholds to evaluate (default 1:5)
#   ref           : "past" (default), "present", or "both"
#   y_limits      : y-axis limits for the "_limited" plot version
#                    (default c(1e-2, 1e10); set NULL to skip making it)
#   out_dir       : if not NULL, saves the requested PNGs there
#   width, height, dpi : passed to ggsave()
#
# Returns (invisibly) a list with:
#   $results -- named list of raw per-member/gmst-grid/k results (by ref)
#   $summary -- named list of median/IQR summaries (by ref)
#   $plots   -- named list of ggplot objects (e.g. $past_all, $past_limited)
# =============================================================================

run_PR_vs_gmst_analysis_oldvers <- function(
    tx_cols, pe_cols, gmst_cols,
    df_bin,
    y_subset, ret_period, y_selected, n,
    k_values = 1:4,
    ref = c("past", "present", "both"),
    y_limits = c(1e-2, 1e10),
    out_dir  = NULL,
    width = 10, height = 5, dpi = 600
) {
  
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(scales)
  
  ref <- match.arg(ref)
  refs_to_run <- if (ref == "both") c("past", "present") else ref
  
  # ---------------------------------------------------------------------
  # GMST grid spanning the full ensemble's observed range
  # ---------------------------------------------------------------------
  gmst_seq <- seq(
    min(unlist(gmst_model[gmst_cols]), na.rm = TRUE),
    max(unlist(gmst_model[gmst_cols]), na.rm = TRUE),
    length.out = 100
  )
  
  # ---------------------------------------------------------------------
  # Per-member PR curves relative to a fixed reference (present or past)
  # ---------------------------------------------------------------------
  calc_results_gmst <- function(this_ref) {
    
    lapply(seq_along(tx_cols), function(i) {
      
      model_PE  <- glm(pe_bin  ~ gmst, data = df_bin, family = binomial)
      model_TX  <- glm(tx_bin  ~ gmst, data = df_bin, family = binomial)
      model_BIV <- glm(biv_bin ~ gmst, data = df_bin, family = binomial)
      
      get_p <- function(model, gmst_val) {
        predict(model, newdata = data.frame(gmst = gmst_val), type = "response")
      }
      
      yy <- which(df_bin$years == y_selected)
      
      gmst_present <- df_bin$gmst[yy]
      gmst_ref <- gmst_present - 1.2
      
      gmst_ref <- if (this_ref == "present") gmst_present else gmst_past
      
      lapply(k_values, function(k) {
        
        pbin_more <- function(p) {
          pbinom(k - 1, size = n, prob = p, lower.tail = FALSE)
        }
        
        p_PE_ref  <- get_p(model_PE,  gmst_ref)
        p_TX_ref  <- get_p(model_TX,  gmst_ref)
        p_BIV_ref <- get_p(model_BIV, gmst_ref)
        
        p_PE_fut  <- get_p(model_PE,  gmst_seq)
        p_TX_fut  <- get_p(model_TX,  gmst_seq)
        p_BIV_fut <- get_p(model_BIV, gmst_seq)
        
        data.frame(
          member = i,
          ref = this_ref,
          gmst_ref = gmst_ref,
          gmst = gmst_seq,
          k = k,
          PE  = pbin_more(p_PE_fut)  / pbin_more(p_PE_ref),
          TX  = pbin_more(p_TX_fut)  / pbin_more(p_TX_ref),
          BIV = pbin_more(p_BIV_fut) / pbin_more(p_BIV_ref)
        )
      }) |> bind_rows()
      
    }) |> bind_rows()
  }
  
  # ---------------------------------------------------------------------
  # Summarise across members (median + IQR) for plotting
  # ---------------------------------------------------------------------
  summarise_gmst <- function(results_gmst) {
    
    results_gmst %>%
      pivot_longer(
        cols = c(PE, TX, BIV),
        names_to = "type",
        values_to = "PR"
      ) %>%
      mutate(
        type = factor(type, levels = c("PE", "TX", "BIV")),
        k_label = factor(
          paste0("k ≥ ", k),
          levels = paste0("k ≥ ", k_values)
        )
      ) %>%
      group_by(gmst, k_label, type, ref) %>%
      summarise(
        PR_median = median(PR, na.rm = TRUE),
        PR_q25 = quantile(PR, 0.25, na.rm = TRUE),
        PR_q75 = quantile(PR, 0.75, na.rm = TRUE),
        .groups = "drop"
      )
  }
  
  # ---------------------------------------------------------------------
  # Plot builder
  # ---------------------------------------------------------------------
  make_pr_gmst_plot <- function(plot_summary, title_text, ylims = NULL) {
    
    p <- ggplot(
      plot_summary,
      aes(x = gmst, y = PR_median, color = k_label, fill = k_label)
    ) +
      geom_ribbon(aes(ymin = PR_q25, ymax = PR_q75), alpha = 0.18, color = NA) +
      geom_line(linewidth = 1.1) +
      facet_wrap(~ type, nrow = 1) +
      geom_hline(yintercept = 1, linetype = "dashed", color = "grey40") +
      scale_y_log10(
        breaks = 10^seq(-4, 12, by = 2),
        labels = scales::trans_format("log10", scales::math_format(10^.x))
      ) +
      annotation_logticks(sides = "l") +
      labs(
        x = "GMST anomaly (°C)",
        y = expression("Probability ratio, " * PR["bin,more"]),
        color = "Threshold",
        fill = "Threshold",
        title = title_text
      ) +
      theme_classic(base_size = 13) +
      theme(
        plot.title = element_text(face = "bold"),
        strip.text = element_text(face = "bold", size = 14),
        legend.position = "bottom",
        panel.spacing = unit(1.3, "lines")
      )
    
    if (!is.null(ylims)) p <- p + coord_cartesian(ylim = ylims)
    
    p
  }
  
  # ---------------------------------------------------------------------
  # Run only what was asked for (past by default)
  # ---------------------------------------------------------------------
  results <- list()
  summary <- list()
  plots   <- list()
  
  title_map <- c(
    past    = paste0("Probability ratio relative to past climate, n = ", n),
    present = paste0("Probability ratio relative to present climate, n = ", n)
  )
  
  for (this_ref in refs_to_run) {
    results[[this_ref]] <- calc_results_gmst(this_ref)
    summary[[this_ref]] <- summarise_gmst(results[[this_ref]])
    
    plots[[paste0(this_ref, "_all")]] <- make_pr_gmst_plot(
      summary[[this_ref]], title_map[[this_ref]]
    )
    
    if (!is.null(y_limits)) {
      plots[[paste0(this_ref, "_limited")]] <- make_pr_gmst_plot(
        summary[[this_ref]], title_map[[this_ref]], ylims = y_limits
      )
    }
  }
  
  # ---------------------------------------------------------------------
  # Optional save
  # ---------------------------------------------------------------------
  if (!is.null(out_dir)) {
    for (nm in names(plots)) {
      ggsave(
        file.path(out_dir, paste0("PR_GMST_RP",ret_period,'_', nm, ".png")),
        plots[[nm]],
        width = width, height = height, dpi = dpi
      )
    }
  }
  
  invisible(list(results = results, summary = summary, plots = plots))
}
######################################################################################









