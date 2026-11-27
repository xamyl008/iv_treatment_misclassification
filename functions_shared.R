library(dplyr)
library(tidyr)
library(ggplot2)
library(quantreg)
library(patchwork)

# =====================================================
# CONSTANTS & COLORS
# =====================================================
EST_NAMES <- c("naive1", "mix1", "naive0", "mix0")
ALL_NAMES <- c(EST_NAMES, paste0(EST_NAMES, "_rr"))
COL_METHOD <- c(naive = "purple", mixture = "deeppink")

FILL_MV <- c("naive.raw"          = "purple4",
             "naive.rearranged"   = "mediumpurple3",
             "mixture.raw"        = "deeppink",
             "mixture.rearranged" = "plum1")
FILL_MV_LABELS <- c("naive.raw"          = "Naive (no rearr.)",
                    "naive.rearranged"   = "Naive (rearr.)",
                    "mixture.raw"        = "Mixture (no rearr.)",
                    "mixture.rearranged" = "Mixture (rearr.)")

VERSION_LABELS <- c(raw = "No rearr.", rearranged = "Rearr. + trunc.")
theme_set(theme_bw(base_size = 12) +
            theme(panel.grid.minor = element_blank(),
                  strip.background = element_rect(fill = "grey95"),
                  legend.position = "bottom"))


# =====================================================
# FUNCTIONS
# =====================================================
#' Round Numeric Columns in a Data Frame
#'
#' @param df A data frame.
#' @param digits Number of decimal places to round to. Defaults to 3.
#'
#' @return A data frame with all numeric columns rounded to the
#'   specified number of decimal places.
round_tbl <- function(df, digits = 3) {
  df %>%
    mutate(across(where(is.numeric), ~ round(.x, digits)))
}

#' Rearrange and Truncate an Estimated CDF
#'
#' @param x A numeric vector of evaluation points.
#' @param y A numeric vector of estimated CDF values evaluated at the
#'   points in `x`.
#'   
#' @references Chernozhukov, V., Fernández‐Val, I., & Galichon, A. (2010). 
#' Quantile and Probability Curves Without Crossing. 
#' Econometrica, 78(3), 1093–1125. https://doi.org/10.3982/ECTA7880
#'
#' @return A numeric vector containing the rearranged CDF values,
#'   truncated to the interval [0, 1].
rearrange_n_truncate <- function(x, y) {
  cdf_step <- stepfun(x[-length(x)], y)
  out <- as.numeric(rearrange(cdf_step)(x))
  pmin(pmax(out, 0), 1)
}

# =====================================================
# Misclassification parameters
# =====================================================
#' Calculate Sensitivity and Specificity from η*, π_1, π_0
#'
#' @param eta_star The observed probability of a positive classification, 
#' i.e., η* = P(D*= 1)
#' @param pi0 Probability of a true negative classification, 
#' i.e., π_0 = P(D = 0| D* = 0)
#' @param pi1 Probability of a true positive classification, 
#' i.e., π_1 = P(D = 1| D* = 1)
#' @param check Logical. If TRUE (default), checks that `eta_star` is
#'   between 0 and 1 and that sensitivity and specificity do not exceed 1.
#'
#' @return A named numeric vector containing the sensitivity (`se`)
#'   and specificity (`sp`).
se_sp_from_eta_star <- function(eta_star, pi0, pi1, check = TRUE) {
  Delta <- pi0 + pi1 - 1
  eta   <- eta_star * Delta + (1 - pi0)
  se <- pi1 * eta_star / eta
  sp <- pi0 * (1 - eta_star) / (1 - eta)
  if (check) stopifnot(eta_star > 0, eta_star < 1, se <= 1, sp <= 1)
  c(se = se, sp = sp)
}

#' Calculate Sensitivity and Specificity from η, π_1, π_0
#'
#' @param eta The true probability of a positive classification,
#'   i.e., η = P(D = 1).
#' @param pi0 Probability of a true negative classification,
#'   i.e., π_0 = P(D = 0 | D* = 0).
#' @param pi1 Probability of a true positive classification,
#'   i.e., π_1 = P(D = 1 | D* = 1).
#' @param check Logical. If TRUE (default), checks that the calculated
#'   `eta_star` is strictly between 0 and 1 and that sensitivity and
#'   specificity do not exceed 1.
#'
#' @return A named numeric vector containing the sensitivity (`se`)
#'   and specificity (`sp`).
se_sp_from_eta <- function(eta, pi0, pi1, check = TRUE) {
  eta_star <- (eta - (1 - pi0)) / (pi0 + pi1 - 1)
  se_sp_from_eta_star(eta_star, pi0, pi1, check)
}

# =====================================================
# Estimators
# =====================================================
#' Calculate Empirical CDFs Within Each (Z, D*) Cell
#'
#' @param Y A numeric vector of outcome observations.
#' @param Z A binary vector of the instrument assignment.
#' @param Dstar A binary vector of the observed-misclassified treatment status.
#' @param grid A numeric vector of evaluation points.
#'
#' @return A list containing the empirical CDFs of `Y` evaluated at
#' `grid` for each combination of `Z` and `Dstar`:
#'   `F11` (Z = 1, D* = 1), `F10` (Z = 1, D* = 0),
#'   `F01` (Z = 0, D* = 1), and `F00` (Z = 0, D* = 0).
cell_cdfs <- function(Y, Z, Dstar, grid) {
  f <- function(z, d) ecdf(Y[Z == z & Dstar == d])(grid)
  list(F11 = f(1, 1), F10 = f(1, 0), F01 = f(0, 1), F00 = f(0, 0))
}

#' Estimate Naive Complier CDFs
#'
#' @param cells A list containing the empirical CDFs of `Y` in each
#'   `(Z, D*)` cell, as returned by `cell_cdfs()`.
#' @param q1 Probability of observed treatment assignment (`D* = 1`)
#'   given `Z = 1`, i.e., q_1 = P(D* = 1 | Z = 1).
#' @param q0 Probability of observed treatment assignment (`D* = 1`)
#'   given `Z = 0`, i.e., q_0 = P(D* = 1 | Z = 0).
#'
#' @return A list containing the estimated naive complier CDFs for
#'   `D = 1` (`F1`) and `D = 0` (`F0`), along with the estimated
#'   proportions of always-takers (`phi_at`), never-takers (`phi_nt`),
#'   and compliers (`phi_co`).
estimate_naive <- function(cells, q1, q0) {
  phi_at <- q0; phi_nt <- 1 - q1; phi_co <- q1 - q0
  with(cells, list(
    F1  = ((phi_co + phi_at) * F11 - phi_at * F01) / phi_co,
    F0  = ((phi_co + phi_nt) * F00 - phi_nt * F10) / phi_co,
    phi = c(phi_at = phi_at, phi_nt = phi_nt, phi_co = phi_co)
  ))
}

#' Estimate Complier CDFs Using the Mixture Approach
#'
#' @param cells A list containing the empirical CDFs of `Y` in each
#'   `(Z, D*)` cell, as returned by `cell_cdfs()`.
#' @param q1 Probability of observed treatment assignment (`D* = 1`)
#'   given `Z = 1`, i.e., q_1 = P(D* = 1 | Z = 1).
#' @param q0 Probability of observed treatment assignment (`D* = 1`)
#'   given `Z = 0`, i.e., q_0 = P(D* = 1 | Z = 0).
#' @param se Sensitivity of the misclassified treatment indicator,
#'   i.e., P(D* = 1 | D = 1).
#' @param sp Specificity of the misclassified treatment indicator,
#'   i.e., P(D* = 0 | D = 0).
#'
#' @return A list containing the estimated complier CDFs for
#'   `D = 1` (`F1`) and `D = 0` (`F0`), along with the estimated
#'   proportions of always-takers (`phi_at`), never-takers (`phi_nt`),
#'   and compliers (`phi_co`).
estimate_mixture <- function(cells, q1, q0, se, sp) {
  p_from_q <- function(q) (q - (1 - sp)) / (se + sp - 1)
  p_1 <- p_from_q(q1); p_0 <- p_from_q(q0)
  
  pi1_1 <- se * p_1 / q1; pi0_1 <- sp * (1 - p_1) / (1 - q1)
  pi1_0 <- se * p_0 / q0; pi0_0 <- sp * (1 - p_0) / (1 - q0)
  Delta_1 <- pi1_1 + pi0_1 - 1
  Delta_0 <- pi1_0 + pi0_0 - 1
  lambda <- (p_1 - p_0) / p_1
  tau    <- (p_1 - p_0) / (1 - p_0)
  
  with(cells, list(
    F1 = ((pi0_1 * F11 - (1 - pi1_1) * F10) / Delta_1 -
            (1 - lambda) * (pi0_0 * F01 - (1 - pi1_0) * F00) / Delta_0) / lambda,
    F0 = ((pi1_0 * F00 - (1 - pi0_0) * F01) / Delta_0 +
            (1 - tau) * ((1 - pi0_1) * F11 - pi1_1 * F10) / Delta_1) / tau,
    phi = c(phi_at = p_0, phi_nt = 1 - p_1, phi_co = p_1 - p_0)
  ))
}

#' Estimate Naive and Mixture-Based Complier CDFs Before and After
#' Rearrangement and Truncation
#' @param Y A numeric vector of outcome observations.
#' @param Z A binary vector of instrument assignment.
#' @param Dstar A binary vector of observed-misclassified treatment status.
#' @param grid A numeric vector of evaluation points.
#' @param se Sensitivity of the misclassified treatment indicator,
#'   i.e., P(D* = 1 | D = 1).
#' @param sp Specificity of the misclassified treatment indicator,
#'   i.e., P(D* = 0 | D = 0).
#'
#' @return A list containing the estimated complier CDFs (`cdf`) for
#'   both treatment arms, using the naive and mixture approaches,
#'   before and after rearrangement and truncation, and the estimated
#'   principal stratum proportions (`phi`) for both approaches.
estimate_all <- function(Y, Z, Dstar, grid, se, sp) {
  cells <- cell_cdfs(Y, Z, Dstar, grid)
  q1 <- mean(Dstar[Z == 1]); q0 <- mean(Dstar[Z == 0])
  nv <- estimate_naive(cells, q1, q0)
  mx <- estimate_mixture(cells, q1, q0, se, sp)
  
  raw <- rbind(naive1 = nv$F1, mix1 = mx$F1, naive0 = nv$F0, mix0 = mx$F0)
  rr  <- t(apply(raw, 1, function(v) rearrange_n_truncate(grid, v)))
  rownames(rr) <- paste0(rownames(raw), "_rr")
  
  list(cdf = rbind(raw, rr),
       phi = rbind(naive = nv$phi, mixture = mx$phi))
}

# =====================================================
# Prepare DataFrames for plotting
# =====================================================
#' Expand CDF Vectors into an Estimator-Specific Matrix
#'
#' @param v1 A numeric vector of CDF values for the treated arm.
#' @param v0 A numeric vector of CDF values for the untreated arm.
#' @param v1_rr A numeric vector of rearranged CDF values for the treated
#'   arm. Defaults to `v1`.
#' @param v0_rr A numeric vector of rearranged CDF values for the untreated
#'   arm. Defaults to `v0`.
#'
#' @return A matrix with eight rows, one for each estimator defined in
#'   `ALL_NAMES`, containing the corresponding CDF values.
expand_by_arm <- function(v1, v0, v1_rr = v1, v0_rr = v0) {
  out <- rbind(v1, v1, v0, v0, v1_rr, v1_rr, v0_rr, v0_rr)
  dimnames(out) <- list(ALL_NAMES, NULL)
  out
}
#' Add Estimator Labels to a Data Frame
#'
#' @param df A data frame containing an `estimator` column.
#'
#' @return The input data frame with three additional columns:
#'   `version` (raw or rearranged), `method` (naive or mixture),
#'   and `arm` (treated or untreated complier CDF).
label_estimators <- function(df) {
  df$version <- ifelse(grepl("_rr$", df$estimator), "rearranged", "raw")
  df$method  <- ifelse(grepl("^naive", df$estimator), "naive", "mixture")
  df$arm     <- ifelse(grepl("1", df$estimator), "F_co^(1)", "F_co^(0)")
  df
}
#' Convert Complier CDF Labels to Plotting Expressions
#'
#' @param x A character vector of complier CDF labels.
#'
#' @return A character vector containing the corresponding plotmath
#'   expressions for the treated and untreated complier CDFs.
arm_label <- function(x) {
  ifelse(grepl("\\(1\\)", x), "F[co]^{(1)}", "F[co]^{(0)}")
}

# =====================================================
# Metrics
# =====================================================
#' Calculate Estimation Error Metrics Across Simulation Replications
#'
#' @param res An array of estimated CDF values with dimensions
#'   (number of estimators, number of grid points, number of replications).
#' @param truth A matrix of true CDF values, with one row per estimator
#'   and one column per grid point.
#' @param w An optional matrix of weights for the grid points, with the
#'   same dimensions as `truth`. Defaults to uniform weights.
#'
#' @return A data frame containing the following error metrics for each
#'   estimator: sup-norm error (`sup_error`), weighted L1 error
#'   (`L1_error`), weighted L2 error (`L2_error`), mean squared error
#'   (`MSE`), and sup-norm bias (`sup_bias`). The results are also
#'   labeled by arm, method, and version.
calculate_metrics <- function(res, truth, w = NULL) {
  m <- dim(res)[2]
  if (is.null(w)) w <- matrix(1 / m, nrow(truth), m, dimnames = list(rownames(truth), NULL))
  
  out <- do.call(rbind, lapply(dimnames(res)[[1]], function(est) {
    err <- res[est, , ] - truth[est, ]
    wi  <- w[est, ]
    data.frame(
      estimator = est,
      sup_error = mean(apply(abs(err), 2, max)),
      L1_error  = mean(colSums(wi * abs(err))),
      L2_error  = mean(sqrt(colSums(wi * err^2))),
      MSE       = mean(colSums(wi * err^2)),
      sup_bias  = max(abs(rowMeans(err)))
    )
  }))
  out <- label_estimators(out)
  out <- out[order(out$arm, out$version, out$method),
             c("arm", "method", "version", "sup_error", "L1_error", "L2_error", "MSE", "sup_bias")]
  rownames(out) <- NULL
  out
}

#' Extract a Quantile from a CDF
#'
#' @param Fvals A numeric vector of CDF values evaluated on `grid`.
#' @param grid A numeric vector of evaluation points corresponding to
#'   the CDF values in `Fvals`.
#' @param p A probability level between 0 and 1.
#'
#' @return The smallest grid value at which the CDF reaches or exceeds
#'   `p`. Returns `NA` if the CDF does not reach `p` on the grid.
quant_from_cdf <- function(Fvals, grid, p) {
  k <- which(Fvals >= p)[1]
  if (is.na(k)) NA_real_ else grid[k]
}

#' Calculate Quantile Estimates and Bias Across Simulation Replications
#'
#' @param res An array of estimated CDF values with dimensions
#'   (number of estimators, number of grid points, number of replications).
#' @param grid A numeric vector of evaluation points corresponding to
#'   the CDF values in `res` and `truth`.
#' @param probs A numeric vector of quantile probability levels.
#' @param truth A matrix of true CDF values, with one row per estimator
#'   and one column per grid point.
#'
#' @return A data frame containing, for each estimator and probability
#'   level, the true quantile (`true`), mean estimated quantile
#'   (`mean_est`) across replications, bias (`bias`), and number of 
#'   missing quantile estimates (`n_NA`). The results are also labeled 
#'   by arm, method, and version.
quantile_table <- function(res, grid, probs, truth) {
  out <- do.call(rbind, lapply(dimnames(res)[[1]], function(est) {
    do.call(rbind, lapply(probs, function(p) {
      qh <- apply(res[est, , ], 2, quant_from_cdf, grid = grid, p = p)
      qt <- quant_from_cdf(truth[est, ], grid, p)
      data.frame(estimator = est, p = p, true = qt,
                 mean_est = mean(qh, na.rm = TRUE),
                 bias = mean(qh, na.rm = TRUE) - qt,
                 n_NA = sum(is.na(qh)))
    }))
  }))
  out <- label_estimators(out)
  out <- out[order(out$arm, out$p, out$version, out$method),
             c("arm", "method", "version", "p", "true", "mean_est", "bias", "n_NA")]
  rownames(out) <- NULL
  out
}

# =====================================================
# Monotonicity diagnostics
# =====================================================
#' Check Monotonicity of an Estimated CDF
#'
#' @param F A numeric vector of CDF values evaluated on an ordered grid.
#' @param tol A numerical tolerance for identifying monotonicity violations.
#'   Defaults to 1e-10.
#'
#' @return A data frame containing whether any monotonicity violations
#'   were detected (`Violated`), the number of violations
#'   (`N_violations`), the minimum increment between consecutive CDF
#'   values (`Minimum_increment`), and the maximum absolute increment
#'   (`Maximum_increment_abs`).
check_monotone <- function(F, tol = 1e-10) {
  d <- diff(F)
  data.frame(Violated = any(d < -tol), N_violations = sum(d < -tol),
             Minimum_increment = round(min(d), 6),
             Maximum_increment_abs = round(max(abs(d)), 6))
}

#' Summarize Monotonicity Checks Across Multiple CDF Curves
#'
#' @param curves A matrix of CDF curves, with one curve per row and
#'   evaluation points across columns.
#'
#' @return A data frame containing the monotonicity check results for
#'   each curve, including the curve name, whether monotonicity
#'   violations were detected, the number of violations, the minimum
#'   increment, and the maximum absolute increment.
monotone_table <- function(curves) {
  do.call(rbind, lapply(rownames(curves), function(nm)
    cbind(Curve = nm, check_monotone(curves[nm, ]))))
}

# =====================================================
# Plots
# =====================================================
#' Plot CDF Estimation Error Metrics Across Multiple Scenarios
#'
#' @param metrics A data frame containing the estimation error metrics
#'   and estimator labels, as returned by `calculate_metrics()`.
#' @param which A character vector specifying the metrics to plot.
#'   Defaults to `sup_error`, `L1_error`, and `L2_error`.
#' @param subtitle An optional character string specifying the plot subtitle.
#' @param title An optional character string specifying the plot title.
#' @param blank An optional data frame containing a column `value` used
#'   to control the y-axis range of the plot. Defaults to `NULL`.
#'
#' @return A ggplot object displaying the selected estimation error
#'   metrics by estimation method, version, and complier arm.
plot_metrics <- function(metrics,
                        which = c("sup_error", "L1_error", "L2_error"),
                        subtitle = NULL,
                        title = NULL,
                        blank = NULL) { 
  p <- metrics %>%
    pivot_longer(all_of(which), names_to = "metric", values_to = "value") %>%
    mutate(metric  = factor(metric, levels = which),
           arm     = factor(arm_label(arm), levels = c("F[co]^{(1)}", "F[co]^{(0)}")),
           method  = factor(method, levels = c("naive", "mixture")),
           version = factor(version, levels = c("raw", "rearranged")),
           grp     = factor(paste(method, version, sep = "."), levels = names(FILL_MV))) %>%
    ggplot(aes(method, value, fill = grp)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.7,
             colour = "black", linewidth = 0.3) +
    geom_text(aes(label = sprintf("%.3f", value)),
              position = position_dodge(width = 0.90),
              vjust = -0.4, size = 2.6) +
    facet_grid(metric ~ arm, scales = "free_y", labeller = labeller(arm = label_parsed)) +
    scale_fill_manual(values = FILL_MV, labels = FILL_MV_LABELS, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.25)),
                       breaks = scales::breaks_pretty(n = 3)) +
    guides(fill = guide_legend(nrow = 1)) +
    labs(x = NULL, y = "Error", title = title, subtitle = subtitle) +
    theme(plot.title     = element_text(size = 10, face = "bold"),
          plot.subtitle  = element_text(size = 8),
          strip.text.x   = element_text(size = 7.5, margin = margin(1, 1, 1, 1)),
          strip.text.y     = element_text(size = 8, margin = margin(2, 2, 2, 2)),
          strip.background = element_rect(fill = "grey95"))
  
  if (!is.null(blank))
    p <- p + geom_blank(data = blank, aes(y = value), inherit.aes = FALSE)
  p
}

#' Plot CDF Estimation Error Metrics panel
#'
#' @param metrics_list A list of data frames containing the estimation
#'   error metrics and estimator labels, as returned by `calculate_metrics()`.
#' @param subtitles An optional list of character strings specifying
#'   the subtitle for each panel. Defaults to `NULL`.
#' @param reps Number of Monte Carlo replications used to obtain the
#'   average estimates.
#' @param ncol Number of columns in the plot layout. Defaults to 2.
#' @param which A character vector specifying the metrics to plot.
#'   Defaults to `sup_error`, `L1_error`, and `L2_error`.
#'
#' @return A combined ggplot object displaying the selected estimation
#'   error metrics across multiple scenarios, with a shared legend.
plot_metrics_panel <- function(metrics_list, subtitles = NULL, reps, ncol = 2,
                               which = c("sup_error", "L1_error", "L2_error")) {
  if (is.null(subtitles)) subtitles <- vector("list", length(metrics_list))
  
  # common upper limit per metric across ALL scenarios
  blank <- bind_rows(metrics_list) %>%
    pivot_longer(all_of(which), names_to = "metric", values_to = "value") %>%
    group_by(metric) %>%
    summarise(lo = 0, hi = max(value), .groups = "drop") %>%
    pivot_longer(c(lo, hi), values_to = "value") %>%
    mutate(metric = factor(metric, levels = which))
  
  plots <- Map(function(m, s) plot_metrics(m, which = which, subtitle = s, blank = blank),
               metrics_list, subtitles)
  patchwork::wrap_plots(plots, ncol = ncol, guides = "collect") +
    patchwork::plot_annotation(
      title = paste0("Average CDF estimation error | average over ", reps, " replications"),
      theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5))) &
    theme(legend.position   = "bottom",
          legend.text       = element_text(size = 7),
          legend.key.size   = unit(0.35, "cm"),
          legend.key.height = unit(0.3, "cm"),
          legend.spacing.x  = unit(0.15, "cm"),
          legend.margin     = margin(0, 0, 0, 0),
          legend.box.margin = margin(-4, 0, 0, 0))
}

#' Create Plot Labels from Simulation Parameters
#'
#' @param pi0 Probability of a true negative classification,
#'   i.e., π_0 = P(D = 0 | D* = 0).
#' @param pi1 Probability of a true positive classification,
#'   i.e., π_1 = P(D = 1 | D* = 1).
#' @param p1 Optional probability of treatment assignment (`D = 1`)
#'   given `Z = 1`. If provided, `p0` is also included in the label.
#' @param p0 Optional probability of treatment assignment (`D = 1`)
#'   given `Z = 0`. Used when `p1` is provided.
#' @param reps Number of Monte Carlo replications. Defaults to `NULL`.
#'
#' @return A parsed plotmath expression containing the specified
#'   simulation parameters and, if provided, the number of replications.
param_label <- function(pi0, pi1, p1 = NULL, p0 = NULL, reps = NULL) {
  txt <- sprintf("pi[0]==%.2f~~pi[1]==%.2f", pi0, pi1)
  if (!is.null(p1))   txt <- paste0(txt, sprintf("~~p[1]==%.2f~~p[0]==%.2f", p1, p0))
  if (!is.null(reps)) txt <- paste0(txt, sprintf("~~'|'~~'average over %d replications'", reps))
  parse(text = txt)
}


#' Plot Estimated and True Complier Quantiles
#'
#' @param qt A data frame containing true and mean estimated quantiles,
#'   along with their probability levels, estimation methods, versions,
#'   and complier arms, as returned by `quantile_table()`.
#' @param subtitle An optional character string specifying the plot subtitle.
#' @param title A character string specifying the plot title.
#'   Defaults to `"Estimated vs true quantiles"`.
#' @param blank An optional data frame containing a column `y` used to
#'   control the y-axis range of the plot. Defaults to `NULL`.
#'
#' @return A ggplot object comparing mean estimated quantiles with
#'   their true values across quantile levels, methods, versions,
#'   and complier arms.
plot_quantiles <- function(qt, subtitle = NULL, title = "Estimated vs true quantiles",
                           blank = NULL) {  
  qt <- qt %>% mutate(arm = factor(arm_label(arm), levels = c("F[co]^{(1)}", "F[co]^{(0)}")),
                      p_f = factor(paste0(100 * p, "%"), levels = paste0(100 * sort(unique(p)), "%")))
  true_df <- qt %>% distinct(arm, p_f, true)
  p <- ggplot(qt, aes(x = p_f)) +
    geom_errorbar(data = true_df, aes(ymin = true, ymax = true, linetype = "True"),
                  width = 0.85, colour = "black", linewidth = 0.9) +
    geom_point(aes(y = mean_est, colour = method, shape = version),
               position = position_dodge(width = 0.6), size = 3) +
    facet_wrap(~ arm, scales = "free_y", labeller = label_parsed) +
    scale_colour_manual(values = COL_METHOD, name = NULL) +
    scale_shape_manual(values = c(raw = 16, rearranged = 17),
                       labels = VERSION_LABELS, name = NULL) +
    scale_linetype_manual(values = c(True = "solid"), name = NULL) +
    labs(x = "Quantile level", y = "Mean estimated quantile",
         title = title, subtitle = subtitle) +
    theme(plot.title = element_text(size = 10, face = "bold"),
          plot.subtitle = element_text(size = 8))
  if (!is.null(blank))
    p <- p + geom_blank(data = blank, aes(y = y), inherit.aes = FALSE)
  p
}

#' Plot Bias of Estimated Complier Quantiles
#'
#' @param qt A data frame containing quantile estimates and their biases,
#'   along with probability levels, estimation methods, versions,
#'   and complier arms, as returned by `quantile_table()`.
#' @param subtitle An optional character string specifying the plot subtitle.
#' @param title A character string specifying the plot title.
#'   Defaults to `"Bias of estimated quantiles"`.
#' @param ylim An optional numeric vector of length two specifying the
#'   lower and upper limits of the displayed y-axis. Defaults to `NULL`.
#'
#' @return A ggplot object displaying quantile estimation bias across
#'   probability levels, methods, versions, and complier arms.
plot_quantile_bias <- function(qt, subtitle = NULL, title = "Bias of estimated quantiles",
                               ylim = NULL) { 
  qt <- qt %>% mutate(arm = factor(arm_label(arm), levels = c("F[co]^{(1)}", "F[co]^{(0)}")),
                      p_f = factor(paste0(100 * p, "%"), levels = paste0(100 * sort(unique(p)), "%")))
  p <- ggplot(qt, aes(p_f, bias, colour = method, shape = version)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_point(position = position_dodge(width = 0.6), size = 3) +
    facet_wrap(~ arm, labeller = label_parsed) +
    scale_colour_manual(values = COL_METHOD, name = NULL) +
    scale_shape_manual(values = c(raw = 16, rearranged = 17), name = NULL) +
    labs(x = "Quantile level", y = "Bias",
         title = title, subtitle = subtitle) +
    theme(plot.title = element_text(size = 10, face = "bold"),
          plot.subtitle = element_text(size = 8))
  if (!is.null(ylim)) p <- p + coord_cartesian(ylim = ylim)
  p
}

#' Combine Multiple Plots with a Shared Legend and Common Title
#'
#' @param plots A list of ggplot objects to combine.
#' @param title A character string specifying the common plot title.
#' @param ncol Number of columns in the plot layout. Defaults to 2.
#'
#' @return A combined patchwork plot with a shared legend and common title.
combine_panel <- function(plots, title, ncol = 2) {
  patchwork::wrap_plots(plots, ncol = ncol, guides = "collect") +
    patchwork::plot_annotation(
      title = title,
      theme = theme(plot.title = element_text(size = 16, face = "bold", hjust = 0.5))) &
    theme(legend.position   = "bottom",
          legend.text       = element_text(size = 7),
          legend.key.size   = unit(0.35, "cm"),
          legend.key.height = unit(0.3, "cm"),
          legend.spacing.x  = unit(0.15, "cm"),
          legend.margin     = margin(0, 0, 0, 0),
          legend.box.margin = margin(-4, 0, 0, 0))
}

#' Plot Quantile Estimates Across Multiple Scenarios
#'
#' @param qt_list A list of data frames containing quantile estimates
#'   and their true values, as returned by `quantile_table()`,
#'   with one data frame per scenario.
#' @param subtitles An optional list of character strings specifying
#'   the subtitle for each panel. Defaults to `NULL`.
#' @param reps Number of Monte Carlo replications used to obtain the
#'   average estimates.
#' @param ncol Number of columns in the plot layout. Defaults to 2.
#'
#' @return A combined ggplot object comparing estimated and true
#'   complier quantiles across scenarios, with a shared legend.
plot_quantiles_panel <- function(qt_list, subtitles = NULL, reps, ncol = 2) {
  if (is.null(subtitles)) subtitles <- vector("list", length(qt_list))
  
  blank <- bind_rows(qt_list) %>%
    mutate(arm = factor(arm_label(arm), levels = c("F[co]^{(1)}", "F[co]^{(0)}"))) %>%
    group_by(arm) %>%
    summarise(lo = min(c(true, mean_est), na.rm = TRUE),
              hi = max(c(true, mean_est), na.rm = TRUE), .groups = "drop") %>%
    pivot_longer(c(lo, hi), values_to = "y")
  
  plots <- Map(function(q, s) plot_quantiles(q, subtitle = s, title = NULL, blank = blank),
               qt_list, subtitles)
  combine_panel(plots, paste0("Estimated vs true quantiles | average over ", reps, " replications"), ncol)
}

#' Plot Quantile Estimation Bias Across Multiple Scenarios
#'
#' @param qt_list A list of data frames containing quantile estimates
#'   and their biases, as returned by `quantile_table()`,
#'   with one data frame per scenario.
#' @param subtitles An optional list of character strings specifying
#'   the subtitle for each panel. Defaults to `NULL`.
#' @param reps Number of Monte Carlo replications used to obtain the
#'   average estimates.
#' @param ncol Number of columns in the plot layout. Defaults to 2.
#'
#' @return A combined ggplot object displaying quantile estimation
#'   bias across scenarios, with a shared legend.
plot_quantile_bias_panel <- function(qt_list, subtitles = NULL, reps, ncol = 2) {
  if (is.null(subtitles)) subtitles <- vector("list", length(qt_list))
  
  rng  <- range(c(0, unlist(lapply(qt_list, `[[`, "bias"))), na.rm = TRUE)
  ylim <- rng + c(-1, 1) * 0.05 * diff(rng)       # 5% padding
  
  plots <- Map(function(q, s) plot_quantile_bias(q, subtitle = s, title = NULL, ylim = ylim),
               qt_list, subtitles)
  combine_panel(plots, paste0("Bias of estimated quantiles | average over ", reps, " replications"), ncol)
}




#' Plot Average Estimated Complier CDFs
#'
#' @param res An array of estimated CDF values with dimensions
#'   (number of estimators, number of grid points, number of replications).
#' @param grid A numeric vector of evaluation points corresponding to
#'   the CDF values in `res` and `truth`.
#' @param truth A matrix of true CDF values, with one row per estimator
#'   and one column per grid point.
#' @param truth_label A character string specifying the legend label
#'   for the true CDFs. Defaults to `"True"`.
#' @param subtitle An optional character string specifying the plot subtitle.
#'
#' @return A ggplot object displaying the true CDFs and average estimated
#'   CDFs obtained using the naive and mixture approaches, before and
#'   after rearrangement, for both complier arms.
plot_mean_cdfs <- function(res, grid, truth, truth_label = "True", subtitle = NULL) {
  est_mean <- apply(res, c(1, 2), mean, na.rm = TRUE)
  build <- function(suffix, version) {
    bind_rows(lapply(c("1", "0"), function(a) data.frame(
      x = grid, arm = a, version = version,
      True    = truth[paste0("naive", a, suffix), ],
      Naive   = est_mean[paste0("naive", a, suffix), ],
      Mixture = est_mean[paste0("mix", a, suffix), ])))
  }
  df <- bind_rows(build("", "raw"), build("_rr", "rearranged")) %>%
    pivot_longer(c(True, Naive, Mixture), names_to = "Method", values_to = "CDF") %>%
    mutate(arm = factor(ifelse(arm == "1", "F[co]^{(1)}", "F[co]^{(0)}"),
                        levels = c("F[co]^{(1)}", "F[co]^{(0)}")),
           version = factor(version, levels = c("raw", "rearranged")),
           Method  = factor(Method, levels = c("True", "Naive", "Mixture")))
  labs_m <- c(True = truth_label, Naive = "Naive (D*)", Mixture = "Mixture (D*)")
  ggplot(df, aes(x, CDF, colour = Method, linetype = Method)) +
    geom_line(linewidth = 0.9) +
    facet_grid(version ~ arm,
               labeller = labeller(arm = label_parsed, version = VERSION_LABELS)) +
    scale_colour_manual(values = c(True = "darkturquoise", Naive = "purple", Mixture = "deeppink"),
                        labels = labs_m) +
    scale_linetype_manual(values = c(True = "solid", Naive = "dotted", Mixture = "dashed"),
                          labels = labs_m) +
    labs(x = "Y", y = "CDF", title = "Average estimated complier CDFs", subtitle = subtitle) +
    theme(legend.title     = element_text(size = 12),
          legend.text      = element_text(size = 12),   
          legend.key.width = unit(1.4, "cm"))           
}