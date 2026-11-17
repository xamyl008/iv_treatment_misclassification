# =====================================================
# Read Data
# =====================================================
#' Load the Oregon Health Insurance Experiment Data
#'
#' @param path A character string specifying the path to the data file.
#'
#' @return A data frame containing the `merged_data` dataset, with
#'   the labels removed from the true treatment indicator (`D`) and
#'   its values converted to numeric.
load_oregon <- function(path) {
  e <- new.env(); load(path, envir = e)
  d <- e$merged_data
  d$D <- as.numeric(haven::zap_labels(d$D))
  d
}

#' Generate Replications of a Misclassified Treatment Indicator
#'
#' @param D A binary numeric vector of true treatment indicators.
#' @param se Sensitivity of the misclassified treatment indicator,
#'   i.e., P(D* = 1 | D = 1).
#' @param sp Specificity of the misclassified treatment indicator,
#'   i.e., P(D* = 0 | D = 0).
#' @param n_rep Number of replications to generate.
#'
#' @return A matrix with `length(D)` rows and `n_rep` columns.
#'   Each column contains an independent replication of `Dstar`,
#'   where D*_i follows a Bernoulli distribution with probability
#'   se if D_i = 1 and 1 - sp if D_i = 0.
generate_Dstar_reps <- function(D, se, sp, n_rep) {
  replicate(n_rep, rbinom(length(D), 1, ifelse(D == 1, se, 1 - sp)))
}

# =====================================================
# Estimation
# =====================================================
#' Estimate Benchmark Complier CDFs Using the True Treatment Indicator
#'
#' @param data A data frame containing the outcome (`Y`), instrument
#'   (`Z`), and true treatment indicator (`D`).
#' @param grid A numeric vector of evaluation points at which the CDFs
#'   are computed.
#'
#' @return A list containing the benchmark naive complier CDF estimates
#'   for `D = 1` (`F1`) and `D = 0` (`F0`), their rearranged and
#'   truncated versions (`F1_rr` and `F0_rr`), and the estimated
#'   proportions of always-takers, never-takers, and compliers (`phi`).
estimate_benchmark <- function(data, grid) {
  cells <- cell_cdfs(data$Y, data$Z, data$D, grid)
  nv <- estimate_naive(cells, mean(data$D[data$Z == 1]), mean(data$D[data$Z == 0]))
  list(F1 = nv$F1, F0 = nv$F0,
       F1_rr = rearrange_n_truncate(grid, nv$F1),
       F0_rr = rearrange_n_truncate(grid, nv$F0),
       phi = nv$phi)
}

# =====================================================
# Plotting
# =====================================================
CELL_COLORS <- c("darkturquoise", "deeppink", "darkolivegreen1", "purple")
#' Count Observations in Each (Z, D) Cell
#'
#' @param Z A binary vector of instrument assignments.
#' @param D A binary vector of treatment indicators.
#' @param dlab A character string specifying the label used for the
#'   treatment indicator in the returned names. Defaults to `"D"`.
#'
#' @return A named numeric vector containing the number of observations
#'   in each of the four `(Z, D)` cells.
count_cells <- function(Z, D, dlab = "D") {
  setNames(c(sum(Z == 0 & D == 0), sum(Z == 0 & D == 1), sum(Z == 1 & D == 0), sum(Z == 1 & D == 1)),
           c(paste0("Z=0, ", dlab, "=0"), paste0("Z=0, ", dlab, "=1"),
             paste0("Z=1, ", dlab, "=0"), paste0("Z=1, ", dlab, "=1")))
}

#' Calculate Histogram Counts Within Each (Z, D) Cell
#'
#' @param Y A numeric vector of observed outcome values.
#' @param Z A binary vector of instrument assignments.
#' @param D A binary vector of treatment indicators.
#' @param breaks A numeric vector specifying the histogram bin boundaries.
#'
#' @return A data frame containing the histogram counts for each
#'   combination of `Z`, `D`, and outcome bin, along with the midpoint
#'   of each bin.
hist_counts <- function(Y, Z, D, breaks) {
  nb  <- length(breaks) - 1
  bin <- cut(Y, breaks, include.lowest = TRUE, labels = FALSE)
  as.data.frame(table(Z = factor(Z, levels = 0:1), D = factor(D, levels = 0:1),
                      bin = factor(bin, levels = seq_len(nb))), responseName = "count") %>%
    mutate(across(c(Z, D, bin), ~ as.integer(as.character(.x))),
           midpoint = (breaks[bin] + breaks[bin + 1]) / 2)
}

#' Run Monte Carlo Replications Using Real Data
#'
#' @param data A data frame containing the outcome (`Y`), instrument
#'   (`Z`), and true treatment indicator (`D`).
#' @param Dstar_reps A matrix containing replications of the
#'   misclassified treatment indicator (`Dstar`), with one replication
#'   per column.
#' @param grid A numeric vector of evaluation points at which the CDFs
#'   are computed.
#' @param se Sensitivity of the misclassified treatment indicator,
#'   i.e., P(D* = 1 | D = 1).
#' @param sp Specificity of the misclassified treatment indicator,
#'   i.e., P(D* = 0 | D = 0).
#' @param breaks A numeric vector specifying the histogram bin boundaries.
#'
#' @return A list containing the estimated CDFs (`res`), estimated
#'   principal stratum proportions (`phi`), cell counts (`counts`),
#'   and histogram counts within each `(Z, D*)` cell (`hist`),
#'   across all Monte Carlo replications.
run_mc_real <- function(data, Dstar_reps, grid, se, sp, breaks) {
  R <- ncol(Dstar_reps)
  res    <- array(NA_real_, c(8, length(grid), R), dimnames = list(ALL_NAMES, NULL, NULL))
  phi    <- array(NA_real_, c(2, 3, R),
                  dimnames = list(c("naive", "mixture"), c("phi_at", "phi_nt", "phi_co"), NULL))
  counts <- matrix(NA_real_, 4, R)
  hists  <- vector("list", R)
  for (r in seq_len(R)) {
    Ds <- Dstar_reps[, r]
    est <- estimate_all(data$Y, data$Z, Ds, grid, se, sp)
    res[, , r] <- est$cdf
    phi[, , r] <- est$phi
    counts[, r] <- count_cells(data$Z, Ds, "D*")
    hists[[r]] <- hist_counts(data$Y, data$Z, Ds, breaks) %>% mutate(Rep = r)
  }
  rownames(counts) <- names(count_cells(data$Z, Dstar_reps[, 1], "D*"))
  list(res = res, phi = phi, counts = counts, hist = bind_rows(hists))
}

#' Plot Outcome Histograms Within Each (Z, D) Cell
#'
#' @param df A data frame containing histogram counts and bin midpoints,
#'   as returned by `hist_counts()`.
#' @param dlab A character string specifying the label used for the
#'   treatment indicator in the facet labels.
#' @param title A character string specifying the plot title.
#' @param ylab A character string specifying the y-axis label.
#'   Defaults to `"Count"`.
#' @param subtitle An optional character string specifying the plot subtitle.
#'
#' @return A ggplot object displaying the outcome histograms separately
#'   for each combination of `Z` and `D`.
plot_hist_cells <- function(df, dlab, title, ylab = "Count", subtitle = NULL) {
  w <- diff(range(df$midpoint)) / (length(unique(df$midpoint)) - 1)
  df$group <- interaction(df$Z, df$D)
  ggplot(df, aes(midpoint, count, fill = group)) +
    geom_col(width = w, colour = "black", alpha = 0.7) +
    facet_grid(Z ~ D, labeller = labeller(Z = function(x) paste("Z =", x),
                                          D = function(x) paste(dlab, "=", x))) +
    scale_fill_manual(values = setNames(CELL_COLORS, c("0.0", "0.1", "1.0", "1.1"))) +
    guides(fill = "none") +
    labs(x = "Mental Health Score (MCS-8)", y = ylab, title = title, subtitle = subtitle) +
    theme_minimal()
}

#' Plot Observation Counts Across Treatment and Instrument Cells
#'
#' @param counts A numeric vector containing the observation
#'   counts for each cell.
#' @param title A character string specifying the plot title.
#' @param ylab A character string specifying the y-axis label.
#' @param subtitle An optional character string specifying the plot subtitle.
#' @param digits Number of decimal places to display in the count labels.
#'   Defaults to 0.
#'
#' @return A ggplot object displaying the observation counts for each cell.
plot_counts <- function(counts, title, ylab, subtitle = NULL, digits = 0) {
  df <- data.frame(group = factor(names(counts), levels = names(counts)), count = as.numeric(counts))
  ggplot(df, aes(group, count, fill = group)) +
    geom_col(width = 0.7) +
    geom_text(aes(label = round(count, digits)), vjust = -0.3, size = 4.5) +
    scale_fill_manual(values = setNames(CELL_COLORS, names(counts))) +
    labs(title = title, subtitle = subtitle, x = "", y = ylab) +
    theme_minimal(base_size = 13) +
    theme(legend.position = "none", plot.title = element_text(face = "bold"))
}

# =====================================================
# Proportions of Classes and their Plot
# =====================================================
#' Create a Table of Estimated Principal Stratum Proportions
#'
#' @param bench_phi A named numeric vector containing the benchmark
#'   proportions of always-takers, never-takers, and compliers,
#'   estimated using the true treatment indicator.
#' @param phi_arr An array containing the estimated proportions for
#'   the naive and mixture approaches across Monte Carlo replications.
#'
#' @return A data frame comparing the benchmark proportions with the
#'   average naive and mixture estimates, rounded to 3 decimal places.
phi_table <- function(bench_phi, phi_arr) {
  avg <- apply(phi_arr, c(1, 2), mean)
  data.frame(Method = c("Benchmark: true D", "Naive: D*", "Mixture: D*"),
             rbind(bench_phi, avg["naive", ], avg["mixture", ]), row.names = NULL) %>%
    mutate(across(where(is.numeric), ~ round(.x, 3)))
}

#' Plot Average Estimated Principal Stratum Proportions
#'
#' @param phi_results A data frame containing the estimated proportions
#'   of always-takers (`phi_at`), never-takers (`phi_nt`), and compliers
#'   (`phi_co`) for the benchmark, naive, and mixture approaches,
#'   as returned by `phi_table()`.
#' @param n_rep Number of Monte Carlo replications used to obtain the
#'   average estimates.
#' @param subtitle An optional character string specifying the plot subtitle.
#'
#' @return A ggplot object comparing the estimated proportions of
#'   always-takers, never-takers, and compliers across the benchmark,
#'   naive, and mixture approaches.
plot_phi <- function(phi_results, n_rep, subtitle = NULL) {
  lv <- c("Benchmark: true D", "Naive: D*", "Mixture: D*")
  phi_results %>%
    pivot_longer(c(phi_at, phi_nt, phi_co), names_to = "Class", values_to = "Proportion") %>%
    mutate(Class = factor(Class, levels = c("phi_at", "phi_nt", "phi_co"),
                          labels = c("Always-takers", "Never-takers", "Compliers")),
           Method = factor(Method, levels = lv)) %>%
    ggplot(aes(Method, Proportion, fill = Method)) +
    geom_col(width = 0.7) +
    geom_text(aes(label = sprintf("%.3f", Proportion)), vjust = -0.3, size = 3.5) +
    facet_wrap(~ Class, nrow = 1) +
    scale_fill_manual(values = c("Benchmark: true D" = "darkturquoise",
                                 "Naive: D*" = "purple4", "Mixture: D*" = "deeppink")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(title = "Average Class Proportions", subtitle = subtitle,
         x = NULL, y = "Proportion") +
    theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))
}