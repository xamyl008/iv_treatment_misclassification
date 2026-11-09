source("./functions_shared.R")
source("./functions_real_data.R")

# ---- Data and parameters ----
merged_data <- load_oregon("./Data/oregonhie_merged_data.RData")
pi0 <- 0.85; pi1 <- 0.90      # π_0 = P(D = 0| D* = 0), π_1 = P(D = 1| D* = 1)
n_rep <- 1000                 # Number of Monte Carlo replications
probs <- c(0.25, 0.75, 0.90)  # quantiles of interest

set.seed(1)
# Calculate sensitivity and specificity using the observed treatment
sesp <- se_sp_from_eta(mean(merged_data$D), pi0, pi1)
se <- sesp[["se"]]; sp <- sesp[["sp"]]
# Generate replications of the misclassified treatment indicator.
Dstar_reps <- generate_Dstar_reps(merged_data$D, se, sp, n_rep)

# outcome evaluation grid
grid   <- seq(min(merged_data$Y), max(merged_data$Y), length.out = 200)
breaks <- seq(min(merged_data$Y), max(merged_data$Y), length.out = 31)

# ---- Benchmark (true D) ----
bench <- estimate_benchmark(merged_data, grid)
truth <- expand_by_arm(bench$F1, bench$F0, bench$F1_rr, bench$F0_rr)

# ---- Descriptive plots: true D ----
print(plot_hist_cells(hist_counts(merged_data$Y, merged_data$Z, merged_data$D, breaks), "D",
                      "Distribution of Mental Health by Lottery (Z) and Medicaid Enrollment (D)"))
n_true <- count_cells(merged_data$Z, merged_data$D, "D")
print(plot_counts(n_true, "Counts by Lottery Status (Z) and Medicaid Enrollment (D)",
                  "Number of Individuals", paste("Total observations:", nrow(merged_data))))

# ---- Monte Carlo over D* ----
out <- run_mc_real(merged_data, Dstar_reps, grid, se, sp, breaks)

# ---- Descriptive plots: D* (averaged) ----
hist_avg <- out$hist %>% group_by(Z, D, midpoint) %>% summarise(count = mean(count), .groups = "drop")
print(plot_hist_cells(hist_avg, "D*", "Average Distribution of Mental Health by Lottery (Z) and Misclassified Treatment (D*)",
                      "Average Count", paste("Average across", n_rep, "realizations")))
print(plot_counts(rowMeans(out$counts), "Average Counts by Lottery Status (Z) and Misclassified Treatment (D*)",
                  "Average Number of Individuals", paste("Average across", n_rep, "realizations"), digits = 2))

# ---- CDFs, metrics, quantiles ----
print(plot_mean_cdfs(out$res, grid, truth, truth_label = "Benchmark: true D"))

metrics <- calculate_metrics(out$res, truth)       # uniform weights on the grid
print(round_tbl(metrics))
print(plot_metrics(metrics, which = c("sup_error", "MSE"),
                   subtitle = paste("Average across", n_rep, "realizations")))

qt <- quantile_table(out$res, grid, probs, truth)
print(round_tbl(qt))

# ---- Class proportions ----
phi_results <- phi_table(bench$phi, out$phi)
print(phi_results)
print(plot_phi(phi_results, n_rep))

# ---- Monotonicity checks ----
curves <- rbind(apply(out$res, c(1, 2), mean), `rownames<-`(truth, paste0("benchmark_", ALL_NAMES)))
print(monotone_table(curves))