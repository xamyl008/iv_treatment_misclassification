source("./functions_shared.R")
source("./functions_real_data.R")

# ---- Load data and define simulation settings ----
merged_data <- load_oregon("./Data/oregonhie_merged_data.RData")
n_rep <- 1000
probs <- c(0.25, 0.75, 0.90) # Quantiles levels

# Classification accuracy scenarios
pis <- data.frame(pi0 = c(0.85, 0.75), pi1 = c(0.90, 0.80))
pis$label <- sprintf("pi0 = %.2f, pi1 = %.2f", pis$pi0, pis$pi1)

grid   <- seq(min(merged_data$Y), max(merged_data$Y), length.out = 200)
breaks <- seq(min(merged_data$Y), max(merged_data$Y), length.out = 31)

# ---- Benchmark (true D); does not depend on pi ----
bench <- estimate_benchmark(merged_data, grid)
truth <- expand_by_arm(bench$F1, bench$F0, bench$F1_rr, bench$F0_rr)

# ---- Descriptive plots: true D ----
print(plot_hist_cells(hist_counts(merged_data$Y, merged_data$Z, merged_data$D, breaks), "D",
                      "Distribution of Mental Health by Lottery (Z) and Medicaid Enrollment (D)"))
n_true <- count_cells(merged_data$Z, merged_data$D, "D")
print(plot_counts(n_true, "Counts by Lottery Status (Z) and Medicaid Enrollment (D)",
                  "Number of Individuals", paste("Total observations:", nrow(merged_data))))

# ---- Monte Carlo analysis using the misclassified treatment indicator (D*) ----
metrics_list <- vector("list", nrow(pis))

for (k in seq_len(nrow(pis))) {
  pi0 <- pis$pi0[k]; pi1 <- pis$pi1[k]; lab <- pis$label[k]
  sub <- param_label(pi0, pi1, reps = n_rep)
  
  set.seed(1)
  sesp <- se_sp_from_eta(mean(merged_data$D), pi0, pi1) # Calculate (se, sp) for generating D*.
  se <- sesp[["se"]]; sp <- sesp[["sp"]]
  Dstar_reps <- generate_Dstar_reps(merged_data$D, se, sp, n_rep)
  
  # ---- Realized se and sp across replications ----
  D <- merged_data$D
  se_hat <- colMeans(Dstar_reps[D == 1, , drop = FALSE])
  sp_hat <- 1 - colMeans(Dstar_reps[D == 0, , drop = FALSE])
  cat("\n====", lab, "====\n")
  cat(sprintf("true se = %.4f | true sp = %.4f\n", se, sp))
  cat(sprintf("mean se_hat = %.4f (sd %.4f) | mean sp_hat = %.4f (sd %.4f)\n",
              mean(se_hat), sd(se_hat), mean(sp_hat), sd(sp_hat)))
  
  out <- run_mc_real(merged_data, Dstar_reps, grid, se, sp, breaks)
  
  # Descriptive plots: D* (averaged)
  hist_avg <- out$hist %>% group_by(Z, D, midpoint) %>%
    summarise(count = mean(count), .groups = "drop")
  print(plot_hist_cells(hist_avg, "D*",
                        "Average Distribution of Mental Health by Lottery (Z) and Misclassified Treatment (D*)",
                        "Average Count", sub))
  print(plot_counts(rowMeans(out$counts),
                    "Average Counts by Lottery Status (Z) and Misclassified Treatment (D*)",
                    "Average Number of Individuals", sub, digits = 2))
  
  print(plot_mean_cdfs(out$res, grid, truth, truth_label = "Benchmark: true D", subtitle = sub))
  
  # Metrics 
  metrics_list[[k]] <- calculate_metrics(out$res, truth)   # uniform weights on the grid
  cat("\n====", lab, "====\n")
  print(round_tbl(metrics_list[[k]]))
  
  # Quantile table only (no plots)
  print(round_tbl(quantile_table(out$res, grid, probs, truth)))
  
  # Class proportions
  phi_results <- phi_table(bench$phi, out$phi)
  print(phi_results)
  print(plot_phi(phi_results, n_rep, subtitle = sub))
  
  # Monotonicity checks
  curves <- rbind(apply(out$res, c(1, 2), mean),
                  `rownames<-`(truth, paste0("benchmark_", ALL_NAMES)))
  print(monotone_table(curves))
}

# ---- Plots of metrics panels ----
subtitles <- lapply(seq_len(nrow(pis)), function(k)
  param_label(pis$pi0[k], pis$pi1[k]))
p_panel <- plot_metrics_panel(metrics_list, subtitles, reps = n_rep, ncol = 2,
                              which = c("sup_error", "MSE"))
print(p_panel)
