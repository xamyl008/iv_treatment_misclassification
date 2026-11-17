source("./functions_shared.R")
source("./functions_simulation.R")

# ---- Define simulation scenarios ----
# Scenarios determine the instrument strength and the 
# classification accuracy parameters (pi0, pi1). 
# Their order determines the panel order.
scenarios <- data.frame(
  strength = c("strong", "strong", "medium", "medium"),
  pi0      = c(0.85, 0.75, 0.85, 0.75),
  pi1      = c(0.90, 0.80, 0.90, 0.80),
  stringsAsFactors = FALSE
)
scenarios$label <- sprintf("%s, pi0 = %.2f, pi1 = %.2f",
                           scenarios$strength, scenarios$pi0, scenarios$pi1)

# ---- Common setup ----
n_param <- 10000
grid  <- seq(-7, 7, length.out = 2000)
probs <- c(0.25, 0.75, 0.90) # Quantiles levels
mu    <- sim_params()$mu

F1 <- pnorm(grid, mu["co1"]); F0 <- pnorm(grid, mu["co0"])
w1 <- diff(c(0, F1)); w1 <- w1 / sum(w1)
w0 <- diff(c(0, F0)); w0 <- w0 / sum(w0)
truth   <- expand_by_arm(F1, F0)
weights <- expand_by_arm(w1, w0)

# ---- Monte Carlo simulations across scenarios ----
metrics_list <- vector("list", nrow(scenarios))
subtitles    <- vector("list", nrow(scenarios))
qt_list      <- vector("list", nrow(scenarios))

R <- 1000
for (s in seq_len(nrow(scenarios))) {
  sc  <- scenarios[s, ]
  par <- sim_params(strength = sc$strength, pi0 = sc$pi0, pi1 = sc$pi1)
  sub <- param_label(sc$pi0, sc$pi1, par$p1, par$p0, reps = R)           # other plots
  subtitles[[s]] <- param_label(sc$pi0, sc$pi1, par$p1, par$p0)          # error panel
  
  set.seed(1)
  res <- run_mc_sim(n = n_param, R = R, par = par, grid = grid)
  
  # Calculate estimation error metrics and remove the sup-norm bias.
  metrics_list[[s]] <- calculate_metrics(res, truth, weights) %>% select(-sup_bias)
  cat("\n====", sc$label, "====\n")
  print(round_tbl(metrics_list[[s]]))
  # Estimate quantiles and summarize their performance across replications.
  qt_list[[s]] <- quantile_table(res, grid, probs, truth)
  print(round_tbl(qt_list[[s]]))
  # Plot the true CDFs and average estimated CDFs.
  print(plot_mean_cdfs(res, grid, truth, truth_label = "True", subtitle = sub))
  # Monotonicity checks
  print(monotone_table(apply(res, c(1, 2), mean)))
}
# Plots of metrics and quantiles panels
p_panel <- plot_metrics_panel(metrics_list, subtitles, reps = R, ncol = 2)
print(p_panel)
p_quant_panel <- plot_quantiles_panel(qt_list, subtitles, reps = R, ncol = 2)
print(p_quant_panel)
p_qbias_panel <- plot_quantile_bias_panel(qt_list, subtitles, reps = R, ncol = 2)
print(p_qbias_panel)

