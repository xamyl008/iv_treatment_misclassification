source("./functions_shared.R")
source("./functions_simulation.R")

# ---- Setup ----
par  <- sim_params(strength = "medium", pi0 = 0.75, pi1 = 0.80)  # "strong" / "weak"
grid <- seq(-7, 7, length.out = 2000)
probs <- c(0.25, 0.75, 0.90)

F1 <- pnorm(grid, par$mu["co1"]); F0 <- pnorm(grid, par$mu["co0"])
w1 <- diff(c(0, F1)); w1 <- w1 / sum(w1)
w0 <- diff(c(0, F0)); w0 <- w0 / sum(w0)
truth   <- expand_by_arm(F1, F0)
weights <- expand_by_arm(w1, w0)

# ---- Monte Carlo ----
set.seed(1)
res <- run_mc_sim(n = 2000, R = 1000, par = par, grid = grid)

# ---- Metrics ----
# ---- Metrics ----
metrics <- calculate_metrics(res, truth, weights)
print(round_tbl(metrics))
print(plot_metrics(metrics))

# ---- Quantiles ----
qt <- quantile_table(res, grid, probs, truth)
print(round_tbl(qt))
print(plot_quantiles(qt))
print(plot_quantile_bias(qt))

# ---- Mean CDFs ----
print(plot_mean_cdfs(res, grid, truth, truth_label = "True"))

# ---- Monotonicity ----
print(monotone_table(apply(res, c(1, 2), mean)))

