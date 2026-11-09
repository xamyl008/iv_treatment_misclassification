source("./functions_shared.R")
source("./functions_simulation.R")

# ---- Simulation setup ----
# Define: Instrument strength (weak, medium, strong), and misclassification
# probabilities π_0 = P(D = 0| D* = 0), π_1 = P(D = 1| D* = 1)
par  <- sim_params(strength = "medium", pi0 = 0.75, pi1 = 0.80)
grid <- seq(-7, 7, length.out = 2000)
probs <- c(0.25, 0.75, 0.90) # quantiles of interest

# Compute the true complier CDFs.
# Outcomes follow normal distributions with variance 1 and means mu_co1 and mu_co0.
F1 <- pnorm(grid, par$mu["co1"]); F0 <- pnorm(grid, par$mu["co0"])
# weights for estimation errors
w1 <- diff(c(0, F1)); w1 <- w1 / sum(w1)
w0 <- diff(c(0, F0)); w0 <- w0 / sum(w0)
truth   <- expand_by_arm(F1, F0)
weights <- expand_by_arm(w1, w0)

# ---- Monte Carlo simulation ----
set.seed(1)
res <- run_mc_sim(n = 2000, R = 1000, par = par, grid = grid)

# ---- Estimation error metrics ----
metrics <- calculate_metrics(res, truth, weights)
print(round_tbl(metrics))
print(plot_metrics(metrics))

# ---- Quantile estimation ----
qt <- quantile_table(res, grid, probs, truth)
print(round_tbl(qt))
print(plot_quantiles(qt))
print(plot_quantile_bias(qt))

# ---- Average estimated CDFs ----
print(plot_mean_cdfs(res, grid, truth, truth_label = "True"))

# ---- Monotonicity checks ----
print(monotone_table(apply(res, c(1, 2), mean)))

