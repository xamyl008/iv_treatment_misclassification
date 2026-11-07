# ---- Fixed parameters ----
pi0 <- 0.75; pi1 <- 0.80; Delta <- pi1 + pi0 - 1
#strength
#p1 <- 0.95; p0 <- 0.15 # strong
p1 <- 0.70; p0 <- 0.35 # medium
#p1 <- 0.50; p0 <- 0.40 # weak
phi_at <- p0;  phi_nt <- 1 - p1; phi_co <- 1 - phi_at - phi_nt
mu <- c(co0 = -1, co1 = 1, at = 2, nt = -2)

# ---- Fine grid (increase m for a finer grid) ----
m    <- 2000
grid <- seq(-7, 7, length.out = m)
Fco1_true <- pnorm(grid, mu["co1"])
Fco0_true <- pnorm(grid, mu["co0"])

# Quadrature weights for  ∫ g(x) dF(x)  (increments of the true CDF, normalised)
w1 <- diff(c(0, Fco1_true)); w1 <- w1 / sum(w1)
w0 <- diff(c(0, Fco0_true)); w0 <- w0 / sum(w0)

# True quantiles
probs <- c(0.25, 0.75, 0.90)
q_true <- list(`1` = qnorm(probs, mu["co1"]), `0` = qnorm(probs, mu["co0"]))

# True eta, eta*, se, sp
eta_true      <- p1 * 0.5 + p0 * 0.5
eta_star_true <- (eta_true - (1 - pi0)) / Delta
se_true <- pi1 * eta_star_true / eta_true
sp_true <- pi0 * (1 - eta_star_true) / (1 - eta_true)

# ---- Rearrangement + truncation ----
rearrange_n_truncate <- function(x, y){
  cdf_step <- stepfun(x[-length(x)], y)
  cdf_rearranged_step <- rearrange(cdf_step)
  cdf_rearranged <- as.numeric(cdf_rearranged_step(x))
  pmin(pmax(cdf_rearranged, 0), 1)
}

est_names <- c("naive1", "mix1", "naive0", "mix0")
all_names <- c(est_names, paste0(est_names, "_rr"))

# ---- One replication ----
sim_once <- function(n) {
  Z <- rbinom(n, 1, 0.5)
  D <- rbinom(n, 1, ifelse(Z == 1, p1, p0))
  
  S <- character(n)
  S[Z == 1 & D == 0] <- "nt"
  S[Z == 0 & D == 1] <- "at"
  i <- Z == 1 & D == 1
  S[i] <- ifelse(runif(sum(i)) < phi_co / p1, "co", "at")
  j <- Z == 0 & D == 0
  S[j] <- ifelse(runif(sum(j)) < phi_co / (1 - p0), "co", "nt")
  
  Y <- rnorm(n, mean = ifelse(S == "co", ifelse(Z == 1, mu["co1"], mu["co0"]),
                              ifelse(S == "at", mu["at"], mu["nt"])))
  
  Dstar <- rbinom(n, 1, ifelse(D == 1, se_true, 1 - sp_true))
  
  Fcell <- function(z, d) ecdf(Y[Z == z & Dstar == d])(grid)
  F11 <- Fcell(1, 1); F10 <- Fcell(1, 0)
  F01 <- Fcell(0, 1); F00 <- Fcell(0, 0)
  
  q_1 <- mean(Dstar[Z == 1]); q_0 <- mean(Dstar[Z == 0])
  
  # Naive
  phi_co_n <- q_1 - q_0; phi_at_n <- q_0; phi_nt_n <- 1 - q_1
  naive1 <- ((phi_co_n + phi_at_n) * F11 - phi_at_n * F01) / phi_co_n
  naive0 <- ((phi_co_n + phi_nt_n) * F00 - phi_nt_n * F10) / phi_co_n
  
  # Mixture plug-in
  eta_star <- mean(Dstar)
  eta      <- eta_star * Delta + (1 - pi0)
  se <- pi1 * eta_star / eta
  sp <- pi0 * (1 - eta_star) / (1 - eta)
  
  p_from_q <- function(q) (q - (1 - sp)) / (se + sp - 1)
  p_1 <- p_from_q(q_1); p_0 <- p_from_q(q_0)
  
  pi1_1 <- se * p_1 / q_1;   pi0_1 <- sp * (1 - p_1) / (1 - q_1)
  pi1_0 <- se * p_0 / q_0;   pi0_0 <- sp * (1 - p_0) / (1 - q_0)
  Delta_1 <- pi1_1 + pi0_1 - 1
  Delta_0 <- pi1_0 + pi0_0 - 1
  
  lambda <- (p_1 - p_0) / p_1
  tau    <- (p_1 - p_0) / (1 - p_0)
  
  mix1 <- ((pi0_1 * F11 - (1 - pi1_1) * F10) / Delta_1 -
             (1 - lambda) * (pi0_0 * F01 - (1 - pi1_0) * F00) / Delta_0) / lambda
  mix0 <- ((pi1_0 * F00 - (1 - pi0_0) * F01) / Delta_0 +
             (1 - tau) * ((1 - pi0_1) * F11 - pi1_1 * F10) / Delta_1) / tau
  
  raw <- rbind(naive1 = naive1, mix1 = mix1, naive0 = naive0, mix0 = mix0)
  rr  <- t(apply(raw, 1, function(v) rearrange_n_truncate(grid, v)))
  rownames(rr) <- paste0(rownames(raw), "_rr")
  
  rbind(raw, rr)    # 8 x m
}

###########################################
###########################################
# ---- Monte Carlo ----
n <- 2000; R <- 1000
set.seed(1)
res <- replicate(R, sim_once(n))     # 8 x m x R
dimnames(res)[[1]] <- all_names

# ---- Helpers ----
arm_of  <- function(est) if (grepl("1", est)) "1" else "0"
Ftrue_of <- function(est) if (arm_of(est) == "1") Fco1_true else Fco0_true
w_of     <- function(est) if (arm_of(est) == "1") w1 else w0

# Generalised inverse: smallest grid point with Fhat >= p (NA if never reached)
quant_from_cdf <- function(Fvals, p) {
  k <- which(Fvals >= p)[1]
  if (is.na(k)) NA_real_ else grid[k]
}

###########################################
###########################################
# ---- Performance metrics ----
calculate_metrics <- function(est) {
  Fhat <- res[est, , ]                       # m x R
  err  <- Fhat - Ftrue_of(est)               # m x R 
  w    <- w_of(est)
  
  sup_err <- apply(abs(err), 2, max)                 # sup_i |Fhat - F|
  l1_err  <- colSums(w * abs(err))                   # ∫ |Fhat - F| dF
  l2_err  <- sqrt(colSums(w * err^2))                # [∫ |Fhat - F|^2 dF]^{1/2}
  
  # Pointwise Monte Carlo bias
  bias_curve <- rowMeans(Fhat, na.rm = TRUE) - Ftrue_of(est)  
  sup_bias <- max(abs(bias_curve))
  
  data.frame(
    estimator = est,
    sup_error = mean(sup_err),
    L1_error  = mean(l1_err),
    L2_error  = mean(l2_err),
    sup_bias  = sup_bias
  )
}

metrics <- do.call(rbind, lapply(all_names, calculate_metrics))
metrics$version   <- ifelse(grepl("_rr$", metrics$estimator), "rearranged", "raw")
metrics$method    <- ifelse(grepl("^naive", metrics$estimator), "naive", "mixture")
metrics$arm       <- ifelse(grepl("1", metrics$estimator), "F_co^(1)", "F_co^(0)")
metrics <- metrics[, c(
  "arm", "method", "version",
  "sup_error", "L1_error", "L2_error", "sup_bias"
)]
metrics <- metrics[order(metrics$arm, metrics$version, metrics$method), ]
rownames(metrics) <- NULL
metrics[5:7] <- lapply(metrics[5:7], round, digits = 4)
cat("\n==== CDF error metrics (averaged over MC replications) ====\n")
print(metrics)


# ---- Quantile comparison ----
quant_tab <- do.call(rbind, lapply(all_names, function(est) {
  Fhat <- res[est, , ]
  arm  <- arm_of(est)
  do.call(rbind, lapply(seq_along(probs), function(k) {
    qh <- apply(Fhat, 2, quant_from_cdf, p = probs[k])
    data.frame(
      arm = paste0("F_co^(", arm, ")"),
      method = ifelse(grepl("^naive", est), "naive", "mixture"),
      version = ifelse(grepl("_rr$", est), "rearranged", "raw"),
      p = probs[k],
      true = q_true[[arm]][k],
      mean_est = mean(qh, na.rm = TRUE),
      bias = mean(qh, na.rm = TRUE) - q_true[[arm]][k]
      #rmse = sqrt(mean((qh - q_true[[arm]][k])^2, na.rm = TRUE)),
      #n_NA = sum(is.na(qh))
    )
  }))
}))
quant_tab <- quant_tab[order(quant_tab$arm, quant_tab$p, quant_tab$version, quant_tab$method), ]
rownames(quant_tab) <- NULL
quant_tab[5:6] <- lapply(quant_tab[5:6], round, digits = 4)
cat("\n==== Quantile comparison (25%, 75%, 90%) ====\n")
print(quant_tab)



# ---- Shared styling ----
arm_label <- function(x) ifelse(grepl("\\(1\\)", x), "F[co]^{(1)}", "F[co]^{(0)}")

col_method <- c(naive = "purple", mixture = "deeppink")
fill_ver   <- c(raw = "grey70", rearranged = "grey25")

theme_set(theme_bw(base_size = 12) +
            theme(panel.grid.minor = element_blank(),
                  strip.background = element_rect(fill = "grey95"),
                  legend.position = "bottom"))

# =====================================================
# 1) CDF error metrics
# =====================================================
met_long <- metrics %>%
  pivot_longer(
    c(sup_error, L1_error, L2_error, sup_bias),
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(
    metric = factor(
      metric,
      levels = c("sup_error", "L1_error", "L2_error", "sup_bias"),
      labels = c(
        "Sup_error",
        "L1_error",
        "L2_error",
        "Sup_bias"
      )
    ),
    arm = factor(
      arm_label(arm),
      levels = c("F[co]^{(1)}", "F[co]^{(0)}")
    ),
    method = factor(method, levels = c("naive", "mixture")),
    version = factor(version, levels = c("raw", "rearranged"))
  )

p_metrics <- ggplot(
  met_long,
  aes(x = method, y = value, fill = version)
) +
  geom_col(
    position = position_dodge(width = 0.75),
    width = 0.7,
    colour = "black",
    linewidth = 0.3
  ) +
  geom_text(
    aes(label = sprintf("%.3f", value)),
    position = position_dodge(width = 0.75),
    vjust = -0.4,
    size = 3
  ) +
  facet_grid(
    metric ~ arm,
    scales = "free_y",
    labeller = label_parsed
  ) +
  scale_fill_manual(values = fill_ver, name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(
    x = NULL,
    y = "Mean error over MC replications &Bias",
    title = "CDF estimation error and bias by method and version"
  )

print(p_metrics)

# =====================================================
# 2) Quantiles
# =====================================================
quant_plot <- quant_tab %>%
  mutate(
    mean_est = as.numeric(mean_est),
    arm      = factor(arm_label(arm), levels = c("F[co]^{(1)}", "F[co]^{(0)}")),
    method   = factor(method,  levels = c("naive", "mixture")),
    version  = factor(version, levels = c("raw", "rearranged")),
    p_f      = factor(paste0(100 * p, "%"), levels = paste0(100 * sort(unique(p)), "%")),
    bias     = mean_est - true
  )

true_df <- quant_plot %>% distinct(arm, p_f, true)

# 2a) Estimated quantiles vs truth
p_quant <- ggplot(quant_plot, aes(x = p_f)) +
  geom_errorbar(data = true_df, aes(ymin = true, ymax = true, linetype = "True"),
                width = 0.85, colour = "black", linewidth = 0.9) +
  geom_point(aes(y = mean_est, colour = method, shape = version),
             position = position_dodge(width = 0.6), size = 3) +
  facet_wrap(~ arm, scales = "free_y", labeller = label_parsed) +
  scale_colour_manual(values = col_method, name = NULL) +
  scale_shape_manual(values = c(raw = 16, rearranged = 17), name = NULL) +
  scale_linetype_manual(values = c(True = "solid"), name = NULL) +
  labs(x = "Quantile level", y = "Mean estimated quantile",
       title = "Estimated vs true quantiles")

print(p_quant)

# 2b) Bias of the quantile estimates
p_qbias <- ggplot(quant_plot, aes(x = p_f, y = bias, colour = method, shape = version)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_point(position = position_dodge(width = 0.6), size = 3) +
  facet_wrap(~ arm, labeller = label_parsed) +
  scale_colour_manual(values = col_method, name = NULL) +
  scale_shape_manual(values = c(raw = 16, rearranged = 17), name = NULL) +
  labs(x = "Quantile level", y = "Bias (mean estimate - true)",
       title = "Bias of estimated quantiles")

print(p_qbias)



###########################################
###########################################
# ---- Plots (mean estimated CDFs: raw on top row, rearranged on bottom row) ----
est_mean <- apply(res, c(1, 2), mean, na.rm = TRUE)

cols <- c("turquoise", "purple", "deeppink")
ltys <- c(1, 2, 3)
lwds <- c(2.5, 2, 2)

op <- par(mfrow = c(2, 2), mar = c(4.5, 4, 3, 1), oma = c(2.5, 0, 0, 0))

plot_panel <- function(true, nv, mx, main) {
  matplot(grid, cbind(true, est_mean[nv, ], est_mean[mx, ]),
          type = "l", lty = ltys, lwd = lwds, col = cols,
          xlab = "x", ylab = "CDF", main = main, las = 1,
          cex.main = 1.2, cex.axis = 0.9)
}

plot_panel(Fco1_true, "naive1",    "mix1",    expression(F[co]^{(1)}~"- raw"))
plot_panel(Fco0_true, "naive0",    "mix0",    expression(F[co]^{(0)}~"- raw"))
plot_panel(Fco1_true, "naive1_rr", "mix1_rr", expression(F[co]^{(1)}~"- rearranged"))
plot_panel(Fco0_true, "naive0_rr", "mix0_rr", expression(F[co]^{(0)}~"- rearranged"))

par(xpd = NA)
legend(x = "bottom", inset = c(0, -0.22), legend = c("True", "Naive", "Mixture"),
       col = cols, lty = ltys, lwd = lwds, horiz = TRUE, bty = "n",
       cex = 0.8, xjust = 0.5, y.intersp = 0.8, seg.len = 2)
par(op)
