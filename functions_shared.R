library(dplyr)
library(tidyr)
library(ggplot2)
library(Rearrangement)   # provides rearrange(); quantreg does not

round_tbl <- function(df, digits = 4) {
  df %>% mutate(across(where(is.numeric), ~ round(.x, digits)))
}

# ---- Constants ----
EST_NAMES <- c("naive1", "mix1", "naive0", "mix0")
ALL_NAMES <- c(EST_NAMES, paste0(EST_NAMES, "_rr"))
COL_METHOD <- c(naive = "purple", mixture = "deeppink")
# Method colour; darker tone = rearranged + truncated
FILL_MV <- c("naive.raw"          = "purple",
             "naive.rearranged"   = "purple4",
             "mixture.raw"        = "deeppink",
             "mixture.rearranged" = "deeppink4")
FILL_MV_LABELS <- c("naive.raw"          = "Naive (raw)",
                    "naive.rearranged"   = "Naive (rearranged + truncated)",
                    "mixture.raw"        = "Mixture (raw)",
                    "mixture.rearranged" = "Mixture (rearranged + truncated)")

theme_set(theme_bw(base_size = 12) +
            theme(panel.grid.minor = element_blank(),
                  strip.background = element_rect(fill = "grey95"),
                  legend.position = "bottom"))

# =====================================================
# Rearrangement + truncation (Chernozhukov et al. 2010)
# =====================================================
rearrange_n_truncate <- function(x, y) {
  cdf_step <- stepfun(x[-length(x)], y)
  out <- as.numeric(rearrange(cdf_step)(x))
  pmin(pmax(out, 0), 1)
}

# =====================================================
# Misclassification parameters
# =====================================================
se_sp_from_eta_star <- function(eta_star, pi0, pi1, check = TRUE) {
  Delta <- pi0 + pi1 - 1
  eta   <- eta_star * Delta + (1 - pi0)
  se <- pi1 * eta_star / eta
  sp <- pi0 * (1 - eta_star) / (1 - eta)
  if (check) stopifnot(eta_star > 0, eta_star < 1, se <= 1, sp <= 1)
  c(se = se, sp = sp)
}

se_sp_from_eta <- function(eta, pi0, pi1, check = TRUE) {
  eta_star <- (eta - (1 - pi0)) / (pi0 + pi1 - 1)
  se_sp_from_eta_star(eta_star, pi0, pi1, check)
}

# =====================================================
# Estimators
# =====================================================
# Empirical CDFs of Y in each (Z, D*) cell, evaluated on `grid`
cell_cdfs <- function(Y, Z, Dstar, grid) {
  f <- function(z, d) ecdf(Y[Z == z & Dstar == d])(grid)
  list(F11 = f(1, 1), F10 = f(1, 0), F01 = f(0, 1), F00 = f(0, 0))
}

estimate_naive <- function(cells, q1, q0) {
  phi_at <- q0; phi_nt <- 1 - q1; phi_co <- q1 - q0
  with(cells, list(
    F1  = ((phi_co + phi_at) * F11 - phi_at * F01) / phi_co,
    F0  = ((phi_co + phi_nt) * F00 - phi_nt * F10) / phi_co,
    phi = c(phi_at = phi_at, phi_nt = phi_nt, phi_co = phi_co)
  ))
}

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

# Naive + mixture, raw + rearranged  ->  8 x m matrix (rows = ALL_NAMES)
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
# Truth / weight matrices (8 x m), one row per estimator
# =====================================================
expand_by_arm <- function(v1, v0, v1_rr = v1, v0_rr = v0) {
  out <- rbind(v1, v1, v0, v0, v1_rr, v1_rr, v0_rr, v0_rr)
  dimnames(out) <- list(ALL_NAMES, NULL)
  out
}

label_estimators <- function(df) {
  df$version <- ifelse(grepl("_rr$", df$estimator), "rearranged", "raw")
  df$method  <- ifelse(grepl("^naive", df$estimator), "naive", "mixture")
  df$arm     <- ifelse(grepl("1", df$estimator), "F_co^(1)", "F_co^(0)")
  df
}
arm_label <- function(x) ifelse(grepl("\\(1\\)", x), "F[co]^{(1)}", "F[co]^{(0)}")

# =====================================================
# Metrics
# =====================================================
# res: [8, m, R]; truth, w: 8 x m  (w defaults to uniform weights)
calculate_metrics <- function(res, truth, w = NULL) {
  m <- dim(res)[2]
  if (is.null(w)) w <- matrix(1 / m, nrow(truth), m, dimnames = list(rownames(truth), NULL))
  
  out <- do.call(rbind, lapply(dimnames(res)[[1]], function(est) {
    err <- res[est, , ] - truth[est, ]          # m x R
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

quant_from_cdf <- function(Fvals, grid, p) {
  k <- which(Fvals >= p)[1]
  if (is.na(k)) NA_real_ else grid[k]
}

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
# Monotonicity diagnostics (rows of `curves` = curves)
# =====================================================
check_monotone <- function(F, tol = 1e-10) {
  d <- diff(F)
  data.frame(Violated = any(d < -tol), N_violations = sum(d < -tol),
             Minimum_increment = round(min(d), 6),
             Maximum_increment_abs = round(max(abs(d)), 6))
}
monotone_table <- function(curves) {
  do.call(rbind, lapply(rownames(curves), function(nm)
    cbind(Curve = nm, check_monotone(curves[nm, ]))))
}

# =====================================================
# Plots
# =====================================================
plot_metrics <- function(metrics,
                         which = c("sup_error", "L1_error", "L2_error", "sup_bias"),
                         subtitle = NULL) {
  metrics %>%
    pivot_longer(all_of(which), names_to = "metric", values_to = "value") %>%
    mutate(metric  = factor(metric, levels = which),
           arm     = factor(arm_label(arm), levels = c("F[co]^{(1)}", "F[co]^{(0)}")),
           method  = factor(method, levels = c("naive", "mixture")),
           version = factor(version, levels = c("raw", "rearranged")),
           grp     = factor(paste(method, version, sep = "."), levels = names(FILL_MV))) %>%
    ggplot(aes(method, value, fill = grp)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.7,
             colour = "black", linewidth = 0.3) +
    geom_text(aes(label = sprintf("%.4f", value)),
              position = position_dodge(width = 0.75), vjust = -0.4, size = 3) +
    facet_grid(metric ~ arm, scales = "free_y", labeller = labeller(arm = label_parsed)) +
    scale_fill_manual(values = FILL_MV, labels = FILL_MV_LABELS, name = NULL) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    guides(fill = guide_legend(nrow = 2)) +
    labs(x = NULL, y = "Mean error / bias over MC replications",
         title = "CDF estimation error and bias by method and version",
         subtitle = subtitle)
}

plot_quantiles <- function(qt) {
  qt <- qt %>% mutate(arm = factor(arm_label(arm), levels = c("F[co]^{(1)}", "F[co]^{(0)}")),
                      p_f = factor(paste0(100 * p, "%"), levels = paste0(100 * sort(unique(p)), "%")))
  true_df <- qt %>% distinct(arm, p_f, true)
  ggplot(qt, aes(x = p_f)) +
    geom_errorbar(data = true_df, aes(ymin = true, ymax = true, linetype = "True"),
                  width = 0.85, colour = "black", linewidth = 0.9) +
    geom_point(aes(y = mean_est, colour = method, shape = version),
               position = position_dodge(width = 0.6), size = 3) +
    facet_wrap(~ arm, scales = "free_y", labeller = label_parsed) +
    scale_colour_manual(values = COL_METHOD, name = NULL) +
    scale_shape_manual(values = c(raw = 16, rearranged = 17), name = NULL) +
    scale_linetype_manual(values = c(True = "solid"), name = NULL) +
    labs(x = "Quantile level", y = "Mean estimated quantile", title = "Estimated vs true quantiles")
}

plot_quantile_bias <- function(qt) {
  qt <- qt %>% mutate(arm = factor(arm_label(arm), levels = c("F[co]^{(1)}", "F[co]^{(0)}")),
                      p_f = factor(paste0(100 * p, "%"), levels = paste0(100 * sort(unique(p)), "%")))
  ggplot(qt, aes(p_f, bias, colour = method, shape = version)) +
    geom_hline(yintercept = 0, linetype = "dashed") +
    geom_point(position = position_dodge(width = 0.6), size = 3) +
    facet_wrap(~ arm, labeller = label_parsed) +
    scale_colour_manual(values = COL_METHOD, name = NULL) +
    scale_shape_manual(values = c(raw = 16, rearranged = 17), name = NULL) +
    labs(x = "Quantile level", y = "Bias (mean estimate - true)", title = "Bias of estimated quantiles")
}

# Mean CDFs: raw (top) vs rearranged (bottom), F_co^1 vs F_co^0
plot_mean_cdfs <- function(res, grid, truth, truth_label = "True") {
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
  labs_m <- c(True = truth_label, Naive = "Naive: D*", Mixture = "Mixture: D*")
  ggplot(df, aes(x, CDF, colour = Method, linetype = Method)) +
    geom_line(linewidth = 0.9) +
    facet_grid(version ~ arm, labeller = labeller(arm = label_parsed)) +
    scale_colour_manual(values = c(True = "darkturquoise", Naive = "purple", Mixture = "deeppink"), labels = labs_m) +
    scale_linetype_manual(values = c(True = "solid", Naive = "dotted", Mixture = "dashed"), labels = labs_m) +
    labs(x = "Y", y = "CDF", title = "Average estimated complier CDFs")
}