load_oregon <- function(path) {
  e <- new.env(); load(path, envir = e)
  d <- e$merged_data
  d$D <- as.numeric(haven::zap_labels(d$D))
  d
}

generate_Dstar_reps <- function(D, se, sp, n_rep) {
  replicate(n_rep, rbinom(length(D), 1, ifelse(D == 1, se, 1 - sp)))
}

# Benchmark: naive estimator with the TRUE D (raw + rearranged)
estimate_benchmark <- function(data, grid) {
  cells <- cell_cdfs(data$Y, data$Z, data$D, grid)
  nv <- estimate_naive(cells, mean(data$D[data$Z == 1]), mean(data$D[data$Z == 0]))
  list(F1 = nv$F1, F0 = nv$F0,
       F1_rr = rearrange_n_truncate(grid, nv$F1),
       F0_rr = rearrange_n_truncate(grid, nv$F0),
       phi = nv$phi)
}

CELL_COLORS <- c("darkturquoise", "deeppink", "darkolivegreen1", "purple")

count_cells <- function(Z, D, dlab = "D") {
  setNames(c(sum(Z == 0 & D == 0), sum(Z == 0 & D == 1), sum(Z == 1 & D == 0), sum(Z == 1 & D == 1)),
           c(paste0("Z=0, ", dlab, "=0"), paste0("Z=0, ", dlab, "=1"),
             paste0("Z=1, ", dlab, "=0"), paste0("Z=1, ", dlab, "=1")))
}

hist_counts <- function(Y, Z, D, breaks) {
  nb  <- length(breaks) - 1
  bin <- cut(Y, breaks, include.lowest = TRUE, labels = FALSE)
  as.data.frame(table(Z = factor(Z, levels = 0:1), D = factor(D, levels = 0:1),
                      bin = factor(bin, levels = seq_len(nb))), responseName = "count") %>%
    mutate(across(c(Z, D, bin), ~ as.integer(as.character(.x))),
           midpoint = (breaks[bin] + breaks[bin + 1]) / 2)
}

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

phi_table <- function(bench_phi, phi_arr) {
  avg <- apply(phi_arr, c(1, 2), mean)
  data.frame(Method = c("Benchmark: true D", "Naive: D*", "Mixture: D*"),
             rbind(bench_phi, avg["naive", ], avg["mixture", ]), row.names = NULL) %>%
    mutate(across(where(is.numeric), ~ round(.x, 4)))
}

plot_phi <- function(phi_results, n_rep) {
  lv <- c("Benchmark: true D", "Naive: D*", "Mixture: D*")
  phi_results %>%
    pivot_longer(c(phi_at, phi_nt, phi_co), names_to = "Class", values_to = "Proportion") %>%
    mutate(Class = factor(Class, levels = c("phi_at", "phi_nt", "phi_co"),
                          labels = c("Always-takers", "Never-takers", "Compliers")),
           Method = factor(Method, levels = lv)) %>%
    ggplot(aes(Method, Proportion, fill = Method)) +
    geom_col(width = 0.7) +
    geom_text(aes(label = sprintf("%.4f", Proportion)), vjust = -0.3, size = 3.5) +
    facet_wrap(~ Class, nrow = 1) +
    scale_fill_manual(values = c("Benchmark: true D" = "darkturquoise",
                                 "Naive: D*" = "purple", "Mixture: D*" = "deeppink")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
    labs(title = "Average Class Proportions",
         subtitle = paste("Naive and mixture estimates averaged across", n_rep, "realizations"),
         x = NULL, y = "Proportion") +
    theme(legend.position = "none", axis.text.x = element_text(angle = 30, hjust = 1))
}