library(tidyr)
library(dplyr)
library(ggplot2)
library(quantreg)

##############################################
# Read data
##############################################
load("./Data/oregonhie_merged_data.RData")
merged_data$D <- as.numeric(haven::zap_labels(merged_data$D))

##############################################
# Parameters
##############################################
#pi0 <- 0.85; pi1 <- 0.90
pi0 <- 0.75; pi1 <- 0.70
Delta <- pi0 + pi1 - 1
n_rep <- 1000

##############################################
# Generate 1000 realizations of D*
##############################################
set.seed(1)

eta <- mean(merged_data$D)
eta_star <- (eta - (1 - pi0)) / Delta
se <- pi1 * eta_star / eta
sp <- pi0 * (1 - eta_star) / (1 - eta)

stopifnot(
  eta_star > 0, eta_star < 1,
  se <= 1, sp <= 1
)
Delta_tilde <- sp + se - 1


# 1000 realizations of D* (each col is one D*)
Dstar_reps <- replicate(
  n_rep,
  rbinom(nrow(merged_data), 1, 
  ifelse(merged_data$D == 1, se, 1 - sp))
)
dim(Dstar_reps)
# nrow(merged_data) x 1000
##############################################
# INITIAL PLOTS: TRUE D
##############################################
merged_data$group_D <- interaction(merged_data$Z, merged_data$D)
my_colors <- c(
  "0.0" = "darkturquoise","0.1" = "deeppink","1.0" = "darkolivegreen1","1.1" = "purple"
)
ggplot(merged_data, aes(x = Y, fill = group_D)) +
  geom_histogram(
    bins = 30, color = "black", alpha = 0.7, position = "identity"
  ) +
  facet_grid(Z ~ D, labeller = labeller(
    Z = c(`0` = "Z = 0", `1` = "Z = 1"),
    D = c(`0` = "D = 0", `1` = "D = 1")
  )) +
  scale_fill_manual(values = my_colors) +
  guides(fill = "none") +
  labs(
    x = "Mental Health Score (MCS-8)",
    y = "Count",
    title = "Distribution of Mental Health by Lottery (Z) and Medicaid Enrollment (D)"
  ) +
  theme_minimal()


##############################################
# Counts: TRUE D
##############################################

n_tot <- nrow(merged_data)

n_00 <- nrow(merged_data %>% filter(Z == 0 & D == 0))
n_11 <- nrow(merged_data %>% filter(Z == 1 & D == 1))
n_at <- nrow(merged_data %>% filter(Z == 0 & D == 1))
n_nt <- nrow(merged_data %>% filter(Z == 1 & D == 0))

plot_df <- tibble(
  group = c(
    "Z=0, D=0\n(NT + Comp no Trm)","Z=0, D=1\n(AT)","Z=1, D=0\n(NT)","Z=1, D=1\n(AT + Comp Trm)"
  ),
  count = c(n_00, n_at, n_nt, n_11)
)

ggplot(plot_df, aes(x = group, y = count, fill = group)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(
    aes(label = count), vjust = -0.3, size = 4.5
  ) +
  scale_fill_manual(values = c(
    "Z=0, D=0\n(NT + Comp no Trm)" = "darkturquoise","Z=0, D=1\n(AT)" = "deeppink","Z=1, D=0\n(NT)" = "darkolivegreen1","Z=1, D=1\n(AT + Comp Trm)" = "purple"
  )) +
  labs(
    title = "Counts by Lottery Status (Z) and Medicaid Enrollment (D)",
    subtitle = paste("Total observations:", n_tot),
    x = "",
    y = "Number of Individuals"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold")
  )


##############################################
# Helpers: empirical CDF
##############################################
ecdf_values <- function(y, grid) {
  sapply(grid, function(x) mean(y <= x))
}
#############################################
# monotone rearrangement and truncation
# (Chernozhukov et al. 2010)
##############################################
rearrange_n_truncate <- function(x, y) {
  cdf_step <- stepfun(x[-length(x)], y)
  # Apply rearrangement
  cdf_rearranged_step <- rearrange(cdf_step)
  cdf_rearranged <- as.numeric(cdf_rearranged_step(x))
  # Truncate
  cdf_rearranged <- pmin(pmax(cdf_rearranged, 0), 1)
  return(cdf_rearranged)
}
##############################################
# Function: naive estimator
##############################################
estimate_naive <- function(data, Dvar) {
  data <- data %>% mutate(Duse = {{Dvar}})
  
  # sizes
  n00 <- sum(data$Z == 0 & data$Duse == 0)
  n01 <- sum(data$Z == 0 & data$Duse == 1)
  n10 <- sum(data$Z == 1 & data$Duse == 0)
  n11 <- sum(data$Z == 1 & data$Duse == 1)
  
  phi_at <- n01 / (n00 + n01)
  phi_nt <- n10 / (n10 + n11)
  phi_co <- 1 - phi_at - phi_nt
  
  F11 <- data %>% filter(Z == 1, Duse == 1) %>% pull(Y)
  F01 <- data %>% filter(Z == 0, Duse == 1) %>% pull(Y)
  F00 <- data %>% filter(Z == 0, Duse == 0) %>% pull(Y)
  F10 <- data %>% filter(Z == 1, Duse == 0) %>% pull(Y)
  
  grid <- seq(min(data$Y), max(data$Y), length.out = 200)
  
  F11s <- ecdf_values(F11, grid)
  F01s <- ecdf_values(F01, grid)
  F00s <- ecdf_values(F00, grid)
  F10s <- ecdf_values(F10, grid)
  
  Fco1 <- ((phi_co + phi_at) * F11s - phi_at * F01s) / phi_co
  Fco0 <- ((phi_co + phi_nt) * F00s - phi_nt * F10s) / phi_co
  
  list(
    grid = grid,
    Fco1 = Fco1,
    Fco0 = Fco0,
    phi = c(phi_at, phi_nt, phi_co)
  )
}
##############################################
# Mixture approach: group-specific parameters
##############################################
estimate_mixture <- function(data, se, sp, grid) {
  # Observed treatment probabilities within each Z group
  q_1 <- mean(data$D_star[data$Z == 1])
  q_0 <- mean(data$D_star[data$Z == 0])
  
  # Recover P(D = 1 | Z = z)
  p_from_q <- function(q) (q - (1 - sp)) / (se + sp - 1)
  p_1 <- p_from_q(q_1); p_0 <- p_from_q(q_0)
  
  pi1_1 <- se * p_1 / q_1;   pi0_1 <- sp * (1 - p_1) / (1 - q_1)
  pi1_0 <- se * p_0 / q_0;   pi0_0 <- sp * (1 - p_0) / (1 - q_0)
  Delta_1 <- pi1_1 + pi0_1 - 1
  Delta_0 <- pi1_0 + pi0_0 - 1
  
  phi_at <- p_0
  phi_nt <- 1 - p_1
  phi_co <- p_1 - p_0
  
  lambda <- (p_1 - p_0) / p_1
  tau    <- (p_1 - p_0) / (1 - p_0)
  
  # Empirical CDFs conditional on (Z, D*)
  F11 <- data %>%filter(Z == 1, D_star == 1) %>%pull(Y)
  F10 <- data %>%filter(Z == 1, D_star == 0) %>%pull(Y)
  F01 <- data %>%filter(Z == 0, D_star == 1) %>%pull(Y)
  F00 <- data %>%filter(Z == 0, D_star == 0) %>%pull(Y)
  
  # Evaluate CDFs on the common grid
  F11s <- ecdf_values(F11, grid)
  F10s <- ecdf_values(F10, grid)
  F01s <- ecdf_values(F01, grid)
  F00s <- ecdf_values(F00, grid)
  
  # Mixture estimator for F_co^1
  Fco1 <- ((pi0_1*F11s - (1-pi1_1)*F10s)/Delta_1 -
             (1-lambda)*(pi0_0*F01s - (1-pi1_0)*F00s)/Delta_0)/lambda
  Fco0 <- ((pi1_0*F00s - (1-pi0_0)*F01s)/Delta_0 +
             (1-tau)*((1-pi0_1)*F11s - pi1_1*F10s)/Delta_1)/tau
  
  list(
    grid = grid,
    Fco1 = Fco1,
    Fco0 = Fco0,
    
    phi = c(phi_at = phi_at,phi_nt = phi_nt,phi_co = phi_co),
    p = c(p_0 = p_0, p_1 = p_1),
    
    lambda = lambda,tau = tau,
    pi = c(pi1_1 = pi1_1,pi0_1 = pi0_1,pi1_0 = pi1_0,pi0_0 = pi0_0),
    
    Delta = c(Delta_0 = Delta_0, Delta_1 = Delta_1)
  )
}
##############################################
# TRUE D: BENCHMARK
##############################################
true <- estimate_naive(merged_data, D)

# Rearrange and truncate benchmark CDFs
true$rearranged_Fco1 <- rearrange_n_truncate(
  true$grid,
  true$Fco1
)
true$rearranged_Fco0 <- rearrange_n_truncate(
  true$grid,
  true$Fco0
)

##############################################
# MAIN SIMULATION: 1000 REALIZATIONS
##############################################
# Store results from each realization
simulation_results <- vector("list", n_rep)
count_results <- vector("list", n_rep)
hist_results <- vector("list", n_rep)
##############################################
# metrics
##############################################
sup_distance <- function(true, est) {
  max(abs(true - est))
}
mse_distance <- function(true, est) {
  mean((true - est)^2)
}
##############################################
# Simulation loop
##############################################
for (r in 1:n_rep) {
  # Create dataset with realization r of D*
  data_r <- merged_data
  data_r$D_star <- Dstar_reps[, r]
  ############################################
  # 1. Naive estimator
  ############################################
  naive_r <- estimate_naive(
    data_r,
    D_star
  )
  naive_r$rearranged_Fco1 <- rearrange_n_truncate(
    naive_r$grid,
    naive_r$Fco1
  )
  naive_r$rearranged_Fco0 <- rearrange_n_truncate(
    naive_r$grid,
    naive_r$Fco0
  )
  
  ############################################
  # 2. Mixture estimator
  ############################################
  mixture_r <- estimate_mixture(data_r, se, sp, true$grid)
  mixture_r$rearranged_Fco1 <- rearrange_n_truncate(
    mixture_r$grid,
    mixture_r$Fco1
  )
  mixture_r$rearranged_Fco0 <- rearrange_n_truncate(
    mixture_r$grid,
    mixture_r$Fco0
  )
  
  ############################################
  # 3. Accuracy metrics: RAW CDFs
  ############################################
  metrics_raw <- data.frame(
    Outcome = c("Fco1", "Fco1", "Fco0", "Fco0"),
    Type = "Raw",
    Method = c("Naive", "Mixture", "Naive", "Mixture"),
    Sup_norm = c(
      sup_distance(true$Fco1, naive_r$Fco1),
      sup_distance(true$Fco1, mixture_r$Fco1),
      sup_distance(true$Fco0, naive_r$Fco0),
      sup_distance(true$Fco0, mixture_r$Fco0)
    ),
    MSE = c(
      mse_distance(true$Fco1, naive_r$Fco1),
      mse_distance(true$Fco1, mixture_r$Fco1),
      mse_distance(true$Fco0, naive_r$Fco0),
      mse_distance(true$Fco0, mixture_r$Fco0)
    )
  )
  
  ############################################
  # 4. Accuracy metrics: REARRANGED CDFs
  ############################################
  metrics_rearranged <- data.frame(
    Outcome = c("Fco1", "Fco1", "Fco0", "Fco0"),
    Type = "Rearranged",
    Method = c("Naive", "Mixture", "Naive", "Mixture"),
    Sup_norm = c(
      sup_distance(true$rearranged_Fco1,naive_r$rearranged_Fco1),
      sup_distance(true$rearranged_Fco1,mixture_r$rearranged_Fco1),
      sup_distance(true$rearranged_Fco0,naive_r$rearranged_Fco0),
      sup_distance(true$rearranged_Fco0,mixture_r$rearranged_Fco0)
    ),
    
    MSE = c(
      mse_distance(true$rearranged_Fco1,naive_r$rearranged_Fco1),
      mse_distance(true$rearranged_Fco1,mixture_r$rearranged_Fco1),
      mse_distance(true$rearranged_Fco0,naive_r$rearranged_Fco0),
      mse_distance(true$rearranged_Fco0,mixture_r$rearranged_Fco0)
    )
  )
  
  metrics_r <- bind_rows(metrics_raw, metrics_rearranged) %>%
    mutate(Rep = r)
  
  ############################################
  # 5. Class proportions
  ############################################
  phi_r <- data.frame(
    Rep = r,
    Method = c("Naive", "Mixture"),
    
    phi_at = c(naive_r$phi[1], mixture_r$phi[1]),
    phi_nt = c(naive_r$phi[2],mixture_r$phi[2]),
    phi_co = c(naive_r$phi[3],mixture_r$phi[3])
  )
  
  ############################################
  # 6. Counts for each Z and D*
  ############################################
  count_r <- data.frame(
    Rep = r,
    group = c(
      "Z=0, D*=0", "Z=0, D*=1", "Z=1, D*=0", "Z=1, D*=1"
      ),
    
    count = c(
      sum(data_r$Z == 0 & data_r$D_star == 0),
      sum(data_r$Z == 0 & data_r$D_star == 1),
      sum(data_r$Z == 1 & data_r$D_star == 0),
      sum(data_r$Z == 1 & data_r$D_star == 1)
    )
  )
  
  ############################################
  # 7. Histogram counts for each realization
  ############################################
  breaks <- seq(min(merged_data$Y),max(merged_data$Y),length.out = 31)
  bin_id <- cut(
    data_r$Y,
    breaks = breaks,
    include.lowest = TRUE,
    labels = FALSE
  )
  hist_r <- as.data.frame(
    table(
      Z = factor(data_r$Z, levels = c(0, 1)),
      D_star = factor(data_r$D_star, levels = c(0, 1)),
      bin_id = factor(bin_id, levels = 1:30)
    )
  ) %>%
    mutate(
      Rep = r,
      count = Freq
    ) %>%
    select(Rep, Z, D_star, bin_id, count)
  
  ############################################
  # 8. Save all results
  ############################################
  simulation_results[[r]] <- list(
    naive = naive_r,
    mixture = mixture_r,
    metrics = metrics_r,
    phi = phi_r,
    counts = count_r,
    histogram = hist_r
  )
  
}

##############################################
# Combine results from all realizations
##############################################
metrics_all <- bind_rows(
  lapply(simulation_results, function(x) x$metrics)
)
phi_all <- bind_rows(
  lapply(simulation_results, function(x) x$phi)
)
counts_all <- bind_rows(
  lapply(simulation_results, function(x) x$counts)
)
hist_all <- bind_rows(
  lapply(simulation_results, function(x) x$histogram)
)


##############################################
# AVERAGE CDFs
##############################################
# Helper to calculate average CDF across replications
average_cdf <- function(method, cdf_name) {
  cdf_matrix <- sapply(
    simulation_results,
    function(x) x[[method]][[cdf_name]]
  )
  rowMeans(cdf_matrix)
}
##############################################
# Naive: raw CDFs
##############################################
naive <- list(
  grid = true$grid,
  Fco1 = average_cdf("naive", "Fco1"),
  Fco0 = average_cdf("naive", "Fco0"),
  
  rearranged_Fco1 = average_cdf(
    "naive",
    "rearranged_Fco1"
  ),
  rearranged_Fco0 = average_cdf(
    "naive",
    "rearranged_Fco0"
  )
)

##############################################
# Mixture: raw CDFs
##############################################
mixture <- list(
  grid = true$grid,
  Fco1 = average_cdf("mixture", "Fco1"),
  Fco0 = average_cdf("mixture", "Fco0"),
  
  rearranged_Fco1 = average_cdf(
    "mixture",
    "rearranged_Fco1"
  ),
  rearranged_Fco0 = average_cdf(
    "mixture",
    "rearranged_Fco0"
  )
)

##############################################
# INITIAL PLOTS: D* (avg  across 1000 realizations)
##############################################
hist_average <- hist_all %>%
  group_by(Z, D_star, bin_id) %>%
  summarise(mean_count = mean(count), .groups = "drop"
  ) %>%
  mutate(
    midpoint = (
      breaks[as.integer(as.character(bin_id))] +
        breaks[as.integer(as.character(bin_id)) + 1]
    ) / 2,
    group_Dstar = interaction(Z, D_star)
  )

ggplot(
  hist_average,
  aes(x = midpoint, y = mean_count, fill = group_Dstar)
) +
  geom_col(
    width = diff(breaks)[1],
    color = "black",
    alpha = 0.7
  ) +
  facet_grid(Z ~ D_star, labeller = labeller(
    Z = c(`0` = "Z = 0", `1` = "Z = 1"),
    D_star = c(`0` = "D* = 0", `1` = "D* = 1")
  )) +
  scale_fill_manual(values = my_colors) +
  guides(fill = "none") +
  labs(
    x = "Mental Health Score (MCS-8)",
    y = "Average Count",
    title = "Average Distribution of Mental Health by Lottery (Z) and Misclassified Treatment (D*)",
    subtitle = paste("Average across", n_rep, "realizations")
  ) +
  theme_minimal()

##############################################
# Average counts across 1000 realizations
##############################################
plot_df_star <- counts_all %>%
  group_by(group) %>%
  summarise(
    count = mean(count),
    .groups = "drop"
  ) %>%
  mutate(
    group = factor(
      group,
      levels = c(
        "Z=0, D*=0",
        "Z=0, D*=1",
        "Z=1, D*=0",
        "Z=1, D*=1"
      )
    )
  )
ggplot(plot_df_star, aes(x = group, y = count, fill = group)) +
  geom_bar(stat = "identity", width = 0.7) +
  geom_text(
    aes(label = round(count, 2)),
    vjust = -0.3,
    size = 4.5
  ) +
  scale_fill_manual(values = c(
    "Z=0, D*=0" = "darkturquoise",
    "Z=0, D*=1" = "deeppink",
    "Z=1, D*=0" = "darkolivegreen1",
    "Z=1, D*=1" = "purple"
  )) +
  labs(
    title = "Average Counts by Lottery Status (Z) and Misclassified Treatment (D*)",
    subtitle = paste("Average across", n_rep, "realizations"),
    x = "",
    y = "Average Number of Individuals"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold")
  )

##############################################
# CDF plots: RAW estimates
##############################################
plot_cdf <- function(
    true_cdf,
    naive_cdf,
    mixture_cdf,
    y_label,
    plot_title,
    rearranged = FALSE
) {

  plot_data <- data.frame(
    y = true$grid,
    Benchmark = true_cdf,
    Naive_Dstar = naive_cdf,
    Mixture_Dstar = mixture_cdf
  )
  
  plot_long <- tidyr::pivot_longer(
    plot_data,
    cols = -y,
    names_to = "Method",
    values_to = "CDF"
  )
  
  if (rearranged) {
    labels <- c(
      "Naive_Dstar" = "Naive: D* (rearranged)",
      "Benchmark" = "Benchmark: true D (rearranged)",
      "Mixture_Dstar" = "Mixture: D* (rearranged)"
    )
  } else {
    labels <- c(
      "Naive_Dstar" = "Naive: D*",
      "Benchmark" = "Benchmark: true D",
      "Mixture_Dstar" = "Mixture: D*"
    )
  }
  ggplot(
    plot_long,
    aes(
      x = y,
      y = CDF,
      color = Method,
      linetype = Method
    )
  ) +
    geom_line(linewidth = 1) +
    scale_color_manual(
      values = c(
        "Naive_Dstar" = "purple",
        "Benchmark" =  "darkturquoise",
        "Mixture_Dstar" = "deeppink"
      ),
      labels = labels
    ) +
    scale_linetype_manual(
      values = c(
        "Naive_Dstar" = "dotted",
        "Benchmark" = "solid",
        "Mixture_Dstar" = "dashed"
      ),
      labels = labels
    ) +
    labs(
      x = "Y",
      y = y_label,
      title = plot_title,
      color = "Method",
      linetype = "Method"
    ) +
    theme_bw()
}

##############################################
# Raw Fco1 & Fco0
##############################################
p_F1_raw <- plot_cdf(
  true$Fco1,
  naive$Fco1,
  mixture$Fco1,
  expression(F[co]^1),
  "Average raw complier CDF under treatment"
)

p_F0_raw <- plot_cdf(
  true$Fco0,
  naive$Fco0,
  mixture$Fco0,
  expression(F[co]^0),
  "Average raw complier CDF under control"
)

# Display plots
p_F1_raw
p_F0_raw
##############################################
# CDF plots: REARRANGED estimates
##############################################

##############################################
# Rearranged Fco1 & Fco0
##############################################

p_F1_rearranged <- plot_cdf(
  true$rearranged_Fco1,
  naive$rearranged_Fco1,
  mixture$rearranged_Fco1,
  expression(F[co]^1),
  "Average rearranged complier CDF under treatment",
  rearranged = TRUE
)

p_F0_rearranged <- plot_cdf(
  true$rearranged_Fco0,
  naive$rearranged_Fco0,
  mixture$rearranged_Fco0,
  expression(F[co]^0),
  "Average rearranged complier CDF under control",
  rearranged = TRUE
)

# Display plots
p_F1_rearranged
p_F0_rearranged
##############################################
# METRICS: RAW AND REARRANGED CDFs
##############################################
# Average metrics across all realizations
metric_results <- metrics_all %>%
  group_by(Outcome, Type, Method) %>%
  summarise(
    Sup_norm = mean(Sup_norm),
    MSE = mean(MSE),
    .groups = "drop"
  )
##############################################
# Round metrics
##############################################
metric_results_display <- metric_results %>%
  mutate(
    Sup_norm = round(Sup_norm, 4),
    MSE = round(MSE, 4)
  )
print(metric_results_display)

##############################################
# Prepare factors for plots
##############################################
metric_results_display <- metric_results_display %>%
  mutate(
    Outcome = factor(Outcome, levels = c("Fco1", "Fco0")),
    Type = factor(Type, levels = c("Raw", "Rearranged")),
    Method = factor(Method, levels = c("Naive", "Mixture"))
  )
##############################################
# 1. Supremum norm
##############################################
p_sup <- ggplot(
  metric_results_display,
  aes(x = Method, y = Sup_norm, fill = Method)
) +
  geom_col(
    width = 0.65,position = position_dodge()
  ) +
  geom_text(
    aes(label = sprintf("%.4f", Sup_norm)),vjust = -0.4,size = 3.5
  ) +
  facet_grid(Type ~ Outcome) +
  scale_fill_manual(
    values = c(
      "Naive" = "purple",
      "Mixture" = "deeppink"
    )
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.15))
  ) +
  labs(
    title = "Average Supremum Norm Distance",
    subtitle = paste("Average across", n_rep, "realizations"),
    x = NULL,
    y = "Average Supremum norm",
    fill = "Method"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    panel.grid.major.x = element_blank()
  )
print(p_sup)

##############################################
# 2. Mean squared error
##############################################
p_mse <- ggplot(
  metric_results_display,
  aes(x = Method, y = MSE, fill = Method)
) +
  geom_col(width = 0.65,position = position_dodge()) +
  geom_text(
    aes(label = sprintf("%.4f", MSE)),vjust = -0.4,size = 3.5
  ) +
  facet_grid(Type ~ Outcome) +
  scale_fill_manual(
    values = c(
      "Naive" = "purple",
      "Mixture" = "deeppink"
    )
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2))) +
  labs(
    title = "Average Mean Squared Error",
    subtitle = paste("Average across", n_rep, "realizations"),
    x = NULL,
    y = "Average MSE",
    fill = "Method"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "bottom",
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    panel.grid.major.x = element_blank()
  )
print(p_mse)

##############################################
# CLASS PROPORTIONS
##############################################
# Average phi estimates across realizations
phi_average <- phi_all %>%
  group_by(Method) %>%
  summarise(
    phi_at = mean(phi_at),
    phi_nt = mean(phi_nt),
    phi_co = mean(phi_co),
    .groups = "drop"
  )
##############################################
# Add benchmark
##############################################
phi_results <- bind_rows(
  data.frame(
    Method = "Benchmark: true D",
    phi_at = true$phi[1],
    phi_nt = true$phi[2],
    phi_co = true$phi[3]
  ),
  data.frame(
    Method = "Naive: D*",
    phi_at = phi_average$phi_at[phi_average$Method == "Naive"],
    phi_nt = phi_average$phi_nt[phi_average$Method == "Naive"],
    phi_co = phi_average$phi_co[phi_average$Method == "Naive"]
  ),
  data.frame(
    Method = "Mixture: D*",
    phi_at = phi_average$phi_at[phi_average$Method == "Mixture"],
    phi_nt = phi_average$phi_nt[phi_average$Method == "Mixture"],
    phi_co = phi_average$phi_co[phi_average$Method == "Mixture"]
  )
) %>%
  mutate(
    across(where(is.numeric), ~ round(.x, 4))
  )

print(phi_results)
##############################################
# Bar chart: class proportions
##############################################
phi_long <- phi_results %>%
  pivot_longer(
    cols = c(phi_at, phi_nt, phi_co),
    names_to = "Class",
    values_to = "Proportion"
  ) %>%
  mutate(
    Class = factor(
      Class,
      levels = c("phi_at", "phi_nt", "phi_co"),
      labels = c("Always-takers", "Never-takers", "Compliers")
    ),
    Method = factor(
      Method,
      levels = c(
        "Benchmark: true D",
        "Naive: D*",
        "Mixture: D*"
      )
    )
  )
p_phi <- ggplot(
  phi_long,
  aes(x = Method, y = Proportion, fill = Method)
) +
  geom_col(width = 0.7) +
  geom_text(
    aes(label = sprintf("%.4f", Proportion)),
    vjust = -0.3,
    size = 3.5
  ) +
  facet_wrap(~Class, nrow = 1) +
  scale_fill_manual(
    values = c(
      "Benchmark: true D" = "darkturquoise",
      "Naive: D*" = "purple",
      "Mixture: D*" = "deeppink"
    )
  ) +
  scale_y_continuous(
    expand = expansion(mult = c(0, 0.15))
  ) +
  labs(
    title = "Average Class Proportions",
    subtitle = paste("Naive and mixture estimates averaged across", n_rep, "realizations"),
    x = NULL,
    y = "Proportion",
    fill = "Method"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    legend.position = "none",
    strip.text = element_text(face = "bold"),
    plot.title = element_text(face = "bold"),
    axis.text.x = element_text(angle = 30, hjust = 1),
    panel.grid.major.x = element_blank()
  )
print(p_phi)

##############################################
# MONOTONICITY DIAGNOSTICS
##############################################
check_monotone <- function(F, tol = 1e-10) {
  diffs <- diff(F)
  list(
    violated = any(diffs < -tol),
    n_violations = sum(diffs < -tol),
    min_difference = min(diffs),
    max_difference_abs = max(abs(diffs))
  )
}
##############################################
# Curves: average estimates
##############################################
curves <- list(
  "Benchmark Fco1 raw" = true$Fco1,
  "Benchmark Fco0 raw" = true$Fco0,
  
  "Naive Fco1 raw" = naive$Fco1,
  "Naive Fco0 raw" = naive$Fco0,
  
  "Mixture Fco1 raw" = mixture$Fco1,
  "Mixture Fco0 raw" = mixture$Fco0,
  
  "Benchmark Fco1 rearranged" = true$rearranged_Fco1,
  "Benchmark Fco0 rearranged" = true$rearranged_Fco0,
  
  "Naive Fco1 rearranged" = naive$rearranged_Fco1,
  "Naive Fco0 rearranged" = naive$rearranged_Fco0,
  
  "Mixture Fco1 rearranged" = mixture$rearranged_Fco1,
  "Mixture Fco0 rearranged" = mixture$rearranged_Fco0
  
)

##############################################
# Calculate diagnostics
##############################################
results <- bind_rows(lapply(names(curves), function(nm) {
  chk <- check_monotone(curves[[nm]])
  data.frame(
    Curve = nm,
    Violated = chk$violated,
    N_violations = chk$n_violations,
    Minimum_increment = chk$min_difference,
    Maximum_increment_abs = chk$max_difference_abs
  )
})) %>%
  mutate(
    Minimum_increment = round(Minimum_increment, 6),
    Maximum_increment_abs = round(Maximum_increment_abs, 6)
  )
print(results)
