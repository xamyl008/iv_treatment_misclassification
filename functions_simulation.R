#' Define Parameters for the Simulation Study
#'
#' @param strength A character string specifying the instrument strength.
#'   Must be `"strong"`, `"medium"`, or `"weak"`.
#' @param pi0 Probability of a true negative classification,
#'   i.e., π_0 = P(D = 0 | D* = 0).
#' @param pi1 Probability of a true positive classification,
#'   i.e., π_1 = P(D = 1 | D* = 1).
#' @param mu A named numeric vector specifying the outcome means for
#'   compliers under no treatment (`co0`) and treatment (`co1`),
#'   always-takers (`at`), and never-takers (`nt`).
#'   Defaults to `c(co0 = -1, co1 = 1, at = 2, nt = -2)`.
#'
#' @return A list containing the simulation parameters, including the
#'   treatment probabilities (`p1`, `p0`), principal stratum proportions
#'   (`phi_at`, `phi_nt`, `phi_co`), outcome means (`mu`), and the
#'   sensitivity (`se`) and specificity (`sp`) of the misclassified
#'   treatment indicator.
sim_params <- function(strength = c("medium", "strong", "weak"),
                       pi0 = 0.75, pi1 = 0.80,
                       mu = c(co0 = -1, co1 = 1, at = 2, nt = -2)) {
  strength <- match.arg(strength)
  pp <- switch(strength,
               strong = c(p1 = 0.95, p0 = 0.15),
               medium = c(p1 = 0.70, p0 = 0.35),
               weak   = c(p1 = 0.50, p0 = 0.40))
  p1 <- pp[["p1"]]; p0 <- pp[["p0"]]
  eta <- p1 * 0.5 + p0 * 0.5
  sesp <- se_sp_from_eta(eta, pi0, pi1)
  
  list(pi0 = pi0, pi1 = pi1, p1 = p1, p0 = p0,
       phi_at = p0, phi_nt = 1 - p1, phi_co = 1 - p0 - (1 - p1),
       mu = mu,
       se = sesp[["se"]], sp = sesp[["sp"]])
}

#' Run One Replication of the Simulation Study
#'
#' @param n Sample size.
#' @param par A list of simulation parameters, as returned by
#'   `sim_params()`.
#' @param grid A numeric vector of evaluation points at which the CDFs
#'   are computed.
#'
#' @return A list containing the estimated CDFs and principal stratum
#'   proportions from the naive and mixture approaches, before and
#'   after rearrangement and truncation, as returned by `estimate_all()`.
sim_once <- function(n, par, grid) {
  with(par, {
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
    Dstar <- rbinom(n, 1, ifelse(D == 1, se, 1 - sp))
    
    # se, sp re-estimated from D* in every replication
    sesp <- se_sp_from_eta_star(mean(Dstar), pi0, pi1, check = FALSE)
    estimate_all(Y, Z, Dstar, grid, sesp[["se"]], sesp[["sp"]])
  })
}

#' Run Monte Carlo Simulations
#'
#' @param n Sample size for each simulation replication.
#' @param R Number of Monte Carlo replications.
#' @param par A list of simulation parameters, as returned by
#'   `sim_params()`.
#' @param grid A numeric vector of evaluation points at which the CDFs
#'   are computed.
#'
#' @return An array of estimated CDF values with dimensions
#'   (number of estimators, number of grid points, number of replications).
run_mc_sim <- function(n, R, par, grid) {
  res <- replicate(R, sim_once(n, par, grid)$cdf)   # 8 x m x R
  dimnames(res)[[1]] <- ALL_NAMES
  res
}

