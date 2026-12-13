# Data-generating process of the Monte Carlo study (Section 5.1, model (5.1)):
#
#   y_it = alpha_i + x_it + (1 + gamma x_it + kappa alpha_i) u_it,
#   alpha_i ~ chi^2_1,  x_it = (alpha_i + e_it) / 2,  e_it ~ chi^2_1,  u_it ~ F,  all independent,
#
# with F the standard normal ("normal"), Student t with 3 degrees of freedom ("t3") or chi^2_3 standardized to mean
# zero and unit variance ("chisq3"). kappa = 0 gives location-shift individual effects (the null hypothesis);
# for kappa > 0, alpha_i(tau) = alpha_i {1 + kappa F^{-1}(tau)} + F^{-1}(tau) varies with tau.
# The slope is beta(tau) = 1 + gamma F^{-1}(tau).
#
# Returns a data frame with columns id, period, y, x (sorted by id, then period); attribute "beta" holds a function
# of tau giving beta(tau).
simulate_panel <- function(n, T, kappa = 0, err = c("normal", "t3", "chisq3"), gamma = 0.5) {
  err <- match.arg(err)
  rerr <- switch(err, normal = function(N) rnorm(N), t3 = function(N) rt(N, 3),
                 chisq3 = function(N) (rchisq(N, 3) - 3) / sqrt(6))
  qerr <- switch(err, normal = qnorm, t3 = function(p) qt(p, 3), chisq3 = function(p) (qchisq(p, 3) - 3) / sqrt(6))
  a <- rchisq(n, 1); A <- rep(a, each = T)
  x <- 0.5 * (A + rchisq(n * T, 1)); u <- rerr(n * T)
  d <- data.frame(id = rep(seq_len(n), each = T), period = rep(seq_len(T), n),
                  y = A + x + (1 + gamma * x + kappa * A) * u, x = x)
  attr(d, "beta") <- function(tau) 1 + gamma * qerr(tau)
  d
}
