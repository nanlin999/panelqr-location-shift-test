# Example: the estimators and the location-shift test on one simulated panel.
# Run from the repository root:  Rscript examples/example_simulation.R
# Takes about a minute on one core.
source("R/location_shift_test.R")
source("R/simulate_panel.R")

set.seed(1)
tau <- 0.75
d <- simulate_panel(n = 2000, T = 20, kappa = 0, err = "normal")   # null hypothesis: location-shift effects
beta_tau <- attr(d, "beta")(tau)
cat(sprintf("Simulated panel: n = 2000, T = 20, tau = %.2f, true beta(tau) = %.4f\n\n", tau, beta_tau))

# 1. FE-QR and TS-QR estimators on the full panel
b_fe <- fe_qr(d$y, d$x, d$id, tau)
b_ts <- ts_qr(d$y, d$x, d$id, tau)

# 2. Split-panel jackknife corrections. FE-QR: split aligned so that tau * T1 is an integer (here T1 = 8, Remark 1);
#    TS-QR: equal halves (T1 = 10).
half_fe <- split_half(d$period, tau, aligned = TRUE)
half_ts <- split_half(d$period, tau, aligned = FALSE)
b_fe_spj <- spj(fe_qr, d$y, d$x, d$id, half_fe, tau)
b_ts_spj <- spj(ts_qr, d$y, d$x, d$id, half_ts, tau)

print(round(data.frame(estimate = c(b_fe, b_ts, b_fe_spj, b_ts_spj),
                       error = c(b_fe, b_ts, b_fe_spj, b_ts_spj) - beta_tau,
                       row.names = c("FE-QR", "TS-QR", "FE-QR, SPJ", "TS-QR, SPJ")), 4))

# 3. Group-based test with G = 20 random groups of individuals. With a panel distributed across machines, pass the
#    machine of each individual as `groups`; the test then needs one round of communication (Section 4.1).
test <- location_shift_test(d$y, d$x, d$id, tau, G = 20, half_fe = half_fe, half_ts = half_ts)
cat("\nLocation-shift test (G = 20):\n")
print(round(test$coef, 4))

# Under an alternative (kappa > 0) the TS-QR estimator is inconsistent and the test rejects:
d1 <- simulate_panel(n = 2000, T = 20, kappa = 0.25, err = "normal")
test1 <- location_shift_test(d1$y, d1$x, d1$id, tau, G = 20, half_fe = half_fe, half_ts = half_ts)
cat("\nSame design with kappa = 0.25:\n")
print(round(test1$coef, 4))
