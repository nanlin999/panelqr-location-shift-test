# Calibrated size check for Section 6: the group-based test on simulated outcomes that satisfy the location-shift null,
# using the observed regressors of the London panel, with serial dependence and common day shocks calibrated to the data.
#   y*_it = alpha_i + x_it'b + (1 + x_it'g) Q(U_it),  U_it = Phi(sqrt(rho) c_t + sqrt(1 - rho) e_it),
#   c_t and e_it Gaussian AR(1) with unit variance and coefficients phi_c, phi_e; Q the empirical quantile function of the
#   within residuals of log consumption. Then Q_{y*}(tau | x, alpha_i) = alpha_i + Q(tau) + x'{b + g Q(tau)}: Canay's model.
# Calibration (from log daily kWh): alpha_i = household means; b = median FE-SPJ slopes; g from the interquartile
#   difference of the FE-SPJ slopes; rho, phi_c, phi_e from the within residuals.
# Usage: Rscript application/app_size.R <panel.csv.gz> <R> <G> <tau1,tau2,...> <dep: 1 calibrated, 0 iid> <out.csv>
args <- commandArgs(TRUE)
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "app_funcs.R"))
dat <- read.csv(gzfile(args[1])); Rrep <- as.integer(args[2]); G <- as.integer(args[3])
taus <- as.numeric(strsplit(args[4], ",")[[1]]); dep <- as.integer(args[5]) == 1; out <- args[6]
dat$y <- log(dat$kwh)
n <- length(unique(dat$id)); Tn <- length(unique(dat$t)); X <- as.matrix(dat[, xn])
stopifnot(all(dat$t == rep(seq_len(Tn), n)))

# --- calibration ---
Xd <- X - apply(X, 2, ave, dat$id); e <- (dat$y - ave(dat$y, dat$id)) - drop(Xd %*% qr.solve(Xd, dat$y - ave(dat$y, dat$id)))
Em <- matrix(e, Tn, n)                                    # T x n residual matrix
m <- rowMeans(Em); rho <- var(m) / var(e)
ac1 <- function(v) cor(v[-1], v[-length(v)])
phi_tot <- mean(apply(Em, 2, ac1)); phi_c <- ac1(m); phi_e <- (phi_tot - rho * phi_c) / (1 - rho)
if (!dep) { rho <- 0; phi_c <- 0; phi_e <- 0 }
Qs <- sort(e); qfun <- function(u) Qs[pmax(1, ceiling(u * length(Qs)))]
iqr <- unname(diff(quantile(e, c(0.25, 0.75))))
b <- c(0.0198, 0.0431, 0.0089, -0.0925, 0.0628)          # FE-SPJ estimates at tau = 0.5 (application table in Section 6)
g <- (c(0.0218, 0.0621, 0.0299, -0.0995, 0.0776) - c(0.0176, 0.0159, -0.0186, -0.0836, 0.0428)) / iqr
alpha <- rep(tapply(dat$y, dat$id, mean), each = Tn); scale <- 1 + drop(X %*% g); stopifnot(min(scale) > 0)
cat(sprintf("calibration: rho %.4f, phi_c %.3f, phi_e %.3f (total lag-1 autocorr %.3f), IQR %.3f, scale range [%.2f, %.2f]\n",
            rho, phi_c, phi_e, phi_tot, iqr, min(scale), max(scale)))

ar1 <- function(Tn, k, phi) {                             # T x k matrix of unit-variance Gaussian AR(1) series
  Z <- matrix(rnorm(Tn * k), Tn, k)
  if (phi != 0) for (t in 2:Tn) Z[t, ] <- phi * Z[t - 1, ] + sqrt(1 - phi^2) * Z[t, ]
  Z
}
gen <- function() {
  Zc <- ar1(Tn, 1, phi_c)[, 1]; Ze <- ar1(Tn, n, phi_e)
  U <- pnorm(sqrt(rho) * Zc + sqrt(1 - rho) * Ze)       # column i = household i, rows = days
  alpha + drop(X %*% b) + scale * qfun(c(U))
}

RNGkind("L'Ecuyer-CMRG"); set.seed(20131 + 7 * dep)
d0 <- dat[, c("id", "week", xn)]
if (dep) {                                                # check: dependence of the simulated residuals
  d0$y <- gen(); Xs <- X - apply(X, 2, ave, dat$id); es <- d0$y - ave(d0$y, dat$id); es <- es - drop(Xs %*% qr.solve(Xs, es))
  Es <- matrix(es, Tn, n); cat(sprintf("simulated: rho %.4f, total lag-1 autocorr %.3f\n", var(rowMeans(Es)) / var(es), mean(apply(Es, 2, ac1))))
}
safe_write <- function(row, out) {                        # forked workers can interrupt file opening (EINTR): retry
  for (k in 1:20) {
    ok <- tryCatch({ write.table(row, out, sep = ",", append = file.exists(out), col.names = !file.exists(out), row.names = FALSE); TRUE },
                   error = function(e) FALSE)
    if (ok) return(invisible(TRUE)); Sys.sleep(0.5)
  }
  stop("could not write ", out)
}
done <- if (file.exists(out)) unique(read.csv(out)$rep) else integer(0)   # resume: skip finished replications
t0 <- proc.time()[["elapsed"]]
for (r in setdiff(seq_len(Rrep), done)) {
  set.seed(1e5 * (1 + dep) + r)                           # one seed per replication: reproducible and resumable
  d0$y <- gen(); grp <- sample(rep(seq_len(G), length.out = n))
  for (tau in taus) {
    z <- group_test(d0, G, tau, grp)
    row <- data.frame(rep = r, tau = tau, dep = as.integer(dep), G = G, p_F = z$p_F, t(setNames(z$p_t, paste0("p_", xn))),
                      t(setNames(z$Db, paste0("D_", xn))))
    safe_write(row, out)
  }
  cat(sprintf("rep %d done, %.0fs\n", r, proc.time()[["elapsed"]] - t0))
}
