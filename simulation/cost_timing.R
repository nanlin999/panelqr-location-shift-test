# Computing time of the components of the test (Table 4 of the manuscript).
# Single R process, sequential: no mclapply, R's reference (single-threaded) BLAS.
# Time = elapsed wall-clock seconds (proc.time), median over `reps` repetitions on independent draws,
# run with no other jobs on the machine. Model (5.1) with kappa = 0, tau = 0.75, normal errors.
# Usage: Rscript cost_timing.R [reps]
args <- commandArgs(TRUE); reps <- if (length(args)) as.integer(args[1]) else 3
suppressMessages({library(quantreg); library(SparseM)})
tau <- 0.75; gamma <- 0.5
gen <- function(n, T, kappa) {
  a <- rchisq(n, 1); A <- rep(a, each = T)
  x <- 0.5 * (A + rchisq(n * T, 1)); u <- rnorm(n * T)
  list(y = A + x + (1 + gamma * x + kappa * A) * u, x = x, id = rep(seq_len(n), each = T), n = n, T = T)
}
# FE-QR slope by sparse interior point on [x, individual dummies]
fe_slope <- function(y, x, id, n) {
  N <- length(y)
  X <- new("matrix.csr", ra = as.numeric(rbind(x, 1)), ja = as.integer(rbind(1L, 1L + id)),
           ia = as.integer(seq(1, by = 2, length.out = N + 1)), dimension = as.integer(c(N, n + 1)))
  rq.fit.sfn(X, y, tau = tau)$coef[1]
}
# two-step slope: within OLS, then quantile regression of the adjusted outcomes on (1, x)
twostep_slope <- function(y, x, id) {
  yb <- ave(y, id); xb <- ave(x, id)
  theta <- sum((x - xb) * (y - yb)) / sum((x - xb)^2)
  yt <- y - (yb - xb * theta)
  rq.fit(cbind(1, x), yt, tau = tau, method = "fn")$coef[2]
}
cat("R:", R.version.string, "| quantreg", as.character(packageVersion("quantreg")),
    "| SparseM", as.character(packageVersion("SparseM")), "\n")
cat("BLAS:", extSoftVersion()[["BLAS"]], "\n")
cat("CPU:", system("sysctl -n machdep.cpu.brand_string", intern = TRUE),
    "| RAM (GB):", as.numeric(system("sysctl -n hw.memsize", intern = TRUE)) / 2^30, "\n\n")
set.seed(11)
tm <- function(expr) { t0 <- proc.time()[["elapsed"]]; force(expr); proc.time()[["elapsed"]] - t0 }
for (s in list(c(5e3, 20), c(1e5, 10), c(1e5, 20), c(2e5, 20))) {
  n <- s[1]; T <- s[2]
  out <- t(sapply(seq_len(reps), function(r) {
    d <- gen(n, T, 0); h1 <- rep((1:T) <= T %/% 2, n)
    c(fe_full = tm(fe_slope(d$y, d$x, d$id, n)),
      fe_halves = tm({fe_slope(d$y[h1], d$x[h1], d$id[h1], n); fe_slope(d$y[!h1], d$x[!h1], d$id[!h1], n)}),
      ts_full = tm(twostep_slope(d$y, d$x, d$id)),
      ts_halves = tm({twostep_slope(d$y[h1], d$x[h1], d$id[h1]); twostep_slope(d$y[!h1], d$x[!h1], d$id[!h1])}))
  }))
  m <- apply(out, 2, median)
  cat(sprintf("n=%g T=%d (median of %d): FE full %.2f, FE halves %.2f, FE-SPJ %.2f | TS full %.2f, TS-SPJ %.2f | ratio %.2f | range FE-SPJ %.2f-%.2f\n",
              n, T, reps, m[1], m[2], m[1] + m[2], m[3], m[3] + m[4], (m[3] + m[4]) / (m[1] + m[2]),
              min(out[, 1] + out[, 2]), max(out[, 1] + out[, 2])))
  flush.console()
}
