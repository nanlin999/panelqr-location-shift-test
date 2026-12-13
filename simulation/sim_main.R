# Simulations for "A scalable test for location-shift individual effects in panel quantile regression" (Section 5).
# Estimators: FE-QR (sparse interior point, quantreg::rq.fit.sfn) and unsmoothed two-step (within OLS + rq "fn").
# Jackknife: FE-QR with a split aligned to tau*T where one exists (Remark 1); two-step with equal halves.
# Tests: group-based t test over M groups (machines); Wald statistics of the Supplementary Material (pooled = 1 adds the pooled one).
# Usage: Rscript sim_main.R <n> <T> <kappa> <R> <M> <pooled:0/1> [tau] [err: normal|t3|chisq3] [csv]
suppressMessages({library(quantreg); library(SparseM); library(parallel)})

args <- commandArgs(TRUE)
n <- as.integer(args[1]); T <- as.integer(args[2]); kappa <- as.numeric(args[3])
R <- as.integer(args[4]); M <- as.integer(args[5]); do_pooled <- as.integer(args[6]) == 1
tau <- if (length(args) >= 7) as.numeric(args[7]) else 0.75
err <- if (length(args) >= 8) args[8] else "normal"
csv <- if (length(args) >= 9) args[9] else NA
# error distributions (mean zero): normal, Student t with 3 df (heavy tails), standardized chi-square with 3 df (skewed)
rerr <- switch(err, normal = function(N) rnorm(N), t3 = function(N) rt(N, 3), chisq3 = function(N) (rchisq(N, 3) - 3) / sqrt(6))
qerr <- switch(err, normal = function(p) qnorm(p), t3 = function(p) qt(p, 3), chisq3 = function(p) (qchisq(p, 3) - 3) / sqrt(6))
gamma <- 0.5; beta_true <- 1 + gamma * qerr(tau)

gen <- function(n, T, kappa) {
  a <- rchisq(n, 1); A <- rep(a, each = T)
  x <- 0.5 * (A + rchisq(n * T, 1)); u <- rerr(n * T)
  list(y = A + x + (1 + gamma * x + kappa * A) * u, x = x, id = rep(seq_len(n), each = T), n = n, T = T)
}
psi <- function(u) tau - (u <= 0)

# ---- estimators returning slope, residuals and the pieces needed for influence functions ----
fe_fit <- function(y, x, id, n) {
  N <- length(y)
  X <- new("matrix.csr", ra = as.numeric(rbind(x, 1)), ja = as.integer(rbind(1L, 1L + id)),
           ia = as.integer(seq(1, by = 2, length.out = N + 1)), dimension = as.integer(c(N, n + 1)))
  cf <- rq.fit.sfn(X, y, tau = tau)$coef
  list(beta = unname(cf[1]), u = y - cf[1 + id] - cf[1] * x)
}
ts_fit <- function(y, x, id) {
  yb <- ave(y, id); xb <- ave(x, id); xdd <- x - xb; ydd <- y - yb
  theta <- sum(xdd * ydd) / sum(xdd^2)
  atil <- yb - xb * theta
  b <- rq.fit(cbind(1, x), y - atil, tau = tau, method = "fn")$coef
  list(beta = unname(b[2]), u = y - atil - b[1] - b[2] * x, eps = ydd - xdd * theta, xdd = xdd, xb = xb)
}
split_T1 <- function(T, aligned) {
  if (!aligned || abs(tau * T - round(tau * T)) > 1e-8) return(T %/% 2)
  cand <- 1:(T - 1); ok <- cand[abs(tau * cand - round(tau * cand)) < 1e-8]
  if (length(ok) == 0) return(T %/% 2)   # no aligned split exists (e.g. tau = 0.1, T = 10)
  ok[which.min(abs(ok - T / 2))]
}
spj <- function(d, fit, T1) {
  h1 <- rep((1:d$T) <= T1, d$n); T2 <- d$T - T1
  full <- fit(d, rep(TRUE, length(d$y)))
  b1 <- fit(d, h1)$beta; b2 <- fit(d, !h1)$beta
  list(full = full, spj = unname(2 * full$beta - (T1 / d$T) * b1 - (T2 / d$T) * b2))
}
fe_on <- function(d, sel) fe_fit(d$y[sel], d$x[sel], d$id[sel], d$n)
ts_on <- function(d, sel) ts_fit(d$y[sel], d$x[sel], d$id[sel])

# ---- contrast and clustered variance contribution for one panel (pooled panel or one machine) ----
contrast <- function(d) {
  fe <- spj(d, fe_on, split_T1(d$T, TRUE)); ts <- spj(d, ts_on, split_T1(d$T, FALSE))
  N <- length(d$y)
  # FE influence function (Chiang-Wu): z = x - gamma_i, gamma_i density-weighted individual mean
  uf <- fe$full$u; hf <- (IQR(uf) / 1.349) * d$T^(-1/8); kf <- dnorm(uf / hf) / hf
  gi <- ave(kf * d$x, d$id) / pmax(ave(kf, d$id), 1e-10); z <- d$x - gi
  Gam <- mean(kf * z^2); psiFE <- z * psi(uf) / Gam
  # two-step influence function: Z = psi(u_hat) W + A B^{-1} xdd eps_hat (gamma^W_i reproduced by u_hat)
  tf <- ts$full; ut <- tf$u; ht <- (IQR(ut) / 1.349) * d$T^(-1/8); kt <- dnorm(ut / ht) / ht
  Psi <- matrix(c(mean(kt), mean(kt * d$x), mean(kt * d$x), mean(kt * d$x^2)), 2, 2)
  A <- c(mean(kt * tf$xb), mean(kt * d$x * tf$xb)); Bw <- mean(tf$xdd^2)
  Z1 <- psi(ut) + A[1] / Bw * tf$xdd * tf$eps; Z2 <- psi(ut) * d$x + A[2] / Bw * tf$xdd * tf$eps
  Pinv <- solve(Psi); psiTS <- Pinv[2, 1] * Z1 + Pinv[2, 2] * Z2
  Si <- rowsum(psiTS - psiFE, d$id)[, 1]
  c(D = ts$spj - fe$spj, V = sum(Si^2), fe_spj = fe$spj, ts_spj = ts$spj, fe_raw = fe$full$beta, ts_raw = tf$beta)
}
subpanel <- function(d, ids) {
  sel <- d$id %in% ids
  list(y = d$y[sel], x = d$x[sel], id = match(d$id[sel], ids), n = length(ids), T = d$T)
}

one_rep <- function(r) {
  d <- gen(n, T, kappa); NT <- n * T
  out <- c()
  if (do_pooled) {
    cp <- contrast(d)
    out <- c(out, W_pooled = NT * cp[["D"]]^2 / (cp[["V"]] / NT), D_pooled = cp[["D"]], sd_hat_pooled = sqrt(cp[["V"]] / NT),
             fe_spj = cp[["fe_spj"]] - beta_true, ts_spj = cp[["ts_spj"]] - beta_true,
             fe_raw = cp[["fe_raw"]] - beta_true, ts_raw = cp[["ts_raw"]] - beta_true)
  }
  groups <- split(seq_len(n), rep(seq_len(M), length.out = n))
  cm <- sapply(groups, function(g) contrast(subpanel(d, g)))
  Dbar <- mean(cm["D", ]); SigM <- sum(cm["V", ]) / NT
  tstat <- Dbar / (sd(cm["D", ]) / sqrt(M))
  c(out, W_oneround = NT * Dbar^2 / SigM, D_oneround = Dbar, sd_hat_oneround = sqrt(SigM), t = tstat,
    fe_spj_m = mean(cm["fe_spj", ]) - beta_true, ts_spj_m = mean(cm["ts_spj", ]) - beta_true)
}

# Replications r, r + 7, r + 14, ... are computed, in this order, from the r-th of 7 consecutive L'Ecuyer-CMRG
# random-number streams following the seed. The results therefore do not depend on the number of cores used;
# the streams are computed in parallel where the operating system allows it.
run_reps <- function(R, f, streams = 7) {
  s <- get(".Random.seed", envir = .GlobalEnv); seeds <- vector("list", streams)
  for (j in seq_len(streams)) { s <- nextRNGStream(s); seeds[[j]] <- s }
  idx <- lapply(seq_len(streams), function(j) if (j <= R) seq(j, R, by = streams) else integer(0))
  chain <- function(j) { assign(".Random.seed", seeds[[j]], envir = .GlobalEnv); lapply(idx[[j]], f) }
  cores <- if (.Platform$OS.type == "windows") 1L else min(streams, detectCores())
  out <- mclapply(seq_len(streams), chain, mc.cores = cores, mc.set.seed = FALSE)
  res <- vector("list", R)
  for (j in seq_len(streams)) res[idx[[j]]] <- out[[j]]
  do.call(rbind, res)
}

RNGkind("L'Ecuyer-CMRG"); set.seed(1000 * n + 10 * T + round(100 * kappa) + (err != "normal") * (1e7 * match(err, c("normal", "t3", "chisq3")) + round(1e5 * tau)))
t0 <- proc.time()[["elapsed"]]
res <- run_reps(R, one_rep)
NT <- n * T; crit <- qchisq(0.95, 1); tcrit <- qt(0.975, M - 1)
line <- sprintf("err=%s n=%d T=%d kappa=%.2f tau=%.2f R=%d M=%d split_FE=%d", err, n, T, kappa, tau, R, M, split_T1(T, TRUE))
if (do_pooled) {
  sd_emp <- sd(sqrt(NT) * res[, "D_pooled"])
  line <- paste0(line, sprintf(" | pooled Wald rej %.3f, sd_hat/sd_emp %.2f | bias FE %+.4f TS %+.4f FE-SPJ %+.4f TS-SPJ %+.4f | sd FE-SPJ %.4f TS-SPJ %.4f",
    mean(res[, "W_pooled"] > crit), mean(res[, "sd_hat_pooled"]) / sd_emp,
    mean(res[, "fe_raw"]), mean(res[, "ts_raw"]), mean(res[, "fe_spj"]), mean(res[, "ts_spj"]), sd(res[, "fe_spj"]), sd(res[, "ts_spj"])))
}
sd_emp_m <- sd(sqrt(NT) * res[, "D_oneround"])
line <- paste0(line, sprintf(" | one-round Wald rej %.3f, sd_hat/sd_emp %.2f | t-test rej %.3f | machine-avg bias FE-SPJ %+.4f TS-SPJ %+.4f | %.0fs",
  mean(res[, "W_oneround"] > crit), mean(res[, "sd_hat_oneround"]) / sd_emp_m, mean(abs(res[, "t"]) > tcrit),
  mean(res[, "fe_spj_m"]), mean(res[, "ts_spj_m"]), proc.time()[["elapsed"]] - t0))
cat(line, "\n")
if (!is.na(csv)) {
  row <- data.frame(err = err, n = n, T = T, kappa = kappa, tau = tau, R = R, G = M, split_FE = split_T1(T, TRUE),
                    rej_t = mean(abs(res[, "t"]) > tcrit), rej_wald_oneround = mean(res[, "W_oneround"] > crit),
                    bias_fe_spj = mean(res[, "fe_spj_m"]), bias_ts_spj = mean(res[, "ts_spj_m"]),
                    # with pooled = 1: Supplementary Tables S1 and S2 (full-panel estimates); NA otherwise
                    rej_wald_pooled = if (do_pooled) mean(res[, "W_pooled"] > crit) else NA,
                    pooled_bias_fe = if (do_pooled) mean(res[, "fe_raw"]) else NA,
                    pooled_bias_fe_spj = if (do_pooled) mean(res[, "fe_spj"]) else NA,
                    pooled_bias_ts = if (do_pooled) mean(res[, "ts_raw"]) else NA,
                    pooled_bias_ts_spj = if (do_pooled) mean(res[, "ts_spj"]) else NA,
                    pooled_sd_fe_spj = if (do_pooled) sd(res[, "fe_spj"]) else NA,
                    pooled_sd_ts_spj = if (do_pooled) sd(res[, "ts_spj"]) else NA,
                    secs = round(proc.time()[["elapsed"]] - t0))
  write.table(row, csv, sep = ",", row.names = FALSE, col.names = !file.exists(csv), append = file.exists(csv))
}
