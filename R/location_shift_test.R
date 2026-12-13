# Functions for "A scalable test for location-shift individual effects in panel quantile regression".
#
# Model: Q_tau(y_it | x_it, alpha_i) = alpha_i(tau) + x_it' beta(tau), i = 1, ..., n, t = 1, ..., T.
#
#   fe_qr()        fixed-effects quantile regression (FE-QR) estimator of beta(tau)
#   ts_qr()        two-step (TS-QR) estimator of Canay (2011)
#   spj()          split-panel jackknife (SPJ) correction of either estimator
#   split_half()   first-half indicator for the jackknife, with the split aligned to tau * T1 (Remark 1)
#   location_shift_test()  group-based test of the location-shift hypothesis (Section 3.3); with the
#                  machines of a distributed panel as groups, it is the one-round test of Section 4.1
#
# Arguments shared by the functions:
#   y    outcome, length N = n * T
#   X    N x p matrix (or vector) of regressors, without an intercept
#   id   individual identifier, length N
#   tau  quantile level in (0, 1)
suppressMessages({library(quantreg); library(SparseM); library(parallel)})

# FE-QR: quantile regression of y on X and one dummy per individual, computed by the sparse
# Frisch-Newton interior-point algorithm (quantreg::rq.fit.sfn). Returns the p slope coefficients.
fe_qr <- function(y, X, id, tau) {
  X <- as.matrix(X); N <- length(y); p <- ncol(X)
  id <- match(id, unique(id)); n <- max(id)
  D <- new("matrix.csr", ra = as.numeric(t(cbind(X, 1))),
           ja = as.integer(t(cbind(matrix(seq_len(p), N, p, byrow = TRUE), p + id))),
           ia = as.integer(seq(1, by = p + 1, length.out = N + 1)), dimension = as.integer(c(N, p + n)))
  b <- rq.fit.sfn(D, y, tau = tau, control = list(tmpmax = 1e6, nnzlmax = 1e8, small = 1e-06))$coef[seq_len(p)]
  setNames(b, colnames(X))
}

# TS-QR: (1) within (fixed-effects least-squares) estimator theta; (2) alpha_tilde_i = mean_t(y_it - x_it' theta);
# (3) quantile regression of y_it - alpha_tilde_i on (1, x_it) by the Frisch-Newton algorithm. Returns the slopes.
ts_qr <- function(y, X, id, tau) {
  X <- as.matrix(X)
  Xb <- apply(X, 2, ave, id); Xd <- X - Xb; yd <- y - ave(y, id)
  theta <- qr.solve(Xd, yd)
  atil <- ave(y, id) - drop(Xb %*% theta)
  b <- rq.fit(cbind(1, X), y - atil, tau = tau, method = "fn")$coef[-1]
  setNames(b, colnames(X))
}

# Split-panel jackknife: 2 * b(full) - (T1/T) b(first half) - (T2/T) b(second half), where `half` is TRUE for the
# observations in the first half-panel (any split of the periods, the same for all individuals).
spj <- function(estimator, y, X, id, half, tau) {
  X <- as.matrix(X); w <- mean(half)
  2 * estimator(y, X, id, tau) - w * estimator(y[half], X[half, , drop = FALSE], id[half], tau) -
    (1 - w) * estimator(y[!half], X[!half, , drop = FALSE], id[!half], tau)
}

# First-half indicator for periods `period` in 1..T. With aligned = TRUE (FE-QR), T1 is the integer closest to T/2
# for which tau * T1 is an integer, when tau * T is an integer and such a T1 exists (Remark 1); otherwise T1 = floor(T/2).
split_half <- function(period, tau, aligned = FALSE) {
  T <- max(period); T1 <- T %/% 2
  if (aligned && abs(tau * T - round(tau * T)) < 1e-8) {
    ok <- which(abs(tau * seq_len(T - 1) - round(tau * seq_len(T - 1))) < 1e-8)
    if (length(ok) > 0) T1 <- ok[which.min(abs(ok - T / 2))]
  }
  period <= T1
}

# Group-based test. The individuals are split into G groups (at random, unless `groups` is given); in each group the
# SPJ-corrected TS-QR and FE-QR estimators are computed and contrasted, D_g = b_TS,g - b_FE,g. The test uses the mean
# and covariance of the G contrasts: t statistics with G - 1 degrees of freedom for each coefficient and Hotelling's
# statistic, (G - p) T^2 / {(G - 1) p} ~ F(p, G - p), for all p coefficients (requires G > p).
#   half_fe, half_ts  first-half indicators for the FE-QR and TS-QR jackknife (length N)
#   groups            optional: group of each individual, in the order of unique(id), e.g. the machine that holds it
#   cores             number of cores over which the groups are computed (1 on Windows)
location_shift_test <- function(y, X, id, tau, G = 20, half_fe, half_ts = half_fe, groups = NULL, cores = 1) {
  X <- as.matrix(X); p <- ncol(X); if (is.null(colnames(X))) colnames(X) <- if (p == 1) "x" else paste0("x", seq_len(p))
  ids <- unique(id); n <- length(ids)
  if (is.null(groups)) groups <- sample(rep(seq_len(G), length.out = n))
  G <- length(unique(groups)); g_obs <- groups[match(id, ids)]
  one_group <- function(g) {
    s <- g_obs == g
    fe <- spj(fe_qr, y[s], X[s, , drop = FALSE], id[s], half_fe[s], tau)
    ts <- spj(ts_qr, y[s], X[s, , drop = FALSE], id[s], half_ts[s], tau)
    rbind(fe = fe, ts = ts)
  }
  est <- mclapply(sort(unique(groups)), one_group, mc.cores = cores)
  FE <- t(sapply(est, function(e) e["fe", ])); TS <- t(sapply(est, function(e) e["ts", ]))
  if (p == 1) { FE <- t(FE); TS <- t(TS) }
  colnames(FE) <- colnames(TS) <- colnames(X)
  D <- TS - FE; Dbar <- colMeans(D); S <- cov(D); se <- sqrt(diag(S) / G); tj <- Dbar / se
  out <- list(coef = data.frame(FE_SPJ = colMeans(FE), TS_SPJ = colMeans(TS), D = Dbar, se_D = se, t = tj,
                                p_value = 2 * pt(-abs(tj), G - 1), row.names = colnames(X)),
              G = G, FE = FE, TS = TS)
  if (p > 1 && G > p) {
    Fst <- (G - p) / ((G - 1) * p) * G * drop(t(Dbar) %*% solve(S, Dbar))
    out$hotelling <- c(F = Fst, df1 = p, df2 = G - p, p_value = pf(Fst, p, G - p, lower.tail = FALSE))
  }
  out
}
