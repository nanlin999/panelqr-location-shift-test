# Shared functions for the application (Section 6): estimators, split-panel jackknife, group-based test.
suppressMessages({library(quantreg); library(SparseM); library(parallel)})
xn <- c("hdd", "weekend", "holiday", "tou_high", "tou_low"); p <- length(xn)

fe_fit <- function(y, X, id, tau) {
  N <- length(y); ng <- max(id)
  M <- new("matrix.csr", ra = as.numeric(t(cbind(X, 1))), ja = as.integer(t(cbind(matrix(1:p, N, p, byrow = TRUE), p + id))),
           ia = as.integer(seq(1, by = p + 1, length.out = N + 1)), dimension = as.integer(c(N, p + ng)))
  rq.fit.sfn(M, y, tau = tau, control = list(tmpmax = 1e6, nnzlmax = 1e8, small = 1e-06))$coef[1:p]
}
ts_fit <- function(y, X, id, tau) {
  Xd <- X - apply(X, 2, ave, id); yd <- y - ave(y, id)
  theta <- qr.solve(Xd, yd)
  atil <- ave(y, id) - drop(apply(X, 2, ave, id) %*% theta)
  rq.fit(cbind(1, X), y - atil, tau = tau, method = "fn")$coef[-1]
}
spj <- function(fit, y, X, id, half, tau)
  2 * fit(y, X, id, tau) - 0.5 * fit(y[half], X[half, ], id[half], tau) - 0.5 * fit(y[!half], X[!half, ], id[!half], tau)

# Group-based test on panel `dat` (columns id, week, y and xn); half = odd weeks. Returns per-group estimates and statistics.
group_test <- function(dat, G, tau, grp, cores = max(1, detectCores() - 1)) {
  res <- mclapply(seq_len(G), function(g) {
    s <- dat[dat$id %in% which(grp == g), ]
    id <- match(s$id, sort(unique(s$id))); X <- as.matrix(s[, xn]); half <- s$week %% 2 == 1
    fe <- unname(spj(fe_fit, s$y, X, id, half, tau)); ts <- unname(spj(ts_fit, s$y, X, id, half, tau))
    c(fe = fe, ts = ts, D = ts - fe)
  }, mc.cores = cores)
  R <- do.call(rbind, res)
  D <- R[, paste0("D", 1:p)]; Db <- colMeans(D); S <- cov(D)
  Fst <- (G - p) / ((G - 1) * p) * G * drop(t(Db) %*% solve(S, Db))
  tj <- Db / sqrt(diag(S) / G)
  list(R = R, Db = Db, se = sqrt(diag(S) / G), t = tj, p_t = 2 * pt(-abs(tj), G - 1),
       F = Fst, p_F = pf(Fst, p, G - p, lower.tail = FALSE))
}
