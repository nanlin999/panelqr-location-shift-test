# Diagnose the Wald variance: compare influence-function (IF) variances with empirical variances for
# FE and TS separately, with and without the jackknife.
# Usage (from simulation/): Rscript diag_variance.R <n> <T> <kappa> <R> <G> 1  (Supplementary Table S3: n = 2000, T = 10, 20, 40, kappa = 0, R = 500, G = 20)
L <- readLines("sim_main.R"); L[grep("^args <- commandArgs", L)] <- "args <- commandArgs(TRUE)"
eval(parse(text = L[1:(grep("^RNGkind", L) - 1)]))
diag1 <- function(r) {
  d <- gen(n, T, kappa); NT <- n * T
  fe <- spj(d, fe_on, split_T1(d$T, TRUE)); ts <- spj(d, ts_on, split_T1(d$T, FALSE))
  uf <- fe$full$u; hf <- (IQR(uf) / 1.349) * d$T^(-1/8); kf <- dnorm(uf / hf) / hf
  gi <- ave(kf * d$x, d$id) / pmax(ave(kf, d$id), 1e-10); z <- d$x - gi
  Gam <- mean(kf * z^2); psiFE <- z * psi(uf) / Gam
  tf <- ts$full; ut <- tf$u; ht <- (IQR(ut) / 1.349) * d$T^(-1/8); kt <- dnorm(ut / ht) / ht
  Psi <- matrix(c(mean(kt), mean(kt * d$x), mean(kt * d$x), mean(kt * d$x^2)), 2, 2)
  A <- c(mean(kt * tf$xb), mean(kt * d$x * tf$xb)); Bw <- mean(tf$xdd^2)
  Z1 <- psi(ut) + A[1] / Bw * tf$xdd * tf$eps; Z2 <- psi(ut) * d$x + A[2] / Bw * tf$xdd * tf$eps
  Pinv <- solve(Psi); psiTS <- Pinv[2, 1] * Z1 + Pinv[2, 2] * Z2
  sF <- rowsum(psiFE, d$id)[, 1]; sT <- rowsum(psiTS, d$id)[, 1]
  c(feS = fe$spj, tsS = ts$spj, feR = fe$full$beta, tsR = tf$beta,
    vF = sum(sF^2) / NT, vT = sum(sT^2) / NT, vD = sum((sT - sF)^2) / NT, cFT = sum(sT * sF) / NT, hf = hf)
}
RNGkind("L'Ecuyer-CMRG"); set.seed(5)
res <- run_reps(R, diag1); NT <- n * T
e <- function(v) var(sqrt(NT) * v)
cat(sprintf("n=%d T=%d R=%d | IF var: FE %.2f TS %.2f diff %.2f (cov %.2f) | empirical var: FE-SPJ %.2f TS-SPJ %.2f diff-SPJ %.2f | FE-raw %.2f TS-raw %.2f diff-raw %.2f | corr(FE,TS) SPJ %.3f raw %.3f | h %.2f\n",
  n, T, R, mean(res[, "vF"]), mean(res[, "vT"]), mean(res[, "vD"]), mean(res[, "cFT"]),
  e(res[, "feS"]), e(res[, "tsS"]), e(res[, "tsS"] - res[, "feS"]), e(res[, "feR"]), e(res[, "tsR"]), e(res[, "tsR"] - res[, "feR"]),
  cor(res[, "feS"], res[, "tsS"]), cor(res[, "feR"], res[, "tsR"]), mean(res[, "hf"])))
