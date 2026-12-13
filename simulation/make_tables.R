# Tables of the simulation study from the output of run_scenarios.sh.
# Usage (from simulation/): Rscript make_tables.R
# Reads whichever of results_table1.csv, results_table2.csv, results_table3.csv and results_tableS1.csv exist
# and prints Tables 1-3 of the paper and Supplementary Tables S1 and S2; scenarios not yet run are shown as ".".
rd <- function(f) if (file.exists(f)) read.csv(f) else NULL
d <- do.call(rbind, lapply(c("results_table1.csv", "results_table2.csv", "results_table3.csv"), rd))
s <- rd("results_tableS1.csv")
taus <- c(0.1, 0.25, 0.5, 0.75, 0.9); ns <- c(2000, 20000, 100000); Ts <- c(10, 20, 40)
pick <- function(x, col, e, n, T, k, tau = 0.75, G = 20) {
  if (is.null(x)) return(".")
  r <- x[x$err == e & x$n == n & x$T == T & x$kappa == k & abs(x$tau - tau) < 1e-8 & x$G == G, col]
  if (length(r) == 0) "." else formatC(r[length(r)], format = "f", digits = if (grepl("bias|sd", col)) 4 else 3)
}
row <- function(...) cat(sprintf("%-8s", c(...)), "\n", sep = "")
for (k in c(0, 0.25)) {
  cat(sprintf("\nTable %d: rejection frequencies, kappa = %.2f, G = 20\n", if (k == 0) 1 else 2, k))
  row("errors", "n", "T", paste0("tau=", taus))
  for (e in c("normal", "t3", "chisq3")) for (n in ns) for (T in Ts)
    row(e, n, T, sapply(taus, function(t) pick(d, "rej_t", e, n, T, k, t)))
}
cat("\nTable 3: rejection frequencies, normal errors, tau = 0.75; size (kappa = 0) and power (kappa = 0.25)\n")
row("n", "T", "G=10", "G=20", "G=40", "G=10", "G=20", "G=40")
for (n in c(2000, 20000)) for (T in Ts)
  row(n, T, sapply(c(10, 20, 40), function(G) pick(d, "rej_t", "normal", n, T, 0, G = G)),
      sapply(c(10, 20, 40), function(G) pick(d, "rej_t", "normal", n, T, 0.25, G = G)))
cat("\nTable S1: bias (FE, FE-SPJ, TS, TS-SPJ) and standard deviation (FE-SPJ, TS-SPJ), normal errors, tau = 0.75\n")
row("n", "T", "kappa", "FE", "FE-SPJ", "TS", "TS-SPJ", "sdFE-SPJ", "sdTS-SPJ")
for (n in ns) for (T in Ts) for (k in c(0, 0.25))
  row(n, T, k, sapply(c("pooled_bias_fe", "pooled_bias_fe_spj", "pooled_bias_ts", "pooled_bias_ts_spj",
                        "pooled_sd_fe_spj", "pooled_sd_ts_spj"), function(col) pick(s, col, "normal", n, T, k)))
cat("\nTable S2: rejection frequencies, normal errors, tau = 0.75, G = 20\n")
row("n", "T", "kappa", "Group", "Wald(1)", "Wald(pool)")
for (n in ns) for (T in Ts) for (k in c(0, 0.25))
  row(n, T, k, sapply(c("rej_t", "rej_wald_oneround", "rej_wald_pooled"), function(col) pick(s, col, "normal", n, T, k)))
