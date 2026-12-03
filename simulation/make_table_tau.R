# LaTeX body of the table of rejection frequencies by quantile level and error distribution (Section 5).
# Usage: Rscript make_table_tau.R extended_results.csv
d <- read.csv(commandArgs(TRUE)[1]); taus <- c(0.1, 0.25, 0.5, 0.75, 0.9)
lab <- c(normal = "Normal", t3 = "$t_3$", chisq3 = "$\\chi^2_3$")
cell <- function(e, n, T, k, tau) {
  r <- d[d$err == e & d$n == n & d$T == T & d$kappa == k & abs(d$tau - tau) < 1e-8, "rej_t"]
  if (length(r) == 0) "--" else sprintf("%.3f", r[length(r)])
}
panel <- function(k, nT) for (e in names(lab)) for (i in seq_len(nrow(nT))) {
  first <- if (i == 1) lab[[e]] else ""
  cat(sprintf("%s & %s & %d & %s\\\\\n", first, format(nT$n[i], big.mark = "{,}"), nT$T[i],
              paste(sapply(taus, function(t) cell(e, nT$n[i], nT$T[i], k, t)), collapse = " & ")))
  if (i == nrow(nT) && e != "chisq3") cat("\\addlinespace\n")
}
cat("\\multicolumn{8}{l}{\\emph{Size} ($\\kappa=0$)}\\\\\n")
panel(0, data.frame(n = c(2000, 2000, 2000, 20000, 20000), T = c(10, 20, 40, 20, 40)))
cat("\\midrule\n\\multicolumn{8}{l}{\\emph{Power} ($\\kappa=0.25$)}\\\\\n")
panel(0.25, data.frame(n = c(2000, 2000, 2000), T = c(10, 20, 40)))
