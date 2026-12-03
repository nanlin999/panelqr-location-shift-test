# Summarize the calibrated size check: rejection frequencies at 5% and 10% of Hotelling and of each t test, by tau.
# Usage: Rscript application/size_summary.R application/size_dep.csv
s <- read.csv(commandArgs(TRUE)[1]); pc <- grep("^p_", names(s), value = TRUE)
for (tau in sort(unique(s$tau))) {
  z <- s[s$tau == tau, ]
  cat(sprintf("tau = %.2f, R = %d (MC s.e. at 5%%: %.3f)\n", tau, nrow(z), sqrt(0.05 * 0.95 / nrow(z))))
  print(round(rbind(`5%` = colMeans(z[, pc] < 0.05), `10%` = colMeans(z[, pc] < 0.10)), 3))
}
