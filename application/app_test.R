# Application (Section 6): group-based test of location-shift individual effects on the London smart-meter panel.
# Panel: output of prep_lcl_panel.py. Outcome log daily kWh ("log") or kWh ("level").
# Jackknife split: interleaved weeks (odd weeks / even weeks, 168 days each), for both estimators.
# Usage: Rscript application/app_test.R <panel.csv.gz> <log|level> <G> <tau1,tau2,...> [seed]
args <- commandArgs(TRUE)
source(file.path(dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))), "app_funcs.R"))
dat <- read.csv(gzfile(args[1])); outcome <- args[2]; G <- as.integer(args[3])
taus <- as.numeric(strsplit(args[4], ",")[[1]]); seed <- if (length(args) >= 5) as.integer(args[5]) else 2013
dat$y <- if (outcome == "log") log(dat$kwh) else dat$kwh
n <- length(unique(dat$id)); Tn <- length(unique(dat$t))
set.seed(seed)
grp <- sample(rep(seq_len(G), length.out = n))           # random assignment of households to groups
t0 <- proc.time()[["elapsed"]]
for (tau in taus) {
  r <- group_test(dat, G, tau, grp)
  cat(sprintf("\n%s outcome, tau = %.2f, G = %d (n = %d, T = %d), %.0fs elapsed\n", outcome, tau, G, n, Tn, proc.time()[["elapsed"]] - t0))
  tab <- data.frame(FE_SPJ = colMeans(r$R[, paste0("fe", 1:p)]), TS_SPJ = colMeans(r$R[, paste0("ts", 1:p)]),
                    D = r$Db, se_D = r$se, t = r$t, p_t = r$p_t, row.names = xn)
  print(round(tab, 4))
  cat(sprintf("Hotelling: F = %.3f on (%d, %d) df, p = %.4f\n", r$F, p, G - p, r$p_F))
}
