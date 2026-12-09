# LaTeX bodies of the simulation tables of Section 5, from sim_results.csv.
# Usage: Rscript make_tables.R sim_results.csv
# Prints: size table (kappa = 0), power table (kappa = 0.25), table for the number of groups G.
d <- read.csv(commandArgs(TRUE)[1])
taus <- c(0.1, 0.25, 0.5, 0.75, 0.9); ns <- c(2000, 20000, 100000); Ts <- c(10, 20, 40)
lab <- c(normal = "Normal", t3 = "$t_3$", chisq3 = "$\\chi^2_3$")
stopifnot(all(d$R == 500))
get <- function(e, n, T, k, tau, G = 20) {
  r <- d[d$err == e & d$n == n & d$T == T & d$kappa == k & abs(d$tau - tau) < 1e-8 & d$G == G, "rej_t"]
  if (length(r) != 1) stop(sprintf("cell err=%s n=%d T=%d kappa=%.2f tau=%.2f G=%d found %d times", e, n, T, k, tau, G, length(r)))
  sprintf("%.3f", r)
}
fmt_n <- function(n) format(n, big.mark = "{,}", scientific = FALSE)
grid_table <- function(k) {
  cat(sprintf("%% rejection frequencies, kappa = %.2f\n", k))
  for (e in names(lab)) {
    first <- TRUE
    for (n in ns) for (T in Ts) {
      cat(sprintf("%s & %s & %d & %s\\\\\n", if (first) lab[[e]] else "", fmt_n(n), T,
                  paste(sapply(taus, function(t) get(e, n, T, k, t)), collapse = " & ")))
      first <- FALSE
    }
    if (e != "chisq3") cat("\\addlinespace\n")
  }
}
grid_table(0)
grid_table(0.25)
cat("% number of groups: normal errors, tau = 0.75; size (kappa = 0) then power (kappa = 0.25), G = 10, 20, 40\n")
for (n in c(2000, 20000)) for (T in Ts)
  cat(sprintf("%s & %d & %s & %s\\\\\n", fmt_n(n), T,
              paste(sapply(c(10, 20, 40), function(G) get("normal", n, T, 0, 0.75, G)), collapse = " & "),
              paste(sapply(c(10, 20, 40), function(G) get("normal", n, T, 0.25, 0.75, G)), collapse = " & ")))
