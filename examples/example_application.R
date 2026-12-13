# Example: the location-shift test on the London smart-meter panel (Section 6), log daily consumption, tau = 0.5.
# Requires the panel built by the data-processing steps in README.md (data/derived/lcl_panel_2013.csv.gz).
# Run from the repository root:  Rscript examples/example_application.R [cores]
# Takes about a minute on 7 cores (n = 4,062 households, T = 336 days); set cores to the number available.
source("R/location_shift_test.R")
args <- commandArgs(TRUE); cores <- if (length(args)) as.integer(args[1]) else 1

dat <- read.csv(gzfile("data/derived/lcl_panel_2013.csv.gz"))
dat <- dat[order(dat$id, dat$t), ]
xn <- c("hdd", "weekend", "holiday", "tou_high", "tou_low")   # heating degree days, weekend, bank holiday, price signals
X <- as.matrix(dat[, xn]); y <- log(dat$kwh)

# Jackknife split for both estimators: odd weeks / even weeks (168 days each), so that tau * T1 is an integer and
# each half-panel covers the whole year.
half <- dat$week %% 2 == 1

tau <- 0.5
set.seed(2013)                                              # random assignment of households to G = 20 groups
test <- location_shift_test(y, X, dat$id, tau, G = 20, half_fe = half, cores = cores)

cat(sprintf("London panel, log daily kWh, tau = %.2f, G = %d groups\n", tau, test$G))
print(round(test$coef, 4))
h <- test$hotelling
cat(sprintf("Hotelling: F = %.3f on (%d, %d) df, p-value = %.4f\n", h[["F"]], h[["df1"]], h[["df2"]], h[["p_value"]]))
