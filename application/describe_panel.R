# Descriptive statistics of the London panel reported in Section 6: heterogeneity of heating responses
# and the seasonality of the price signals.
# Usage: Rscript application/describe_panel.R <panel.csv.gz>
dat <- read.csv(gzfile(commandArgs(TRUE)[1])); dat$y <- log(dat$kwh)
n <- length(unique(dat$id)); Tn <- length(unique(dat$t)); stopifnot(all(dat$t == rep(seq_len(Tn), n)))
xn <- c("hdd", "weekend", "holiday", "tou_high", "tou_low")

# household-by-household least squares on the common regressors (price signals only for ToU households)
hh <- lapply(split(dat, dat$id), function(s) {
  X <- cbind(1, as.matrix(s[, xn])); X <- X[, colSums(X != 0) > 0, drop = FALSE]
  f <- lm.fit(X, s$y)
  c(hdd = unname(f$coefficients[2]), ybar = mean(s$y), kwh = mean(s$kwh))
})
hh <- do.call(rbind, hh)
cat(sprintf("household LS slopes on hdd: mean %.4f, sd %.4f; correlation with mean consumption %.3f (log scale %.3f)\n",
            mean(hh[, "hdd"]), sd(hh[, "hdd"]), cor(hh[, "hdd"], hh[, "kwh"]), cor(hh[, "hdd"], hh[, "ybar"])))

day <- dat[dat$id == dat$id[1], c("t", "hdd")]

# price signals: daily share of High / Low half-hours (ToU households) and heating degree days
tou <- dat[dat$tou_high > 0 | dat$tou_low > 0, ]
sig <- aggregate(cbind(tou_high, tou_low) ~ t, data = dat[dat$id %in% unique(tou$id), ], FUN = mean)
sig <- merge(sig, day, by = "t")
cat(sprintf("correlation with hdd: Low share %.3f, High share %.3f\n", cor(sig$tou_low, sig$hdd), cor(sig$tou_high, sig$hdd)))
