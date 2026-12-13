# A scalable test for location-shift individual effects in panel quantile regression

R code for the test proposed in the paper *A scalable test for location-shift individual effects in panel quantile regression*, with an example on simulated data and an example on the London smart-meter data of the paper.

In the panel quantile regression model Q(τ | xᵢₜ, αᵢ) = αᵢ(τ) + xᵢₜ′β(τ), the two-step estimator of Canay (2011) is consistent when the individual effects are location shifts, αᵢ(τ) = αᵢ + a(τ), while the fixed-effects quantile regression estimator is consistent without this restriction. The test contrasts the two estimators after correcting both by the split-panel jackknife. The contrast is computed within G groups of individuals, and the test statistic is Hotelling's statistic of the G group contrasts, which reduces to a t-statistic for a single coefficient. When a large panel is distributed across machines, the machines serve as the groups and the test needs a single round of communication.

## Contents

```
R/location_shift_test.R      functions: estimators, split-panel jackknife, the test
R/simulate_panel.R           data-generating process of the simulation study (model (5.1))
examples/example_simulation.R    the estimators and the test on one simulated panel
examples/example_application.R   the test on the London smart-meter panel
data_processing/             Python scripts that build the London panel from the public raw data
```

## Requirements

- R (version 4.5 was used) with the packages `quantreg` and `SparseM`.
- For the London data only: Python 3 with `pandas`, `numpy` and `openpyxl`.

## Functions

All functions take the outcome `y`, the regressors `X` (a vector or a matrix without an intercept), the individual identifier `id` and the quantile level `tau`.

| Function | Description |
|---|---|
| `fe_qr(y, X, id, tau)` | Fixed-effects quantile regression (FE-QR) estimator of β(τ), computed by the sparse Frisch–Newton interior-point algorithm |
| `ts_qr(y, X, id, tau)` | Two-step (TS-QR) estimator: within estimator, individual means of the residuals, then quantile regression of the adjusted outcome |
| `split_half(period, tau, aligned)` | First-half indicator for the jackknife; with `aligned = TRUE` (for FE-QR) the split T₁ is chosen so that τT₁ is an integer where possible |
| `spj(estimator, y, X, id, half, tau)` | Split-panel jackknife correction of `fe_qr` or `ts_qr` |
| `location_shift_test(y, X, id, tau, G, half_fe, half_ts, groups, cores)` | The group-based test: SPJ-corrected estimates and contrast for each coefficient, t-statistics with G − 1 degrees of freedom and Hotelling's F statistic. `groups` assigns individuals to groups (by default at random), for example the machine that holds each individual; `cores` computes the groups in parallel (macOS and Linux) |
| `simulate_panel(n, T, kappa, err)` | Simulated panel from model (5.1) of the paper; `kappa = 0` gives location-shift effects, `err` is `"normal"`, `"t3"` or `"chisq3"` |

## Example on simulated data

```
Rscript examples/example_simulation.R
```

simulates one panel with n = 2,000 individuals and T = 20 periods under the null hypothesis, computes the FE-QR and TS-QR estimators and their split-panel jackknife corrections at τ = 0.75, applies the test with G = 20 groups, and repeats the test on a panel generated under an alternative (κ = 0.25). It takes about a minute.

## Example on the London smart-meter data

The data are public; download the following files into `data/raw/`:

1. Low Carbon London smart-meter data (UK Power Networks), London Datastore,
   <https://data.london.gov.uk/dataset/smartmeter-energy-use-data-in-london-households>:
   `Partitioned LCL Data.zip` (save as `data/raw/lcl/PartitionedLCLData.zip`) and `Tariffs.xlsx` (save as `data/raw/lcl/Tariffs.xlsx`).
2. Daily weather at London Heathrow from the Global Historical Climatology Network-Daily (NOAA), station UKM00003772,
   <https://www.ncei.noaa.gov/data/global-historical-climatology-network-daily/access/UKM00003772.csv>
   (save as `data/raw/weather/UKM00003772.csv`).

Then, from the repository root, build the panel and run the test:

```
python -I data_processing/aggregate_lcl.py data/raw/lcl/PartitionedLCLData.zip data/derived/lcl_daily.csv.gz
python -I data_processing/prep_lcl_panel.py data/derived/lcl_daily.csv.gz data/raw/weather/UKM00003772.csv data/raw/lcl/Tariffs.xlsx data/derived/lcl_panel_2013.csv.gz
Rscript examples/example_application.R 4
```

`aggregate_lcl.py` aggregates the half-hourly readings to daily consumption per household. `prep_lcl_panel.py` builds the balanced household-day panel for 48 full weeks of 2013 (n = 4,062 households, T = 336 days) with heating degree days, weekend and bank-holiday indicators and the time-of-use price signals. `example_application.R` applies the test to log daily consumption at τ = 0.5 with G = 20 groups and the odd/even-week split for the jackknife; the last argument is the number of cores (about a minute on 7 cores). Other quantile levels are obtained by changing `tau` in the script.

## License

MIT (see `LICENSE`).
