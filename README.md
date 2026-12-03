# A scalable test for location-shift individual effects in panel quantile regression

Code for the simulations and the empirical application of the paper *A scalable test for location-shift individual effects in panel quantile regression*.

The test compares two estimators of the slope coefficients in the panel quantile regression model
Q(τ | x, αᵢ) = αᵢ(τ) + x′β(τ): the fixed-effects quantile regression (FE-QR) estimator and the two-step estimator of Canay (2011).
Both estimators are corrected by the split-panel jackknife (SPJ). The SPJ-corrected contrast is computed within G groups of individuals, and the test statistic is Hotelling's statistic of the group contrasts (a t-statistic for a single coefficient).

No data are included in this repository. The application uses publicly available data that each user downloads from the original sources (see below), and the scripts reproduce every processing step.

## Layout

```
simulation/    Monte Carlo study (Section 5 and Supplementary Material, Section S3)
application/   London smart-meter application (Section 6)
```

## Requirements

- R (version 4.5.3 was used) with the packages `quantreg` (6.1), `SparseM` (1.84-2) and `parallel`.
- Python 3 (version 3.9.6 was used) with `pandas` (2.3.3), `numpy` (2.0.2) and `openpyxl` (3.1.5), for the data processing in the application.

## Simulation

All commands are run from `simulation/`.

```
Rscript sim_main.R <n> <T> <kappa> <R> <M> <pooled:0/1> [tau] [err] [csv]
```

simulates `R` replications of the model

y_it = αᵢ + x_it + (1 + γ x_it + κ αᵢ) u_it,   αᵢ ~ χ²₁,   x_it = (αᵢ + e_it)/2,   e_it ~ χ²₁,   γ = 0.5,

where `kappa = 0` gives the null hypothesis (location-shift individual effects) and `kappa > 0` an alternative. `err` is the distribution of u_it: `normal`, `t3` (Student t with 3 degrees of freedom) or `chisq3` (χ²₃ standardized to mean 0 and variance 1); the default is `normal`. `tau` is the quantile level (default 0.75) and `M` the number of groups G (machines). With `pooled = 1` the script also computes the Wald statistics of the Supplementary Material, which require the full-panel estimates. A summary line is printed for each run, and with `csv` a row is appended to that file. Each run sets its own seed, so every cell is reproducible on its own.

| Script | Output | Reproduces |
|---|---|---|
| `run_grid.sh` | `grid_results.txt` | Size and power at τ = 0.75 with normal errors (main size table); Wald statistics (Supplementary Material, Section S3) |
| `run_Gcheck.sh` | `Gcheck_results.txt` | Sensitivity to the number of groups G |
| `run_extended.sh` | `extended_results.csv`, `extended_log.txt` | Size and power across quantile levels τ ∈ {0.1, 0.25, 0.5, 0.75, 0.9} and error distributions |
| `run_followup.sh` | `cost_timing_results.txt`, `extended_results.csv` | Computing time with no other jobs running; tails (τ = 0.1, 0.9) at n = 20,000 and T = 40 |
| `cost_timing.R` | `cost_timing_results.txt` | Computing time of the components of the test |
| `make_table_tau.R` | LaTeX table body | Table of rejection frequencies by quantile level and error distribution, from `extended_results.csv` |
| `diag_variance.R` | appended to `grid_results.txt` | Variance diagnostics for the Wald statistics (Supplementary Material) |

### Computing environment and timing

All results were computed on a MacBook Pro (Apple M1 Pro, 8 cores: 6 performance and 2 efficiency, 16 GB memory) under macOS 14.4.1 with R's reference (single-threaded) BLAS.

- `sim_main.R` distributes the replications over `detectCores() - 1` worker processes with `parallel::mclapply`. The run times it prints are elapsed (wall-clock) times of the whole run and are not used in the paper.
- `cost_timing.R` measures each component in a single R process without any parallel computation, as elapsed (wall-clock) time from `proc.time()`, and reports the median of three repetitions on independent draws. It was run with no other jobs on the machine. In the distributed setting the machines compute their parts at the same time, so the elapsed time of the test is that of the machine with the most individuals; the row with n = 5,000 corresponds to one of 20 machines that share n = 100,000 individuals.

## Application

### Data

Download the following files into `data/raw/` (not part of this repository):

1. Low Carbon London smart-meter data (UK Power Networks), London Datastore,
   <https://data.london.gov.uk/dataset/smartmeter-energy-use-data-in-london-households>:
   `Partitioned LCL Data.zip` (save as `data/raw/lcl/PartitionedLCLData.zip`) and `Tariffs.xlsx` (save as `data/raw/lcl/Tariffs.xlsx`).
2. Daily weather at London Heathrow from the Global Historical Climatology Network-Daily (NOAA), station UKM00003772,
   <https://www.ncei.noaa.gov/data/global-historical-climatology-network-daily/access/UKM00003772.csv>
   (save as `data/raw/weather/UKM00003772.csv`).

### Steps

Run from the repository root. Intermediate files are written to `data/derived/`, which is excluded from the repository.

```
python -I application/aggregate_lcl.py data/raw/lcl/PartitionedLCLData.zip data/derived/lcl_daily.csv.gz
python -I application/prep_lcl_panel.py data/derived/lcl_daily.csv.gz data/raw/weather/UKM00003772.csv data/raw/lcl/Tariffs.xlsx data/derived/lcl_panel_2013.csv.gz
Rscript application/describe_panel.R data/derived/lcl_panel_2013.csv.gz
Rscript application/app_test.R data/derived/lcl_panel_2013.csv.gz log 20 0.25,0.5,0.75
Rscript application/app_test.R data/derived/lcl_panel_2013.csv.gz level 20 0.25,0.5,0.75
Rscript application/app_test.R data/derived/lcl_panel_2013.csv.gz log 40 0.25,0.5,0.75
Rscript application/app_size.R data/derived/lcl_panel_2013.csv.gz 100 20 0.5,0.75 1 application/size_dep.csv
Rscript application/size_summary.R application/size_dep.csv
```

| Script | Purpose |
|---|---|
| `aggregate_lcl.py` | Aggregates the half-hourly readings to daily consumption per household, reading the zip archive member by member |
| `prep_lcl_panel.py` | Builds the balanced household-day panel for 48 full weeks of 2013 (n = 4,062, T = 336) with heating degree days, weekend and holiday indicators and the time-of-use price signals |
| `describe_panel.R` | Descriptive statistics in Section 6 (serial correlation, common day effects, heterogeneity of heating responses) |
| `app_funcs.R` | Estimators, split-panel jackknife and the group-based test |
| `app_test.R` | The test on the London panel; output in `app_results.txt` |
| `app_size.R`, `size_summary.R` | Calibrated size check: the test on simulated outcomes that satisfy the null with the observed regressors; output in `size_dep.csv` |

## License

MIT (see `LICENSE`).
