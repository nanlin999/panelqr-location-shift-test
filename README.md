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

- R with the packages `quantreg` (6.1), `SparseM` (1.84-2) and `parallel`. Version 4.5 was used.
- Python 3 (version 3.9.6 was used) with `pandas` (2.3.3), `numpy` (2.0.2) and `openpyxl` (3.1.5), for the data processing in the application.

## Simulation

All commands are run from `simulation/`. The scripts run on macOS and Linux; on Windows, use the Windows Subsystem for Linux (with native Windows R, `sim_main.R` runs on a single core).

### One scenario

```
Rscript sim_main.R <n> <T> <kappa> <R> <G> <pooled:0/1> [tau] [err] [out.csv]
```

simulates `R` replications of the model

y_it = αᵢ + x_it + (1 + γ x_it + κ αᵢ) u_it,   αᵢ ~ χ²₁,   x_it = (αᵢ + e_it)/2,   e_it ~ χ²₁,   γ = 0.5,

where `kappa = 0` gives the null hypothesis (location-shift individual effects) and `kappa > 0` an alternative. `err` is the distribution of u_it: `normal`, `t3` (Student t with 3 degrees of freedom) or `chisq3` (χ²₃ standardized to mean 0 and variance 1); the default is `normal`. `tau` is the quantile level (default 0.75) and `G` the number of groups. With `pooled = 1` the script also computes the Wald statistics with the full-panel estimates of the Supplementary Material. The script prints a summary line and, if `out.csv` is given, appends one row to it. For example,

```
Rscript sim_main.R 2000 20 0 500 20 0 0.9 t3
```

gives the entry of Table 1 for t₃ errors, n = 2,000, T = 20 and τ = 0.9. Each scenario sets its own seed, so every entry of the tables can be reproduced on its own. The replications are spread over the available cores, and the results do not depend on the number of cores.

### All scenarios of a table

```
bash run_scenarios.sh table1     # Table 1 (size): 135 scenarios
bash run_scenarios.sh table2     # Table 2 (power): 135 scenarios
bash run_scenarios.sh table3     # Table 3 (number of groups G = 10, 40): 24 scenarios
bash run_scenarios.sh tableS1    # Supplementary Tables S1 and S2: 18 scenarios
Rscript make_tables.R            # prints the tables from the results files written above
```

`run_scenarios.sh` runs the scenarios one after another and writes `results_<table>.csv`. The panel sizes can be restricted with the variables `N` and `T`, for example `N=2000 bash run_scenarios.sh table1` for the 45 scenarios with n = 2,000. `make_tables.R` shows scenarios that have not been run as ".".

The remaining two tables:

```
Rscript diag_variance.R 2000 10 0 500 20 1     # Supplementary Table S3; repeat with T = 20 and 40
Rscript cost_timing.R 3                        # Table 4 (computing time; see below)
```

### Computing time and memory

With 7 cores (Intel Xeon or Apple M1), one scenario with 500 replications takes about 0.5–2 minutes for n = 2,000, 5–30 minutes for n = 20,000, and 0.5–6 hours for n = 100,000; the scenarios with n = 2,000 take about 1.5 hours in all, and those with n = 20,000 about 17 hours. The scenarios with n = 100,000 need about 30 GB of memory and are best run on a large machine or spread over several machines with the `N` and `T` variables.

`cost_timing.R` measures each component of the test in a single R process without parallel computation, as elapsed (wall-clock) time, and reports the median of three repetitions on independent draws; it should be run with no other jobs on the machine. The times in Table 4 were measured on a MacBook Pro (Apple M1 Pro, 16 GB memory) with R's reference BLAS. In the distributed setting the machines compute their parts at the same time, so the elapsed time of the test is that of the machine with the most individuals; the row with n = 5,000 corresponds to one of 20 machines that share n = 100,000 individuals.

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
```

| Script | Purpose |
|---|---|
| `aggregate_lcl.py` | Aggregates the half-hourly readings to daily consumption per household, reading the zip archive member by member |
| `prep_lcl_panel.py` | Builds the balanced household-day panel for 48 full weeks of 2013 (n = 4,062, T = 336) with heating degree days, weekend and holiday indicators and the time-of-use price signals |
| `describe_panel.R` | Descriptive statistics in Section 6 (heterogeneity of heating responses, seasonality of the price signals) |
| `app_funcs.R` | Estimators, split-panel jackknife and the group-based test |
| `app_test.R` | The test on the London panel; output in `app_results.txt`. The elapsed times printed there are cumulative over the quantile levels of a run; the time reported in Section 6 is that of the log-outcome run with G = 20, made with no other jobs on the machine. |

## License

MIT (see `LICENSE`).
