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

- R with the packages `quantreg` (6.1), `SparseM` (1.84-2) and `parallel`. Versions 4.5.3 (Mac) and 4.5.2 (Linux cluster) were used.
- Python 3 (version 3.9.6 was used) with `pandas` (2.3.3), `numpy` (2.0.2) and `openpyxl` (3.1.5), for the data processing in the application.

## Simulation

All commands are run from `simulation/`.

```
Rscript sim_main.R <n> <T> <kappa> <R> <G> <pooled:0/1> [tau] [err] [csv]
```

simulates `R` replications of the model

y_it = αᵢ + x_it + (1 + γ x_it + κ αᵢ) u_it,   αᵢ ~ χ²₁,   x_it = (αᵢ + e_it)/2,   e_it ~ χ²₁,   γ = 0.5,

where `kappa = 0` gives the null hypothesis (location-shift individual effects) and `kappa > 0` an alternative. `err` is the distribution of u_it: `normal`, `t3` (Student t with 3 degrees of freedom) or `chisq3` (χ²₃ standardized to mean 0 and variance 1); the default is `normal`. `tau` is the quantile level (default 0.75) and `G` the number of groups (machines). With `pooled = 1` the script also computes the Wald statistics of the Supplementary Material, which require the full-panel estimates. A summary line is printed for each run, and with `csv` a row is appended to that file. Each run sets its own seed, so every cell is reproducible on its own.

The replications are distributed over worker processes with `parallel::mclapply` and the L'Ecuyer-CMRG generator, which gives each worker its own random-number stream, so the results depend on the number of workers. All results in the paper use 7 workers. `sim_main.R` takes the number of workers from the environment variable `SLURM_CPUS_PER_TASK` and otherwise uses `detectCores() - 1`; `run_local.sh` and `run_cell.slurm` set it to 7.

### Design and results

`tasks.txt` lists the 294 simulation cells, one per line (`n T kappa R tau err G pooled`), all with R = 500 replications:

- n ∈ {2,000, 20,000, 100,000}, T ∈ {10, 20, 40}, τ ∈ {0.1, 0.25, 0.5, 0.75, 0.9}, three error distributions, κ ∈ {0, 0.25}, G = 20 (270 cells);
- G ∈ {10, 40} for normal errors, τ = 0.75 and n ≤ 20,000 (24 cells);
- the Wald statistics with the full-panel estimates (`pooled = 1`) for normal errors, τ = 0.75 and G = 20 (18 cells).

| File | Contents |
|---|---|
| `sim_results.csv` | One row per cell: rejection frequencies of the group-based test (`rej_t`) and of the one-round Wald statistic, average bias of the SPJ-corrected estimators, elapsed time of the cell in seconds (`secs`) and the machine |
| `sim_log.txt` | The summary line printed by `sim_main.R` for each cell, including the pooled Wald statistics and the bias and standard deviations of Supplementary Tables S1 and S2 |
| `diag_variance_results.txt` | Variance diagnostics for the Wald statistics (Supplementary Table S3) |
| `cost_timing_results.txt` | Computing time of the components of the test (Table 4) |

To run all cells on a Slurm cluster (add `--account` and `--partition` for your cluster to `run_cell.slurm`):

```
bash submit.sh          # one array task per line of tasks.txt; output in cells/ and logs/
```

To run cells one after another on one machine (lines `first` to `last` of `tasks.txt`):

```
bash run_local.sh [first] [last]     # appends to sim_results_local.csv and sim_log_local.txt
```

The remaining outputs:

```
Rscript make_tables.R sim_results.csv                          # LaTeX bodies of Tables 1-3
Rscript diag_variance.R 2000 10 0 500 20 1 >  diag_variance_results.txt
Rscript diag_variance.R 2000 20 0 500 20 1 >> diag_variance_results.txt
Rscript diag_variance.R 2000 40 0 500 20 1 >> diag_variance_results.txt
Rscript cost_timing.R 3 > cost_timing_results.txt
```

`make_tables.R` stops if a cell is missing or has a number of replications other than 500.

### Computing environment and timing

- The cells with n = 2,000 were run on a MacBook Pro (Apple M1 Pro, 8 cores, 16 GB memory, macOS, R's reference BLAS). All other cells were run on a Linux cluster (Intel Xeon Gold 6242, 6338 or 6342 nodes, 7 cores per cell, R 4.5.2 with Intel MKL, one BLAS thread); the column `machine` of `sim_results.csv` records the processor of each cell. With 7 workers, a cell gives the same results on both machines.
- The column `secs` is the elapsed (wall-clock) time of the whole cell, which depends on the machine and its load; these times are a record of the computational cost of the study and are not used in the paper. The longest cell (n = 100,000, T = 40, with the pooled Wald statistics) took about 6 hours and 30 GB of memory.
- `cost_timing.R` measures each component in a single R process without any parallel computation, as elapsed (wall-clock) time from `proc.time()`, and reports the median of three repetitions on independent draws. It was run on the MacBook Pro with no other jobs on the machine. In the distributed setting the machines compute their parts at the same time, so the elapsed time of the test is that of the machine with the most individuals; the row with n = 5,000 corresponds to one of 20 machines that share n = 100,000 individuals.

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
