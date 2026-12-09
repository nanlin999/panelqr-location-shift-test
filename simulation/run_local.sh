#!/bin/bash
# Run the cells of tasks.txt one after another on one machine (7 worker processes each).
# Usage: bash run_local.sh [first_line] [last_line]; appends to sim_results_local.csv and sim_log_local.txt.
cd "$(dirname "$0")"
export SLURM_CPUS_PER_TASK=${SLURM_CPUS_PER_TASK:-7}   # 7 workers reproduce the paper exactly (sim_main.R)
grep -v '^#' tasks.txt | sed -n "${1:-1},${2:-\$}p" | while read n T kappa R tau err G pooled; do
  Rscript sim_main.R "$n" "$T" "$kappa" "$R" "$G" "$pooled" "$tau" "$err" sim_results_local.csv >> sim_log_local.txt < /dev/null
done
