#!/bin/bash
#SBATCH --cpus-per-task=7
#SBATCH --job-name=sim_cell
# One simulation cell per Slurm array task. Add --account/--partition for your cluster.
# Env: TASKS (task file), OUT (output folder). Task line: n T kappa R tau err G pooled.
# 7 worker processes per cell, as for all results in the paper (see sim_main.R).
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cd "$SLURM_SUBMIT_DIR"
line=$(grep -v '^#' "$TASKS" | sed -n "${SLURM_ARRAY_TASK_ID}p")
id=$(printf "%03d" "$SLURM_ARRAY_TASK_ID"); f="$OUT/cell_$id.csv"
if [ -s "$f" ]; then echo "exists: $f"; exit 0; fi
read n T kappa R tau err G pooled <<< "$line"
echo "task $id: $line | host $(hostname) | $(date) | cpus $SLURM_CPUS_PER_TASK"
rm -f "$OUT/cell_$id.tmp"
Rscript -e 'source("sim_main.R")' "$n" "$T" "$kappa" "$R" "$G" "$pooled" "$tau" "$err" "$OUT/cell_$id.tmp" && mv "$OUT/cell_$id.tmp" "$f"
echo "done $(date) | elapsed ${SECONDS}s"
