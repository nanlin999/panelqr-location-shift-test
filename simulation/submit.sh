#!/bin/bash
# Submit all cells of tasks.txt as a Slurm array (run from simulation/). Output: cells/cell_XXX.csv, logs/cell_XXX.out.
# Finished cells are skipped, so the script can be rerun after failures.
set -e
mkdir -p cells logs
N=$(grep -vc '^#' tasks.txt)
sbatch --array=1-$N --mem=${MEM:-32G} --time=${TIME:-10:00:00} --output=logs/cell_%a.out \
  --export=ALL,TASKS=tasks.txt,OUT=cells run_cell.slurm
