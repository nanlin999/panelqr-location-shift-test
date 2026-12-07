#!/bin/bash
# Full simulation grid (Section 5). Output: grid_results.txt
cd "$(dirname "$0")"
out=grid_results.txt; : > $out
for T in 10 20 40; do for k in 0 0.25 0.5; do Rscript sim_main.R 2000 $T $k 500 20 1 >> $out; done; done
for T in 10 20 24; do for k in 0 0.25; do Rscript sim_main.R 20000 $T $k 200 20 1 >> $out; done; done
for T in 10 20 24; do Rscript sim_main.R 100000 $T 0 100 20 0 >> $out; done
Rscript diag_variance.R 2000 10 0 200 20 1 >> $out
Rscript diag_variance.R 2000 20 0 200 20 1 >> $out
Rscript diag_variance.R 2000 40 0 200 20 1 >> $out
