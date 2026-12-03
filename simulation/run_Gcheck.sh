#!/bin/bash
# Sensitivity of the group-based test to the number of groups G (= M in sim_main.R). Runs after the main grid.
cd "$(dirname "$0")"
while pgrep -f run_grid.sh > /dev/null; do sleep 30; done
out=Gcheck_results.txt; : > $out
for G in 10 40; do
  for T in 10 20; do for k in 0 0.25; do Rscript sim_main.R 2000 $T $k 500 $G 0 >> $out; done; done
  for T in 10 20; do for k in 0 0.25; do Rscript sim_main.R 20000 $T $k 200 $G 0 >> $out; done; done
done
