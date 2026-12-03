#!/bin/bash
# 1) computing time with no other jobs running; 2) tails at n = 20000, T = 40.
cd "$(dirname "$0")"
Rscript cost_timing.R 3 > cost_timing_results.txt 2>&1
for e in normal t3 chisq3; do for tau in 0.1 0.9; do
  Rscript sim_main.R 20000 40 0 200 20 0 $tau $e extended_results.csv >> extended_log.txt 2>&1
done; done
echo DONE_FOLLOWUP >> extended_log.txt
