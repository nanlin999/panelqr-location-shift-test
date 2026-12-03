#!/bin/bash
# 1) timing on an idle machine; 2) extended size/power grid over quantile levels and error distributions.
cd "$(dirname "$0")"
Rscript cost_timing.R 3 > cost_timing_results.txt 2>&1
OUT=extended_results.csv
for e in normal t3 chisq3; do
  for tau in 0.1 0.25 0.5 0.75 0.9; do
    for T in 10 20 40; do for k in 0 0.25; do
      Rscript sim_main.R 2000 $T $k 500 20 0 $tau $e $OUT >> extended_log.txt 2>&1
    done; done
  done
done
for e in normal t3 chisq3; do
  for tau in 0.1 0.25 0.5 0.75 0.9; do
    Rscript sim_main.R 20000 20 0 200 20 0 $tau $e $OUT >> extended_log.txt 2>&1
  done
done
echo DONE >> extended_log.txt
