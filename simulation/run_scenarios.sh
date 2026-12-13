#!/bin/bash
# Run the simulation scenarios behind one table of the paper, one scenario after another.
# Each scenario uses the available cores; the results do not depend on their number (see run_reps in sim_main.R).
#
# Usage (from simulation/):  bash run_scenarios.sh <table> [out.csv]
#   table1   size: kappa = 0, three error distributions, n, T and five quantile levels (135 scenarios)
#   table2   power: as table1 with kappa = 0.25 (135 scenarios)
#   table3   number of groups: G = 10 and 40, normal errors, tau = 0.75, n <= 20000 (24 scenarios;
#            the G = 20 column is the corresponding scenarios of tables 1 and 2)
#   tableS1  bias and Wald statistics (Supplementary Tables S1 and S2): normal errors, tau = 0.75, G = 20,
#            with the pooled Wald statistic (18 scenarios)
# Restrict the panel sizes with the variables N and T, for example
#   N=2000 bash run_scenarios.sh table1          # the 45 scenarios with n = 2000
#   N=20000 T=20 bash run_scenarios.sh table2
# Each scenario prints one summary line and appends one row to out.csv (default results_<table>.csv).
cd "$(dirname "$0")"
table=$1; out=${2:-results_$table.csv}
NS=${N:-"2000 20000 100000"}; TS=${T:-"10 20 40"}
TAUS="0.1 0.25 0.5 0.75 0.9"; ERRS="normal t3 chisq3"
run() { echo "Rscript sim_main.R $*" >&2; Rscript sim_main.R "$@" "$out" < /dev/null; }
case $table in
  table1|table2)
    k=$([ "$table" = table1 ] && echo 0 || echo 0.25)
    for e in $ERRS; do for n in $NS; do for t in $TS; do for tau in $TAUS; do
      run "$n" "$t" "$k" 500 20 0 "$tau" "$e"; done; done; done; done ;;
  table3)
    for n in $NS; do [ "$n" -le 20000 ] || continue; for t in $TS; do for G in 10 40; do for k in 0 0.25; do
      run "$n" "$t" "$k" 500 "$G" 0 0.75 normal; done; done; done; done ;;
  tableS1)
    for n in $NS; do for t in $TS; do for k in 0 0.25; do
      run "$n" "$t" "$k" 500 20 1 0.75 normal; done; done; done ;;
  *) sed -n '2,17p' "$0"; exit 1 ;;
esac
