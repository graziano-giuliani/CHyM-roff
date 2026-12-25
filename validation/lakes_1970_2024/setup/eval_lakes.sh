#!/bin/bash
# Evaluation of the lake test 1970-2024 (statistics from 1972).
T=${T:-$(cd "$(dirname "$0")" && pwd)}
source /opt-ictp/ESMF/env202508   # site environment (argo): adapt
RUN=$T/..
CASES="ref lakes_k0.01 lakes_k0.03 lakes_k0.1"
for c in $CASES; do
  ( cd $T/$c && mkdir -p eval && cd eval && \
    for cfg in $RUN/../experiments/med.yaml $RUN/test_1970_2024/tune.yaml; do
      python3 $RUN/grdc_plot.py --config $cfg --model-files '../output/med_??????????.nc' \
        --static $RUN/chym_stk.nc --grdc $RUN/GRDC --first-year 1972 > log_$(basename $cfg .yaml) 2>&1
    done
    python3 $T/budget_monthly.py ../log budget_monthly.txt "case $c" ) &
done
args=""
for c in $CASES; do args="$args $c=$T/$c/output/med_??????????.nc"; done
( cd $T && CHYM_RUN=$RUN python3 $T/lake_daily.py $RUN/chym_stk.nc $RUN/GRDC $T/lakes.txt \
    1972 2024 $args > lake_daily.txt 2>&1 ) &
( cd $T && CELL_OVERRIDE="6348610=328:375" CHYM_RUN=$RUN python3 $T/daily_compare.py \
    $RUN/chym_stk.nc $RUN/GRDC 1972 2024 6348610,6348800,6139395 $args > como_po_rhone.txt 2>&1 ) &
wait
cd $T
python3 budget_summary.py $T 1972 $CASES > budget_summary.txt
python3 stations_summary.py Med-CHyM_stations.txt $CASES > stations_summary.txt
python3 stations_summary.py Tune_stations.txt $CASES >> stations_summary.txt
rm -rf $RUN/__pycache__ $T/__pycache__
echo EVAL DONE
