#!/bin/bash
# GRDC evaluation of every case (1972-2024: two years of spin-up skipped)
# run directory: copy setup/* to run/test_1970_2024 and start from there
T=${T:-$(cd "$(dirname "$0")" && pwd)}
source /opt-ictp/ESMF/env202508   # site environment (argo): adapt
for c in nodams dams irr025 irr050 irr075 irr100 dams_irr025 dams_irr050 dams_irr075 dams_irr100; do
  ( cd $T/$c && mkdir -p eval && cd eval && \
    for cfg in ../../../../experiments/med.yaml ../../tune.yaml; do
      python3 ../../../grdc_plot.py --config $cfg --model-files '../output/med_??????????.nc' \
        --static ../../../chym_stk.nc --grdc ../../../GRDC --first-year 1972 > log_$(basename $cfg .yaml) 2>&1
    done ) &
done
wait
rm -rf $T/../__pycache__
echo EVAL DONE
