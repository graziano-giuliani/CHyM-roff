#!/bin/bash
# Run every case of the 1970-2024 test on this node, 4 MPI processes each,
# shared memory only (the Omni-Path contexts are too few for 10 jobs).
# run directory: copy setup/* to run/test_1970_2024 and start from there
T=${T:-$(cd "$(dirname "$0")" && pwd)}
source /opt-ictp/ESMF/env202508   # site environment (argo): adapt
cd $T
for c in nodams dams irr025 irr050 irr075 irr100 dams_irr025 dams_irr050 dams_irr075 dams_irr100; do
  ( cd $T/$c && rm -f DONE FAILED && \
    mpirun --mca pml ob1 --mca mtl ^ofi,psm2 --mca btl self,vader -np 4 \
      ../../../chymroff chymroff.namelist > log 2>&1 && touch DONE || touch FAILED ) &
done
wait
