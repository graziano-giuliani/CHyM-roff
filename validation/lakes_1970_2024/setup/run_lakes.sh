#!/bin/bash
# Lake test 1970-2024 on one node: reference (dams + irrigation 0.75) and
# the same with the HydroLAKES lakes for three outflow coefficients.
T=${T:-$(cd "$(dirname "$0")" && pwd)}
source /opt-ictp/ESMF/env202508   # site environment (argo): adapt
cd $T
mk() {  # mk NAME LAKETABLE
  mkdir -p $T/$1/output
  sed -e "s|tdninp = 'input/runoff'|tdninp = '../../input/runoff'|" \
      -e "s|tdnstk = 'chym_stk.nc'|tdnstk = '../../chym_stk.nc'|" \
      -e "s|tdnres = 'reservoirs.txt'|tdnres = '../../reservoirs.txt'|" \
      -e "s|tdnirr = ' '|tdnirr = '../../input/irrigation_isimip3a_med005.nc'|" \
      -e "s|tdnlak = ' '|tdnlak = '$2'|" \
      -e "s|iorstfreq = 2,|iorstfreq = 1,|" $T/chymroff_era5.namelist > $T/$1/chymroff.namelist
}
mk ref ' '
for k in 0.01 0.03 0.1; do
  awk -v k=$k '/^#/ {print; next} NF>=9 {$7=sprintf("%6.3f",k)} {print}' lakes.txt > lakes_k$k.txt
  mk lakes_k$k ../lakes_k$k.txt
done
for c in ref lakes_k0.01 lakes_k0.03 lakes_k0.1; do
  ( cd $T/$c && rm -f DONE FAILED && \
    mpirun --mca pml ob1 --mca mtl ^ofi,psm2 --mca btl self,vader -np 10 \
      ../src/chymroff chymroff.namelist > log 2>&1 && touch DONE || touch FAILED ) &
done
wait
