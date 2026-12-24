#!/bin/bash
# mkcase.sh NAME RES(0/1) IRRFRAC(0 = no irrigation) [EDATE]
# Creates run/test_1970_2024/NAME with its namelist (from chymroff_era5.namelist.test)
set -e
# run directory: copy setup/* to run/test_1970_2024 and start from there
T=${T:-$(cd "$(dirname "$0")" && pwd)}
name=$1; res=$2; irr=$3; edate=${4:-2024123100}
mkdir -p $T/$name/output
nl=$T/$name/chymroff.namelist
sed -e "s|tdninp = 'input/runoff'|tdninp = '../../input/runoff'|" \
    -e "s|tdnstk = 'chym_stk.nc'|tdnstk = '../../chym_stk.nc'|" \
    -e "s|iorstfreq = 2,|iorstfreq = 1,|" \
    -e "s|edate = 2024123100|edate = $edate|" \
    $T/chymroff_era5.namelist.test > $nl
if [ "$res" = 1 ]; then
  sed -i "s|tdnres = 'reservoirs.txt'|tdnres = '../../reservoirs.txt'|" $nl
else
  sed -i "s|tdnres = 'reservoirs.txt'|tdnres = ' '|" $nl
fi
if [ "$irr" != 0 ]; then
  sed -i -e "s|tdnirr = ' '|tdnirr = '../../input/irrigation_isimip3a_med005.nc'|" \
         -e "s|irrfrac = 1.0,|irrfrac = $irr,|" $nl
fi
grep -E "tdninp|tdnstk|tdnres|tdnirr|irrfrac|iorstfreq|edate|tdnsim" $nl | sed "s/^/  $name: /"
