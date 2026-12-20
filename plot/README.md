# Evaluation of CHyM-roff over the Mediterranean and Black Sea

Results of the configuration described in the main [README](../README.md):
static file *grid/chym_stk_med005.nc* (0.05°, channel roughness 0.010,
Chow table, slope over 20 m / 400 km), hillslope store of 1.5 days, driven by
the ERA5 daily runoff of 1990-1991. 1990 is the spin-up: the statistics are
for 1991 only, so the monthly correlation and KGE of *grdc_plot.py*, which
need more than one year, are not computed.

| File | Content |
|---|---|
| *Med-CHyM_climatology.png*, *Med-CHyM_timeseries.png* | *run/grdc_plot.py*: seasonal cycle and monthly series at the main GRDC stations, run with the 36 dams of *run/reservoirs_all_1km3.txt* |
| *Med-CHyM_seas.png* | discharge into the Mediterranean (286 km³/yr) and the Black Sea (438 km³/yr), against Ludwig et al. (2009) |
| *Med-CHyM_stations.txt*, *Med-CHyM_catalogue.txt* | statistics of the plotted stations; all the GRDC stations with their model cell |
| *Med-CHyM_nodams_\** | the same for the run without dams |
| *Med-CHyM_daily_comparison.txt* | daily correlation, lag and monthly KGE at the GRDC stations above 1000 km², for the old static file, the new one without and with the hillslope store, and with dams |
| *calibration_travel_time.png*, *calibration_pairs.txt* | *calibration/calibrate_velocity.py*: travel time of the flood waves between 235 pairs of stations, model against observed |
| *calibration_hillslope.txt* | *calibration/calibrate_hillslope.py*: scores of the residence time of the hillslope store |

Summary at the GRDC stations (medians, 1991):

| Configuration | daily r | lag (days) | monthly KGE | mean model/obs |
|---|---|---|---|---|
| old static file | 0.58 | -1 | 0.48 | 0.91 |
| new static file, no hillslope store | 0.46 | -2 | 0.50 | 0.93 |
| new static file, hillslope store 1.5 days | 0.70 | 0 | 0.50 | 0.93 |
| same, with 36 dams | 0.70 | 0 | 0.50 | 0.93 |

The discharge data are from the Global Runoff Data Centre, 56068 Koblenz,
Germany (https://portal.grdc.bafg.de); the GRDC data themselves are not
redistributed here.

Reference: Ludwig, W., Dumont, E., Meybeck, M., Heussner, S. (2009): River discharges of water and nutrients to the Mediterranean and Black Sea: major drivers for ecosystem changes during past and future decades? *Progress in Oceanography*, 80, 199-217. [doi:10.1016/j.pocean.2009.02.001](https://doi.org/10.1016/j.pocean.2009.02.001)
