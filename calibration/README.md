# Calibration of the river velocity and of the hillslope store

The velocity of the water in the rivers decides **when** the runoff reaches
the sea: the date of the floods and the seasonal cycle of the discharge into
the ocean model. It has almost no effect on the mean discharge, which is set
by the runoff data. This directory contains the program to calibrate it with
the observed discharge of the gauging stations of the
[Global Runoff Data Centre](https://grdc.bafg.de) (GRDC).

## The method

In CHyM-roff every cell is a linear store emptied at the velocity <i>v</i> of the
static file (variable `alf`): a flood wave takes

```math
T = \sum \frac{\Delta x}{v}
```

to go from a gauging station to the next one downstream. The same time is
measured in the observations, as the lag of the largest correlation between
the daily discharge of the two stations. The comparison needs neither the
runoff data nor a model run: the errors of the runoff (in volume and in time)
do not enter, and a new set of parameters is tested in seconds.

The program `calibrate_velocity.py`:

1. places every GRDC station on the river cell, within 25 km, whose upstream
   area is the closest to the GRDC catchment area (with a small penalty for
   the distance), and drops the stations with an area error above 10%;
2. takes all the pairs of stations connected along the model network, at
   least 40 km apart, where the downstream catchment is at most twice the
   upstream one (otherwise the tributaries in between dominate the signal);
3. measures the observed lag: the logarithm of the daily discharge, with its
   61-day running mean removed so that only the flood waves are left, is
   correlated between the two stations for lags from -3 to 30 days; the
   maximum is refined to a fraction of a day. Pairs with a correlation below
   0.75 are dropped;
4. computes the model travel time with the velocity formula of
   `hydro2chym.py`, for any value of the channel roughness <i>n<sub>c</sub></i>
   (`channel_n`);
5. finds the <i>n<sub>c</sub></i> which fits the observed times. Each river has the same
   weight whatever its number of pairs, and the fit is repeated leaving out
   one river at a time, to measure the error on rivers not used in the fit.

The velocity formula is described in the [grid Readme](../grid/Readme.md).
In the rivers (drained area above <i>D<sub>min</sub></i>) the velocity is inversely
proportional to <i>n<sub>c</sub></i>, which is the calibration parameter. With an old
configuration, which has `delta` in place of `channel_n`, the program fits
δ. The slope along the rivers is
the other critical input, see below.

## GRDC data

The discharge data are distributed by the GRDC through its
[Data Portal](https://portal.grdc.bafg.de) (free registration):

1. Select the stations in the domain of the model, by country or by river
   basin, and the **daily** discharge.
2. Download them in the netCDF format (`GRDC-Daily.nc`) or as ASCII files
   (`*_Q_Day.Cmd.txt`), and put them in a directory, e.g. `run/GRDC`.

The data are released for research only, and **must not be redistributed**:
do not commit them to the repository. Their use must be acknowledged as:

> The Global Runoff Data Centre, 56068 Koblenz, Germany

citing in the text the GRDC data portal and the download date. The same data
are used by `run/grdc_plot.py` to evaluate a model run.

## Procedure

1. Create the static file with `grid/hydro2chym.py` (see the
   [grid Readme](../grid/Readme.md)).

2. Run the calibration, with the YAML file used for the static file:

   ```bash
   cd calibration
   python3 calibrate_velocity.py ../grid/chym_stk.nc ../experiments/med.yaml ../run/GRDC
   ```

   It needs `numpy`, `scipy`, `netCDF4`, `pyyaml` and `matplotlib`, and runs
   in about a minute.

3. Read the output:
   * the error of the travel times with the <i>n<sub>c</sub></i> of the YAML file, the
     best <i>n<sub>c</sub></i> and its error on the rivers left out of the fit;
   * the observed and model travel times summed by river;
   * the ratio model/observed by catchment size;
   * `calibration_pairs.txt`, all the pairs, and
     `calibration_travel_time.png`, model against observed times.

4. Write the new `channel_n` under `velocity` in the YAML file and create the
   static file again. Running the calibration once more must show the error
   of the best value.

5. Check a model run with `run/grdc_plot.py`: the seasonal cycle, and the
   timing of the floods at the stations.

## Choices

**Which stations and rivers.** Only rivers with two or more stations along
them count. Their weight is equal, so check the table by river: if one river
has most of the pairs and a very different result from the others, the value
is mainly its own. Leave out with `--exclude` the rivers where the flood waves
are changed by the regulation: a chain of run-of-river power plants (the
Rhône in France), large reservoirs, diversions for irrigation. On such rivers
the observed lag is often near zero, as the plants release water at the same
time.

**Which period.** By default all the years with data at both stations. Use
`--period` to select the years after the construction of the large dams, or
the years of the model simulation.

**The pairs.** `--min-km` (40 km) and `--min-ratio` (0.5) choose how far
apart and how similar the stations of a pair must be. Shorter pairs have lags
below one day, which the daily data cannot measure well. With a smaller ratio
the tributaries between the stations add their own floods and the lag is
shortened. `--min-r` (0.75) drops the pairs where the two series are too
different for their lag to mean anything.

**The slope.** The velocity depends on √<i>S</i>, and the travel time on the
cells with the smallest slope. On the large rivers the drop is a few
centimetres per kilometre, while the error of the DEM is some metres: the
slope is therefore measured over a reach which is extended upstream and
downstream until the drop is `min_drop` (20 m) or the length is `max_length`
(400 km), in the `slope` section of the YAML file. Too short a reach leaves
many cells at the minimum slope (10<sup>−5</sup>) and the rivers far too slow, which
a smaller <i>n<sub>c</sub></i> cannot correct everywhere (the error of a reach would move
to the others). To change these values create the static file again and
repeat the calibration: the best values give the smallest error on the rivers
left out of the fit. The 3" *conditioned* DEM of HydroSHEDS must not be used
for the slope: the river beds are carved in steps, flat for hundreds of
kilometres on the large rivers.

**The hillslopes.** The method does not calibrate the hillslopes (drained
area below `min_area`): gauging stations on catchments below a few hundred
square kilometres are rare, and the daily data cannot resolve the few hours
the water takes there. Their velocity is set by the table of Manning
coefficients and by `hillslope_factor`, which multiplies it. The table groups
the land use classes in families with the values of Chow (1959); the factor
1.6 keeps the mean velocity of the hillslopes of the previous table. The
factor has little effect on the timing of the floods: the delay of the
catchments is given by the hillslope store, calibrated below.

**The other parameters.** If the ratio model/observed changes with the
catchment size, the dependence of the velocity on the drained area is wrong:
change `gamma` or `beta`. `max_velocity` (5 m/s) limits the velocity in the
steep streams: the output gives the fraction of the cells at the limit, which
should stay small. A single channel roughness was preferred to a roughness
proportional to the land use of the river cell (the old <i>M</i>/δ): it fits
the travel times slightly better, and the roughness of a channel does not
depend on the fields around it.

**Impounded reaches.** A flood wave crosses a reservoir much faster than it
flows in the river. Flagging the cells of the GDW reservoirs and the
backwater of the dams, with a high velocity, did not improve the travel
times in the Mediterranean domain: the GDW database misses most run-of-river
plants (the Rhône downstream of Lyon), and the calibration of <i>n<sub>c</sub></i> already
includes the impounded reaches of the other rivers.

## The hillslope store

The runoff of the land and climate models reaches the rivers the same day,
while the real catchments answer later, through the soil and the hillslopes.
With the velocity calibrated, the discharge of the model at the GRDC stations
was still about one day early, whatever the size of the catchment. The model
passes the runoff of each cell through a linear store of residence time <i>k</i>
(`hillslope_k` in the namelist, days) before it enters the river.

The routing is linear: every flux is proportional to a storage. A linear
store on the input of every cell is then the same as one store applied to
the discharge, so a run with `hillslope_k = 0` is enough to test any <i>k</i>. The
program `calibrate_hillslope.py`:

1. places the GRDC stations on the network as `calibrate_velocity.py`;
2. reads the daily discharge of the run at the station cells, and passes it
   through a linear store of residence <i>k</i>, for each <i>k</i> of `--k`;
3. computes the median over the stations of the daily correlation with the
   observations, of the lag of the flood waves of the model behind the
   observed ones (negative: the model is early) and of the monthly
   Kling-Gupta efficiency, also by catchment size.

The suggested <i>k</i> has the largest median daily correlation:

```bash
cd calibration
python3 calibrate_hillslope.py ../run/chym_stk.nc "../run/output/med_??????????.nc" ../run/GRDC --first-year 1991
```

**Choices.** The run must have `hillslope_k = 0` (the program checks the
attribute `hillslope_k_days` of the output) and no dams or irrigation, which
make the routing non-linear. Skip the spin-up with `--first-year`. The
monthly efficiency changes little with <i>k</i>: the store moves the floods by a
day or two, which matters for the daily discharge and for the coupled ocean
at daily scale. The small catchments prefer a shorter, the medium ones a
longer residence time: the value is a compromise, to be checked by catchment
size in the output of the program.

## Result for the Mediterranean and Black Sea

With the GRDC daily data of 413 stations in the domain (254 placed within 10%
of their catchment area, 235 pairs on 14 rivers):

| Slope | River roughness | Travel time error (left-out rivers) |
|---|---|---|
| conditioned DEM, reach of 1 m drop (before) | <i>M</i>/δ, δ = 4.5 | 2.2 days |
| conditioned DEM, reach of 1 m drop | <i>M</i>/δ, best δ = 19.4 | 0.5 days, 33% of the cells at 5 m/s |
| void-filled DEM, reach of 20 m drop or 400 km | <i>M</i>/δ, δ = 10 | 0.45 (0.49) days |
| void-filled DEM, reach of 20 m drop or 400 km | <i>n<sub>c</sub></i> = 0.010 | 0.43 (0.45) days |

The travel time of the Danube from Achleiten to the delta, about 2500 km, was
49 days in the model, against 16 observed. With <i>n<sub>c</sub></i> = 0.010 the sum over
all the Danube pairs is 357 days, against 359 observed. The Rhône is still
too slow in the model, because of the hydropower plants along it.

Hillslope store, from a 1990-1991 run with the ERA5 runoff (182 stations,
1991; medians over the stations):

| <i>k</i> (days) | daily correlation | lag of the model (days) | monthly KGE |
|---|---|---|---|
| 0 | 0.59 | -1.08 | 0.48 |
| 1.0 | 0.67 | -0.44 | 0.48 |
| 1.5 | 0.68 | -0.24 | 0.47 |
| 2.0 | 0.67 | -0.07 | 0.47 |
| 3.0 | 0.65 | +0.19 | 0.47 |

<i>k</i> = 1.5 days is used.
