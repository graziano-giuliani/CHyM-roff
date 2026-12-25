# Validation of CHyM-roff over the Mediterranean and Black Sea

Reference results of the configuration described in the main
[README](../README.md):
* static file `grid/chym_stk_med005.nc` (0.05°, channel roughness 0.01016,
  Chow table, slope over 20 m / 400 km);
* hillslope store of 1.5 days;
* experiment settings `experiments/med.yaml`.

The directory holds:
* **`era5_1970_2024/`**: the reference runs 1970-2024 with the ERA5 daily
  runoff, without and with the dams and the irrigation, and the tuning of
  `irrfrac`;
* **`lakes_1970_2024/`**: the same with the natural lakes, and the choice of
  their outflow coefficient;
* **the calibration files** of the channel velocity and the hillslope store;
* **the 1990-1991 confirmation run** that chose the static file and the
  hillslope store.

The discharge data are from the Global Runoff Data Centre, 56068 Koblenz,
Germany (https://portal.grdc.bafg.de). Only statistics derived from them are
given here; the GRDC data themselves are not redistributed.

## Reference runs 1970-2024 (`era5_1970_2024/`)

### Setup

* **Forcing:** ERA5 daily mean total runoff, 1970-2024, on the CHyM grid
  (`run/input/runoff_YYYY.nc`).
* **Dams:** `run/reservoirs.txt` (GDW 1.0, 321 active dams of 100 MCM or
  more, Danube excluded).
* **Irrigation:** `run/input/irrigation_isimip3a_med005.nc`, made by
  `run/isimip_irrigation.py --config ../experiments/med.yaml` from the hindcast
  of the ISIMIP irrigation ensemble (doi:10.5281/zenodo.25573177). It holds the
  monthly consumption 1969-2021 on the routed cells, about 50 km³/yr; later
  years repeat 2021. The Nile, which is prescribed, is excluded.
* **Statistics** are for 1972-2024; 1970-1971 are the spin-up.

There are 10 runs. Each directory holds its namelist (`chymroff.namelist`):

| Case | Reservoirs | `irrfrac` |
|---|---|---|
| `nodams` | no | no irrigation |
| `dams` | yes | no irrigation |
| `irr025`, `irr050`, `irr075`, `irr100` | no | 0.25, 0.50, 0.75, 1.0 |
| `dams_irr025`, `dams_irr050`, `dams_irr075`, `dams_irr100` | yes | 0.25, 0.50, 0.75, 1.0 |

The four references are `nodams`, `dams`, `irr075` and `dams_irr075`. They
use the tuned `irrfrac` of 0.75 and come with figures.

### Files

| File | Content |
|---|---|
| `budget_summary.txt` | domain water budget of every case, annual and June-August means: runoff in, discharge to the sea, irrigation taken and unmet, reservoir evaporation, largest daily residual |
| `tune_summary.txt` | scores of every case at the GRDC stations (automatic choice), all stations and those affected by the irrigation, with the June-August ratio station by station |
| `<case>/Med-CHyM_stations.txt` | the 10 main stations of `experiments/med.yaml`: model cell, mean, ratio, correlations, KGE, June-August mean and ratio |
| `<case>/Tune_stations.txt` | the same for all the GRDC stations of more than 5000 km² (`setup/tune.yaml`) |
| `<case>/budget_monthly.txt` | monthly mean of the daily domain budget, 1970-2024 |
| `<ref>/Med-CHyM_climatology.png` | seasonal cycle at the 10 main stations, with the 10-90% range across the years |
| `<ref>/Med-CHyM_timeseries.png` | monthly series at the 10 main stations |
| `<ref>/Med-CHyM_seas.png` | discharge into the Mediterranean and the Black Sea, against Ludwig et al. (2009) |
| `setup/` | the scripts to make, run and evaluate the cases (see [Reproduce](#reproduce)) |

### Water budget (1972-2024 means, m³/s; 1000 m³/s = 31.6 km³/yr)

| Case | to the sea | irrigation taken | unmet | met | reservoir evaporation | to the sea, June-August |
|---|---|---|---|---|---|---|
| `nodams` | 21118 | - | - | - | - | 20193 |
| `dams` | 20937 | - | - | - | 131 | 20372 |
| `irr075` | 20343 | 776 | 426 | 65% | - | 18934 |
| `dams_irr075` | 20129 | 812 | 390 | 68% | 130 | 19083 |
| `dams_irr100` | 19912 | 1030 | 573 | 64% | 129 | 18732 |

* The runoff into the domain is 21116 m³/s in every case.
* The largest daily residual is 0.5 m³/s without dams and 13 m³/s with dams.
* The irrigation is mostly in summer: 1306 m³/s are taken in June-August in
  `dams_irr075`, and 557 m³/s are unmet.
* The unmet part is demand the rivers cannot supply where and when it occurs.
  It stands for the groundwater and the other sources the model does not have.
* The reservoirs store the winter flow and raise the share of the demand met
  by about 3 points.

Discharge into the seas (`Med-CHyM_seas.png`, km³/yr):

| Case | Mediterranean | Black Sea |
|---|---|---|
| `nodams` | 314 | 366 |
| `dams` | 313 | 362 |
| `irr075` | 296 | 360 |
| `dams_irr075` | 293 | 356 |
| Ludwig et al. (2009) | 357 | 400 |

### Main stations

Each cell gives the model/observed mean ratio, the monthly KGE, and the
model/observed ratio of the June-August mean:

| Station | obs m³/s | `nodams` | `dams` | `irr075` | `dams_irr075` |
|---|---|---|---|---|---|
| Danube, Ceatal Izmail | 6451 | 0.86 / 0.59 / 1.06 | 0.85 / 0.59 / 1.06 | 0.85 / 0.58 / 1.05 | 0.85 / 0.59 / 1.05 |
| Po, Pontelagoscuro | 1506 | 0.92 / 0.78 / 1.28 | 0.92 / 0.78 / 1.27 | 0.84 / 0.69 / 1.04 | 0.84 / 0.69 / 1.03 |
| Rhône, Tarascon | 1650 | 0.92 / 0.64 / 1.18 | 0.92 / 0.69 / 1.18 | 0.92 / 0.64 / 1.17 | 0.92 / 0.69 / 1.16 |
| Ebro, Tortosa | 317 | 0.98 / 0.61 / 1.41 | 0.96 / 0.47 / 1.53 | 0.85 / 0.65 / 1.20 | 0.83 / 0.51 / 1.32 |
| Don, Razdorskaya | 612 | 1.18 / -0.01 / 1.28 | 1.13 / 0.25 / 1.26 | 1.15 / -0.05 / 1.24 | 1.10 / 0.22 / 1.22 |
| Dnieper, Dnepr power plant | 1503 | 1.07 / 0.30 / 1.26 | 1.05 / 0.35 / 1.26 | 1.07 / 0.30 / 1.25 | 1.04 / 0.36 / 1.24 |
| Maritsa, Svilengrad | 103 | 1.04 / 0.46 / 1.92 | 1.03 / 0.44 / 1.88 | 1.01 / 0.50 / 1.87 | 1.00 / 0.49 / 1.83 |
| Kızılırmak, Inoezuekosaca | 204 | 0.58 / -0.02 / 0.77 | 0.53 / 0.56 / 0.79 | 0.51 / -0.29 / 0.64 | 0.44 / 0.30 / 0.66 |
| Kuban, Krasnodar | 334 | 1.66 / -0.04 / 1.65 | 1.65 / -0.02 / 1.62 | 1.65 / -0.03 / 1.64 | 1.64 / -0.00 / 1.61 |
| Dniester, Tighina | 289 | 0.95 / 0.63 / 1.02 | 0.94 / 0.49 / 0.92 | 0.93 / 0.61 / 0.99 | 0.92 / 0.48 / 0.89 |

![Seasonal cycle at the main GRDC stations, dams and irrigation, 1972-2024](era5_1970_2024/dams_irr075/Med-CHyM_climatology.png)

### Tuning of `irrfrac`

`irrfrac` is the share of the ISIMIP consumption taken from the rivers. The
rest is supplied by groundwater and other sources outside the model.

The tuning set is `tune_summary.txt`:
* 73 GRDC stations of more than 5000 km² with data in 1972-2024 and a
  model/GRDC area ratio within 0.8-1.25;
* 24 of them are affected by the irrigation, meaning their June-August mean
  changes by more than 5% at `irrfrac` 1.0.

At the affected stations (medians):

| `irrfrac` | KGE, no dams | June-August ratio, no dams | KGE, dams | June-August ratio, dams |
|---|---|---|---|---|
| no irrigation | 0.555 | 0.81 | 0.500 | 0.91 |
| 0.25 | 0.520 | 0.74 | 0.485 | 0.77 |
| 0.50 | 0.530 | 0.66 | 0.495 | 0.68 |
| 0.75 | 0.510 | 0.57 | 0.460 | 0.60 |
| 1.0 | 0.475 | 0.54 | 0.450 | 0.56 |

The affected stations split into two groups.

* **Large irrigated rivers, with summer flow too high without irrigation:**
  the Po, Adige, Ebro, Segre, Yeşilırmak, Segura and Chelif. They improve
  steadily up to `irrfrac` 0.75-1.0.
  * Po: June-August ratio 1.27 → 1.03 at 0.75.
  * Segre: 1.37 → 1.13.
  * Ebro: 1.53 → 1.32.
* **Semi-arid rivers of Anatolia and eastern Spain, with summer flow already
  too low without irrigation:** the Kızılırmak, Sakarya, Ceyhan, Gediz,
  Büyük Menderes, Júcar and Turia. Any withdrawal makes them worse.
  * The deficit is in the forcing: ERA5 has little summer runoff there.
  * The karst and groundwater baseflow that feeds these rivers is not in the
    model.
  * `irrfrac` should not be used to compensate this deficit.

Because of the second group, the medians favour no irrigation at all, so they
cannot choose the value. `irrfrac` is therefore chosen from the rivers where
the irrigation signal is resolved, the first group: **0.75**.
* It brings the Po's summer flow to the observations.
* It leaves 25% of the consumption to groundwater, within the 20-50%
  groundwater share of the irrigation reported for the Mediterranean
  countries by Siebert et al. (2010).
* It is the value set in the MED namelists (`run/chymroff*.namelist`, and
  `chym.namelist` of CHyM_cpl).

The semi-arid rivers remain a known error of the forcing. With 0.75 the
median KGE at the affected stations drops by 0.04-0.05.

### Reproduce

The scripts in `setup/` were run on the argo cluster: one node, 10 cases of 4
MPI processes each, about 14 hours. Copy them to `run/test_1970_2024`; the
scripts work in their own directory (or in `$T` if set). The `source` line
loads the argo environment: adapt it to your site.

1. `mkcase.sh NAME RES IRRFRAC` writes `NAME/chymroff.namelist` from
   `chymroff_era5.namelist.test`.
2. `run_all.sh` runs the cases. It uses shared-memory MPI
   (`--mca pml ob1 --mca mtl ^ofi,psm2 --mca btl self,vader`), because the
   Omni-Path contexts of a node run out with 10 jobs.
3. `eval_all.sh` runs `run/grdc_plot.py` with `experiments/med.yaml` and
   `tune.yaml` from 1972.
4. `budget_summary.py`, `budget_monthly.py` and `tune_summary.py` read the
   run logs and the station tables.

## Natural lakes 1970-2024 (`lakes_1970_2024/`)

The HydroLAKES natural lakes (`run/lakes.txt`, WaterGAP outflow) tested
with three outflow coefficients, `k_day` = 0.01 (the WaterGAP value), 0.03
and 0.1 d⁻¹, on top of the reference `dams_irr075` (dams, irrigation with
`irrfrac` 0.75). The reference was run again with the same executable and
gives the same budget and scores as `era5_1970_2024/dams_irr075`. The
tested table, `setup/lakes_tested.txt`, has 50 active lakes; the table made
with `k_day` 0.03, now in `run/lakes.txt`, has two more (floodplain lakes of
the lower Prut and of the Kuban, which pass the flow-through test with the
faster outflow).

### Files

- `lakes_k0.01/`, `lakes_k0.03/`, `lakes_k0.1/`: namelist, monthly budget,
  station tables and figures of `run/grdc_plot.py` (as in
  `era5_1970_2024/`). The figure of the main README is
  `lakes_k0.03/Med-CHyM_climatology.png`.
- `lake_daily.txt`: daily scores 1972-2024 at the 16 GRDC stations (at least
  500 km²) downstream of a lake draining at least 10% of their area.
- `como_po_rhone.txt`: daily scores of the Adda at the Lake Como outlet, the
  Po at Pontelagoscuro and the Rhône at Tarascon.
- `stations_summary.txt`, `budget_summary.txt`: the 10 main stations, the
  73 tuning stations and the domain budget of the four cases.
- `setup/`: the scripts (see Reproduce).

### Results

Daily scores at the 16 stations below the lakes (medians; CV ratio: model
over observed coefficient of variation, 1 is right):

| case | r | KGE | CV ratio | stations with a higher KGE |
|---|---|---|---|---|
| no lakes (`dams_irr075`) | 0.65 | 0.51 | 1.12 | - |
| `k_day` 0.01 | 0.63 | 0.52 | 0.89 | 56% |
| `k_day` 0.03 | 0.63 | 0.51 | 0.98 | 56% |
| `k_day` 0.1 | 0.63 | 0.53 | 1.02 | 56% |

| station (daily KGE) | no lakes | 0.01 | 0.03 | 0.1 |
|---|---|---|---|---|
| Rhône, Chancy (below Lake Geneva) | 0.12 | 0.47 | 0.42 | 0.34 |
| Adda, Lake Como outlet | 0.29 | 0.55 | 0.54 | 0.51 |
| Po, Pontelagoscuro | 0.68 | 0.75 | 0.74 | 0.73 |
| Rhône, Tarascon | 0.70 | 0.71 | 0.71 | 0.71 |
| Kocasu, Akcasusurluk (below Ulubat) | 0.54 | 0.41 | 0.47 | 0.52 |
| Traun, Wels | 0.50 | 0.44 | 0.45 | 0.46 |

The lakes correct the too variable flow below them; the WaterGAP coefficient
makes it too smooth (CV ratio 0.89), and 0.1 loses a third of the gain below
Lake Geneva, whose outflow is regulated. `k_day` = 0.03 is the default. The
monthly scores of the main and tuning stations do not change (median KGE
0.485 and 0.510 in all cases), and neither does the budget: the discharge to
the sea in June-August grows by 0.6%, the largest daily residual is 12 m³/s.
The Sió below Lake Balaton is three times the observed discharge in all
cases: the lake loses most of its inflow by evaporation, and the net lake
evaporation is 0 in `experiments/med.yaml`.

### Reproduce

As for `era5_1970_2024/`, on one argo node (4 cases of 10 MPI processes,
about 7 hours). In a directory `run/test_lakes` with the model built in
`src/`, `chymroff_era5.namelist` and the lake table as `lakes.txt`:
`run_lakes.sh` writes and runs the cases, `eval_lakes.sh` runs
`run/grdc_plot.py`, `lake_daily.py`, `daily_compare.py` (with the Adda cell
of the Lake Como outlet set by hand), `stations_summary.py` and the budget
scripts of `era5_1970_2024/setup` (copied to the same directory).

## Calibration

| File | Content |
|---|---|
| `calibration_travel_time.png`, `calibration_pairs.txt` | `calibration/calibrate_velocity.py` with the GRDC data of 1970-2024: travel time of the flood waves between 290 pairs of stations on 24 rivers, model against observed |
| `calibration_hillslope.txt` | `calibration/calibrate_hillslope.py`: scores of the residence time of the hillslope store, 354 stations, ten years of a 1970-2024 run |
| `Med-CHyM_catalogue.txt` | all the GRDC stations with their model cell, area and period of data |

## Confirmation run 1990-1991

The confirmation run chose the configuration. 1990 is the spin-up and the
statistics are for 1991. `Med-CHyM_daily_comparison.txt` gives the daily
correlation, lag and monthly KGE at the GRDC stations above 1000 km² for four
setups: the old static file, the new one without and with the hillslope
store, and with dams.

Medians:

| Configuration | daily r | lag (days) | monthly KGE | mean model/obs |
|---|---|---|---|---|
| old static file | 0.58 | -1 | 0.48 | 0.91 |
| new static file, no hillslope store | 0.46 | -2 | 0.50 | 0.93 |
| new static file, hillslope store 1.5 days | 0.70 | 0 | 0.50 | 0.93 |
| same, with 36 dams | 0.70 | 0 | 0.50 | 0.93 |

## References

* Ludwig, W., Dumont, E., Meybeck, M., Heussner, S. (2009): River discharges of water and nutrients to the Mediterranean and Black Sea: major drivers for ecosystem changes during past and future decades? *Progress in Oceanography*, 80, 199-217. [doi:10.1016/j.pocean.2009.02.001](https://doi.org/10.1016/j.pocean.2009.02.001)
* Siebert, S., Burke, J., Faures, J. M., Frenken, K., Hoogeveen, J., Döll, P., Portmann, F. T. (2010): Groundwater use for irrigation – a global inventory. *Hydrology and Earth System Sciences*, 14, 1863-1880. [doi:10.5194/hess-14-1863-2010](https://doi.org/10.5194/hess-14-1863-2010)
* Irrigation water consumption for river routing models: ISIMIP ensembles for hindcasts and CMIP6 scenarios. Zenodo. [doi:10.5281/zenodo.25573177](https://doi.org/10.5281/zenodo.25573177)
