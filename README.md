# CHyM-roff

CHyM-roff is a distributed river routing model: it takes the runoff of a land
surface or climate model and routes it along the river network to the sea,
giving the discharge of every river cell and the freshwater flux into the
ocean. It is derived from the hydrological model CHyM (Cetemps Hydrological
Model; Tomassetti et al., 2005; Coppola et al., 2007, 2014).

The code in this repository is a fork of the work done at ICTP by Fabio Di
Sante ([repository](https://github.com/fdisante/CHyM-roff)), modified by
[Graziano Giuliani](https://www.ictp.it/member/graziano-giuliani) for the
evaluation of the RegCM-ES1-1 ICTP coupled regional model over the
Mediterranean basin ([MED12-ocean-mit](https://github.com/graziano-giuliani/MED12-ocean-mit)).
The same routing, without the MPI parallelization and with the runoff coming
from the coupler, is the `CHyM_cpl` component of RegESM.

Contents:

1. [Model description](#model-description): grid and river network,
   equations, flow velocity, hillslope store, outlets, irrigation, dams
2. [Parameters and data](#parameters-and-data): every parameter, its value
   and where it comes from
3. [Calibration and evaluation](#calibration-and-evaluation) over the
   Mediterranean and Black Sea
4. [Steps to run](#steps-to-run)
5. [References](#references)

## History

The original CHyM (Tomassetti et al., 2005; Coppola et al., 2007) is a
complete hydrological model: it extracts the drainage network from a DEM with
a cellular automata algorithm, computes infiltration, evapotranspiration and
melting, and routes the surface water. CHyM-roff keeps only the routing, as
the soil processes are left to the land model which provides the runoff. The
main changes made on Fabio Di Sante's version are:

1. The river network and the static fields are created by a new python
   program, `grid/hydro2chym.py`, from the HydroSHEDS hydrography (Lehner et
   al., 2008) and the GLCC land use (Loveland et al., 2000). It replaces the
   Fortran *preproc* of the original CHyM, which computed the network from a
   smoothed DEM with the cellular automata method.
2. A new formulation of the flow velocity, with the slope measured along the
   rivers, a channel roughness calibrated with the GRDC discharge data and a
   hillslope roughness from the floodplain values of Chow (1959).
3. A hillslope linear store, which delays the runoff before it enters the
   rivers.
4. The large dams, with the release rule of Hanasaki et al. (2006) and the
   data of the Global Dam Watch database (Lehner et al., 2024).
5. A seasonal scheme for the irrigation withdrawal.
6. The aggregation of the river mouths into outlets for the ocean model, and
   prescribed discharges for the rivers outside the domain (the Nile).
7. A python script, `run/era5_runoff.py`, to prepare the runoff of the ERA5
   reanalysis.
8. Configuration with Fortran namelists, CF-compliant netCDF output with
   CORDEX-like metadata, restart files, and a general revision of the code.

## Model description

### Grid and river network

The model works on a regular latitude-longitude grid, 0.05 degrees (about
5 km) for the Mediterranean and Black Sea domain. Each cell drains into one
of its eight neighbours (D8 flow directions), so that the network is a tree
whose roots are the river mouths.

The network is not computed from a DEM, but upscaled from the 15 arc-second
flow directions of HydroSHEDS (Lehner et al., 2008), which are derived from
the SRTM elevation data and corrected with river and coastline vectors. Each
model cell is an exact number of 15" pixels (12 at 0.05 degrees). The outlet
pixel of a cell is the pixel with the largest upstream area among the streams
which really cross it; the flow direction of the cell is given by the cell of
the next outlet pixel found downstream. Where that cell is not a neighbour, a
short path is searched, giving the priority to the largest rivers. The method
is similar in principle to the upscaling of Eilander et al. (2021). The
drained area of the large rivers is within 1% (median) of the HydroSHEDS
value.

Only the basins which drain into the seas of interest (for the coupled model,
the seas of the ocean model) are kept: they are selected by following the
HydroSHEDS flow directions to a point given in each sea. A cell is sea if
more than half of it is sea. The closed basins and the basins draining
elsewhere are masked out. The grid must contain the whole catchments: a river
whose basin cannot be in the grid has its discharge prescribed (the Nile, see
below). The details are in the [grid Readme](grid/Readme.md).

### Routing equations

Each land cell <i>i</i> is a linear store of water. Its volume <i>W<sub>i</sub></i> (m³) changes
with the inflow from the upstream cells, the outflow to the downstream cell
and the input from the hillslope store <i>H<sub>i</sub></i>:

```math
\frac{dW_i}{dt} = \sum_{j \to i} Q_j - Q_i + \frac{H_i}{k}
```

The outflow is the volume per unit length of river times the flow velocity
<i>v<sub>i</sub></i>:

```math
Q_i = v_i \frac{W_i}{\Delta x_i}
```

where Δ<i>x<sub>i</sub></i> is the distance to the centre of the downstream cell. This
is the continuity equation of the kinematic wave, discretized on the river
network, with a velocity which depends on the cell and not on the discharge:
every cell empties with the time scale Δ<i>x<sub>i</sub></i> / <i>v<sub>i</sub></i>, and a flood wave
takes Σ Δ<i>x</i> / <i>v</i> to travel along a river. The routing is linear,
which is what makes the calibration of the velocity and of the hillslope
store possible without model runs (see below). The same type of scheme is
used in other global routing models (e.g. TRIP, Oki and Sud, 1998; Arora and
Boer, 1999).

The equations are integrated with an explicit time step, a fraction of the
time step of the runoff data: Δ<i>t</i> = 3600 · `dstep` / `step` seconds, 288 s for
daily data and `step = 300`. The outflow of a step is limited to the volume
of the cell. The `efficiency` parameter of the namelist multiplies the
outflow (1 for no loss). The water leaving a cell into the sea goes to the
outlets (see below); the water of the cells draining into an inland sink or
out of the grid leaves the model, and is reported in the water budget.

### Flow velocity

The velocity of the water leaving a cell follows the Manning (1891) formula:

```math
v = \frac{\sqrt{S}\, R^{2/3}}{n}
```

with <i>S</i> the slope along the river, <i>R</i> the hydraulic radius (m) and <i>n</i> the
roughness (s m<sup>−1/3</sup>). It is computed once, by `grid/hydro2chym.py`, and
written in the static file (variable `alf`).

#### Hydraulic radius

The size of a river channel grows with its discharge,
and so with its drained area <i>D</i> (km², the cell included), following the
hydraulic geometry relations of Leopold and Maddock (1953). The hydraulic
radius is:

```math
R = \alpha + \beta \max(D, D_{min})^{\gamma}
```

with α = 0.0015 m, β = 0.05, γ = 1/3 and
<i>D<sub>min</sub></i> = 100 km². The exponent 1/3, close to the depth exponent of the
hydraulic geometry (about 0.4 of the discharge, which is about proportional
to the area), was confirmed by the calibration (best value 0.32).

#### Roughness

The water of a cell with a small drained area flows on the
hillslopes and in the small streams, whose roughness is that of the land
cover; the water of a cell with a large drained area flows in a river
channel. The roughness goes from one to the other with the drained area:

```math
\frac{1}{n} = \frac{1-x}{f M} + \frac{x}{n_c} \qquad x = \min(D/D_{min}, 1)
```

where <i>M</i> is the Manning coefficient of the land use of the cell, <i>f</i> = 1.6
a factor, and <i>n<sub>c</sub></i> = 0.010 the channel roughness, the same for all the
rivers. <i>n<sub>c</sub></i> is calibrated with the travel time of the flood waves between
gauging stations (see below). It is lower than the roughness of a real
channel (0.025–0.040; Chow, 1959), as it also includes the effect of the
coarse grid: the flood wave is faster than the water, and the hydraulic
radius of the formula is that of the mean, not of the flood, discharge.

#### Manning coefficients of the land use

The 100 classes of the GLCC Global
Ecosystems legend (Loveland et al., 2000) are grouped in 16 families, each
with the floodplain value of Chow (1959, Table 5-6):

| Family | <i>M</i> | Family | <i>M</i> |
|---|---|---|---|
| urban areas (paved surfaces) | 0.015 | scrub | 0.070 |
| bare ground | 0.030 | fields and woods, savanna | 0.080 |
| short grass | 0.030 | herbaceous wetlands | 0.080 |
| open water and shores | 0.035 | forest and tree crops | 0.100 |
| sparse desert shrubs | 0.035 | open and dry woods | 0.120 |
| crops and towns | 0.035 | wooded wetlands | 0.120 |
| field crops | 0.040 | forest | 0.150 |
| grass and shrubs | 0.050 | dense tropical forest and bamboo | 0.200 |

The factor <i>f</i> = 1.6 keeps the mean hillslope velocity of the
previous table, which was taken from the HEC-RAS Hydraulic Reference Manual.

#### Slope

The slope is measured along the river on the HydroSHEDS
void-filled DEM at 15", made monotone along the flow. On the large rivers
of the plains the drop is a few centimetres per kilometre, while the errors
of the DEM are some metres: the slope of a single cell would be flat or
uphill, and the velocity far too low. The slope of a cell is therefore
measured over a reach, extended downstream and upstream along the main stem
(the upstream branch with the largest area), until the drop is at least 20 m
or the length 400 km. On the steep streams the reach is one cell long. The
minimum slope is 10<sup>−5</sup>. The conditioned DEM of HydroSHEDS is not used:
its river beds are carved in flat steps, hundreds of kilometres long on the
large rivers.

#### Limit

The velocity is limited to 5 m/s, which affects 7% of the cells,
mostly on the steep streams of the mountains.

All these parameters are in the file `grid/hydro2chym.yaml`.

### Hillslope store

The runoff of the land and climate models reaches the rivers the same day it
is produced, while the real catchments answer later, through the soil, the
interflow and the hillslopes: at the GRDC stations the model discharge was
about one day early whatever the size of the catchment, and its daily
correlation with the observations low. A larger hillslope roughness cannot
give this delay with physical values. The runoff <i>r</i> (m/s) of a cell of area
<i>A</i> therefore goes first through a linear store <i>H</i> (m³):

```math
\frac{dH}{dt} = r A - \frac{H}{k}
```

whose outflow enters the river store of the same cell. The residence time
<i>k</i> is the namelist parameter `hillslope_k`, in days; 0 removes the store
(the runoff enters the river directly). It is integrated exactly for a
constant input over the time step. The value <i>k</i> = 1.5 days is calibrated
with the GRDC stations (see below). The store is a single linear reservoir,
the simplest conceptual model of the catchment response (Nash, 1957).

### Outlets and prescribed discharges

The discharge of all the river mouths is collected at outlets for the ocean
model. River mouths closer than `mouthsep` (25 km) are aggregated: the
largest mouths become outlets first, and every other mouth sends its water to
the nearest one. The outlets are at least `mouthsep` apart, so that the
coupler of RegESM keeps them all. The output variable `dis_sea` is the mean
discharge of each outlet over the input time step.

The Nile basin cannot be in the grid. Its discharge is prescribed, from a
monthly climatology of the discharge to the sea of the Med-CORDEX phase 3
protocol (Somot et al., 2023, section 3.10, the same as in phase 2): 336 to
634 m³/s, with an annual mean of 444 m³/s (14 km³/yr) after Nixon (2003) and
the FAO data, interpolated daily (the values are in `mod_param.F90`), split equally between the Damietta and
Rosetta branches. It is active by default: use `./configure --disable-nile` if the
Nile is not in your domain.

### Irrigation (optional)

The withdrawal of water for irrigation is represented on the cells of the
crop classes listed in the namelist (`nfarm`, `ifarm`; the GLCC classes
30, 31, 35–39, 76 and 92–96 are the crops). In each time step a fraction
<i>r<sub>m</sub></i>/Δ<i>t</i> of the water of the cell is not transmitted downstream, and a
fraction <i>r<sub>l</sub></i>&nbsp;<i>r<sub>m</sub></i>/Δ<i>t</i> of it is lost to evaporation:

```math
Q_i = \left(1 - \frac{r_m}{\Delta t}\right) v_i \frac{W_i}{\Delta x_i}
\qquad W_i \leftarrow \left(1 - \frac{r_l\,r_m}{\Delta t}\right) W_i
```

<i>r<sub>m</sub></i> changes with the calendar month (`irmonfac`) and <i>r<sub>l</sub></i> is a constant
(`irloss`). The scheme is off by default (`nfarm = 0`).

### Dams and reservoirs (optional)

The large dams change the seasonal cycle of the discharge: they store the
spring floods and release water in summer. A dam is placed on the river cell
with the upstream area of the table (see below), and the storage of that cell
becomes the reservoir. The release follows the rule of Hanasaki et al.
(2006) for non-irrigation reservoirs:

```math
r' = k_r\, \bar{i} \qquad k_r = \frac{S_0}{0.85\, C}
```

```math
r = \begin{cases}
r' & c \ge 0.5 \\
\left(\dfrac{c}{0.5}\right)^2 r' + \left[1 - \left(\dfrac{c}{0.5}\right)^2\right] i & c < 0.5
\end{cases}
```

where <i>C</i> is the capacity, <i>c</i> = <i>C</i>/(<i>ī</i> · 1 yr) the ratio of
the capacity to the mean annual inflow, <i>ī</i> the mean inflow (a one-year
running mean), <i>i</i> the current inflow and <i>S<sub>0</sub></i> the storage at the start of
the operational year, when <i>k<sub>r</sub></i> is reset. The water above the capacity is
spilled. The losses are the net evaporation from the reservoir surface,
scaled with the filling and with a fixed monthly cycle, and a constant
consumptive use. A dam is a plain river before its first year of operation.
The reservoirs found empty at the start (cold start, or a restart without
them) are filled to the fraction `resfill` of their capacity. The data of the
dams are from the Global Dam Watch database (Lehner et al., 2024).

### Water budget

At each input step the model prints the budget of the routed water, as mean
fluxes in m³/s: runoff input, discharge to the sea, outflow out of the
catchments, inland sinks, irrigation losses, water created to keep the
storage positive, change of the storage (river and hillslope stores) and the
residual, which is zero to the rounding of single precision. The reservoir
losses are reported separately.

## Parameters and data

### Parameters

| Parameter | Value | Where | Origin |
|---|---|---|---|
| Grid resolution | 0.05° | `hydro2chym.yaml` | 12 × 15" HydroSHEDS pixels |
| α, β | 0.0015 m, 0.05 | `hydro2chym.yaml` | values of the previous CHyM-roff, not recalibrated |
| γ | 1/3 | `hydro2chym.yaml` | hydraulic geometry (Leopold and Maddock, 1953); confirmed by the calibration (0.32) |
| <i>D<sub>min</sub></i> | 100 km² | `hydro2chym.yaml` | upper limit of the hillslope cells (about 5 cells) |
| <i>n<sub>c</sub></i> (`channel_n`) | 0.010 | `hydro2chym.yaml` | calibrated with the GRDC travel times (best 0.0093) |
| <i>M</i> (`manning`) | 0.015–0.200 | `hydro2chym.yaml` | Chow (1959), Table 5-6 |
| <i>f</i> (`hillslope_factor`) | 1.6 | `hydro2chym.yaml` | mean hillslope velocity of the previous table |
| `min_drop`, `max_length` | 20 m, 400 km | `hydro2chym.yaml` | DEM errors of some metres; best travel times |
| `max_velocity` | 5 m/s | `hydro2chym.yaml` | natural rivers rarely exceed a few m/s; 7% of the cells at the limit |
| `hillslope_k` | 1.5 days | namelist | calibrated with the GRDC daily discharge |
| `step` | 300 | namelist | stability: <i>v</i> Δ<i>t</i> &lt; Δ<i>x</i> everywhere |
| `mouthsep` | 25 km | namelist | outlets resolved by the ocean model coupler |
| `efficiency` | 1.0 | namelist | no loss in the transfer |
| `irmonfac`, `irloss` | see namelist | namelist | off by default |
| `resfill` | 0.5 | namelist | initial filling of the empty reservoirs |
| `convfac` | 1.0 | namelist | runoff in mm/s (kg m⁻² s⁻¹); 1000/3600 for ERA5 in m/h |

### Datasets

| Dataset | Use | Reference |
|---|---|---|
| HydroSHEDS v1, 15" flow directions, accumulation, mask, void-filled DEM | river network, drained area, slope | Lehner et al. (2008), https://www.hydrosheds.org |
| GLCC v2, Global Ecosystems legend, 30" | land use, hillslope roughness | Loveland et al. (2000), [doi:10.5066/F7GB230D](https://doi.org/10.5066/F7GB230D) |
| GRDC daily discharge | calibration of <i>n<sub>c</sub></i> and <i>k</i>, evaluation | Global Runoff Data Centre, https://portal.grdc.bafg.de |
| Global Dam Watch v1.0 | dams and reservoirs | Lehner et al. (2024) |
| ERA5 daily runoff | test and calibration runs | Hersbach et al. (2020) |
| Med-CORDEX phase 3 protocol | Nile discharge climatology | Somot et al. (2023) |
| RivDIS v1.1 | monthly discharge at the mouths, for checks | Vörösmarty et al. (1998) |

## Calibration and evaluation

The velocity and the hillslope store decide **when** the runoff reaches the
sea, not how much: the volume is set by the runoff data. Both are calibrated
for the Mediterranean and Black Sea with the GRDC daily discharge, by two
programs in the [calibration](calibration/README.md) directory, where the
method and the choices are described.

### Channel roughness

`calibration/calibrate_velocity.py` measures the
travel time of the flood waves between pairs of gauging stations along the
same river (the lag of the largest correlation of the daily discharge) and
compares it with Σ Δ<i>x</i> / <i>v</i> along the model network. It needs no
model run and no runoff data. With 235 pairs on 14 rivers the travel time
error is 0.43 days (0.45 on the rivers left out of the fit), against 2.2
days with the previous velocity formula and slope. On the Danube, from
Achleiten to the delta, the model travel time went from 49 days to 16, as
observed; the sum over all the Danube pairs is 357 days against 359.

### Residence time of the hillslope store

`calibration/calibrate_hillslope.py` uses a run without
the store: the routing is linear, so a store on every cell is the same as one
store applied to the discharge of the run, and any <i>k</i> is tested without new
runs. With 182 stations and the ERA5 runoff of 1991:

| <i>k</i> (days) | daily correlation | lag of the model (days) | monthly KGE |
|---|---|---|---|
| 0 | 0.59 | -1.08 | 0.48 |
| 1.0 | 0.67 | -0.44 | 0.48 |
| 1.5 | 0.68 | -0.24 | 0.47 |
| 2.0 | 0.67 | -0.07 | 0.47 |
| 3.0 | 0.65 | +0.19 | 0.47 |

(medians over the stations; KGE: Kling-Gupta efficiency, Gupta et al., 2009).
The small catchments prefer a shorter, the medium ones a longer residence
time.

### Confirmation run

A 1990-1991 run with the ERA5 runoff, compared with
the GRDC stations above 1000 km² in 1991 (medians):

| Configuration | daily r (catchments > 50 000 km²) | lag (days) | monthly KGE | mean model/obs |
|---|---|---|---|---|
| previous static file | 0.58 (0.60) | -1 (+3) | 0.48 | 0.91 |
| new static file, no hillslope store | 0.46 (0.74) | -2 (-2) | 0.50 | 0.93 |
| new static file, hillslope store 1.5 days | 0.70 (0.82) | 0 (0) | 0.50 | 0.93 |

The discharge into the seas is 289 km³/yr for the Mediterranean and 428
km³/yr for the Black Sea (286 and 438 with the 36 dams of
`run/reservoirs_all_1km3.txt`), with the Black Sea peak in June instead of
July (Ludwig et al., 2009: 357 and 400 km³/yr). The figures and
tables are in the [plot](plot/README.md) directory.

![Seasonal cycle of the discharge at the main GRDC stations, model and observations](plot/Med-CHyM_climatology.png)

### Remaining errors

The Rhône is too slow, because of the chain of
run-of-river hydropower plants not in the GDW database. Daily correlations
are limited by the runoff data: the ERA5 runoff of a catchment and the
observed discharge have a daily correlation of about 0.5. The mean discharge
of the 1991 run is 0.93 of the observed one (median over the stations).

## Steps to run

The `grid/hydro2chym.py` program pre-computes the river network and the flow velocity for every point of the domain, and the `chymroff` model is taking care of the time integration with configurable timestep, and can be run in parallel. The `chymroff` program needs as input the static file created by the first one, together with the runoff dataset interpolated on the same grid.

The sequence of action to obtain a successful simulation are the following.

### Download the source code from GitHub

```bash
git clone https://github.com/graziano-giuliani/CHyM-roff.git
```

or fork the repository if you plan to modify the code, or download a *zip* snapshot of the code.

### Configure and compile the model

To compile the code, the user needs NetCDF and MPI libraries. The configure script should be able to locate the required bit. The procedure to create the executable is:

```bash
autoreconf -f -i
./configure
make install
```

The compiler is recognized from its own version message, so MPI wrappers and versioned names (`FC=gfortran-13`, `FC=ftn`) also get the right flags. Flags given with `FCFLAGS=...` are added to them. To look for a problem, use `./configure --enable-debug` followed by `make clean` and `make`: no optimization, run time checks (array bounds, pointers, memory, floating point exceptions) and the source line in the error messages. The model is much slower.

Two parts of the model are active by default, and can be excluded:

| Option | Effect |
|---|---|
| `--disable-nile` | The Nile discharge is not prescribed: for a domain without the Nile delta |
| `--disable-runoff` | The variable `runoff`, the discharge to the sea per unit area, is not written in the output |

After a change of the options use `make clean` before `make`.

The `chymroff` binary file will be created in the `bin` directory. The `run` directory contains example namelist files.

### Create the static file

Refer to the [Readme](grid/Readme.md) file in the `grid` directory for the input data needed and for the procedure to follow. Given the global coverage of the input data, the model can run on almost any region of the world. After editing the `hydro2chym.yaml` file for the domain:

```bash
cd grid
python3 hydro2chym.py hydro2chym.yaml
```

It is recommended the user checks the messages of the program and the variables inside the file, to verify the consistency of the river drainage network. Link or copy the file in the `run` directory with the name used in the namelist (`tdnstk`).

### Create the runoff dataset

The user is responsible to prepare the runoff data for the CHyM-roff. The model expects:

* Yearly files, with the name `PREFIX_YYYY.nc`, where the prefix is `tdninp` in the namelist
* The same grid of the static file, from south to north
* A variable `mrro` or `ro`. Multiplied by the `convfac` factor in the namelist it must be in mm/s, i.e. kg m⁻² s⁻¹
* All the time steps of the year, with a frequency of `dstep` hours

For the ERA5 reanalysis, the script `era5_runoff.py` in the `run` directory downloads the data for the region from the [Copernicus CDS](https://cds.climate.copernicus.eu) and creates the files. For the years 1990 and 1991:

```bash
cd run
python3 era5_runoff.py chym_stk.nc 1990 1991 input
```

The download is only for the files which are not already in `input/era5`. The user can put there the daily mean runoff of the CDS dataset `derived-era5-single-levels-daily-statistics`, also global, one file `runoff_YYYY.nc` for each year, and the ERA5 land-sea mask as `lsm.nc`. Another directory can be given with `--era5 DIR`, and with `--no-download` the script never connects to the CDS:

```bash
python3 era5_runoff.py chym_stk.nc 1990 1991 input --era5 /data/era5 --no-download
```

Without download and without the land-sea mask, the script finds the sea points from the runoff. The total runoff is then about 1% lower on the Mediterranean region.

For other datasets, the program [cdo](https://code.mpimet.mpg.de/projects/cdo) can be used for the interpolation.

### Calibrate the river velocity

The velocity parameters of `grid/hydro2chym.yaml` are calibrated for the Mediterranean and Black Sea rivers. For a new domain, the user should check them with the daily discharge of the gauging stations of the [Global Runoff Data Centre](https://grdc.bafg.de), downloaded from the [GRDC Data Portal](https://portal.grdc.bafg.de):

```bash
cd calibration
python3 calibrate_velocity.py ../grid/chym_stk.nc ../grid/hydro2chym.yaml ../run/GRDC
```

The program gives the value of the channel roughness <i>n<sub>c</sub></i> (`channel_n`) which reproduces the observed travel time of the flood waves between the stations, without any model run. The procedure and the choices to make (stations, rivers to leave out, slope) are described in the [calibration Readme](calibration/README.md). The GRDC data must not be redistributed, and their use must be acknowledged as: *The Global Runoff Data Centre, 56068 Koblenz, Germany*.

### Calibrate the hillslope store

The residence time of the hillslope store, `hillslope_k` in the namelist, is
calibrated with a run with `hillslope_k = 0`, without dams and irrigation,
and the same GRDC data:

```bash
cd calibration
python3 calibrate_hillslope.py ../run/chym_stk.nc "../run/output/med_??????????.nc" ../run/GRDC --first-year 1991
```

The program tests a list of residence times on the discharge of the run, and
suggests the one with the largest median daily correlation with the
observations (see the [calibration Readme](calibration/README.md)).

### Create the reservoirs table (optional)

The model can simulate the effect of the large dams, with the release rule of [Hanasaki et al. (2006)](https://doi.org/10.1016/j.jhydrol.2005.11.011). The dams are listed in a text file, the `tdnres` entry in the namelist. Without it, or with a blank name, the rivers are all natural.

The data of the dams are from the [Global Dam Watch](https://www.globaldamwatch.org) (GDW) database, version 1.0:

1. Open the [Database page](https://www.globaldamwatch.org/database) of the GDW site and follow the download link, or go directly to the [figshare repository](https://doi.org/10.6084/m9.figshare.25988293).
2. Download the shapefile version and uncompress it in the `run/GDW` directory. Only the text file `GDW_barriers_v1_0.txt`, distributed with the shapefiles, is needed.

The table is then created with the script `gdw_to_reservoirs.py`, which needs the `numpy`, `pandas` and `netCDF4` python packages:

```bash
cd run
python3 gdw_to_reservoirs.py GDW/GDW_v1_0_shp/GDW_barriers_v1_0.txt chym_stk.nc reservoirs.txt
```

By default all the dams with a capacity of at least 1 km³ are selected, if the river flows into the sea of the static file. Two options are available:

* `--min-cap 500` changes the minimum capacity, in millions of cubic meters
* `--only "Kiev,Kanev,Tsimliansk"` selects the dams by name, the `DAM_NAME` of GDW

**The table depends on the river network: it must be created again each time the static file is changed.** The model places each dam on the river cell which has the upstream area written in the table, not at its coordinates.

The user must check the table. The lines starting with `#` are ignored by the model, and the script comments out the dams which need a decision:

* *CHECK CELL*: no cell within 25 km has an upstream area similar to the GDW one
* *NO YEAR IN GDW*: the construction year is not known. Write it in the `year0` column and remove the `#` to use the dam
* *basin, left out*: dams in the basins listed in `EXCLUDE` at the beginning of the script, the Danube by default

The columns of the table are:

| Column | Content | Source |
|---|---|---|
| name | Name and GDW identifier | GDW |
| lon, lat | Position on the river | GDW |
| upa_km2 | Upstream area of the model cell | static file |
| cap_km3, surf_km2 | Capacity and surface of the reservoir | GDW |
| evap_mm_yr | Net evaporation from the surface | default |
| use_m3s | Water withdrawal | default, 0 |
| year0 | First year of operation. The cell is a natural river before | GDW |
| opmon | First month of the operational year | default |
| qmean_m3s | Mean inflow | GDW |

The default values are rough estimates for the Mediterranean and Black Sea rivers: for other regions edit them, and the `EXCLUDE` list, at the beginning of the script.

The GDW database is distributed under the [CC BY 4.0](http://creativecommons.org/licenses/by/4.0/) license. If it is used, please cite:

> Lehner, B., Beames, P., Mulligan, M., Zarfl, C., De Felice, L., van Soesbergen, A., Thieme, M., Garcia de Leaniz, C., Anand, M., Belletti, B., Brauman, K.A., Januchowski-Hartley, S.R., Lyon, K., Mandle, L., Mazany-Wright, N., Messager, M.L., Pavelsky, T., Pekel, J.-F., Wang, J., Wen, Q., Wishart, M., Xing, T., Yang, X., Higgins, J. (2024): The Global Dam Watch database of river barrier and reservoir information for large-scale applications. *Scientific Data*, 11, 1069. [doi:10.1038/s41597-024-03752-9](https://doi.org/10.1038/s41597-024-03752-9)

### Running the `chymroff` program

The user needs to edit the namelist input file. The examples are in the `run` directory, `chymroff_era5.namelist` for the ERA5 runoff and `chymroff.namelist` for the output of a CORDEX model. The input file names and the data frequency are configurable there, together with the name of the static file.

The user can restart the run from a previous checkpoint file (`rst`) by changing the `isread` entry of the namelist to 1.
The restart file production and frequency is also configurable, and the output file basic naming prefixed part. The user is responsible to create the output file path if it does not already exist.

The user must finally define the time integration window and calendar. Once the input is ready and the model is configured, the user can run the model in parallel in the `run` directory:

```bash
mpirun ../bin/chymroff chymroff.namelist
```

Similar consideration as above for the name of the namelist file. The output files will be created in the requested output path with the requested naming convention. A simple dataset which can be used to verify results is the RivDIS v1.1 available [here](https://doi.org/10.3334/ORNLDAAC/199). Example plotting script is in the run directory as `plot.py`.

### Output files

The output is written in monthly netCDF files, `PREFIX_YYYYMMDDHH.nc`, where the first file takes the start date and the next ones the first day of each month. The files follow the CF conventions, with CORDEX-like metadata:

| Variable | Units | Content |
|---|---|---|
| `dis` | m3 s-1 | discharge leaving each cell, mean over the input time step (`cell_methods = "time: mean"`); missing outside the river network |
| `dis_sea` | m3 s-1 | mean discharge into the sea, on the outlet cells (mouths closer than `mouthsep` km are aggregated) |
| `runoff` | m s-1 | `dis_sea` per unit area of the receiving cell (not present with `./configure --disable-runoff`) |
| `outlet` | m3 s-1 | weight of each outlet (mean discharge of the aggregated mouths) |
| `areacella` | m2 | cell area |
| `upstream_area` | km2 | area drained at the cell outlet, the cell included |

The time of a record is the middle of its input step, with the bounds in `time_bnds`: a daily mean is stamped at 12:00, as in the CORDEX daily files and comparable with the GRDC daily means. A regular latitude-longitude grid has 1-D `lat` and `lon` with their bounds; any other grid 2-D ones. The fill value is 1e20.

The global attributes record the model, the frequency, the creation date, the static file, the reservoir table and the runoff conversion factor. The optional namelist `&metadata` adds the CORDEX ones: `institution`, `institute_id`, `contact`, `project_id`, `domain` (written as `CORDEX_domain`), `driving_model_id`, `driving_experiment_name`, `experiment_id`, `references`, `comment`. Examples are in the namelists in the `run` directory.

The restart files (`_rst.nc`) keep the instantaneous state of the model at their date: the river (`h2o`, `dis`) and hillslope (`hsl`) stores and, with dams, the state of the release rule of each dam (`res_imean`, `res_iprev`, `res_kfac`, `res_release`, with the cell `res_i`, `res_j`). A restarted run gives the same results as a continuous one. The dams are matched by their cell: a dam not found in the restart file (older files, or a changed table) starts from the values of the table.

The script `run/grdc_plot.py` compares the output with the daily or monthly discharge of the GRDC stations (see above): seasonal cycle, monthly series, statistics and the total discharge into the seas. The settings are at its beginning: the output files, the first year to use (to skip the spin-up), the stations to plot.

## References

* Arora, V. K., Boer, G. J. (1999): A variable velocity flow routing algorithm for GCMs. *Journal of Geophysical Research*, 104(D24), 30965-30979. [doi:10.1029/1999JD900905](https://doi.org/10.1029/1999JD900905)
* Chow, V. T. (1959): *Open-channel hydraulics*. McGraw-Hill, New York, 680 pp.
* Coppola, E., Tomassetti, B., Mariotti, L., Verdecchia, M., Visconti, G. (2007): Cellular automata algorithms for drainage network extraction and rainfall data assimilation. *Hydrological Sciences Journal*, 52(3), 579-592. [doi:10.1623/hysj.52.3.579](https://doi.org/10.1623/hysj.52.3.579)
* Coppola, E., Verdecchia, M., Giorgi, F., Colaiuda, V., Tomassetti, B., Lombardi, A. (2014): Changing hydrological conditions in the Po basin under global warming. *Science of the Total Environment*, 493, 1183-1196. [doi:10.1016/j.scitotenv.2014.03.003](https://doi.org/10.1016/j.scitotenv.2014.03.003)
* Eilander, D., van Verseveld, W., Yamazaki, D., Weerts, A., Winsemius, H. C., Ward, P. J. (2021): A hydrography upscaling method for scale-invariant parametrization of distributed hydrological models. *Hydrology and Earth System Sciences*, 25, 5287-5313. [doi:10.5194/hess-25-5287-2021](https://doi.org/10.5194/hess-25-5287-2021)
* GRDC: The Global Runoff Data Centre, 56068 Koblenz, Germany. Data Portal: https://portal.grdc.bafg.de
* Gupta, H. V., Kling, H., Yilmaz, K. K., Martinez, G. F. (2009): Decomposition of the mean squared error and NSE performance criteria: implications for improving hydrological modelling. *Journal of Hydrology*, 377, 80-91. [doi:10.1016/j.jhydrol.2009.08.003](https://doi.org/10.1016/j.jhydrol.2009.08.003)
* Hanasaki, N., Kanae, S., Oki, T. (2006): A reservoir operation scheme for global river routing models. *Journal of Hydrology*, 327, 22-41. [doi:10.1016/j.jhydrol.2005.11.011](https://doi.org/10.1016/j.jhydrol.2005.11.011)
* Hersbach, H., et al. (2020): The ERA5 global reanalysis. *Quarterly Journal of the Royal Meteorological Society*, 146, 1999-2049. [doi:10.1002/qj.3803](https://doi.org/10.1002/qj.3803)
* Lehner, B., Verdin, K., Jarvis, A. (2008): New global hydrography derived from spaceborne elevation data. *Eos, Transactions, AGU*, 89(10), 93-94. [doi:10.1029/2008EO100001](https://doi.org/10.1029/2008EO100001)
* Lehner, B., et al. (2024): The Global Dam Watch database of river barrier and reservoir information for large-scale applications. *Scientific Data*, 11, 1069. [doi:10.1038/s41597-024-03752-9](https://doi.org/10.1038/s41597-024-03752-9)
* Leopold, L. B., Maddock, T. (1953): The hydraulic geometry of stream channels and some physiographic implications. *U.S. Geological Survey Professional Paper* 252. [doi:10.3133/pp252](https://doi.org/10.3133/pp252)
* Loveland, T. R., Reed, B. C., Brown, J. F., Ohlen, D. O., Zhu, Z., Yang, L., Merchant, J. W. (2000): Development of a global land cover characteristics database and IGBP DISCover from 1 km AVHRR data. *International Journal of Remote Sensing*, 21, 1303-1330. [doi:10.1080/014311600210191](https://doi.org/10.1080/014311600210191)
* Ludwig, W., Dumont, E., Meybeck, M., Heussner, S. (2009): River discharges of water and nutrients to the Mediterranean and Black Sea: major drivers for ecosystem changes during past and future decades? *Progress in Oceanography*, 80, 199-217. [doi:10.1016/j.pocean.2009.02.001](https://doi.org/10.1016/j.pocean.2009.02.001)
* Manning, R. (1891): On the flow of water in open channels and pipes. *Transactions of the Institution of Civil Engineers of Ireland*, 20, 161-207.
* Nash, J. E. (1957): The form of the instantaneous unit hydrograph. *IAHS Publication* 45, 114-121.
* Nixon, S. W. (2003): Replacing the Nile: are anthropogenic nutrients providing the fertility once brought to the Mediterranean by a great river? *Ambio*, 32, 30-39.
* Oki, T., Sud, Y. C. (1998): Design of Total Runoff Integrating Pathways (TRIP), a global river channel network. *Earth Interactions*, 2, 1-37.
* Somot, S., Coppola, E., Solmon, F., Jordà, G., Sannino, G., Ahrens, B., Sevault, F., Reale, M. (2023): Med-CORDEX phase 3: Common protocol for the Baseline runs for the CORDEX-CMIP6 framework (v20230803ter). Zenodo. [doi:10.5281/zenodo.8210985](https://doi.org/10.5281/zenodo.8210985)
* Tomassetti, B., Coppola, E., Verdecchia, M., Visconti, G. (2005): Coupling a distributed grid based hydrological model and MM5 meteorological model for flooding alert mapping. *Advances in Geosciences*, 2, 59-63. [doi:10.5194/adgeo-2-59-2005](https://doi.org/10.5194/adgeo-2-59-2005)
* Vörösmarty, C. J., Fekete, B. M., Tucker, B. A. (1998): Global River Discharge, 1807-1991, V. 1.1 (RivDIS). ORNL DAAC. [doi:10.3334/ORNLDAAC/199](https://doi.org/10.3334/ORNLDAAC/199)

# Questions?

Please drop me an email if you need help: [ggiulian\@ictp.it](mailto:ggiulian\@ictp.it)

