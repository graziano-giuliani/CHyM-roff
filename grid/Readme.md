# CHyM static data from HydroSHEDS

The python program **hydro2chym.py** creates the static file needed by CHyM
(grid, mask, river network, drainage area, slope, land use, flow velocity)
for a regional domain. It replaces the Fortran *preproc* program and all the
scripts previously used to prepare its input.

The river network is **not** computed from a smoothed coarse DEM: the 15
arc-second flow directions of HydroSHEDS are coarsened on the model grid.
All the settings are in the experiment file **../experiments/med.yaml**.

## Quick start

```bash
python3 hydro2chym.py ../experiments/med.yaml
```

With the settings provided, this creates the file for the Mediterranean and
Black Sea at 0.05 degrees in less than one minute, using 6 GB of memory.

## Software

Python 3 with `numpy`, `scipy`, `numba`, `netCDF4`, `rasterio` and `pyyaml`:

```bash
pip install numpy scipy numba netCDF4 rasterio pyyaml
```

## Input data

| File | Content | Used for |
|---|---|---|
| `hyd_glo_dir_15s.tif` | Flow directions, 15s, global | River network |
| `hyd_glo_acc_15s.tif` | Flow accumulation, 15s, global | Find the basins cut by the grid edges |
| `hyd_glo_msk_15s.tif` | Mask, 15s, global | Tell sea outlets from inland sinks |
| `hyd_glo_dem_15s.tif` | Void-filled DEM, 15s, global | Elevation and river slope |
| `gbogegeo20.tif` | GLCC Global Ecosystems land use, 30s, global | Roughness |

* The HydroSHEDS version 1 *core products* are available from the
  [HydroSHEDS site](https://www.hydrosheds.org/products/hydrosheds).
  Their license requires the citation given below.
* The GLCC data are available from the USGS
  [here](https://doi.org/10.5066/F7GB230D). The classification required is
  the Global Ecosystems one, in geographic projection.

HydroBASINS, HydroRIVERS and the conditioned DEM are not needed. The
conditioned DEM must not be used for the slope: on the large rivers its bed is
carved in steps, flat for hundreds of kilometres (the Danube is at -9 m from
Orsova for 250 km, at -18 m for the last 300 km).

## How to set up your own domain

Copy `../experiments/template.yaml` (or `med.yaml`) to a new file, edit it following
these steps, and give it as argument to the program. File names in it are relative to its directory.

### 1. Files

Set the `output` name and the paths of the input files.

### 2. Grid

The grid is a regular latitude-longitude one. Each cell is an exact number of
15s pixels, so that no interpolation of the river network is needed:

| `pixels_per_cell` | Resolution |
|---|---|
| 12 | 0.05 degrees |
| 15 | 0.0625 degrees |
| 24 | 0.1 degrees |

`west`, `east`, `south` and `north` are the **edges** of the grid, not the
cell centers, and must be multiples of the resolution.

The grid must contain the **whole catchments** of the rivers, not only the
coast. If a basin is cut, the program reports it:

```text
TRUNCATED basin, mouth 31.44N 30.39E: 259610 of 13971510 pixels are in the grid
```

Enlarge the grid until no important river is listed. If this is not possible,
the discharge of that river must be prescribed in CHyM: this is what is done
for the Nile above.

The memory needed is about 60 bytes for each 15s pixel of the domain, whatever
the resolution chosen: 6 GB for the Mediterranean, and some 22 GB for the Indian
Ocean example of `../experiments/template.yaml`. The domain cannot cross the 180 degrees
meridian.

### 3. Seas

Under `seas` give the longitude and latitude of one point in each sea which
receives the rivers. A sea is all the water connected to that point. Only the
basins flowing there are kept: all the others, and the closed basins, are
masked out. Seas connected only by narrow straits need a point each, as the
straits may be closed at 15s: this is why Marmara, Black Sea and Azov are
listed.

### 4. Barriers

Under `barriers` give boxes (west, east, south, north) where the water must be
cut, to separate a sea from the rest of the ocean. For the Mediterranean it is
Gibraltar.

If the ocean model covers only a **part of an ocean**, use barriers along its
open boundaries. The river grid is in general larger than the ocean domain, to
contain the catchments, and without barriers there would be rivers flowing
into a sea which the ocean model does not have. A complete example for the
Indian Ocean is `../experiments/template.yaml`.

### 5. River slope and flow velocity

The slope <i>S</i> of a cell is measured along its river on the void-filled DEM,
over a reach extended downstream and upstream (on the main stem) until the
drop is `min_drop` (20 m) or the length is `max_length` (400 km), in the
`slope` section. The errors of the DEM are some metres, and on the large
rivers the drop is a few centimetres per kilometre: a reach of one cell would
give a flat or uphill river and a velocity far too low. On the steep streams
the reach is one cell long.


The velocity of the water leaving a cell with slope <i>S</i> and drained area <i>D</i>
(in square kilometers, the cell included) is:

```math
v = \frac{\sqrt{S} R^{\frac{2}{3}}}{n} \qquad R = \alpha + \beta \max(D,D_{min})^{\gamma}
```

where the roughness <i>n</i> is <i>f</i> <i>M</i> on the hillslopes, with <i>M</i> the Manning
coefficient of the land use and <i>f</i> a factor, and the channel roughness <i>n<sub>c</sub></i>
in the rivers, the same everywhere; 1/<i>n</i> goes linearly from one to the other:

```math
\frac{1}{n} = \frac{1-x}{f M} + \frac{x}{n_c} \qquad x = \min(D/D_{min}, 1)
```

The parameters are `alpha`, `beta`, `gamma`, `channel_n` (<i>n<sub>c</sub></i>),
`hillslope_factor` (<i>f</i>) and `min_area` (<i>D<sub>min</sub></i>) under `velocity`, and the
table of <i>M</i> is under `manning`. The velocity is limited to `max_velocity`.
An old configuration with `delta` in place of `channel_n` is still accepted:
it gives <i>n<sub>c</sub></i> = <i>M</i>/δ, which depends on the land use of the river cell.

These are calibration parameters. The river velocity is inversely
proportional to `channel_n`: a smaller value gives earlier and sharper
floods, with almost no effect on the mean discharge. The value of the file,
<i>n<sub>c</sub></i> = 0.010, is calibrated with the travel time of the flood waves between
the GRDC gauging stations of the domain: the procedure, to repeat for a new
domain, is in the [calibration](../calibration/README.md) directory. It is
not a true Manning coefficient, as it also accounts for the flood wave being
faster than the water and for the hydraulic radius of the formula.

The table of <i>M</i> groups the land use classes in families with the floodplain
values of Chow (1959, Table 5-6): short grass 0.030, field crops 0.040, brush
0.050-0.070, timber 0.100-0.120, dense forest 0.150; urban areas are smooth
paved surfaces (0.015). `hillslope_factor` = 1.6 keeps the mean velocity of
the hillslopes of the previous table. It has little effect on the timing of
the floods, as the channel term dominates 1/<i>n</i> above a few tens of square
kilometres: the delay of the catchments is given by the hillslope store of
the model (`hillslope_k` in the namelist), see the
[calibration](../calibration/README.md) directory.

### 6. Run and check

```bash
python3 hydro2chym.py mydomain.yaml
```

Look at the messages of the program:

* `TRUNCATED basin`: see step 2.
* `EXCLUDED` land cells: small areas for which no way to the sea is found.
* `rivers > ... area error`: difference between the drained area in the model
  and in HydroSHEDS. For the Mediterranean the median is 1% above 1000
  square kilometers.
* `land area`: it must be close to the HydroSHEDS one.

Then look at the output file. `dra` shows the river network (use a logarithmic
scale), `msk` the basins selected. Check the position of the mouths and the
drained area of the main rivers.

## Output file

| Variable | Content |
|---|---|
| `lon`, `lat`, `corner_lon`, `corner_lat`, `aer` | Cell center, corners, area (km2) |
| `msk` | 0 excluded, 1 sea receiving the rivers, 2 land |
| `fdm` | Flow direction, 1-8: NW N NE E SE S SW W; 0 none, -1 grid frame |
| `dra` | Upstream area (km2), **without** the cell itself |
| `dem` | Median elevation (m) |
| `acc` | Slope along the river |
| `lus` | Land use. 15 (water) marks all the cells which are not land in CHyM |
| `alf` | Flow velocity (m/s) |
| `run` | Travel time to the mouth (hours) |
| `manning` | Manning coefficients |
| `hs_upa`, `outlet_lat`, `outlet_lon` | HydroSHEDS upstream area and position of the cell outlet. Not used by CHyM, for checks only |

## Use in CHyM

* For the coupled model, set the file name as `dnstt` in `chym.namelist`.
* The prescribed discharges (`NILE`, `BLACKSEA`, `AZOV`) are selected in the
  Makefile of CHyM_cpl. Remove `-DNILE` if the Nile is not in your domain.
* The reservoirs table contains the position and drained area of the dams on
  the model grid. It must be created again with `gdw_to_reservoirs.py` each
  time the grid is changed, see the
  [main README](../README.md).
* The river grid and the ocean grid are independent, so the coastlines are
  different: the discharge must be assigned to the ocean model points.

## How it works

1. The seas are identified, and all the pixels draining there are selected.
2. A cell is sea if more than half of it is sea, otherwise it is land if the
   selected basins are the largest part of what remains.
3. Each land cell has an outlet pixel, which is the one with the largest
   upstream area among the streams which really cross the cell.
4. From the outlet pixel the flow is followed downstream to the outlet of
   another cell. If it is a neighbour, this gives the flow direction.
5. Otherwise a short path is searched, starting from the largest rivers, which
   can take the cells of smaller streams.
6. The slope is computed along the river on the void-filled DEM, over a reach
   of at least one cell, extended until the drop is above the errors of the
   DEM.

## References

* Lehner, B., Verdin, K., Jarvis, A. (2008): New global hydrography derived
  from spaceborne elevation data. *Eos, Transactions, AGU*, 89(10), 93-94.
  [doi:10.1029/2008EO100001](https://doi.org/10.1029/2008EO100001).
  Data available at https://www.hydrosheds.org
* HydroSHEDS Technical Documentation, version 1.4, distributed with the data.
* Global Land Cover Characterization (GLCC), USGS EROS.
  [doi:10.5066/F7GB230D](https://doi.org/10.5066/F7GB230D)
* Chow, V. T. (1959): *Open-channel hydraulics*. McGraw-Hill, New York,
  680 pp.
* Coppola, E., Tomassetti, B., Mariotti, L., Verdecchia, M., Visconti, G.
  (2007): Cellular automata algorithms for drainage network extraction and
  rainfall data assimilation. *Hydrological Sciences Journal*, 52(3), 579-592.
  [doi:10.1623/hysj.52.3.579](https://doi.org/10.1623/hysj.52.3.579)
* Eilander, D. et al. (2021): A hydrography upscaling method for
  scale-invariant parametrization of distributed hydrological models.
  *Hydrology and Earth System Sciences*, 25, 5287-5313.
  [doi:10.5194/hess-25-5287-2021](https://doi.org/10.5194/hess-25-5287-2021).
  The method used here is similar in principle, but it is not the same.
