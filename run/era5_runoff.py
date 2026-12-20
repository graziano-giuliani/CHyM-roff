#!/usr/bin/env python3
"""
Daily ERA5 runoff on the CHyM grid, ready for chymroff.

The daily mean of the ERA5 total runoff (0.25 degrees) is downloaded from the
Copernicus Climate Data Store, only for the region of the CHyM grid. It needs
the cdsapi python package and the user key in ~/.cdsapirc, see
https://cds.climate.copernicus.eu/how-to-api

ERA5 has no runoff at sea points. They are filled with the nearest land point
before the interpolation, otherwise the coastal CHyM cells would be partly
dry. The interpolation is the area weighted (conservative) one.

Output: OUTDIR/runoff_YYYY.nc, variable mrro in kg m-2 s-1 (mm/s): use
convfac = 1.0, dstep = 24 and calendar = 'gregorian' in the namelist.
The files downloaded are kept in OUTDIR/era5 and are not downloaded again.

Usage: era5_runoff.py chym_stk.nc FIRST_YEAR LAST_YEAR [OUTDIR]
"""

import os
import sys
import zipfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from netCDF4 import Dataset, num2date
from scipy import ndimage, sparse

RES = 0.25              # ERA5 resolution, degrees


def retrieve(name, dataset, request):
    """Download a file, if not already there."""
    if os.path.exists(name):
        return name
    import cdsapi
    part = name + ".part"
    cdsapi.Client(quiet=True).retrieve(dataset, request, part)
    if zipfile.is_zipfile(part):        # sometimes the netCDF is in a zip
        with zipfile.ZipFile(part) as z:
            data = z.read(z.namelist()[0])
        with open(part, "wb") as f:
            f.write(data)
    os.replace(part, name)
    print("downloaded", name, flush=True)
    return name


def field(nc, name):
    """Variable with its coordinates, from south to north."""
    lat, lon = nc["latitude"][:].data, nc["longitude"][:].data
    data = nc[name][:].filled(0.0)
    return lat[::-1], lon, data[..., ::-1, :]


def weights(center, res, era):
    """Fraction of each CHyM cell covered by each ERA5 one, in a direction."""
    lo, hi = center[:, None] - res / 2, center[:, None] + res / 2
    over = np.minimum(hi, era + RES / 2) - np.maximum(lo, era - RES / 2)
    w = np.maximum(over, 0.0) / res
    if abs(w.sum(axis=1) - 1).max() > 1e-3:
        sys.exit("the ERA5 data do not cover the CHyM grid")
    return sparse.csr_matrix(w)


def main():
    if len(sys.argv) < 4:
        sys.exit(__doc__)
    static, year1, year2 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    outdir = sys.argv[4] if len(sys.argv) > 4 else "input"
    with Dataset(static) as nc:
        lon, lat = nc["lon"][:].data, nc["lat"][:].data
    if np.ptp(lon, axis=0).max() > 1e-4 or np.ptp(lat, axis=1).max() > 1e-4:
        sys.exit("the CHyM grid must be a regular latitude-longitude one")
    lon, lat = lon[0].astype(float), lat[:, 0].astype(float)
    res = (lon[-1] - lon[0]) / (lon.size - 1)

    # North, west, south, east: multiples of 0.25 with one point more
    down = lambda v: float(np.floor((v - res) / RES) * RES - RES)
    up = lambda v: float(np.ceil((v + res) / RES) * RES + RES)
    area = [min(up(lat[-1]), 90.0), down(lon[0]),
            max(down(lat[0]), -90.0), up(lon[-1])]
    tag = "_".join(f"{v:g}" for v in area)
    era = os.path.join(outdir, "era5")
    os.makedirs(era, exist_ok=True)

    jobs = [(os.path.join(era, f"lsm_{tag}.nc"),
             "reanalysis-era5-single-levels",
             dict(product_type=["reanalysis"], variable=["land_sea_mask"],
                  year=["1990"], month=["01"], day=["01"], time=["00:00"],
                  data_format="netcdf", download_format="unarchived",
                  area=area))]
    for y in range(year1, year2 + 1):
        jobs.append((os.path.join(era, f"ro_{y}_{tag}.nc"),
                     "derived-era5-single-levels-daily-statistics",
                     dict(product_type="reanalysis", variable=["runoff"],
                          year=str(y),
                          month=[f"{m:02d}" for m in range(1, 13)],
                          day=[f"{d:02d}" for d in range(1, 32)],
                          daily_statistic="daily_mean",
                          time_zone="utc+00:00", frequency="1_hourly",
                          area=area)))
    with ThreadPoolExecutor(4) as pool:
        files = list(pool.map(lambda j: retrieve(*j), jobs))

    with Dataset(files[0]) as nc:
        elat, elon, lsm = field(nc, "lsm")
    near = ndimage.distance_transform_edt(
        lsm.reshape(elat.size, elon.size) <= 0.5, return_distances=False,
        return_indices=True)
    wy, wx = weights(lat, res, elat), weights(lon, res, elon)

    for year, name in zip(range(year1, year2 + 1), files[1:]):
        with Dataset(name) as nc:
            la, lo, ro = field(nc, "ro")
            t = nc["valid_time"]
            days = [d.timetuple().tm_yday for d in
                    num2date(t[:], t.units, t.calendar)]
        ndays = 366 if year % 4 == 0 and (year % 100 or not year % 400) else 365
        if days != list(range(1, ndays + 1)):
            sys.exit(f"{name}: the days of the year are not complete")
        if not (np.array_equal(la, elat) and np.array_equal(lo, elon)):
            sys.exit(f"{name}: not on the grid of the land-sea mask")
        ro = np.maximum(ro, 0.0)[:, near[0], near[1]]
        out = os.path.join(outdir, f"runoff_{year}.nc")
        with Dataset(out, "w") as nc:
            nc.createDimension("time", None)
            nc.createDimension("lat", lat.size)
            nc.createDimension("lon", lon.size)
            for n, data, units in (("lat", lat, "degrees_north"),
                                   ("lon", lon, "degrees_east")):
                v = nc.createVariable(n, "f8", (n,))
                v.units = units
                v[:] = data
            t = nc.createVariable("time", "f8", ("time",))
            t.units, t.calendar = f"days since {year}-01-01", "gregorian"
            v = nc.createVariable("mrro", "f4", ("time", "lat", "lon"),
                                  zlib=True, complevel=1,
                                  chunksizes=(1, lat.size, lon.size))
            v.standard_name, v.units = "runoff_flux", "kg m-2 s-1"
            v.long_name = "Total runoff"
            nc.source = "ERA5 daily mean total runoff, Copernicus CDS"
            for d in range(ndays):
                t[d] = d + 0.5
                # hourly accumulation in m -> mm/s
                v[d] = (wx @ (wy @ ro[d]).T).T * 1000.0 / 3600.0
        print("written", out, flush=True)


if __name__ == "__main__":
    main()
