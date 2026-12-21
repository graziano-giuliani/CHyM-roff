#!/usr/bin/env python3
"""
Daily ERA5 runoff on the CHyM grid, ready for chymroff.

The input is the daily mean of the ERA5 total runoff (0.25 degrees), in the
directory OUTDIR/era5 (or the one given with --era5). For each year the script
uses, in this order:

  ro_YYYY_N_W_S_E.nc   the region of the CHyM grid, downloaded by this script
  runoff_YYYY.nc       a file already there, global or for any region which
                       contains the CHyM grid. It is the dataset
                       "derived-era5-single-levels-daily-statistics" of the
                       Copernicus Climate Data Store (daily_mean, 1_hourly)

Only the missing years are downloaded from the Copernicus Climate Data Store,
for the region of the CHyM grid. The download needs the cdsapi python package
and the user key in ~/.cdsapirc, see
https://cds.climate.copernicus.eu/how-to-api
With --no-download nothing is downloaded, and all the years must be there.

ERA5 has no runoff at sea points. They are filled with the nearest land point
before the interpolation, otherwise the coastal CHyM cells would be partly
dry. The interpolation is the area weighted (conservative) one. The ERA5
land-sea mask is the file lsm_N_W_S_E.nc or lsm.nc in the same directory. It is
downloaded if missing. With --no-download, and no such file, the sea points
are those without runoff in all the years, near to points which have it: on
the Mediterranean region the total runoff is then about 1% lower.

Output: OUTDIR/runoff_YYYY.nc, variable mrro in kg m-2 s-1 (mm/s): use
convfac = 1.0, dstep = 24 and calendar = 'gregorian' in the namelist.
"""

import argparse
import os
import sys
import zipfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from netCDF4 import Dataset, num2date
from scipy import ndimage, sparse

RES = 0.25              # ERA5 resolution, degrees
COAST = 2               # without land-sea mask: ERA5 points to fill


def retrieve(name, dataset, request):
    """Download a file."""
    try:
        import cdsapi
    except ImportError:
        sys.exit(f"{name} is missing: the download needs the cdsapi package. "
                 "Without download: --no-download")
    part = name + ".part"
    cdsapi.Client(quiet=True).retrieve(dataset, request, part)
    if zipfile.is_zipfile(part):        # sometimes the netCDF is in a zip
        with zipfile.ZipFile(part) as z:
            data = z.read(z.namelist()[0])
        with open(part, "wb") as f:
            f.write(data)
    os.replace(part, name)
    print("downloaded", name, flush=True)


def points(have, want):
    """Contiguous pieces (first, last + 1, step) of the wanted points."""
    order = np.argsort(have)
    k = np.clip(np.searchsorted(have[order], want - RES / 10), 0,
                have.size - 1)
    idx = order[k]
    if abs(have[idx] - want).max() > RES / 10:
        return None
    cuts = np.flatnonzero(abs(np.diff(idx)) != 1) + 1
    return [(p.min(), p.max() + 1, 1 if p[-1] >= p[0] else -1)
            for p in np.split(idx, cuts)]


def field(name, var, lat, lon):
    """Variable of a file on the points lat, lon, and the days of the year."""
    with Dataset(name) as nc:
        if var not in nc.variables:
            sys.exit(f"{name}: no variable {var}")
        rows = points(nc["latitude"][:].data, lat)
        # The longitudes can be from 0 to 360 or from -180 to 180
        cols = points(nc["longitude"][:].data % 360.0, lon % 360.0)
        if rows is None or cols is None:
            sys.exit(f"{name}: does not cover the CHyM grid")
        data = np.concatenate([np.concatenate([
            nc[var][..., r0:r1, c0:c1].filled(0.0)[..., ::rs, ::cs]
            for c0, c1, cs in cols], axis=-1)
            for r0, r1, rs in rows], axis=-2)
        t = nc["valid_time"]
        when = num2date(t[:], t.units, t.calendar)
        return data, [(d.year, d.timetuple().tm_yday) for d in when]


def weights(center, res, era):
    """Fraction of each CHyM cell covered by each ERA5 one, in a direction."""
    lo, hi = center[:, None] - res / 2, center[:, None] + res / 2
    over = np.minimum(hi, era + RES / 2) - np.maximum(lo, era - RES / 2)
    w = np.maximum(over, 0.0) / res
    if abs(w.sum(axis=1) - 1).max() > 1e-3:
        sys.exit("the ERA5 data do not cover the CHyM grid")
    return sparse.csr_matrix(w)


def arguments():
    p = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("static", metavar="chym_stk.nc", help="CHyM static file")
    p.add_argument("year1", metavar="FIRST_YEAR", type=int)
    p.add_argument("year2", metavar="LAST_YEAR", type=int)
    p.add_argument("outdir", metavar="OUTDIR", nargs="?", default="input",
                   help="output directory (default: input)")
    p.add_argument("--era5", metavar="DIR",
                   help="directory of the ERA5 files (default: OUTDIR/era5)")
    p.add_argument("--no-download", action="store_true",
                   help="use only the files already there")
    return p.parse_args()


def main():
    args = arguments()
    years = range(args.year1, args.year2 + 1)
    if not years:
        sys.exit("LAST_YEAR is before FIRST_YEAR")
    with Dataset(args.static) as nc:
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
    elat = np.arange(round((area[0] - area[2]) / RES) + 1) * RES + area[2]
    elon = np.arange(round((area[3] - area[1]) / RES) + 1) * RES + area[1]
    tag = "_".join(f"{v:g}" for v in area)
    era = args.era5 or os.path.join(args.outdir, "era5")
    os.makedirs(args.outdir, exist_ok=True)

    # The files already there, and the ones to download
    def find(*names):
        paths = [os.path.join(era, n) for n in names]
        return next((p for p in paths if os.path.exists(p)), None)

    files = {y: find(f"ro_{y}_{tag}.nc", f"runoff_{y}.nc") for y in years}
    mask = find(f"lsm_{tag}.nc", "lsm.nc")
    missing = [y for y in years if files[y] is None]
    if args.no_download:
        if missing:
            sys.exit(f"no runoff_YYYY.nc or ro_YYYY_{tag}.nc in {era} for: "
                     + " ".join(map(str, missing)))
    else:
        jobs = []
        if mask is None:
            mask = os.path.join(era, f"lsm_{tag}.nc")
            jobs.append((mask, "reanalysis-era5-single-levels",
                         dict(product_type=["reanalysis"],
                              variable=["land_sea_mask"], year=["1990"],
                              month=["01"], day=["01"], time=["00:00"],
                              data_format="netcdf",
                              download_format="unarchived", area=area)))
        for y in missing:
            files[y] = os.path.join(era, f"ro_{y}_{tag}.nc")
            jobs.append((files[y],
                         "derived-era5-single-levels-daily-statistics",
                         dict(product_type="reanalysis", variable=["runoff"],
                              year=str(y),
                              month=[f"{m:02d}" for m in range(1, 13)],
                              day=[f"{d:02d}" for d in range(1, 32)],
                              daily_statistic="daily_mean",
                              time_zone="utc+00:00", frequency="1_hourly",
                              area=area)))
        if jobs:
            os.makedirs(era, exist_ok=True)
            with ThreadPoolExecutor(4) as pool:
                list(pool.map(lambda j: retrieve(*j), jobs))

    def runoff(year):
        ro, days = field(files[year], "ro", elat, elon)
        ndays = 366 if year % 4 == 0 and (year % 100 or not year % 400) else 365
        if days != [(year, d) for d in range(1, ndays + 1)]:
            sys.exit(f"{files[year]}: not all the days of {year}, in order")
        return np.maximum(ro, 0.0)

    if mask:
        print("land-sea mask from", mask, flush=True)
        lsm = field(mask, "lsm", elat, elon)[0]
        sea = lsm.reshape(elat.size, elon.size) <= 0.5
        fill = sea
    else:
        print("no land-sea mask: sea points from the runoff", flush=True)
        sea = np.ones((elat.size, elon.size), bool)
        for year in years:
            sea &= runoff(year).max(axis=0) <= 0.0
        # The deserts are dry too: fill only the points near to the others
        fill = sea & (ndimage.distance_transform_edt(sea) <= COAST)
    near = ndimage.distance_transform_edt(sea, return_distances=False,
                                          return_indices=True)
    here = np.indices(sea.shape)
    near = np.where(fill, near, here)
    wy, wx = weights(lat, res, elat), weights(lon, res, elon)

    for year in years:
        print("runoff from", files[year], flush=True)
        ro = runoff(year)[:, near[0], near[1]]
        out = os.path.join(args.outdir, f"runoff_{year}.nc")
        if os.path.exists(out) and os.path.samefile(out, files[year]):
            sys.exit(f"{out} is the ERA5 input: use another OUTDIR")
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
            for d in range(ro.shape[0]):
                t[d] = d + 0.5
                # hourly accumulation in m -> mm/s
                v[d] = (wx @ (wy @ ro[d]).T).T * 1000.0 / 3600.0
        print("written", out, flush=True)


if __name__ == "__main__":
    main()
