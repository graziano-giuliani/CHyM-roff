#!/usr/bin/env python3
"""
Calibrate the residence time k of the CHyM hillslope store with the daily
discharge of the GRDC gauging stations.

The runoff of the climate models reaches the rivers the same day, while the
real catchments answer later, through the soil and the hillslopes. CHyM-roff
passes the runoff of each cell through a linear store of residence time k
(namelist hillslope_k, days) before it enters the river. The routing is
linear (every flux proportional to a storage), so a store on every cell is
the same as one store applied to the discharge: a run with hillslope_k = 0
is enough to test any k, without new runs.

  1. Each GRDC station is placed on the river cell as in
     calibrate_velocity.py (closest upstream area within --search-km).
  2. The daily discharge of the run (hillslope_k = 0) at the station cells
     is passed through a linear store of residence k, for each k of --k.
  3. For each k: median over the stations of the daily correlation with the
     observations, of the lag of the model behind the observations (flood
     waves only, as in calibrate_velocity.py; negative: the model is early)
     and of the monthly Kling-Gupta efficiency, also by catchment size.

The suggested k has the largest median daily correlation. Write it in the
namelist (hillslope_k, in &iniparam). Dams and irrigation make the routing
non-linear: use a run without them. See README.md in this directory.

Usage:
  calibrate_hillslope.py STATIC_FILE "OUTPUT_FILES" GRDC [GRDC ...] [options]

OUTPUT_FILES: a quoted pattern of the monthly output files of the run, e.g.
"output/med_??????????.nc". GRDC: as for calibrate_velocity.py.
"""

import argparse
import glob
import os
import sys

import numpy as np
from netCDF4 import Dataset, num2date

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import calibrate_velocity as cv                     # noqa: E402

SIZES = ((0, 3e3), (3e3, 1e4), (1e4, 5e4), (5e4, 2e5), (2e5, 1e9))


def model_daily(pattern, cells, nx):
    """Daily mean discharge at the cells, and the day numbers (since 1970)."""
    files = sorted(glob.glob(pattern))
    if not files:
        sys.exit(f"no output file matches {pattern}")
    days, data = [], []
    for f in files:
        with Dataset(f) as d:
            if getattr(d, "hillslope_k_days", 0.0) > 0.0:
                sys.exit(f"{f} comes from a run with hillslope_k > 0: "
                         "use a run with hillslope_k = 0")
            t = d["time"]
            cal = getattr(t, "calendar", "standard")
            dates = num2date(t[:], t.units, cal,
                             only_use_cftime_datetimes=False)
            mean = "time_bnds" in d.variables      # daily means (CF output)
            v = d["dis"]
            x = np.stack([np.ma.filled(v[:, c // nx, c % nx], np.nan)
                          for c in cells], axis=1).astype(float)
        for k, dt in enumerate(dates):
            days.append(np.datetime64(str(dt)[:10], "D").astype(np.int64))
        data.append(x)
    x = np.concatenate(data)
    days = np.array(days)
    if not mean:
        # older output: the state at the end of the step, stamped at its
        # start; the daily mean is about the mean of two states
        x = 0.5 * (x + np.vstack([x[:1], x[:-1]]))
    order = np.argsort(days, kind="stable")
    days, x = days[order], x[order]
    keep = np.r_[True, np.diff(days) > 0]
    return days[keep], x[keep]


def store(x, k):
    """Daily means through a linear store of residence time k days, exact
    for a daily-constant inflow; the store starts in equilibrium."""
    if k <= 0:
        return x.copy()
    a = np.exp(-1.0 / k)
    y = np.empty_like(x)
    s = x[0] * k
    for t in range(x.shape[0]):
        new = s * a + x[t] * k * (1 - a)
        y[t] = x[t] - (new - s)
        s = new
    return y


def kge_monthly(days, m, o):
    month = days.astype("datetime64[D]").astype("datetime64[M]")
    ok = np.isfinite(o) & np.isfinite(m)
    um = np.unique(month[ok])
    if um.size < 6:
        return np.nan
    mm = np.array([m[ok][month[ok] == u].mean() for u in um])
    mo = np.array([o[ok][month[ok] == u].mean() for u in um])
    r = np.corrcoef(mm, mo)[0, 1]
    return 1 - np.sqrt((r - 1) ** 2 + (mm.mean() / mo.mean() - 1) ** 2 +
                       (mm.std() / mm.mean() / (mo.std() / mo.mean()) - 1) ** 2)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("static", help="CHyM static file of the run")
    ap.add_argument("output", help="quoted pattern of the output files")
    ap.add_argument("grdc", nargs="+", help="GRDC daily files or directories")
    ap.add_argument("--k", type=float, nargs="+",
                    default=[0, 0.5, 1, 1.5, 2, 3, 4], help="days")
    ap.add_argument("--first-year", type=int,
                    help="first year used (skip the spin-up)")
    ap.add_argument("--search-km", type=float, default=25.0)
    ap.add_argument("--max-area-err", type=float, default=0.10)
    ap.add_argument("--min-area", type=float, default=300.0)
    ap.add_argument("--min-days", type=int, default=300)
    a = ap.parse_args()

    g = cv.read_static(a.static)
    ny, nx = g["fdm"].shape
    st, q, day0 = cv.read_grdc(a.grdc)
    lat, lon, up = g["lat"].ravel(), g["lon"].ravel(), g["up"]
    routed = g["routed"].ravel()
    placed = {}
    for k, s in enumerate(st):
        if not s["area"] >= a.min_area:
            continue
        d = cv.gc_km(s["lat"], s["lon"], lat, lon)
        cand = (d <= a.search_km) & routed
        if not cand.any():
            continue
        score = np.where(cand, np.abs(np.log(np.where(cand, up, 1) /
                                             s["area"])) + 0.02 * d, np.inf)
        c = int(np.argmin(score))
        if abs(up[c] / s["area"] - 1) <= a.max_area_err and c not in placed:
            placed[c] = k
    cells = np.array(list(placed))
    days, m = model_daily(a.output, cells, nx)
    if a.first_year:
        keep = days >= np.datetime64(f"{a.first_year}-01-01", "D").astype(
            np.int64)
        days, m = days[keep], m[keep]
    i = days - day0
    inside = (i >= 0) & (i < q.shape[0])
    o = np.full(m.shape, np.nan)
    o[inside] = q[i[inside]][:, [placed[c] for c in cells]]
    use = np.isfinite(o).sum(0) >= a.min_days
    cells, m, o = cells[use], m[:, use], o[:, use]
    area = np.array([st[placed[c]]["area"] for c in cells])
    print(f"{len(st)} GRDC stations read, {use.sum()} on the network with "
          f"at least {a.min_days} days in the {days.size} days of the run")
    if not use.any():
        sys.exit("no station to compare")

    cv.LAGS = np.arange(-5, 31)
    head = " ".join(f"{lo / 1e3:>5.0f}k+" for lo, _ in SIZES)
    print("\nmedians over the stations; by catchment size (km2): " + head)
    print(f"{'k (days)':>8s} | {'daily r':>7s} | {'lag (d)':>7s} | "
          f"{'KGE':>5s} | daily r by size | lag by size")
    best = None
    for k in a.k:
        r, lag, kge = [], [], []
        for n in range(len(cells)):
            x, y = store(m[:, n], k), o[:, n]
            ok = np.isfinite(x) & np.isfinite(y)
            r.append(np.corrcoef(x[ok], y[ok])[0, 1])
            lag.append(cv.wave_lag(cv.highpass(y), cv.highpass(x),
                                   a.min_days // 2)[0])
            kge.append(kge_monthly(days, x, y))
        r, lag, kge = map(np.array, (r, lag, kge))
        by = lambda v: " ".join(
            f"{np.nanmedian(v[(area >= lo) & (area < hi)]):6.2f}"
            if ((area >= lo) & (area < hi)).any() else "     -"
            for lo, hi in SIZES)
        print(f"{k:8.2f} | {np.median(r):7.3f} | {np.nanmedian(lag):+7.2f} | "
              f"{np.nanmedian(kge):5.2f} | {by(r)} | {by(lag)}")
        if best is None or np.median(r) > best[1] + 1e-3:
            best = (k, np.median(r))
    print(f"\nsuggested hillslope_k: {best[0]:g} days (largest median daily "
          "correlation)")


if __name__ == "__main__":
    main()
