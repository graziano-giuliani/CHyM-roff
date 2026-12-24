#!/usr/bin/env python3
"""
Evaluate CHyM-roff discharge against GRDC station data.

For every GRDC station found in GRDC_DIR:
  * the model cell is matched by position AND catchment area: among the
    routed land cells within SEARCH_KM of the station, the one whose upstream
    area (dra + own cell area) is closest to the GRDC catchment area, with a
    small penalty for the distance (DIST_WEIGHT per km), so that a cell on
    another river of similar size far away is not chosen. The
    area ratio is printed in the panel title and flagged when it is poor.
  * the observations are restricted to the model period. If fewer than
    MIN_YEARS of overlap exist, the whole record is used and the panel says
    so, with its own years.
  * the same statistics are computed for model and observations: monthly
    climatology (mean) and the 10-90 % range of the monthly means across years.
  * metrics: ratio of annual means (model/obs), correlation of the seasonal
    cycle and, on the overlapping monthly series, correlation and KGE.

Figures
  <prefix>_climatology.png   seasonal cycle, one panel per station
  <prefix>_timeseries.png    monthly series over the overlap period
  <prefix>_seas.png          total discharge into each region of the
                             experiment (outlets by region, from 'dis_sea'),
                             against the literature values given for it
and a text table <prefix>_stations.txt.

The experiment settings (prefix, stations, regulated rivers, regions and
literature totals) come from the 'validation' and 'regions' sections of the
configuration (--config, e.g. ../experiments/med.yaml); without it the
stations are chosen automatically and all outlets form one region.

GRDC input: either the ASCII files of the GRDC Data Portal (one file per
station, '*_Q_Day.Cmd.txt' or '*_Q_Month.txt', header lines starting with
'#') or the netCDF export (GRDC-Daily.nc / GRDC-Monthly.nc). Both can be
mixed in GRDC_DIR.

Usage: python3 grdc_plot.py [--config ../experiments/med.yaml]
                            [--model-files 'output/med_??????????.nc']
                            [--static chym_stk.nc] [--grdc GRDC]
                            [--first-year 1980]
"""

import argparse
import glob
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from netCDF4 import Dataset, num2date

import chym_config


def date_axis(ax):
    """Date ticks readable for a few months as for decades of output."""
    loc = matplotlib.dates.AutoDateLocator(minticks=4, maxticks=14)
    ax.xaxis.set_major_locator(loc)
    ax.xaxis.set_major_formatter(matplotlib.dates.ConciseDateFormatter(loc))

# =========================================================== settings
# defaults of the command line options (or of the 'validation' section:
# model_files, first_year, static_file, grdc_dir)
MODEL_FILES = "output/med_??????????.nc"   # CHyM-roff output, daily
FIRST_YEAR = None      # first model year used, to skip the spin-up (None: all)
STATIC_FILE = "chym_stk.nc"                # static file used by the run
GRDC_DIR = "GRDC"                          # GRDC ASCII and/or netCDF files

SEARCH_KM = 30.0       # search radius around the station for the model cell
DIST_WEIGHT = 0.02     # penalty per km, in units of |log(area ratio)|
AREA_WARN = 0.25       # flag if |model area / GRDC area - 1| exceeds this
MIN_YEARS = 3          # minimum overlap (valid months / 12) to restrict obs to model period
                       # a shorter model run is compared with the whole GRDC
                       # record: lower it (e.g. 0.9) to compare one year with
                       # the same year
NCOLS = 5

# From the 'validation' section of the configuration (see chym_config.py and
# experiments/med.yaml): set in main().
#   prefix         prefix of the output files
#   regulated      words of the GRDC river names of regulated rivers (dams,
#                  diversions): CHyM simulates natural flow
#   stations       stations to plot, by GRDC number or station name (case
#                  insensitive; the largest catchment wins for repeated
#                  names); empty: the most downstream station of every river
#                  with at least min_area km2 inside the domain
#   cell_override  {grdc_id: [i, j]} model cell (0-based) where the
#                  automatic match is wrong (see <prefix>_catalogue.txt)
#   literature     {region: [km3/yr, reference]} for <prefix>_seas.png
PREFIX = "CHyM"
REGULATED = ()
STATIONS = []
MIN_AREA = 5000.0
CELL_OVERRIDE = {}
LITERATURE = {}

MONTHS = ["Jan", "Feb", "Mar", "Apr", "May", "Jun",
          "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
R_EARTH = 6371.0


# =========================================================== GRDC readers
def read_grdc_ascii(path):
    meta = {}
    keys = {"GRDC-No.": "id", "River": "river", "Station": "station",
            "Latitude (DD)": "lat", "Longitude (DD)": "lon",
            "Catchment area": "area", "Unit of measure": "units"}
    rows = []
    with open(path, encoding="latin-1") as f:
        for line in f:
            if line.startswith("#"):
                for k, v in keys.items():
                    if line[1:].strip().startswith(k):
                        meta[v] = line.split(":", 1)[1].strip()
                continue
            m = re.match(r"\s*(\d{4}-\d{2}-\d{2})\s*;[^;]*;\s*([-\d.eE+]+)", line)
            if m:
                rows.append((m.group(1), float(m.group(2))))
    if not rows or "lat" not in meta:
        return None
    s = pd.Series([v for _, v in rows],
                  index=pd.to_datetime([d for d, _ in rows]), dtype=float)
    s[s < 0] = np.nan                       # -999 = missing
    s = s * discharge_factor(meta.get("units"), path)
    return dict(id=str(meta.get("id", os.path.basename(path))),
                river=meta.get("river", "?"), station=meta.get("station", "?"),
                lat=float(meta["lat"]), lon=float(meta["lon"]),
                area=_to_float(meta.get("area")), series=s, src=path)


def read_grdc_netcdf(path):
    out = []
    with Dataset(path) as d:
        tv = d["time"]
        units = tv.units.strip()
        if units.lower().startswith("days since"):
            # Day arithmetic in numpy datetime64[D]: a nanosecond timedelta
            # overflows beyond ~292 years (106751 days) in older pandas
            base = np.datetime64(units.split("since", 1)[1].strip()[:10], "D")
            days = np.asarray(tv[:], dtype=np.int64).astype("timedelta64[D]")
            idx = pd.DatetimeIndex((base + days).astype("datetime64[ns]"))
        else:
            cal = getattr(tv, "calendar", "standard")
            if cal == 'no_leap':
                 cal = 'noleap'
            t = num2date(tv[:], units, cal, only_use_cftime_datetimes=False)
            idx = pd.to_datetime([str(x)[:10] for x in t])
        q = d["runoff_mean"][:]
        q = np.ma.filled(q.astype(float), np.nan)
        q = q * discharge_factor(getattr(d["runoff_mean"], "units", ""), path)
        if q.shape[0] != len(idx):
            q = q.T
        ids = d["id"][:]
        for k in range(len(ids)):
            s = pd.Series(q[:, k], index=idx)
            s[s < 0] = np.nan
            out.append(dict(id=str(int(ids[k])),
                            river=_nc_str(d, "river_name", k),
                            station=_nc_str(d, "station_name", k),
                            lat=float(d["geo_y"][k]), lon=float(d["geo_x"][k]),
                            area=float(d["area"][k]) if "area" in d.variables else np.nan,
                            series=s, src=path))
    return out


def _nc_str(d, name, k):
    if name not in d.variables:
        return "?"
    v = d[name][k]
    if isinstance(v, str):
        return v.strip()
    return b"".join(np.ma.filled(v, b" ")).decode("latin-1").strip()


def discharge_factor(units, where):
    """Factor converting GRDC discharge to m3/s (the unit of CHyM 'dis')."""
    u = (units or "").lower().replace(" ", "").replace("³", "3").replace("^", "")
    u = u.replace("s-1", "/s").replace("sec", "s")
    if u in ("m3/s", ""):
        if not u:
            print(f"warning: no discharge unit in {where}, assuming m3/s")
        return 1.0
    if u in ("l/s",):
        return 1.0e-3
    sys.exit(f"unknown discharge unit '{units}' in {where}")


def _to_float(x):
    try:
        return float(re.findall(r"[-\d.]+", x)[0])
    except (TypeError, IndexError, ValueError):
        return np.nan


def read_grdc(directory):
    stations = []
    for p in sorted(glob.glob(os.path.join(directory, "*"))):
        if p.endswith(".nc"):
            stations += read_grdc_netcdf(p)
        elif p.endswith(".txt"):
            s = read_grdc_ascii(p)
            if s is not None:
                stations.append(s)
    for s in stations:          # daily or monthly -> monthly means
        ser = s["series"]
        if len(ser) > 1 and np.median(np.diff(ser.index.values)) <= np.timedelta64(1, "D"):
            # daily data: keep a month only if at least 80 % of its days are valid
            ok = ser.resample("MS").count() >= 0.8 * ser.resample("MS").size()
            s["monthly"] = ser.resample("MS").mean().where(ok)
        else:
            s["monthly"] = ser.resample("MS").mean()
        s["area"] = s["area"] if s["area"] and s["area"] > 0 else np.nan
    return stations


# =========================================================== model
def gc_km(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2)
    dl = np.radians(lon2 - lon1)
    a = np.sin((p2 - p1) / 2) ** 2 + np.cos(p1) * np.cos(p2) * np.sin(dl / 2) ** 2
    return 2 * R_EARTH * np.arcsin(np.sqrt(np.minimum(a, 1.0)))


def match_cell(st, g):
    if int(st["id"]) in CELL_OVERRIDE:
        i, j = CELL_OVERRIDE[int(st["id"])]
        return j, i, "override"
    d = gc_km(st["lat"], st["lon"], g["lat"], g["lon"])
    cand = (d <= SEARCH_KM) & g["routed"]
    if not cand.any():
        return None
    up = g["dra"] + g["aer"]
    if np.isfinite(st["area"]):
        score = np.where(cand, np.abs(np.log(up / st["area"])) +
                         DIST_WEIGHT * d, np.inf)
    else:                                  # no area: the largest river nearby
        score = np.where(cand, -up, np.inf)
    j, i = np.unravel_index(np.argmin(score), score.shape)
    return j, i, "auto"


def model_series(files, cells, varname="dis"):
    """Daily series at the given (j, i) cells, read point by point."""
    cells = list(dict.fromkeys(cells))     # two stations can share a cell
    data = {c: [] for c in cells}
    times = []
    for f in files:
        with Dataset(f) as d:
            tv = d["time"]
            cal = getattr(tv, "calendar", "standard")
            if cal == 'no_leap':
                cal = 'noleap'
            t = num2date(tv[:], tv.units, cal, only_use_cftime_datetimes=False)
            # daily means are stamped at mid-day: index them by their date
            times += [pd.Timestamp(str(x)[:19]).normalize() for x in t]
            v = d[varname]
            for (j, i) in cells:
                data[(j, i)].append(np.ma.filled(v[:, j, i].astype(float), np.nan))
    idx = pd.DatetimeIndex(times)
    out = {}
    for c in cells:
        s = pd.Series(np.concatenate(data[c]), index=idx).sort_index()
        out[c] = s[~s.index.duplicated()]
    return out


def sea_totals(files, masks):
    times = []
    tot = {k: [] for k in masks}
    for f in files:
        with Dataset(f) as d:
            if "dis_sea" not in d.variables:
                return None
            tv = d["time"]
            cal = getattr(tv, "calendar", "standard")
            if cal == 'no_leap':
                cal = 'noleap'
            t = num2date(tv[:], tv.units, cal, only_use_cftime_datetimes=False)
            v = d["dis_sea"]
            for k in range(len(t)):
                x = np.ma.filled(v[k].astype(float), 0.0)
                for name, m in masks.items():
                    tot[name].append(x[m].sum())
                times.append(pd.Timestamp(str(t[k])[:19]).normalize())
    idx = pd.DatetimeIndex(times)
    return pd.DataFrame(tot, index=idx).sort_index()


# =========================================================== statistics
def climatology(monthly):
    """Mean seasonal cycle and 10-90 % range of the monthly means across years."""
    g = monthly.groupby(monthly.index.month)
    mean = g.mean().reindex(range(1, 13))
    lo = g.quantile(0.10).reindex(range(1, 13))
    hi = g.quantile(0.90).reindex(range(1, 13))
    return mean, lo, hi


def kge(sim, obs):
    r = np.corrcoef(sim, obs)[0, 1]
    beta = sim.mean() / obs.mean()
    gamma = (sim.std() / sim.mean()) / (obs.std() / obs.mean())
    return 1 - np.sqrt((r - 1) ** 2 + (beta - 1) ** 2 + (gamma - 1) ** 2), r


# =========================================================== main
def main():
    global PREFIX, REGULATED, STATIONS, MIN_AREA, CELL_OVERRIDE, LITERATURE
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    chym_config.add_argument(ap)
    ap.add_argument("--model-files", help=f"default {MODEL_FILES}")
    ap.add_argument("--static", help=f"default {STATIC_FILE}")
    ap.add_argument("--grdc", help=f"default {GRDC_DIR}")
    ap.add_argument("--first-year", type=int)
    a = ap.parse_args()
    exp = chym_config.Experiment(a.config)
    v = exp["validation"]
    PREFIX = str(v["prefix"])
    REGULATED = tuple(str(x).upper() for x in v["regulated"])
    STATIONS = list(v["stations"])
    MIN_AREA = float(v["min_area"])
    CELL_OVERRIDE = {int(k): tuple(x) for k, x in v["cell_override"].items()}
    LITERATURE = {k: tuple(x) for k, x in v["literature"].items()}
    model_files = a.model_files or v.get("model_files", MODEL_FILES)
    static_file = a.static or v.get("static_file", STATIC_FILE)
    grdc_dir = a.grdc or v.get("grdc_dir", GRDC_DIR)
    first_year = a.first_year if a.first_year is not None else v.get("first_year")

    files = sorted(f for f in glob.glob(model_files)
                   if first_year is None or
                   int(os.path.basename(f).rsplit("_", 1)[1][:4]) >= int(first_year))
    if not files:
        sys.exit(f"no model files match {model_files}")
    with Dataset(static_file) as d:
        g = {v: np.asarray(d[v][:]) for v in ("lon", "lat", "lus", "fdm", "dra", "aer")}
    g["routed"] = (g["lus"] != 15) & (g["fdm"] >= 1) & (g["fdm"] <= 9)

    stations = read_grdc(grdc_dir)
    if not stations:
        sys.exit(f"no GRDC station files found in {grdc_dir}")

    # match cells for every station, write the catalogue
    inside = []
    for st in stations:
        m = match_cell(st, g)
        if m is None:
            continue
        j, i, how = m
        st.update(j=j, i=i, how=how, mlat=g["lat"][j, i], mlon=g["lon"][j, i],
                  marea=g["dra"][j, i] + g["aer"][j, i],
                  dist=gc_km(st["lat"], st["lon"], g["lat"][j, i], g["lon"][j, i]))
        inside.append(st)
    with open(f"{PREFIX}_catalogue.txt", "w") as f:
        f.write("# grdc_id | river | station | lat | lon | GRDC area | model area "
                "| ratio | model i j | first | last | valid months\n")
        for st in sorted(inside, key=lambda s: (s["river"], -np.nan_to_num(s["area"]))):
            mo = st["monthly"].dropna()
            f.write(f"{st['id']} | {st['river']} | {st['station']} | {st['lat']:.3f} | "
                    f"{st['lon']:.3f} | {st['area']:.0f} | {st['marea']:.0f} | "
                    f"{st['marea'] / st['area']:.2f} | {st['i']} {st['j']} | "
                    f"{mo.index[0]:%Y-%m} | {mo.index[-1]:%Y-%m} | {len(mo)}\n"
                    if len(mo) else f"{st['id']} | {st['river']} | {st['station']} | no data\n")
    print(f"{len(stations)} GRDC stations read, {len(inside)} inside the model "
          f"domain: see {PREFIX}_catalogue.txt")

    matched = []
    if STATIONS:
        for key in STATIONS:
            if isinstance(key, int) or str(key).isdigit():
                cand = [s for s in inside if s["id"] == str(key)]
            else:
                cand = [s for s in inside if s["station"].upper() == str(key).upper()]
            cand = [s for s in cand if len(s["monthly"].dropna())]
            if not cand:
                print(f"station {key}: not found, no data or outside the domain")
                continue
            matched.append(max(cand, key=lambda s: np.nan_to_num(s["area"])))
    else:
        best = {}
        for st in inside:
            if not (st["area"] >= MIN_AREA) or not len(st["monthly"].dropna()):
                continue
            r = st["river"].upper()
            if r not in best or st["area"] > best[r]["area"]:
                best[r] = st
        matched = sorted(best.values(), key=lambda s: -s["area"])
    if not matched:
        sys.exit("no station selected")

    sim = model_series(files, [(s["j"], s["i"]) for s in matched])
    first = min(s.index[0] for s in sim.values())
    last = max(s.index[-1] for s in sim.values())
    period = f"{first:%Y-%m} to {last:%Y-%m}"

    # statistics per station
    rows = []
    for st in matched:
        ms = sim[(st["j"], st["i"])].resample("MS").mean()
        mo = st["monthly"].dropna()
        ov = mo[(mo.index >= ms.index[0]) & (mo.index <= ms.index[-1])]
        # overlap measured in valid months (years = months / 12)
        st["overlap_years"] = len(ov) / 12.0
        if st["overlap_years"] >= MIN_YEARS:
            st["obs_used"] = ov
            st["obs_label"] = (f"GRDC ({ov.index[0]:%Y-%m} to {ov.index[-1]:%Y-%m}, "
                               f"{len(ov)} months)")
        else:
            st["obs_used"] = mo
            what = "no overlap" if len(ov) == 0 else f"overlap only {len(ov)} months"
            st["obs_label"] = (f"GRDC, {what}: all data ({mo.index[0]:%Y} to "
                               f"{mo.index[-1]:%Y}, {len(mo)} months)")
        st["sim_m"] = ms
        st["clim_o"] = climatology(st["obs_used"])
        st["clim_m"] = climatology(ms)
        co, cm = st["clim_o"][0], st["clim_m"][0]
        st["ratio"] = cm.mean() / co.mean()
        # June-August: the season of the irrigation and of the reservoir filling
        st["jja_o"], st["jja_m"] = co.loc[[6, 7, 8]].mean(), cm.loc[[6, 7, 8]].mean()
        st["ratio_jja"] = st["jja_m"] / st["jja_o"]
        st["r_seas"] = np.corrcoef(cm.values, co.values)[0, 1]
        both = pd.concat([ms, ov], axis=1, join="inner").dropna()
        if len(both) >= 24:
            st["kge"], st["r_month"] = kge(both.iloc[:, 0].values, both.iloc[:, 1].values)
        else:
            st["kge"], st["r_month"] = np.nan, np.nan
        words = set(re.findall(r"[A-Z]+", st["river"].upper()))
        st["regulated"] = any(k in words for k in REGULATED)
        st["area_ratio"] = st["marea"] / st["area"] if np.isfinite(st["area"]) else np.nan
        rows.append(st)

    # ---------------------------------------------------- climatology figure
    n = len(rows)
    nr = int(np.ceil(n / NCOLS))
    fig, axs = plt.subplots(nr, min(n, NCOLS), figsize=(5.2 * min(n, NCOLS), 5.4 * nr),
                            squeeze=False)
    x = np.arange(1, 13)
    for ax, st in zip(axs.ravel(), rows):
        (mo, lo_o, hi_o), (mm, lo_m, hi_m) = st["clim_o"], st["clim_m"]
        ax.fill_between(x, lo_o, hi_o, color="salmon", alpha=0.45, lw=0)
        ax.fill_between(x, lo_m, hi_m, color="deepskyblue", alpha=0.35, lw=0)
        ax.plot(x, mo, color="red", lw=2, label=st["obs_label"])
        ax.plot(x, mm, color="blue", lw=2, label=f"CHyM ({period})")
        ax.set_xticks(x, MONTHS, rotation=45)
        ax.set_ylim(bottom=0)
        ax.set_ylabel("Discharge [m$^3$ s$^{-1}$]")
        flag = ""
        if np.isfinite(st["area_ratio"]) and abs(st["area_ratio"] - 1) > AREA_WARN:
            flag = "  CHECK CELL"
        reg = " [regulated]" if st["regulated"] else ""
        ax.set_title(f"{st['river'].title()} at {st['station'].title()}{reg}\n"
                     f"area model/GRDC = {st['area_ratio']:.2f}{flag}",
                     fontsize=10, color="darkred" if flag else "black")
        txt = f"mean ratio {st['ratio']:.2f}   r seasonal {st['r_seas']:.2f}"
        if np.isfinite(st["kge"]):
            txt += f"\nKGE {st['kge']:.2f}   r monthly {st['r_month']:.2f}"
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), fontsize=7.5,
                  frameon=False, ncol=1)
        ax.text(0.5, -0.42, txt, transform=ax.transAxes, ha="center", va="top",
                fontsize=8.5)
    for ax in axs.ravel()[n:]:
        ax.axis("off")
    fig.suptitle("Mean seasonal cycle; shading: 10-90 % range of the monthly "
                 "means across years", fontsize=12)
    fig.tight_layout()
    fig.savefig(f"{PREFIX}_climatology.png", dpi=110)
    plt.close(fig)

    # ---------------------------------------------------- time series figure
    ts = [st for st in rows if st["overlap_years"] > 0]
    if ts:
        fig, axs = plt.subplots(len(ts), 1, figsize=(14, 2.3 * len(ts)), squeeze=False)
        for ax, st in zip(axs.ravel(), ts):
            ms = st["sim_m"]
            mo = st["monthly"][(st["monthly"].index >= ms.index[0]) &
                               (st["monthly"].index <= ms.index[-1])]
            ax.plot(mo.index, mo.values, color="red", lw=1.4, label="GRDC")
            ax.plot(ms.index, ms.values, color="blue", lw=1.4, label="CHyM")
            ax.set_ylim(bottom=0)
            ax.set_ylabel("m$^3$ s$^{-1}$")
            date_axis(ax)
            ax.set_title(f"{st['river'].title()} at {st['station'].title()}",
                         fontsize=10, loc="left")
            ax.legend(loc="upper right", fontsize=8)
        fig.tight_layout()
        fig.savefig(f"{PREFIX}_timeseries.png", dpi=110)
        plt.close(fig)

    # ---------------------------------------------------- sea totals
    with Dataset(files[0]) as d:
        has_sea = "dis_sea" in d.variables and "outlet" in d.variables
        outlet = np.asarray(d["outlet"][:]) if has_sea else None
    if has_sea:
        reg = exp.region(g["lon"], g["lat"])
        masks = {r: (reg == r) & (outlet > 0) for r in exp.regions()}
        masks = {r: m for r, m in masks.items() if m.any()}
        tot = sea_totals(files, masks)
        if tot is not None:
            k = 86400 * 365.25 / 1e9
            fig, axs = plt.subplots(1, len(masks), figsize=(7 * len(masks), 4.2),
                                    squeeze=False)
            for ax, sea in zip(axs.ravel(), masks):
                monthly = tot[sea].resample("MS").mean() * k
                running = monthly.rolling(12, center=True).mean()
                ax.plot(monthly.index, monthly.values, color="0.6", lw=0.8,
                        label="monthly mean")
                ax.plot(running.index, running.values, color="blue", lw=2,
                        label="12-month running mean")
                date_axis(ax)
                if sea in LITERATURE:
                    ref, src = LITERATURE[sea]
                    ax.axhline(float(ref), color="red", ls="--",
                               label=f"{src}: {float(ref):.0f}")
                ax.set_title(f"{sea}: river discharge, model mean "
                             f"{tot[sea].mean() * k:.0f} km$^3$/yr", fontsize=10)
                ax.set_ylabel("km$^3$ yr$^{-1}$")
                ax.set_ylim(bottom=0)
                ax.legend(fontsize=8)
            fig.tight_layout()
            fig.savefig(f"{PREFIX}_seas.png", dpi=110)
            plt.close(fig)

    # ---------------------------------------------------- table
    with open(f"{PREFIX}_stations.txt", "w") as f:
        f.write(f"# CHyM period {period}\n")
        f.write("# grdc_id | river | station | GRDC lat lon area | model i j lat lon "
                "area | dist_km | area_ratio | obs years used | mean obs | mean "
                "model | ratio | r_seasonal | r_monthly | KGE | regulated | mean obs JJA "
                "| mean model JJA | ratio JJA\n")
        for st in rows:
            f.write(" | ".join([
                st["id"], st["river"], st["station"],
                f"{st['lat']:.3f} {st['lon']:.3f} {st['area']:.0f}",
                f"{st['i']} {st['j']} {st['mlat']:.3f} {st['mlon']:.3f} {st['marea']:.0f}",
                f"{st['dist']:.1f}", f"{st['area_ratio']:.2f}",
                st["obs_label"], f"{st['clim_o'][0].mean():.1f}",
                f"{st['clim_m'][0].mean():.1f}", f"{st['ratio']:.2f}",
                f"{st['r_seas']:.2f}", f"{st['r_month']:.2f}", f"{st['kge']:.2f}",
                str(st["regulated"]), f"{st['jja_o']:.1f}", f"{st['jja_m']:.1f}",
                f"{st['ratio_jja']:.2f}"]) + "\n")
    print(f"wrote {PREFIX}_climatology.png, {PREFIX}_timeseries.png, "
          f"{PREFIX}_seas.png, {PREFIX}_stations.txt")


if __name__ == "__main__":
    main()
