#!/usr/bin/env python3
"""
Calibrate the CHyM river velocity with the travel time of the flood waves
between GRDC gauging stations.

In CHyM-roff every cell is a linear store emptied at the velocity v of the
static file (variable alf), so a flood wave takes sum(dx / v) to go from a
station to the next one downstream. The same time is measured in the
observations, as the lag of the largest correlation between the daily
discharge of the two stations. Only the velocity enters: the comparison does
not depend on the runoff data, on their errors or on a model run.

  1. Each GRDC station is placed on the river cell, within --search-km, with
     the upstream area closest to the GRDC catchment (with a small distance
     penalty). Stations with an area error above --max-area-err are dropped.
  2. Pairs: a station and each station downstream of it, on the model
     network, at least --min-km apart and with at least --min-ratio of its
     catchment (otherwise the tributaries in between dominate the signal).
  3. Observed lag: the daily discharge is log-transformed and its 61-day
     running mean is removed, so that only the flood waves are left. The lag
     of the largest correlation, from -3 to 30 days, is refined to a fraction
     of a day with a parabola. Pairs with a correlation below --min-r, or
     with the maximum at the end of the window, are dropped.
  4. Model travel time along the path with the velocity formula of
     hydro2chym.py, for any value of the channel roughness channel_n (or of
     delta, in the old form of the formula); the slope, the drained area and
     the land use are taken from the static file.
  5. channel_n is chosen to fit the observed times. Every river has the same
     weight whatever its number of pairs (weight 1/sqrt(pairs)), so that a
     river with many stations does not decide alone. The fit is repeated
     leaving out one river at a time, to test the other rivers.

The output is the suggested channel_n, a table of the pairs and a figure. Write
the value in the velocity section of the YAML file and run hydro2chym.py
again. See README.md in this directory for the choices to make.

Usage:
  calibrate_velocity.py STATIC_FILE YAML_FILE GRDC [GRDC ...] [options]

GRDC: the netCDF export of the GRDC Data Portal (daily, GRDC-Daily.nc) or
the ASCII daily files (*_Q_Day.Cmd.txt), or directories containing them.
"""

import argparse
import glob
import os
import re
import sys

import numpy as np
import yaml
from netCDF4 import Dataset
from scipy.optimize import minimize_scalar

ERAD = 6371.0
IR = np.array([0, -1, 0, 1, 1, 1, 0, -1, -1])
JR = np.array([0, 1, 1, 1, 0, -1, -1, -1, 0])
OCEAN = 15
LAGS = np.arange(-3, 31)
HIGHPASS = 61                     # days, running mean removed


# ------------------------------------------------------------------ GRDC
def read_grdc(paths):
    """Daily discharge of all stations on one daily time axis."""
    files = []
    for p in paths:
        if os.path.isdir(p):
            files += sorted(glob.glob(os.path.join(p, "*.nc")))
            files += sorted(glob.glob(os.path.join(p, "*_Q_Day.Cmd.txt")))
        else:
            files.append(p)
    st = []
    for f in files:
        if f.endswith(".nc"):
            st += read_netcdf(f)
        else:
            s = read_ascii(f)
            if s:
                st.append(s)
    if not st:
        sys.exit("no GRDC daily data found")
    day0 = min(s["day0"] for s in st)
    ndays = max(s["day0"] + len(s["q"]) for s in st) - day0
    q = np.full((ndays, len(st)), np.nan, np.float32)
    for k, s in enumerate(st):
        q[s["day0"] - day0:s["day0"] - day0 + len(s["q"]), k] = s["q"]
    q[q < 0] = np.nan
    return st, q, day0


def read_netcdf(path):
    with Dataset(path) as d:
        units = d["time"].units.split("since")
        if not units[0].strip().lower().startswith("day"):
            sys.exit(f"{path}: time is not in days")
        base = np.datetime64(units[1].strip()[:10], "D").astype(np.int64)
        t = np.asarray(d["time"][:], np.int64) + base
        if np.any(np.diff(t) != 1):
            sys.exit(f"{path}: not daily data")
        q = np.ma.filled(d["runoff_mean"][:].astype(np.float32), np.nan)
        if q.shape[0] != t.size:
            q = q.T
        if getattr(d["runoff_mean"], "units", "m3/s").replace(" ", "") not in (
                "m3/s", "m3s-1"):
            sys.exit(f"{path}: discharge not in m3/s")
        out = []
        for k in range(q.shape[1]):
            out.append(dict(id=int(d["id"][k]), river=str(d["river_name"][k]),
                            station=str(d["station_name"][k]),
                            lon=float(d["geo_x"][k]), lat=float(d["geo_y"][k]),
                            area=float(d["area"][k]), day0=int(t[0]),
                            q=q[:, k]))
    return out


def read_ascii(path):
    meta, days, vals = {}, [], []
    keys = {"GRDC-No.": "id", "River": "river", "Station": "station",
            "Latitude (DD)": "lat", "Longitude (DD)": "lon",
            "Catchment area": "area"}
    with open(path, encoding="latin-1") as f:
        for line in f:
            if line.startswith("#"):
                for k, v in keys.items():
                    if line[1:].strip().startswith(k):
                        meta[v] = line.split(":", 1)[1].strip()
                continue
            m = re.match(r"\s*(\d{4}-\d{2}-\d{2})\s*;[^;]*;\s*([-\d.eE+]+)", line)
            if m:
                days.append(np.datetime64(m.group(1), "D").astype(np.int64))
                vals.append(float(m.group(2)))
    if not days or "lat" not in meta:
        return None
    days = np.array(days)
    q = np.full(days.max() - days.min() + 1, np.nan, np.float32)
    q[days - days.min()] = vals
    num = lambda x: float(re.findall(r"[-\d.]+", x)[0])
    return dict(id=int(meta.get("id", 0)), river=meta.get("river", "?"),
                station=meta.get("station", "?"), lon=num(meta["lon"]),
                lat=num(meta["lat"]), area=num(meta.get("area", "nan")),
                day0=int(days.min()), q=q)


# ----------------------------------------------------------------- model
def gc_km(lat1, lon1, lat2, lon2):
    p1, p2 = np.radians(lat1), np.radians(lat2)
    a = (np.sin((p2 - p1) / 2) ** 2 +
         np.cos(p1) * np.cos(p2) * np.sin(np.radians(lon2 - lon1) / 2) ** 2)
    return 2 * ERAD * np.arcsin(np.sqrt(np.minimum(a, 1.0)))


def read_static(path):
    with Dataset(path) as d:
        g = {v: np.asarray(d[v][:], float) for v in
             ("lon", "lat", "fdm", "lus", "dra", "aer", "acc", "alf")}
        g["manning"] = np.asarray(d["manning"][:], float)
    ny, nx = g["fdm"].shape
    fdm = g["fdm"].astype(int)
    routed = (g["lus"] != OCEAN) & (fdm >= 1) & (fdm <= 8)
    f = np.where(routed, fdm, 0).ravel()
    nxt = np.arange(ny * nx) + JR[f] * nx + IR[f]
    nxt[~routed.ravel()] = -1
    lat, lon = g["lat"].ravel(), g["lon"].ravel()
    t = np.maximum(nxt, 0)
    g["dx"] = np.where(nxt >= 0, gc_km(lat, lon, lat[t], lon[t]) * 1e3, 0.0)
    g["nxt"], g["routed"] = nxt, routed
    g["up"] = (g["dra"] + g["aer"]).ravel()
    return g


class Velocity:
    """The velocity formula of hydro2chym.py on the cells of the paths, as a
    function of the river parameter: channel_n, or delta in the old form."""

    def __init__(self, p, g, cells):
        self.p = p
        lus = g["lus"].ravel()[cells].astype(int)
        self.m = g["manning"][lus - 1] * float(p.get("hillslope_factor", 1.0))
        self.s = g["acc"].ravel()[cells]
        self.x = np.minimum(g["up"][cells] / p["min_area"], 1.0)
        self.r = (p["alpha"] + p["beta"] *
                  np.maximum(g["up"][cells], p["min_area"]) ** p["gamma"])
        self.vmax = float(p["max_velocity"]) if p.get("max_velocity") else np.inf
        self.name = "channel_n" if "channel_n" in p else "delta"
        self.value = float(p[self.name])

    def __call__(self, c):
        if self.name == "channel_n":
            inv_n = (1 - self.x) / self.m + self.x / c
        else:
            inv_n = (1 + (c - 1) * self.x) / self.m
        v = np.sqrt(self.s) * self.r ** (2 / 3) * inv_n
        return np.minimum(v, self.vmax)


# ------------------------------------------------------------------ lags
def highpass(q):
    x = np.log(np.maximum(q.astype(float), 1e-3))
    x[~np.isfinite(q)] = np.nan
    ok = np.isfinite(x)
    c = np.convolve(np.where(ok, x, 0), np.ones(HIGHPASS), "same")
    n = np.convolve(ok.astype(float), np.ones(HIGHPASS), "same")
    mean = np.where(n >= 0.75 * HIGHPASS, c / np.maximum(n, 1), np.nan)
    return x - mean


def wave_lag(a, b, min_days):
    """Lag (days) of b behind a, correlation, number of days used."""
    r = np.full(LAGS.size, np.nan)
    used = 0
    for k, lag in enumerate(LAGS):
        u, v = (a[:a.size - lag], b[lag:]) if lag >= 0 else (a[-lag:], b[:lag])
        m = np.isfinite(u) & np.isfinite(v)
        if m.sum() >= min_days:
            r[k] = np.corrcoef(u[m], v[m])[0, 1]
            used = max(used, int(m.sum()))
    if np.all(np.isnan(r)):
        return np.nan, np.nan, 0
    k = int(np.nanargmax(r))
    if k == 0 or k == LAGS.size - 1 or np.isnan(r[k - 1]) or np.isnan(r[k + 1]):
        return np.nan, r[k], used
    y0, y1, y2 = r[k - 1:k + 2]
    den = y0 - 2 * y1 + y2
    return LAGS[k] + (0.5 * (y0 - y2) / den if den < 0 else 0.0), y1, used


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0],
                                 formatter_class=argparse.RawTextHelpFormatter)
    ap.add_argument("static", help="CHyM static file from hydro2chym.py")
    ap.add_argument("config", help="the YAML file used to create it")
    ap.add_argument("grdc", nargs="+", help="GRDC daily files or directories")
    ap.add_argument("--search-km", type=float, default=25.0)
    ap.add_argument("--max-area-err", type=float, default=0.10)
    ap.add_argument("--min-area", type=float, default=300.0,
                    help="smallest GRDC catchment, km2")
    ap.add_argument("--min-km", type=float, default=40.0)
    ap.add_argument("--min-ratio", type=float, default=0.5)
    ap.add_argument("--min-r", type=float, default=0.75)
    ap.add_argument("--min-days", type=int, default=1000)
    ap.add_argument("--period", nargs=2, type=int, metavar=("FIRST", "LAST"),
                    help="years of observations used (default: all)")
    ap.add_argument("--exclude", default="",
                    help="comma-separated GRDC river names to leave out")
    ap.add_argument("--prefix", default="calibration")
    a = ap.parse_args()

    p = yaml.safe_load(open(a.config))["velocity"]
    g = read_static(a.static)
    vel = Velocity(p, g, np.flatnonzero(g["routed"].ravel()))
    check = vel(vel.value)
    file_v = g["alf"].ravel()[g["routed"].ravel()]
    err = np.max(np.abs(check / np.maximum(file_v, 1e-6) - 1))
    if err > 1e-3:
        sys.exit(f"the velocity of {a.static} does not follow the parameters "
                 f"of {a.config} (relative difference {err:.2g}): give the "
                 "YAML file used to create it")

    st, q, day0 = read_grdc(a.grdc)
    if a.period:
        d1 = np.datetime64(f"{a.period[0]}-01-01", "D").astype(np.int64) - day0
        d2 = np.datetime64(f"{a.period[1] + 1}-01-01", "D").astype(np.int64) - day0
        q = q[max(d1, 0):max(d2, 0)]
    excl = {x.strip().upper() for x in a.exclude.split(",") if x.strip()}
    print(f"{len(st)} GRDC stations read")

    # 1. stations on the network
    lat, lon, up = g["lat"].ravel(), g["lon"].ravel(), g["up"]
    routed = g["routed"].ravel()
    at = {}
    for k, s in enumerate(st):
        s["k"] = k
        if not (s["area"] >= a.min_area) or s["river"].upper() in excl:
            continue
        d = gc_km(s["lat"], s["lon"], lat, lon)
        cand = (d <= a.search_km) & routed
        if not cand.any():
            continue
        score = np.where(cand, np.abs(np.log(np.where(cand, up, 1) / s["area"]))
                         + 0.02 * d, np.inf)
        c = int(np.argmin(score))
        if abs(up[c] / s["area"] - 1) <= a.max_area_err:
            s["cell"] = c
            at.setdefault(c, []).append(s)
    placed = [s for s in st if "cell" in s]
    print(f"{len(placed)} stations placed on the network within "
          f"{100 * a.max_area_err:.0f}% of the GRDC area")

    # 2-3. pairs and observed lags
    hp = {}
    pairs = []
    nxt, dx = g["nxt"], g["dx"]
    for s in placed:
        c, length, path = s["cell"], 0.0, []
        while nxt[c] >= 0 and length < 3.0e6:
            path.append(c)
            length += dx[c]
            c = nxt[c]
            for t in at.get(c, []):
                if (s["area"] / t["area"] < a.min_ratio or
                        length < a.min_km * 1e3):
                    continue
                for x in (s, t):
                    if x["k"] not in hp:
                        hp[x["k"]] = highpass(q[:, x["k"]])
                lag, r, n = wave_lag(hp[s["k"]], hp[t["k"]], a.min_days)
                if np.isfinite(lag) and r >= a.min_r:
                    pairs.append(dict(a=s, b=t, km=length / 1e3, obs=lag, r=r,
                                      years=n / 365.25, path=np.array(path)))
    if not pairs:
        sys.exit("no usable pair of stations")
    rivers = sorted({x["a"]["river"].upper() for x in pairs})
    print(f"{len(pairs)} pairs of stations on {len(rivers)} rivers")

    # 4-5. model travel time and fit of delta
    cells = np.concatenate([x["path"] for x in pairs])
    own = np.repeat(np.arange(len(pairs)), [x["path"].size for x in pairs])
    vel = Velocity(p, g, cells)
    dxc = dx[cells]
    travel = lambda c: np.bincount(own, dxc / vel(c), len(pairs)) / 86400
    name, now = vel.name, vel.value
    # the search is on log(c): delta from 1 to 200, channel_n 0.001 to 0.2
    bounds = (0.0, np.log(200.0)) if name == "delta" else (np.log(1e-3),
                                                          np.log(0.2))
    obs = np.array([x["obs"] for x in pairs])
    river = np.array([x["a"]["river"].upper() for x in pairs])
    count = {r: (river == r).sum() for r in rivers}
    w = np.array([1 / np.sqrt(count[r]) for r in river])
    # error of a lag: half a day (daily data) plus 15% of the lag
    sig = np.sqrt(0.5 ** 2 + (0.15 * obs) ** 2)

    def cost(logc, sel):
        e = (travel(np.exp(logc)) - obs)[sel] * w[sel] / sig[sel]
        return np.sum(2 * (np.sqrt(1 + e ** 2) - 1))      # robust (soft L1)

    def fit(sel):
        return np.exp(minimize_scalar(cost, bounds=bounds, args=(sel,),
                                      method="bounded").x)

    allp = np.ones(len(pairs), bool)
    best = fit(allp)
    t0, t1 = travel(now), travel(best)
    out = np.zeros(len(pairs))
    for r in rivers:
        sel = river == r
        out[sel] = travel(fit(~sel))[sel] - obs[sel]
    rms = lambda e: np.sqrt(np.average(e ** 2, weights=w ** 2))

    print(f"\n{name} in {os.path.basename(a.config)}: {now:.4g}   "
          f"travel time error {rms(t0 - obs):.2f} days")
    print(f"best {name}: {best:.4g}   travel time error {rms(t1 - obs):.2f} "
          f"days, {rms(out):.2f} on the rivers left out of the fit")
    if min(abs(np.log(best) - b) for b in bounds) < 0.01:
        print(f"WARNING: {name} at the limit of the search: check the slopes")
    capped = np.mean(vel(best) >= vel.vmax) * 100
    print(f"cells of the paths at max_velocity with the best {name}: "
          f"{capped:.0f}%")

    print("\nsum of the travel times by river (days): observed, model with "
          f"the present and the best {name}")
    print(f"{'river':28s} {'pairs':>5s} {'obs':>7s} {'now':>7s} {'best':>7s}")
    for r in sorted(rivers, key=lambda r: -count[r]):
        s = river == r
        print(f"{r[:28]:28s} {count[r]:5d} {obs[s].sum():7.1f} "
              f"{t0[s].sum():7.1f} {t1[s].sum():7.1f}")
    area = np.sqrt([x["a"]["area"] * x["b"]["area"] for x in pairs])
    print("\nby catchment size (a trend here says gamma, beta or the slopes "
          "need work):")
    for lo, hi in ((0, 1e4), (1e4, 1e5), (1e5, 1e9)):
        s = (area >= lo) & (area < hi)
        if s.any():
            print(f"  {lo:>8.0f} - {hi:<10.0f} km2: {s.sum():4d} pairs, "
                  f"model/observed {t1[s].sum() / obs[s].sum():.2f}")

    with open(f"{a.prefix}_pairs.txt", "w") as f:
        f.write(f"# {name} in the YAML file {now:.4g}, best {best:.4g}\n"
                "# river | upstream station | downstream station | GRDC areas "
                "km2 | km | years | r | observed lag d | model now d | "
                "model best d\n")
        for x, a0, a1 in zip(pairs, t0, t1):
            f.write(f"{x['a']['river']} | {x['a']['station']} | "
                    f"{x['b']['station']} | {x['a']['area']:.0f} "
                    f"{x['b']['area']:.0f} | {x['km']:.0f} | {x['years']:.0f} | "
                    f"{x['r']:.2f} | {x['obs']:.2f} | {a0:.2f} | {a1:.2f}\n")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(6.5, 6))
    top = max(obs.max(), t0.max(), t1.max()) * 1.1
    ax.scatter(obs, t0, s=14, c="0.6", label=f"{name} {now:.4g} (YAML)")
    ax.scatter(obs, t1, s=14, c="tab:blue", label=f"{name} {best:.4g} (best)")
    ax.plot([0, top], [0, top], "k--", lw=0.8)
    ax.set_xlim(-1, top)
    ax.set_ylim(0, top)
    ax.set_xlabel("observed wave travel time (days)")
    ax.set_ylabel("CHyM travel time (days)")
    ax.set_title(f"{len(pairs)} pairs of GRDC stations, {len(rivers)} rivers")
    ax.legend()
    fig.tight_layout()
    fig.savefig(f"{a.prefix}_travel_time.png", dpi=110)
    print(f"\nwrote {a.prefix}_pairs.txt and {a.prefix}_travel_time.png")


if __name__ == "__main__":
    main()
