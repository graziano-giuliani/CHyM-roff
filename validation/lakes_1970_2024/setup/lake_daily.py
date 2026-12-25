"""Daily scores of several CHyM runs at the GRDC stations below the lakes.

usage: lake_daily.py STATIC GRDC_DIR LAKES FIRST LAST CASE=GLOB [CASE=GLOB ...]

Stations: GRDC stations of at least MIN_AREA km2 downstream of an active
lake of the table LAKES (cell found as mod_reservoir does), the lake
draining at least MIN_SHARE of the station area. For each station and case:
daily correlation, KGE, ratio of the coefficients of variation (model/obs,
< 1: smoother than observed) and mean ratio, on the days with data; then the
medians over the stations. The first case is the reference of the 'better'
counts.
"""
import glob, os, sys
import numpy as np
from netCDF4 import Dataset
sys.path.insert(0, os.environ.get("CHYM_RUN", "."))
import grdc_plot as gp

MIN_AREA, MIN_SHARE, MIN_DAYS = 500.0, 0.1, 365
IR = np.array([-1, 0, 1, 1, 1, 0, -1, -1, 0])
JR = np.array([1, 1, 1, 0, -1, -1, -1, 0, 0])

stk, gdir, ltab, y0, y1 = sys.argv[1:6]
cases = [a.split("=", 1) for a in sys.argv[6:]]
with Dataset(stk) as s:
    g = {k: np.asarray(s[k][:], float) for k in ("lon", "lat", "dra", "aer")}
    lus, fdm = np.asarray(s["lus"][:]), np.asarray(s["fdm"][:])
g["routed"] = (lus != 15) & (fdm >= 1) & (fdm <= 8)
up = g["dra"] + g["aer"]

# lake cells, as mod_reservoir (area match + 0.02/km within 25 km)
below = {}                                  # cell -> (lake, lake upa)
for line in open(ltab):
    if line.lstrip().startswith("#") or not line.strip():
        continue
    f = line.split()
    name, lo, la, upa = f[0], float(f[1]), float(f[2]), float(f[3])
    d = gp.gc_km(la, lo, g["lat"], g["lon"])
    sc = np.where(g["routed"] & (d <= 25), np.abs(np.log(up / upa)) + 0.02 * d, np.inf)
    j, i = np.unravel_index(np.argmin(sc), sc.shape)
    for _ in range(fdm.size):               # the lake cell and all downstream
        if (j, i) not in below or below[(j, i)][1] < upa:
            below[(j, i)] = (name, upa)
        if not g["routed"][j, i]:
            break
        jj, ii = j + JR[fdm[j, i] - 1], i + IR[fdm[j, i] - 1]
        if lus[jj, ii] == 15 or not (0 <= jj < fdm.shape[0] and 0 <= ii < fdm.shape[1]):
            break
        j, i = jj, ii

sel = []
for st in gp.read_grdc(gdir):
    if not (np.isfinite(st["area"]) and st["area"] >= MIN_AREA):
        continue
    if st["series"][y0:y1].count() < MIN_DAYS:
        continue
    m = gp.match_cell(st, g)
    if m is None:
        continue
    c = (m[0], m[1])
    if c in below and below[c][1] >= MIN_SHARE * up[c]:
        sel.append((st, c, below[c][0]))
print(f"# {len(sel)} GRDC stations below the lakes of {os.path.basename(ltab)} "
      f"(>= {MIN_AREA:g} km2, lake >= {MIN_SHARE:.0%} of the area), {y0}-{y1}")
cells = list(dict.fromkeys(c for _, c, _ in sel))
series = {c: gp.model_series(sorted(glob.glob(p)), cells) for c, p in cases}
print("# per case: daily r, KGE, CV model/obs, mean model/obs")
print(f"{'river':14s} {'station':22s} {'lake':22s} " + " ".join(f"{c:>27s}" for c, _ in cases))
res = {c: [] for c, _ in cases}
for st, cell, lake in sel:
    o = st["series"][y0:y1]
    out, row = [], {}
    for c, _ in cases:
        m = series[c][cell][y0:y1]
        j = o.dropna().index.intersection(m.dropna().index)
        if len(j) < MIN_DAYS or o[j].mean() <= 0 or m[j].mean() <= 0:
            row = None
            break
        k, r = gp.kge(m[j].to_numpy(), o[j].to_numpy())
        cv = (m[j].std() / m[j].mean()) / (o[j].std() / o[j].mean())
        row[c] = (r, k, cv, m[j].mean() / o[j].mean())
    if row is None:
        continue
    for c, _ in cases:
        res[c].append(row[c])
    print(f"{st['river'][:14]:14s} {st['station'][:22]:22s} {lake[:22]:22s} " +
          " ".join(f"{row[c][0]:6.2f} {row[c][1]:6.2f} {row[c][2]:6.2f} {row[c][3]:6.2f}"
                   for c, _ in cases))
ref = cases[0][0]
print(f"\n# medians over {len(res[ref])} stations; |log CV| = median |ln(CV ratio)|; "
      f"KGE up = stations with a KGE higher than {ref}")
print(f"{'case':16s} {'r':>6s} {'KGE':>6s} {'CV':>6s} {'|logCV|':>8s} {'KGE up':>7s}")
for c, _ in cases:
    a = np.array(res[c])
    up_ = np.mean(a[:, 1] > np.array(res[ref])[:, 1]) * 100 if c != ref else np.nan
    print(f"{c:16s} {np.median(a[:, 0]):6.2f} {np.median(a[:, 1]):6.2f} "
          f"{np.median(a[:, 2]):6.2f} {np.median(np.abs(np.log(a[:, 2]))):8.3f} "
          + (f"{up_:6.0f}%" if c != ref else f"{'-':>7s}"))
