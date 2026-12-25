"""Daily scores at chosen GRDC stations for several CHyM runs.

usage: daily_compare.py STATIC GRDC_DIR FIRST LAST ID[,ID...] CASE=GLOB [CASE=GLOB ...]
For each station and case: daily correlation, KGE, ratio of the daily
coefficients of variation (model/obs: < 1 smoother than observed) and the
mean ratio, on the days with data in FIRST-LAST.
"""
import glob, os, sys
import numpy as np
from netCDF4 import Dataset
sys.path.insert(0, os.environ.get("CHYM_RUN", "."))
import grdc_plot as gp

stk, gdir, y0, y1, ids = sys.argv[1:6]
cases = [a.split("=", 1) for a in sys.argv[6:]]
ids = [s.strip() for s in ids.split(",")]
with Dataset(stk) as s:
    g = {k: np.asarray(s[k][:], float) for k in ("lon", "lat", "dra", "aer")}
    lus, fdm = np.asarray(s["lus"][:]), np.asarray(s["fdm"][:])
g["routed"] = (lus != 15) & (fdm >= 1) & (fdm <= 8)
st = {s["id"]: s for s in gp.read_grdc(gdir) if s["id"] in ids}
gp.CELL_OVERRIDE = {int(k): tuple(map(int, v.split(":"))) for k, v in (x.split("=") for x in os.environ.get("CELL_OVERRIDE", "").split(",") if x)}
cells = {i: gp.match_cell(st[i], g)[:2] for i in ids if i in st}
series = {c: gp.model_series(sorted(glob.glob(p)), list(cells.values())) for c, p in cases}
print(f"# daily scores {y0}-{y1}: r, KGE, CV model/obs, mean model/obs")
print(f"{'river':10s} {'station':24s} " + " ".join(f"{c:>26s}" for c, _ in cases))
for i in ids:
    if i not in st:
        continue
    o = st[i]["series"][y0:y1]
    out = []
    for c, _ in cases:
        m = series[c][cells[i]][y0:y1]
        j = o.dropna().index.intersection(m.dropna().index)
        if len(j) < 100:
            out.append(f"{'no data':>26s}")
            continue
        k, r = gp.kge(m[j].to_numpy(), o[j].to_numpy())
        cv = (m[j].std() / m[j].mean()) / (o[j].std() / o[j].mean())
        out.append(f"{r:6.2f} {k:6.2f} {cv:6.2f} {m[j].mean() / o[j].mean():6.2f}")
    print(f"{st[i]['river'][:10]:10s} {st[i]['station'][:24]:24s} " + " ".join(out))
