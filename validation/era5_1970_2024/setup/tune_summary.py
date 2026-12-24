"""Compare the GRDC station scores of the test cases (Tune_stations.txt).

Stations where irrigation matters: the June-August flow of the run at
irrfrac 1.0 differs by more than 5% from the run without irrigation.
"""
import sys
import numpy as np
root = sys.argv[1]
CASES = ["nodams", "dams", "irr025", "irr050", "irr075", "irr100",
         "dams_irr025", "dams_irr050", "dams_irr075", "dams_irr100"]

def load(c):
    t = {}
    for l in open(f"{root}/{c}/eval/Tune_stations.txt"):
        if l.startswith("#"):
            continue
        f = [x.strip() for x in l.split(" | ")]
        ar = float(f[6])
        if not np.isfinite(float(f[13])) or not (0.8 <= ar <= 1.25):
            continue   # no overlap with 1972-2024, or a poor area match
        t[f[0]] = dict(river=f[1], station=f[2], ratio=float(f[10]),
                       kge=float(f[13]), jja=float(f[17]), mjja=float(f[16]),
                       ojja=float(f[15]))
    return t

T = {c: load(c) for c in CASES}
common = sorted(set.intersection(*[set(t) for t in T.values()]))
aff = {"": [s for s in common
            if abs(T["irr100"][s]["mjja"] / max(T["nodams"][s]["mjja"], 1e-6) - 1) > 0.05]}
print(f"# GRDC stations with data 1972-2024 and area ratio 0.8-1.25: {len(common)};"
      f" affected by irrigation (JJA change > 5% at irrfrac 1.0): {len(aff[''])}")
print("# medians; |log JJA| = median of |ln(model/obs)| of the June-August mean "
      "(0 = perfect); JJA bias = median model/obs June-August")
print(f"{'case':12s} | {'all: KGE':>8s} {'ratio':>6s} {'JJA':>6s} {'|logJJA|':>8s} | "
      f"{'irrig.: KGE':>11s} {'ratio':>6s} {'JJA':>6s} {'|logJJA|':>8s} {'KGE up %':>8s}")
for c in CASES:
    out = [f"{c:12s} |"]
    for sel in (common, aff[""]):
        k = np.array([T[c][s]["kge"] for s in sel])
        r = np.array([T[c][s]["ratio"] for s in sel])
        j = np.array([T[c][s]["jja"] for s in sel])
        lj = np.abs(np.log(np.clip(j, 1e-3, None)))
        out.append(f"{np.median(k):8.3f} {np.median(r):6.2f} {np.median(j):6.2f} "
                   f"{np.median(lj):8.3f}")
    ref = "dams" if c.startswith("dams") else "nodams"
    better = np.mean([T[c][s]["kge"] > T[ref][s]["kge"] for s in aff[""]]) * 100
    out[-1] += f" {better:11.0f}" if c != ref else f" {'-':>11s}"
    print(out[0], out[1], "|", out[2])
print("\n# affected stations, JJA model/obs per case (nodams dams irr025..100 dams_irr025..100)")
for s in sorted(aff[""], key=lambda s: -T["nodams"][s]["ojja"])[:40]:
    print(f"{T['nodams'][s]['river'][:18]:18s} {T['nodams'][s]['station'][:18]:18s} "
          f"obsJJA {T['nodams'][s]['ojja']:8.1f} " +
          " ".join(f"{T[c][s]['jja']:5.2f}" for c in CASES))
