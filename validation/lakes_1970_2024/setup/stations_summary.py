"""Medians of the GRDC station scores of several cases (station tables of
grdc_plot.py), on the stations common to all, with data in the period and a
model/GRDC area ratio within 0.8-1.25.

usage: stations_summary.py TABLE_NAME CASE [CASE ...]   (e.g. Tune_stations.txt)
The first case is the reference of the 'KGE up' count.
"""
import sys
import numpy as np

name, cases = sys.argv[1], sys.argv[2:]


def load(c):
    t = {}
    for l in open(f"{c}/eval/{name}"):
        if l.startswith("#"):
            continue
        f = [x.strip() for x in l.split(" | ")]
        if np.isfinite(float(f[13])) and 0.8 <= float(f[6]) <= 1.25:
            t[f[0]] = (float(f[13]), float(f[10]), float(f[17]), float(f[12]))
    return t


T = {c: load(c) for c in cases}
common = sorted(set.intersection(*[set(t) for t in T.values()]))
print(f"# {name}: {len(common)} stations; medians of the monthly KGE, mean "
      f"ratio, June-August ratio, monthly r; KGE up: stations better than {cases[0]}")
print(f"{'case':14s} {'KGE':>6s} {'ratio':>6s} {'JJA':>6s} {'r':>6s} {'KGE up':>7s}")
for c in cases:
    a = np.array([T[c][s] for s in common])
    up = np.mean(a[:, 0] > np.array([T[cases[0]][s][0] for s in common])) * 100
    print(f"{c:14s} {np.median(a[:, 0]):6.3f} {np.median(a[:, 1]):6.2f} "
          f"{np.median(a[:, 2]):6.2f} {np.median(a[:, 3]):6.2f} "
          + (f"{up:6.0f}%" if c != cases[0] else f"{'-':>7s}"))
