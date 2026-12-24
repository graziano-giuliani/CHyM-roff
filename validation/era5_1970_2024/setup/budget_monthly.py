"""Monthly means of the daily CHyM budget lines of a run log (m3/s)."""
import sys, datetime as dt
import numpy as np
log, out = sys.argv[1], sys.argv[2]
hdr = None
rows = []
for l in open(log):
    if l.startswith(" CHYM - Budget (m3/s):") and hdr is None:
        hdr = l.split(":", 1)[1].split()
    if l.startswith(" CHYM - Budget        :"):
        rows.append(l.split(":", 1)[1].split())
b = np.array(rows, dtype=float)
d0 = dt.date(1970, 1, 1)
key = np.array([(d0 + dt.timedelta(k)).year * 100 + (d0 + dt.timedelta(k)).month
                for k in range(len(b))])
with open(out, "w") as f:
    f.write(f"# monthly mean of the daily domain budget (m3/s) of {sys.argv[3]}\n")
    f.write("#  year mon " + " ".join(f"{h:>10s}" for h in hdr) + "\n")
    for k in np.unique(key):
        m = b[key == k].mean(0)
        f.write(f"{k // 100:6d} {k % 100:3d} " + " ".join(f"{x:10.1f}" for x in m) + "\n")
