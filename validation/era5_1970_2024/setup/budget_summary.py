"""Summarise the daily CHyM budget lines of the test cases (m3/s, 1972-2024).

usage: budget_summary.py ROOT [FIRST [CASE ...]]
"""
import sys, datetime as dt
import numpy as np
CASES = ["nodams", "dams", "irr025", "irr050", "irr075", "irr100",
         "dams_irr025", "dams_irr050", "dams_irr075", "dams_irr100"]
COLS = ["runoff_in", "to_sea", "out_catch", "sinks", "irrigat", "created",
        "dSdt", "residual", "reservoir", "irr_unmet"]
root, first = sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 1972
if len(sys.argv) > 3:                      # cases given on the command line
    CASES = sys.argv[3:]
out = []
out.append(f"# CHyM-roff 1970-2024 ERA5 test, daily budget of the whole domain, "
           f"means {first}-2024 in m3/s (km3/yr = m3/s x 0.03156)")
out.append("# reservoir = reservoir evaporation; irr_unmet = consumption not "
           "available in the rivers; JJA = June-August")
hdr = (f"{'case':12s} {'runoff_in':>10s} {'to_sea':>9s} {'irrigat':>8s} "
       f"{'irr_unmet':>9s} {'met %':>6s} {'res_evap':>8s} {'|resid|max':>10s} "
       f"{'to_sea JJA':>10s} {'irr JJA':>8s} {'unmet JJA':>9s} {'met JJA %':>9s}")
out.append(hdr)
for c in CASES:
    rows = [l.split(":", 1)[1].split() for l in open(f"{root}/{c}/log")
            if l.startswith(" CHYM - Budget        :")]
    b = np.array(rows, dtype=float)
    d0 = dt.date(1970, 1, 1)
    days = [d0 + dt.timedelta(k) for k in range(len(b))]
    yr = np.array([d.year for d in days]); mo = np.array([d.month for d in days])
    sel = yr >= first; jja = sel & np.isin(mo, [6, 7, 8])
    m = dict(zip(COLS, b[sel].mean(0))); j = dict(zip(COLS, b[jja].mean(0)))
    dem, demj = m["irrigat"] + m["irr_unmet"], j["irrigat"] + j["irr_unmet"]
    met = 100 * m["irrigat"] / dem if dem > 0 else np.nan
    metj = 100 * j["irrigat"] / demj if demj > 0 else np.nan
    out.append(f"{c:12s} {m['runoff_in']:10.1f} {m['to_sea']:9.1f} "
               f"{m['irrigat']:8.1f} {m['irr_unmet']:9.1f} {met:6.1f} "
               f"{m['reservoir']:8.1f} {np.abs(b[:, 7]).max():10.1f} "
               f"{j['to_sea']:10.1f} {j['irrigat']:8.1f} {j['irr_unmet']:9.1f} "
               f"{metj:9.1f}")
print("\n".join(out))
