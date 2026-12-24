#!/usr/bin/env python3
"""
Build the CHyM static file (chym_stk.nc) directly from HydroSHEDS.

The river network is not derived from a coarse DEM: the 15" HydroSHEDS flow
directions are coarsened to a regular lat-lon grid whose cells are an exact
number of pixels.

  1. Keep the pixels which drain into the requested seas.
  2. Cell mask: 1 sea, 2 land in the basins, 0 anything else.
  3. Each land cell gets an outlet pixel: the one with the largest upstream
     area among the streams which really cross the cell.
  4. The flow is followed on the pixels from each outlet to the next one, and
     this gives the cell flow direction. When the next outlet is not in a
     neighbour cell, a short path is searched, larger rivers first.
  5. Slope along the river from the pixel elevations, over a reach long
     enough for the DEM errors; drainage area, Manning velocity and runoff
     time as needed by CHyM.

Usage: hydro2chym.py ../experiments/med.yaml

The configuration is the experiment file (experiments/<name>.yaml, see
experiments/template.yaml): this program reads its river grid keys and
ignores the sections of the other tools.
"""

import heapq
import os
import sys
import time

import numba as nb
import numpy as np
import rasterio
import yaml
from netCDF4 import Dataset
from rasterio.windows import Window
from scipy import ndimage

ERAD = 6371.0           # km, as in CHyM
PPD = 240               # HydroSHEDS 15" pixels per degree
OCEAN, IWATER = 15, 14    # land use classes
WATER = (14, 100)         # inland water classes of the land use map
LNTYPES = 110
MINSLOPE = 1.0e-5
MINSEA = 5000           # pixels, smaller water bodies are not a sea
MAXINLAND = 60          # pixels, largest distance of a sea outlet from the sea
SEARCH = 6              # cells, radius of the path search
# CHyM directions 1-8 on (j northward, i eastward)
IR = np.array([0, -1, 0, 1, 1, 1, 0, -1, -1])
JR = np.array([0, 1, 1, 1, 0, -1, -1, -1, 0])

T0 = time.time()


def log(*a):
    print(f"[{time.time() - T0:6.1f}s]", *a, flush=True)


# ------------------------------------------------------------ pixel kernels
@nb.njit(cache=True)
def pixel_downstream(d8):
    """Flat index of the next pixel; -1 no data, -2 terminal, -3 off window."""
    ny, nx = d8.shape
    nxt = np.empty(ny * nx, np.int32)
    for j in range(ny):
        for i in range(nx):
            c = d8[j, i]
            k = j * nx + i
            if c == 255:
                nxt[k] = -1
                continue
            if c == 0:
                nxt[k] = -2
                continue
            di = 1 if c in (1, 2, 128) else (-1 if c in (8, 16, 32) else 0)
            dj = 1 if c in (2, 4, 8) else (-1 if c in (32, 64, 128) else 0)
            jj, ii = j + dj, i + di
            inside = 0 <= jj < ny and 0 <= ii < nx
            nxt[k] = jj * nx + ii if inside else -3
    return nxt


@nb.njit(cache=True)
def basin_order(nxt, wet):
    """Pixels draining to the sea outlets wet, upstream to downstream."""
    n = nxt.size
    state = np.zeros(n, np.int8)        # 0 unknown, 1 in, 2 out
    path = np.empty(n, np.int32)
    for k0 in range(n):
        if state[k0] or nxt[k0] == -1:
            continue
        m, k = 0, k0
        while nxt[k] >= 0 and state[k] == 0:
            path[m] = k
            m += 1
            k = nxt[k]
        if state[k] == 0:
            state[k] = 1 if nxt[k] == -2 and wet[k] else 2
        for q in range(m):
            state[path[q]] = state[k]
    inside = state == 1
    deg = np.zeros(n, np.int8)
    for k in range(n):
        if inside[k] and nxt[k] >= 0:
            deg[nxt[k]] += 1
    order = path
    m = 0
    for k in range(n):
        if inside[k] and deg[k] == 0:
            order[m] = k
            m += 1
    q = 0
    while q < m:
        t = nxt[order[q]]
        q += 1
        if t >= 0:
            deg[t] -= 1
            if deg[t] == 0:
                order[m] = t
                m += 1
    return inside, order[:m].copy()


@nb.njit(cache=True)
def pixel_fields(nxt, order, dem, area, nx):
    """Upstream area and count, steps to the sea, monotone elevation."""
    n = nxt.size
    upa = np.zeros(n)
    cnt = np.zeros(n, np.int32)
    steps = np.zeros(n, np.int32)
    low = dem.astype(np.float32)        # carved: never above any upstream
    for q in range(order.size):
        k = order[q]
        upa[k] += area[k // nx]
        cnt[k] += 1
        t = nxt[k]
        if t >= 0:
            upa[t] += upa[k]
            cnt[t] += cnt[k]
            low[t] = min(low[t], low[k])
    high = dem.astype(np.float32)       # filled: never below any downstream
    for q in range(order.size - 1, -1, -1):
        k = order[q]
        t = nxt[k]
        if t >= 0:
            steps[k] = steps[t] + 1
            high[k] = max(high[k], high[t])
    for q in range(order.size):
        k = order[q]
        low[k] = 0.5 * (low[k] + high[k])
    return upa, cnt, steps, low


@nb.njit(cache=True)
def count_pixels(sea, inside, f, nx):
    ny = inside.size // nx
    nsea = np.zeros((ny // f, nx // f), np.int32)
    nin = np.zeros((ny // f, nx // f), np.int32)
    for j in range(ny):
        for i in range(nx):
            nsea[j // f, i // f] += sea[j, i]
            nin[j // f, i // f] += inside[j * nx + i]
    return nsea, nin


# ------------------------------------------------------------- cell kernels
@nb.njit(cache=True)
def choose_outlets(nxt, inside, upa, order, msk, f, nx, minlen):
    """Outlet pixel of each land cell: largest stream crossing the cell for
    at least minlen pixels, or simply the largest if there is none."""
    n = nxt.size
    cnx = nx // f
    run = np.zeros(n, np.int16)         # longest path inside the cell
    nc = msk.size
    best = np.full(nc, -1, np.int32)
    anyp = np.full(nc, -1, np.int32)
    for q in range(order.size):
        k = order[q]
        run[k] += 1
        c = (k // nx // f) * cnx + (k % nx) // f
        t = nxt[k]
        if t >= 0 and (t // nx // f) * cnx + (t % nx) // f == c:
            run[t] = max(run[t], run[k])
            continue
        if msk[c] != 2:
            continue
        if anyp[c] < 0 or upa[k] > upa[anyp[c]]:
            anyp[c] = k
        if run[k] >= minlen and (best[c] < 0 or upa[k] > upa[best[c]]):
            best[c] = k
    return np.where(best >= 0, best, anyp)


@nb.njit(cache=True)
def follow(nxt, outlet, msk, f, nx):
    """Next cell when the flow reaches a neighbour; -1 if unresolved."""
    cnx = nx // f
    res = np.full(msk.size, -1, np.int32)
    for c in range(msk.size):
        if msk[c] != 2:
            continue
        k = nxt[outlet[c]]
        while k >= 0:
            d = (k // nx // f) * cnx + (k % nx) // f
            if msk[d] == 1 or (msk[d] == 2 and outlet[d] == k):
                if abs(d // cnx - c // cnx) <= 1 and abs(d % cnx - c % cnx) <= 1:
                    res[c] = d
                break
            k = nxt[k]
    return res


@nb.njit(cache=True)
def pixel_step(a, b, dxp, dyp, nx):
    """Distance in km from pixel a to its neighbour b."""
    dj, di = b // nx - a // nx, b % nx - a % nx
    return np.sqrt((dj * dyp) ** 2 + (di * dxp[a // nx]) ** 2)


@nb.njit(cache=True)
def main_stem(nxt, upa, order):
    """Upstream pixel with the largest area, -1 at the springs."""
    up = np.full(nxt.size, -1, np.int32)
    for k in order:
        t = nxt[k]
        if t >= 0 and (up[t] < 0 or upa[k] > upa[up[t]]):
            up[t] = k
    return up


@nb.njit(cache=True)
def river_slope(nxt, up, upa, outlet, z, dxp, dyp, minlen, drop, maxlen,
                minslope, nx):
    """Slope along the river around the outlet pixel. The reach is extended
    downstream and upstream (on the main stem, while it keeps at least half
    of the upstream area) until the drop is at least `drop` m or the length
    is `maxlen` km. Downstream it is at least `minlen` km, the cell size.
    On the large rivers the drop is a few cm per km, and only a long reach
    is above the errors of the DEM."""
    res = np.zeros(outlet.size)
    for c in range(outlet.size):
        d = u = outlet[c]
        if d < 0:
            continue
        big = 0.5 * upa[d]
        ld = lu = 0.0
        while ld < minlen or (z[u] - z[d] < drop and ld + lu < maxlen):
            down = nxt[d] >= 0
            upok = ld >= minlen and up[u] >= 0 and upa[up[u]] >= big
            if down and (ld <= lu or ld < minlen or not upok):
                t = nxt[d]
                ld += pixel_step(d, t, dxp, dyp, nx)
                d = t
            elif upok:
                t = up[u]
                lu += pixel_step(t, u, dxp, dyp, nx)
                u = t
            else:
                break
        if ld + lu > 0.0:
            res[c] = (z[u] - z[d]) / ((ld + lu) * 1000.0)
        res[c] = max(res[c], minslope)
    return res


@nb.njit(cache=True)
def accumulate(nextc, w):
    """Sum of w over the upstream cells, this one included; order; loops."""
    n = nextc.size
    deg = np.zeros(n, np.int32)
    for c in range(n):
        if nextc[c] >= 0:
            deg[nextc[c]] += 1
    acc = w.copy()
    order = np.empty(n, np.int32)
    m = 0
    for c in range(n):
        if deg[c] == 0:
            order[m] = c
            m += 1
    q = 0
    while q < m:
        t = nextc[order[q]]
        if t >= 0:
            acc[t] += acc[order[q]]
            deg[t] -= 1
            if deg[t] == 0:
                order[m] = t
                m += 1
        q += 1
    return acc, order[:m], n - m


@nb.njit(cache=True)
def count_classes(luc, jr, ir, ny, nx, nclass):
    """Pixels of each class; jr, ir: cell of each input row and column."""
    count = np.zeros((ny, nx, nclass + 1), np.int32)
    for j in range(luc.shape[0]):
        for i in range(luc.shape[1]):
            if 0 <= jr[j] < ny and 0 <= ir[i] < nx and luc[j, i] <= nclass:
                count[jr[j], ir[i], luc[j, i]] += 1
    return count


# ------------------------------------------------------- unresolved outlets
def resolve(nextc, nxt, outlet, msk, upa, steps, f, nx):
    """Connect the cells whose next outlet is not in a neighbour cell."""
    cny, cnx = msk.size // (nx // f), nx // f
    land = msk == 2
    cupa = np.where(land, upa[np.maximum(outlet, 0)], 0.0)
    csteps = np.where(land, steps[np.maximum(outlet, 0)], 0)
    todo = np.flatnonzero(land & (nextc < 0))
    todo = todo[np.argsort(-cupa[todo])]
    claimed = np.zeros(msk.size, bool)
    stats = dict(path=0, neighbour=0, sea=0, failed=0)

    def neighbours(c):
        j, i = divmod(c, cnx)
        for dj in (-1, 0, 1):
            for di in (-1, 0, 1):
                if (dj or di) and 0 <= j + dj < cny and 0 <= i + di < cnx:
                    yield c + dj * cnx + di, np.hypot(dj, di)

    def reaches(c, stop):
        """Does the present cell network bring c to stop?"""
        for _ in range(msk.size):
            if c == stop:
                return True
            c = nextc[c]
            if c < 0:
                return False
        return True

    for c in todo:
        if nextc[c] >= 0:               # connected by a larger river
            continue
        cj, ci = divmod(c, cnx)
        near = lambda d: max(abs(d // cnx - cj), abs(d % cnx - ci)) <= SEARCH
        # cells crossed by the true river, and those whose outlet is on it
        river, goals = {}, {}
        k = outlet[c]
        while k >= 0:
            d = (k // nx // f) * cnx + (k % nx) // f
            if not near(d):
                break
            river.setdefault(d, len(river))
            if d != c and (msk[d] == 1 or (land[d] and outlet[d] == k)):
                goals.setdefault(d, len(river))
            last, k = d, nxt[k]
        if k < 0:                       # the mouth is here: any sea cell
            lj, li = divmod(last, cnx)
            for dj in range(-2, 3):
                for di in range(-2, 3):
                    d = (lj + dj) * cnx + li + di
                    if 0 <= lj + dj < cny and 0 <= li + di < cnx and msk[d] == 1:
                        goals.setdefault(d, len(river) + abs(dj) + abs(di))
        # Dijkstra through smaller streams, preferring the true river cells
        best, prev, heap, found = {c: 0.0}, {}, [(0.0, c)], None
        while heap and goals:
            cost, a = heapq.heappop(heap)
            if cost > best[a]:
                continue
            if a in goals and a != c:
                if msk[a] == 1 or not reaches(a, c):
                    found = a
                    break
                continue
            for d, step in neighbours(a):
                if not near(d) or msk[d] == 0 or d == c:
                    continue
                w = step
                if d in goals:
                    w += 0.2 * goals[d]
                elif msk[d] == 1 or claimed[d] or cupa[d] >= cupa[c]:
                    continue
                else:                   # price of the stream taken over
                    w += 10.0 * cupa[d] / cupa[c]
                    w += 0.0 if d in river else 1.0
                if cost + w < best.get(d, np.inf):
                    best[d], prev[d] = cost + w, a
                    heapq.heappush(heap, (cost + w, d))
        if found is not None:
            path = [found]
            while path[-1] != c:
                path.append(prev[path[-1]])
            path.reverse()
            old = {a: nextc[a] for a in path[:-1]}
            for a, b in zip(path[:-1], path[1:]):
                nextc[a] = b
            if msk[found] == 1 or not reaches(found, c):
                claimed[path[:-1]] = True
                # these cells now carry the river of c: slope, true area
                outlet[path[:-1]] = outlet[c]
                cupa[path[:-1]] = cupa[c]
                stats['path'] += 1
                continue
            for a, b in old.items():
                nextc[a] = b
        # otherwise: the neighbour nearest to the sea along its own river
        cand = [d for d, _ in neighbours(c) if land[d] and nextc[d] >= 0
                and csteps[d] < csteps[c] and not reaches(d, c)]
        wet = [d for d, _ in neighbours(c) if msk[d] == 1]
        if wet:
            nextc[c] = wet[0]
            stats['sea'] += 1
        elif cand:
            nextc[c] = min(cand, key=lambda d: (river.get(d, 99), -cupa[d]))
            stats['neighbour'] += 1
        else:
            # last resort: any neighbour already connected to the sea
            cand = [d for d, _ in neighbours(c) if land[d] and nextc[d] >= 0
                    and not reaches(d, c)]
            if cand:
                nextc[c] = max(cand, key=lambda d: cupa[d])
                stats['neighbour'] += 1
            else:
                stats['failed'] += 1
    return stats


# -------------------------------------------------------------------- input
def read_window(path, west, north, nx, ny):
    with rasterio.open(path) as src:
        t = src.transform
        if abs(t.a * PPD - 1) > 1e-6 or abs(t.e * PPD + 1) > 1e-6:
            sys.exit(f"{path} is not a 15 arc-second raster")
        col, row = round((west - t.c) * PPD), round((t.f - north) * PPD)
        if col < 0 or row < 0 or col + nx > src.width or row + ny > src.height:
            sys.exit(f"the grid is not covered by {path}")
        return src.read(1, window=Window(col, row, nx, ny)), src.nodata


def read_landuse(path, west, south, res, land):
    """Land use of the land cells. Lake cells (more than half inland water)
    are class 14, the others have their most common class which is not water.
    Land cells where the map has only water have the class of the nearest."""
    ny, nx = land.shape
    with rasterio.open(path) as src:
        t = src.transform
        c0 = max(int((west - t.c) / t.a) - 1, 0)
        r0 = max(int((t.f - south - ny * res) / -t.e) - 1, 0)
        nc = int(nx * res / t.a) + 3
        nr = int(ny * res / -t.e) + 3
        a = src.read(1, window=Window(c0, r0, nc, nr))
        x = t.c + t.a * (c0 + np.arange(a.shape[1]) + 0.5)
        y = t.f + t.e * (r0 + np.arange(a.shape[0]) + 0.5)
    ir = np.floor((x - west) / res).astype(np.int64)
    jr = np.floor((y - south) / res).astype(np.int64)
    count = count_classes(a, jr, ir, ny, nx, LNTYPES)
    lake = 2 * count[:, :, list(WATER)].sum(axis=2) > count.sum(axis=2)
    count[:, :, [0, OCEAN] + list(WATER)] = 0
    lus = np.argmax(count, axis=2).astype(np.int32)     # 0 if only water
    near = ndimage.distance_transform_edt(lus == 0, return_distances=False,
                                          return_indices=True)
    lus = lus[tuple(near)]
    lus[lake] = IWATER
    lus[~land] = OCEAN
    return lus


def distance(lat1, lon1, lat2, lon2):
    """Great circle distance in m."""
    a1, o1, a2, o2 = (np.radians(v) for v in (lat1, lon1, lat2, lon2))
    h = (np.sin((a2 - a1) / 2) ** 2 +
         np.cos(a1) * np.cos(a2) * np.sin((o2 - o1) / 2) ** 2)
    return 2 * ERAD * 1000 * np.arcsin(np.sqrt(h))


def find_seas(d8, cls, seas, barriers, west, north):
    """Pixels of the requested seas, and the river outlets into them."""
    ny, nx = d8.shape
    water = d8 == 255
    for name, (w, e, s, n) in (barriers or {}).items():
        if w >= e or s >= n:
            sys.exit(f"barrier {name}: give west < east and south < north")
        # the part inside the grid, at least one pixel thick
        j0, j1 = int(np.floor((north - n) * PPD)), int(np.ceil((north - s) * PPD))
        i0, i1 = int(np.floor((w - west) * PPD)), int(np.ceil((e - west) * PPD))
        if j1 <= 0 or i1 <= 0 or j0 >= ny or i0 >= nx:
            print(f"    barrier {name} is outside the grid, ignored")
            continue
        water[max(j0, 0):j1, max(i0, 0):i1] = False
    label, _ = ndimage.label(water, np.ones((3, 3)))
    ids = []
    for name, (lo, la) in seas.items():
        j, i = int((north - la) * PPD), int((lo - west) * PPD)
        if not (0 <= j < ny and 0 <= i < nx):
            sys.exit(f"the point given for {name} is outside the grid")
        if label[j, i] == 0:
            sys.exit(f"the point given for {name} is on land or on a barrier")
        ids.append(label[j, i])
    sea = np.isin(label, ids)
    # A sea outlet (class 2 of the HydroSHEDS mask; 3 is an inland sink) can
    # be some pixels inland. It belongs to the nearest sea, small ponds apart.
    size = np.bincount(label.ravel())
    size[0] = 0
    big = size >= MINSEA
    big[ids] = True             # a sea given in the configuration, any size
    big[0] = False
    dist, (jw, iw) = ndimage.distance_transform_edt(
        ~big[label], return_indices=True)
    near = sea[jw, iw]
    del jw, iw
    outlet = (cls == 2) & (d8 == 0) & near
    wet = outlet & (dist <= MAXINLAND)
    print(f"    sea outlets {wet.sum()}, ignored because more than "
          f"{MAXINLAND} pixels inland {(outlet & ~wet).sum()}")
    # lagoons and gulfs closed at this resolution are part of the sea near them
    sea |= (label > 0) & (dist <= MAXINLAND) & near
    return sea, wet


# --------------------------------------------------------------------- main
def main():
    if len(sys.argv) != 2:
        sys.exit("usage: hydro2chym.py ../experiments/<name>.yaml")
    cfgfile = sys.argv[1]
    cfg = yaml.safe_load(open(cfgfile))
    base = os.path.dirname(os.path.abspath(cfgfile))
    full = lambda p: os.path.join(base, p)

    g = cfg["grid"]
    f = int(g["pixels_per_cell"])
    res = f / PPD
    west, east, south, north = (float(g[k]) for k in
                                ("west", "east", "south", "north"))
    cnx, cny = round((east - west) / res), round((north - south) / res)
    for v in (west, east, south, north):
        if abs(v / res - round(v / res)) > 1e-6:
            sys.exit(f"grid edge {v} is not a multiple of {res} degrees")
    nx, ny = cnx * f, cny * f
    log(f"grid {cnx} x {cny}, {res:.5f} degrees")

    d8, _ = read_window(full(cfg["hydrosheds"]["dir"]), west, north, nx, ny)
    cls, _ = read_window(full(cfg["hydrosheds"]["msk"]), west, north, nx, ny)
    dem, nodata = read_window(full(cfg["hydrosheds"]["dem"]), west, north, nx, ny)
    dem = np.where(dem == nodata, 0, dem).astype(np.int16)
    acc, _ = read_window(full(cfg["hydrosheds"]["acc"]), west, north, nx, ny)
    log("15s rasters read")
    sea, wet = find_seas(d8, cls, cfg["seas"], cfg.get("barriers"),
                         west, north)
    del cls

    # ---- pixel network
    plat = north - (np.arange(ny) + 0.5) / PPD
    dyp = ERAD * np.radians(1 / PPD)
    dxp = dyp * np.cos(np.radians(plat))
    nxt = pixel_downstream(d8)
    inside, order = basin_order(nxt, wet.ravel())
    upa, cnt, steps, z = pixel_fields(nxt, order, dem.ravel(), dxp * dyp, nx)
    mouths = order[nxt[order] < 0]
    log(f"basins: {inside.sum() / 1e6:.1f} million pixels, "
        f"{upa[mouths].sum():.0f} km2")
    cut = mouths[(acc.ravel()[mouths] - cnt[mouths].astype(float)) > 1]
    for k in cut[np.argsort(-upa[cut])]:
        print(f"    TRUNCATED basin, mouth {plat[k // nx]:.2f}N "
              f"{west + (k % nx + .5) / PPD:.2f}E: {cnt[k]} of "
              f"{acc.ravel()[k]} pixels are in the grid")
    del acc

    # ---- cell mask (cells are still north to south here)
    nsea, nin = count_pixels(sea, inside, f, nx)
    msk = np.where(2 * nsea > f * f, 1,
                   np.where((nin > 0) & (nin >= f * f - nsea - nin), 2, 0))
    frame = np.ones_like(msk, bool)
    frame[1:-1, 1:-1] = False
    msk[frame & (msk == 2)] = 0         # CHyM does not route the frame
    m1 = msk.ravel()

    # ---- cell network
    outlet = choose_outlets(nxt, inside, upa, order, m1, f, nx, f // 2)
    nextc = follow(nxt, outlet, m1, f, nx)
    log(f"land cells {(m1 == 2).sum()}, not directly connected "
        f"{((m1 == 2) & (nextc < 0)).sum()}")
    stats = resolve(nextc, nxt, outlet, m1, upa, steps, f, nx)
    log("connected by", stats)
    # what is still isolated is excluded, with all the cells draining there
    last = np.where(nextc >= 0, nextc, np.arange(m1.size))
    for _ in range(int(np.log2(m1.size)) + 1):
        last = last[last]
    drop = (m1 == 2) & (m1[last] != 1)
    if drop.any():
        rows, cols = np.divmod(np.flatnonzero(drop), cnx)
        print(f"    EXCLUDED {drop.sum()} land cells without a way to the sea:",
              ", ".join(f"{north - (j + .5) * res:.2f}N "
                        f"{west + (i + .5) * res:.2f}E"
                        for j, i in list(zip(rows, cols))[:10]))
        m1[drop] = 0
        nextc[drop] = -1

    sp = cfg.get("slope", {})
    up = main_stem(nxt, upa, order)
    slope = river_slope(nxt, up, upa, outlet, z, dxp, dyp, res * 111.0,
                        float(sp.get("min_drop", 20.0)),
                        float(sp.get("max_length", 400.0)), MINSLOPE, nx)
    del up
    # median of the land pixels; it can be below the sea level
    block = np.where(d8 == 255, np.nan, dem).astype(np.float32)
    block = block.reshape(cny, f, cnx, f).swapaxes(1, 2).reshape(-1, f * f)
    cdem = np.zeros(m1.size)
    cdem[m1 == 2] = np.nanmedian(block[m1 == 2], axis=1)
    del block

    # ---- south to north, as the other CHyM files
    flip = lambda a: np.asarray(a).reshape(cny, cnx)[::-1]
    msk = flip(m1).astype(np.int32)
    land = msk == 2
    J, I = np.mgrid[0:cny, 0:cnx]
    nn = flip(nextc)
    has = land & (nn >= 0)
    jn = np.where(has, cny - 1 - nn // cnx, J)
    inn = np.where(has, nn % cnx, I)
    fdm = np.zeros((cny, cnx), np.int32)
    for k in range(1, 9):
        fdm[has & (jn - J == JR[k]) & (inn - I == IR[k])] = k
    fdm[[0, -1], :] = -1
    fdm[:, [0, -1]] = -1

    lat1 = south + (np.arange(cny) + 0.5) * res
    lon1 = west + (np.arange(cnx) + 0.5) * res
    lon, lat = np.meshgrid(lon1, lat1)
    half = res / 2
    area = (ERAD ** 2 * np.radians(res) *
            (np.sin(np.radians(lat + half)) - np.sin(np.radians(lat - half))))

    nextn = np.where(has, jn * cnx + inn, -1).ravel()
    total, corder, loops = accumulate(nextn, np.where(land, area, 0.).ravel())
    if loops:
        sys.exit(f"ERROR: {loops} cells are in or below a loop")
    dra = np.where(land, total.reshape(cny, cnx) - area, 0.0)

    lus = read_landuse(full(cfg["landuse"]), west, south, res, land)

    # ---- Manning velocity of the flow leaving the cell. D is the whole area
    # drained there, this cell included:
    #   v = sqrt(S) R^(2/3) / n        R = alpha + beta max(D, Dmin)^gamma
    #   1/n = (1 - x) / (f M) + x / Nc     x = min(D / Dmin, 1)
    # M is the Manning coefficient of the land use, f the hillslope factor
    # and Nc the roughness of the river channels, the same everywhere. An old
    # configuration with delta in place of channel_n has Nc = M / delta.
    p = cfg["velocity"]
    mann = np.full(LNTYPES, np.nan)
    for k, m in cfg["manning"].items():
        mann[int(k) - 1] = float(m)
    unknown = np.setdiff1d(np.unique(lus[land]), np.flatnonzero(mann > 0) + 1)
    if unknown.size:
        sys.exit(f"no Manning coefficient for land use {unknown}")
    mann = np.where(mann > 0, mann, 0.05)           # classes not in use
    slope = np.where(land, flip(slope), 0.0)
    drained = dra + area
    hrad = (p["alpha"] + p["beta"] *
            np.maximum(drained, p["min_area"]) ** p["gamma"])
    x = np.minimum(drained / p["min_area"], 1.0)
    m = mann[lus - 1] * float(p.get("hillslope_factor", 1.0))
    if "channel_n" in p:
        inv_n = (1 - x) / m + x / float(p["channel_n"])
    else:
        inv_n = (1 + (p["delta"] - 1) * x) / m
    alf = np.where(has, np.sqrt(slope) * hrad ** (2 / 3) * inv_n, 0.0)
    vmax = p.get("max_velocity")
    if vmax:
        fast = alf > float(vmax)
        print(f"    velocity limited to {vmax} m/s in {fast.sum()} cells "
              f"({100 * fast.sum() / land.sum():.1f}%)")
        alf[fast] = float(vmax)
    dx = distance(lat, lon, lat[jn, inn], lon[jn, inn])

    # ---- travel time to the mouth, hours
    hours = np.where(has, dx / np.where(has, alf, 1.0) / 3600.0,
                     0.0).ravel()
    for c in corder[::-1]:
        if nextn[c] >= 0:
            hours[c] += hours[nextn[c]]

    cdem = np.where(land, flip(cdem), 0.0)
    o = flip(outlet)
    hsupa = np.where(land, upa[np.maximum(o, 0)], np.nan)
    olat = np.where(land, north - (o // nx + 0.5) / PPD, np.nan)
    olon = np.where(land, west + (o % nx + 0.5) / PPD, np.nan)

    # ---- output
    out = full(cfg["output"])
    with Dataset(out, "w") as nc:
        for name, n in (("lon", cnx), ("lat", cny), ("corners", 4),
                        ("lntypes", LNTYPES)):
            nc.createDimension(name, n)

        def put(name, data, typ, std, long, units, dims=("lat", "lon"), **kw):
            fill = 1.e20 if typ == "f4" and np.isnan(data).any() else None
            v = nc.createVariable(name, typ, dims, zlib=True, fill_value=fill)
            if std:
                v.standard_name = std
            v.long_name, v.units = long, units
            if dims == ("lat", "lon") and name not in ("lat", "lon"):
                v.coordinates = "lat lon"
            v.setncatts(kw)
            v[:] = np.where(np.isnan(data), 1.e20, data) if fill else data

        put("lon", lon, "f4", "longitude", "Longitude", "degrees_east")
        put("lat", lat, "f4", "latitude", "Latitude", "degrees_north")
        put("aer", area, "f4", "cell_area", "Cell Area", "km2")
        put("msk", msk, "i4", "mask", "Integration mask", "1",
            comment="0: excluded; 1: sea receiving the rivers; 2: land")
        put("dem", cdem, "f4", "elevation", "Elevation", "m")
        put("lus", lus, "i4", "soil_category", "Land Use Category", "1")
        put("fdm", fdm, "i4", "flow_direction", "Flow direction", "1",
            comment="1-8: NW N NE E SE S SW W")
        put("acc", slope, "f4", "slope", "Slope along the river", "1")
        put("dra", dra, "f4", "drainage_area", "Drainage area", "km2",
            comment="upstream area, this cell excluded")
        put("run", hours.reshape(cny, cnx), "f4", "runoff_time",
            "Runoff time to the mouth", "hours")
        put("alf", alf, "f4", "flow_velocity", "Flow velocity", "m s-1")
        cd = ("lat", "lon", "corners")
        e, w = lon1 + half, lon1 - half
        put("corner_lat", np.stack([lat - half, lat - half, lat + half,
            lat + half], -1), "f4", "latitude_bounds", "Latitude Bounds",
            "degrees_north", cd)
        put("corner_lon", np.stack([lon - half, lon + half, lon + half,
            lon - half], -1), "f4", "longitude_bounds", "Longitude Bounds",
            "degrees_east", cd)
        put("manning", mann, "f4", "manning_coefficient",
            "Manning coefficient", "s m-1/3", ("lntypes",))
        # Not read by CHyM: to check the network against HydroSHEDS
        put("hs_upa", hsupa, "f4", None,
            "HydroSHEDS upstream area at the cell outlet pixel", "km2",
            comment="cells taken over by a larger river have its outlet")
        put("outlet_lat", olat, "f4", None, "Latitude of the outlet pixel",
            "degrees_north")
        put("outlet_lon", olon, "f4", None, "Longitude of the outlet pixel",
            "degrees_east")
        nc.Conventions = "CF-1.6"
        nc.title = "ChyM static input basins dataset"
        nc.institution = "ICTP"
        nc.source = "hydro2chym.py from HydroSHEDS v1 15 arc-second data"
        nc.history = time.strftime("%Y-%m-%d %H:%M ") + " ".join(sys.argv)
    log("written", out)

    # ---- summary
    ends = msk[jn, inn]
    print(f"    land cells without direction      {(land & ~has).sum()}")
    print(f"    cells flowing into excluded cells {(has & (ends == 0)).sum()}")
    print(f"    land area {area[land].sum():.0f} km2, "
          f"HydroSHEDS {upa[mouths].sum():.0f} km2")
    tot = dra + area
    for lo in (500, 1000, 5000, 20000):
        s = land & (hsupa >= lo)
        r = np.abs(tot[s] / hsupa[s] - 1)
        print(f"    rivers > {lo:5d} km2: {s.sum():6d} cells, area error "
              f"median {100 * np.median(r):4.1f}%, above 20%: "
              f"{100 * np.mean(r > .2):4.1f}%")
    for name, a in (("slope", slope), ("velocity", alf)):
        print(f"    {name} percentiles 1 50 99 100:",
              np.array2string(np.percentile(a[land], (1, 50, 99, 100)),
                              precision=5))


if __name__ == "__main__":
    main()
