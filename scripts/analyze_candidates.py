"""Inspect numeric candidate files from anneal.rs / rings.rs.

Reads results/anneal_*.txt and results/rings_*.txt, parses POINTS, and reports
the number of distance clusters at several relative tolerances, minimum
normalized triangle area, and whether the configuration is non-convex.
Pure float diagnostics; NOT a proof of anything.
"""
import glob
import math
import os
import re
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")


def parse_points(path):
    txt = open(path).read()
    m = re.search(r"POINTS (.*)", txt)
    if not m:
        return None
    vals = [float(x) for x in re.split(r"[,\s]+", m.group(1).strip()) if x]
    pts = [(vals[i], vals[i + 1]) for i in range(0, len(vals), 2)]
    header = txt.splitlines()[0]
    return header, pts


def clusters(ds, tol):
    ds = sorted(ds)
    cnt = 1
    start = last = ds[0]
    maxrel = 0.0
    for d in ds[1:]:
        if d - last > tol * max(last, 1e-12):
            maxrel = max(maxrel, (last - start) / max(last, 1e-12))
            cnt += 1
            start = d
        last = d
    maxrel = max(maxrel, (last - start) / max(last, 1e-12))
    return cnt, maxrel


def hull_size(pts):
    s = sorted(pts)
    if len(s) <= 2:
        return len(s)

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])

    lower = []
    for p in s:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 1e-12:
            lower.pop()
        lower.append(p)
    upper = []
    for p in reversed(s):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 1e-12:
            upper.pop()
        upper.append(p)
    import math as _m
    ids = set()
    # use rounded coords as ids
    for p in lower + upper:
        ids.add((round(p[0], 9), round(p[1], 9)))
    return len(ids)


def analyze(pts):
    n = len(pts)
    ds = [
        math.hypot(pts[i][0] - pts[j][0], pts[i][1] - pts[j][1])
        for i in range(n)
        for j in range(i + 1, n)
    ]
    out = {}
    for tol in (3e-4, 1e-4, 3e-5, 1e-6):
        c, mr = clusters(ds, tol)
        out[tol] = (c, mr)
    minh = 9.0
    ncol = 0
    for i, j, k in combinations(range(n), 3):
        rx, ry = pts[j][0] - pts[i][0], pts[j][1] - pts[i][1]
        sx, sy = pts[k][0] - pts[i][0], pts[k][1] - pts[i][1]
        tx, ty = pts[k][0] - pts[j][0], pts[k][1] - pts[j][1]
        m2 = max(rx * rx + ry * ry, sx * sx + sy * sy, tx * tx + ty * ty)
        a = abs(rx * sy - ry * sx)
        if m2 > 1e-18:
            h = a / m2
            minh = min(minh, h)
            if h < 1e-7:
                ncol += 1
    out["minh"] = minh
    out["hull"] = hull_size(pts)
    out["ncol"] = ncol
    return out


def main():
    files = sorted(glob.glob(os.path.join(RES, "anneal_*.txt")) +
                   glob.glob(os.path.join(RES, "rings_*.txt")))
    rows = []
    for f in files:
        # skip top30
        if f.endswith("_top30.txt"):
            continue
        r = parse_points(f)
        if not r:
            continue
        header, pts = r
        a = analyze(pts)
        n = len(pts)
        rows.append((n, a[3e-4][0], a[1e-4][0], a[1e-6][0], a["minh"], a["hull"], a["ncol"], os.path.basename(f), header))
    for row in sorted(rows):
        n, d3, d4, d6, mh, hull, nc, name, header = row
        print(f"n={n:2d} D3={d3:3d} D4={d4:3d} D6={d6:3d} minh={mh:.2e} hull={hull:2d}/{n} col={nc:2d} {name}")
        print("      ", header)


if __name__ == "__main__":
    main()
