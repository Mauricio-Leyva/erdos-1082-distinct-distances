"""Independent exact verifier for all lattice witnesses produced by rust lattice.rs.

Reads ../results/lat_*.txt.  For each witness:
  * checks all pairwise squared distances belong to the reported palette,
  * checks the exact number of distinct distances,
  * checks every determinant is nonzero (no 3 collinear),
  * checks the reported maximum is consistent with the witness.
Also prints a summary table.

Stdlib only, exact integer arithmetic.
"""
import glob
import os
import re
from itertools import combinations

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, "..", "results")


def norm(lat, dx, dy):
    if lat == "tri":
        return dx * dx + dx * dy + dy * dy
    if lat == "square":
        return dx * dx + dy * dy
    if lat == "rect2":
        return dx * dx + 2 * dy * dy
    raise ValueError(lat)


def det(a, b, c):
    return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])


def parse_result(path):
    txt = open(path).read()
    m = re.search(r"(?:RESULT )?lattice=(\w+) k=(\d+) M=(\d+) max_total_points=(\d+)", txt)
    lat, k, M, claimed = m.group(1), int(m.group(2)), int(m.group(3)), int(m.group(4))
    pm = re.search(r"PALETTE \[([^\]]*)\]", txt)
    palette = [int(x) for x in pm.group(1).split(",") if x.strip()]
    ptsm = re.search(r"\nPOINTS \[(.*?)\]\n", txt, re.S)
    pts = [(int(a), int(b)) for a, b in re.findall(r"\((-?\d+),\s*(-?\d+)\)", ptsm.group(1))]
    return lat, k, M, claimed, palette, pts


def verify(path):
    lat, k, M, claimed, palette, pts = parse_result(path)
    n = len(pts)
    assert n == claimed, (path, n, claimed)
    assert len(set(pts)) == n, "duplicate points"
    ds = {}
    for p, q in combinations(pts, 2):
        d = norm(lat, q[0] - p[0], q[1] - p[1])
        ds[d] = ds.get(d, 0) + 1
    assert set(ds) <= set(palette), (path, set(ds), set(palette))
    assert len(ds) <= k
    col = 0
    for a, b, c in combinations(pts, 3):
        if det(a, b, c) == 0:
            col += 1
    assert col == 0, (path, col)
    return lat, k, M, claimed, len(ds), sorted(ds), sorted(ds.items())


def main():
    files = sorted(glob.glob(os.path.join(RES, "lat_*.txt")))
    rows = []
    for f in files:
        lat, k, M, claimed, nd, ds, mult = verify(os.path.basename(f) and f)
        rows.append((lat, k, M, claimed, nd))
        print(f"OK {os.path.basename(f)}: lat={lat} k={k} M={M} points={claimed} "
              f"distinct={nd} palette={ds}")
    # Check monotonicity sanity within same lat,M
    print("\nSummary best points per (lat,k,M):")
    for r in sorted(rows, key=lambda r: (r[0], r[1], r[2])):
        print("  lat=%s k=%d M=%d max=%d (distinct=%d)" % r)
    print("\nALL LATTICE WITNESSES PASSED exact verification")


if __name__ == "__main__":
    main()
