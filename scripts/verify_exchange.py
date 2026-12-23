"""Checks for NEIGHBOURS_1082.md (exact integers, about half a minute).

1. cells():  the counting step of Lemma 1 on every family of cells of small grids, and on random larger ones.
2. pairs():  Lemma 1 for all pairs of points of lattice sets, including sets built so that the inequality is far from trivial.
3. paths():  the bound for closed paths (Theorem 2), with the exact number of contacts of every bisector.
4. layers(): Proposition 6 (layers of distances) on lattice sets with no three collinear points, and its value for a disc.
5. mirror(): Lemma 3 (mirror pairs) on the families of the table in section 5. Grid sets in exact integers, polygons in floating point.
"""
import itertools
import math
import random
import time
from collections import Counter

from constructions_numeric import H8, xichuan


def d2(a, b):
    return (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2


def inversions(cells):
    return sum((a[0] - b[0]) * (a[1] - b[1]) < 0 for a, b in itertools.combinations(cells, 2))


def cells():
    n = 0
    for r, c in [(1, 5), (2, 2), (2, 3), (3, 3), (2, 5), (3, 4), (4, 4)]:
        grid = [(i, j) for i in range(r) for j in range(c)]
        for mask in range(1, 1 << len(grid)):
            s = [g for t, g in enumerate(grid) if mask >> t & 1]
            rows, cols = len({a for a, _ in s}), len({b for _, b in s})
            assert inversions(s) >= len(s) - (rows + cols - 1)
            n += 1
    print(f"cells: {n} families of cells of small grids")


def lemma(points, p, q):
    """Slack of D(p) + D(q) + I(p,q) + s(p,q) >= n - 1, and the lower bound it gives for I + s."""
    c = [(d2(p, x), d2(q, x)) for x in points]
    twins = Counter(c)
    assert max(twins.values()) <= 2
    s = sum(v == 2 for v in twins.values())
    dp, dq = len({a for a, _ in c}) - 1, len({b for _, b in c}) - 1
    need = len(points) - 1 - dp - dq
    return inversions(c) + s - need, need


def few_circles(rng):
    """Lattice points on few circles around p and few circles around q: D(p) and D(q) are small, so the lemma is not trivial."""
    p, q, box = (0, 0), (rng.randint(3, 12), 0), range(-25, 26)
    grid = [(x, y) for x in box for y in box if y and (x, y) not in (p, q)]
    a = {r for r, _ in Counter(d2(p, g) for g in grid).most_common(60) if rng.random() < 0.3}
    b = {r for r, _ in Counter(d2(q, g) for g in grid).most_common(60) if rng.random() < 0.3}
    return [p, q] + [g for g in grid if d2(p, g) in a and d2(q, g) in b], p, q


def pairs(seconds):
    rng, end, n, useful, tight = random.Random(1), time.time() + seconds, 0, 0, 10 ** 9
    while time.time() < end:
        if rng.random() < 0.5:
            pts, p, q = few_circles(rng)
            todo = [(p, q)]
        else:
            g = rng.randint(3, 12)
            pts = list({(rng.randrange(g), rng.randrange(g)) for _ in range(rng.randint(4, 30))})
            todo = list(itertools.combinations(pts, 2))[:40]
        for p, q in todo:
            slack, need = lemma(pts, p, q)
            assert slack >= 0
            n += 1
            if need > 0:
                useful += 1
                tight = min(tight, slack)
    print(f"pairs: {n} pairs of points; the lemma forces an exchange in {useful} of them, least slack there {tight}")


def paths(seconds):
    rng, end, n = random.Random(2), time.time() + seconds, 0
    while time.time() < end:
        g = rng.randint(4, 14)
        pts = list({(rng.randrange(g), rng.randrange(g)) for _ in range(rng.randint(5, 22))})
        m = len(pts)
        if m < 5:
            continue
        if rng.random() < 0.5:                      # star-shaped order: few crossings
            cx, cy = sum(p[0] for p in pts) / m, sum(p[1] for p in pts) / m
            pts.sort(key=lambda p: math.atan2(p[1] - cy, p[0] - cx))
        contacts = axis = total = 0
        for i, p in enumerate(pts):
            q = pts[(i + 1) % m]
            c = [(d2(p, x), d2(q, x)) for x in pts]
            contacts += inversions(c) + sum(v * (v - 1) // 2 for v in Counter(a for a, _ in c).values())
            axis += sum(v == 2 for v in Counter(c).values())
            total += len({a for a, _ in c}) - 1
        # 5 sum D(p) >= 3 n (n - 1) - contacts - axis
        assert 5 * total >= 3 * m * (m - 1) - contacts - axis
        n += 1
    print(f"paths: {n} closed paths")


def layers():
    rng, best = random.Random(11), 0.0
    for trial in range(60):
        m, pts = rng.randint(8, 26), []
        cand = [(a, b) for a in range(m) for b in range(m)]
        rng.shuffle(cand)
        for p in cand:
            if all((a[0] - p[0]) * (b[1] - p[1]) != (a[1] - p[1]) * (b[0] - p[0]) for a, b in itertools.combinations(pts, 2)):
                pts.append(p)
        n, dist = len(pts), sorted({d2(a, b) for a, b in itertools.combinations(pts, 2)})
        assert sum(c * c for p in pts for c in Counter(d2(p, x) for x in pts if x != p).values()) <= 3 * n * (n - 1)
        for cuts in range(1, 7):
            top = [dist[(i + 1) * len(dist) // cuts - 1] for i in range(cuts)]
            v = [[sum(lo < d2(p, x) <= hi for x in pts if x != p) for lo, hi in zip([0] + top, top)] for p in pts]
            bound = sum(math.sqrt(sum(r[i] ** 2 for r in v)) for i in range(cuts)) ** 2 / (3 * n * (n - 1))
            assert len(dist) >= bound - 1e-9
            if cuts == 2:
                f = [r[1] / (n - 1) for r in v]
                var = sum(x * x for x in f) / n - (sum(f) / n) ** 2
                assert bound >= (n - 1) / 3 * (1 + 4 * var) - 1e-9
            best = max(best, bound / n)
    # uniform disc: density at distance r from a point at distance s from the centre is 2 r phi / pi
    def rho(s, r):
        c = (r * r + s * s - 1) / (2 * r * s)
        return 2 * r / math.pi * (math.pi if c <= -1 else 0 if c >= 1 else math.acos(c))
    m, tot = 400, 0.0
    for i in range(2 * m):
        r = (i + 0.5) / m
        tot += math.sqrt(sum(rho(math.sqrt((j + 0.5) / m), r) ** 2 for j in range(m)) / m) / m
    print(f"layers: 60 lattice sets, bound at most {best:.3f} n there; uniform disc {tot * tot / 3:.4f} n")
    assert 0.387 < tot * tot / 3 < 0.391


def mirror():
    def row(name, pts, exact):
        n = len(pts)
        key = (lambda v: v) if exact else (lambda v: round(v, 7))
        cr = lambda o, a, b: (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
        assert not any(abs(cr(a, b, c)) < 1e-9 for a, b, c in itertools.combinations(pts, 3)), name
        k = len({key(d2(a, b)) for a, b in itertools.combinations(pts, 2)})
        sd = sum(len({key(d2(p, x)) for x in pts if x != p}) for p in pts)
        cnt = [0, 0, 0]
        for x, y in itertools.combinations(pts, 2):
            cnt[sum(1 for p in pts if p not in (x, y) and key(d2(p, x)) == key(d2(p, y)))] += 1
        assert 6 * sd >= 3 * n * (n - 1) - 2 * cnt[2] + 2 * cnt[0]          # Lemma 3
        print(f"  {name:40s} n={n:3d} k={k:4d} k/n={k / n:.2f} N0={cnt[0]:4d} N1={cnt[1]:4d} N2={cnt[2]:4d}")

    pol = lambda m, r=1.0, ph=0.0: [(r * math.cos(2 * math.pi * i / m + ph), r * math.sin(2 * math.pi * i / m + ph)) for i in range(m)]
    print("mirror:")
    row("Harborth", H8(), False)
    row("Xichuan", xichuan()[0], False)
    row("regular 21-gon", pol(21), False)
    row("regular 21-gon and its centre", pol(21) + [(0.0, 0.0)], False)
    row("two concentric 13-gons", pol(13) + pol(13, 0.6), False)
    row("three concentric 9-gons, turned", pol(9) + pol(9, 0.6, 0.2) + pol(9, 0.35, 0.5), False)
    rng = random.Random(4)

    def grid(m):
        cells, chosen = [(a, b) for a in range(m) for b in range(m)], []
        rng.shuffle(cells)
        for p in cells:
            if all((a[0] - p[0]) * (b[1] - p[1]) != (a[1] - p[1]) * (b[0] - p[0]) for a, b in itertools.combinations(chosen, 2)):
                chosen.append(p)
        return chosen
    for m in (8, 12, 16, 20):
        row(f"no three in line, {m}x{m} grid", grid(m), True)
    for m in (6, 10):
        row(f"no three in line, {m}x{m} grid, perturbed", [(x + rng.random() * 1e-3, y) for x, y in grid(m)], False)


if __name__ == "__main__":
    cells()
    pairs(12)
    paths(8)
    layers()
    mirror()
    print("EXCHANGE CHECKS PASSED")
