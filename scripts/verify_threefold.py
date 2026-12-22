#!/usr/bin/env python3
"""Independent cross-check of rust/src/bin/threefold_symmetry.rs (standard library only).

1. The identities behind the search, on random triangles.
2. Lattice census: for small (D, M), all unions of M concentric triangles in the triangular
   lattice (every centre of order 3, diameter^2 up to a bound) with at most D distances, by a
   direct search; the palettes must be the rational palettes reported by the Rust program.
   (A configuration with a rational palette is similar to a lattice one: conj(z)w is in Q(sqrt -3).)
3. n = 18: every configuration with the palette reported by the Rust program is listed exactly;
   the multiplicity vectors must agree, and each set must be H or T of N18_SYMMETRY_1082.md,
   which contain collinear triples.
4. The enclosures of the regular polygon rule, and its two control polygons.
5. Two concentric regular nonagons of different radii have at least 9 distances.
"""
import cmath
import math
import random
import re
import sys
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
LOG = ROOT / "results" / "threefold_symmetry_log.txt"
W = cmath.exp(2j * math.pi / 3)


def check_identities():
    rng = random.Random(1082)
    err = 0.0
    for _ in range(2000):
        z, w, v = (complex(rng.gauss(0, 1), rng.gauss(0, 1)) for _ in range(3))
        if abs(z) < abs(w):
            z, w = w, z
        if abs(z) < abs(v):
            continue

        def data(z, w):
            s, t = 3 * abs(z) ** 2, 3 * abs(w) ** 2
            k = min(range(3), key=lambda k: abs(z - W**k * w))
            w = W**k * w
            a, b, c = sorted(abs(z - W**j * w) ** 2 for j in range(3))
            assert 3 * a <= s + 1e-9 and b <= s + 1e-9 and c >= t - 1e-9
            side = 1 if (z.conjugate() * w).imag > 0 else -1
            g = complex(s + t - 3 * a, side * (c - b) * math.sqrt(3)) / 6
            e = max(abs(a + b + c - s - t), abs(3 * (a * a + b * b + c * c) - (s + t) ** 2 - 2 * s * t), abs(g - z.conjugate() * w))
            return s, t, a, side * (c - b), w, e

        s, t, a, p, w, e1 = data(z, w)
        s, u, d, q, v, e2 = data(z, v)
        A, C = s + t - 3 * a, s + u - 3 * d
        re_, im = A * C + 3 * p * q, A * q - p * C
        for k, r2 in enumerate((2 * re_, -re_ - 3 * im, -re_ + 3 * im)):
            err = max(err, abs(12 * s * abs(w - W**k * v) ** 2 - 4 * s * (t + u) + r2) / (1 + s * s))
        err = max(err, e1 / (1 + s * s), e2 / (1 + s * s))
    print(f"  largest relative error {err:.1e}")
    return err < 1e-9


N = lambda x, y: x * x + x * y + y * y  # |x + y rho|^2, rho = exp(i pi/3)
ROT = lambda x, y: (-x - y, x)  # multiplication by rho^2


def primitive(values):
    v = sorted(values)
    g = math.gcd(*v)
    return tuple(x // g for x in v)


def census(D, M, bound):
    """Coordinates are multiplied by 3 so that the centre is the origin."""
    out = set()
    r = 2 * math.isqrt(bound) + 2
    for c in (0, 1):  # centre at a lattice point, or at the centre of a triangle
        orbits = []
        for x in range(-r, r + 1):
            for y in range(-r, r + 1):
                p = (3 * x - c, 3 * y - c)
                orb = [p, ROT(*p), ROT(*ROT(*p))]
                if p != (0, 0) and p == min(orb) and N(*p) <= 3 * bound:
                    orbits.append((N(*p), orb))
        orbits.sort(reverse=True)

        def grow(chosen, dist, cand):
            if len(chosen) == M:
                out.add(primitive(dist))
                return
            for i, (n, orb) in enumerate(cand):
                if len(chosen) + len(cand) - i < M:
                    return
                new = dist | {3 * n}
                x, y = orb[0]
                for o in chosen:
                    new = new | {N(x - u, y - v) for u, v in o}
                    if len(new) > D:
                        break
                if len(new) <= D:
                    grow(chosen + [orb], new, cand[i + 1:])

        grow([], frozenset(), orbits)
    return out


def configurations(pal, M):
    """All sets of M concentric triangles with every squared distance in pal, up to similarity
    (listed once for each triangle of the largest size taken as reference)."""
    pal = sorted(pal)
    S = set(pal)
    for s in pal:
        # points as x + y sqrt(-3) in the frame conj(z)*, scaled by 12
        rot = lambda p: ((-p[0] - 3 * p[1]) // 2, (p[0] - p[1]) // 2)
        full = lambda p: [p, rot(p), rot(rot(p))]
        cand = []
        for t in pal:
            if t > s:
                break
            for a in pal:
                for b in pal:
                    c = s + t - a - b
                    if not (a <= b <= c) or a == c or c not in S or 3 * (a * a + b * b + c * c) != (s + t) ** 2 + 2 * s * t:
                        continue
                    if 3 * a > s:
                        continue
                    for side in ((1, -1) if a < b < c else (1,)):
                        cand.append((t, full((2 * (s + t - 3 * a), 2 * side * (c - b)))))
        zz = full((4 * s, 0))
        ok = lambda p, q: all(((p[0][0] - u) ** 2 + 3 * (p[0][1] - v) ** 2) % (48 * s) == 0 and ((p[0][0] - u) ** 2 + 3 * (p[0][1] - v) ** 2) // (48 * s) in S for u, v in q)
        assert all(ok(zz, c[1]) for c in cand)
        adj = [[ok(p[1], q[1]) for q in cand] for p in cand]

        def grow(ch, start):
            if len(ch) == M - 1:
                mult = tuple([s] + [cand[i][0] for i in ch])
                yield tuple(sum(1 for x in mult if x == p) for p in pal), zz + [p for i in ch for p in cand[i][1]]
                return
            for i in range(start, len(cand)):
                if all(adj[i][j] for j in ch):
                    yield from grow(ch + [i], i + 1)

        yield from grow([], 0)


def lattice_set(centre, sizes):
    """Triangular-lattice points with 3|p - centre|^2 in sizes, coordinates times 3."""
    r = range(-6, 7)
    return [p for p in ((3 * x - centre, 3 * y - centre) for x in r for y in r) if N(*p) in {3 * t for t in sizes}]


def frames(pts):
    """The sets 12 conj(z) P and their mirror images, z a point of largest norm."""
    q = [(2 * x + y, y) for x, y in pts]  # (X + Y sqrt(-3)) / 2
    top = max(X * X + 3 * Y * Y for X, Y in q)
    out = set()
    for X, Y in q:
        if X * X + 3 * Y * Y == top:
            f = [((X * u + 3 * Y * v), (X * v - Y * u)) for u, v in q]
            assert all(a % 3 == 0 and b % 3 == 0 for a, b in f)
            out.add(frozenset((a // 3, b // 3) for a, b in f))
            out.add(frozenset((a // 3, -b // 3) for a, b in f))
    return out


def read_log():
    found, undecided, blocks, key = {}, {}, {}, None
    for line in LOG.read_text(encoding="utf-8").splitlines():
        m = re.match(r"D=(\d+) M=(\d+) block (\d+)/(\d+):", line)
        if m:
            key = (int(m[1]), int(m[2]))
            found.setdefault(key, {})
            undecided.setdefault(key, 0)
            blocks.setdefault(key, []).append((int(m[3]), int(m[4])))
        m = re.match(r"\s*FOUND palette \[([\d, ]+)\] multiplicities \{(.*)\}", line)
        if m:
            p = tuple(int(x) for x in m[1].split(","))
            mu = {tuple(int(x) for x in y.split(",")) for y in re.findall(r"\[([\d, ]+)\]", m[2])}
            found[key].setdefault(p, set()).update(mu)
        elif "FOUND" in line:
            found[key].setdefault("irrational", set()).add(line)
        m = re.match(r"undecided flats: (\d+)", line)
        if m:
            undecided[key] += int(m[1])
    return found, undecided, blocks


def check_census(found):
    ok = True
    for (D, M), bound in (((3, 2), 60), ((4, 3), 60), ((5, 4), 49), ((6, 5), 49), ((8, 6), 49)):
        cen = census(D, M, bound)
        rust = {p for p in found[D, M] if p != "irrational"}
        good = cen == rust
        ok &= good
        print(f"  D={D} M={M} diameter^2<={bound}: lattice palettes {sorted(cen)} {'OK' if good else 'MISMATCH ' + str(rust)}")
    return ok


def check_n18(found, undecided, blocks):
    key = (8, 6)
    b = blocks[key]
    ok = undecided[key] == 0 and "irrational" not in found[key]
    ok &= len({x[1] for x in b}) == 1 and sorted(x[0] for x in b) == list(range(b[0][1]))
    print(f"  log: {len(b)} of {b[0][1]} blocks, undecided {undecided[key]}, palettes {sorted(map(str, found[key]))}")
    H, T = frames(lattice_set(0, (3, 9, 12))), frames(lattice_set(1, (1, 4, 7, 13)))
    ok &= all(len(f) == 18 for f in H | T)
    for pal, mus in found[key].items():
        seen, names = {}, set()
        for mu, pts in configurations(pal, 6):
            assert len(set(pts)) == 18
            col = sum((q[0] - p[0]) * (r[1] - p[1]) == (q[1] - p[1]) * (r[0] - p[0]) for p, q, r in combinations(pts, 3))
            seen.setdefault(mu, set()).add(col)
            names.add("H" if frozenset(pts) in H else "T" if frozenset(pts) in T else "other")
        print(f"  {pal}: multiplicities -> collinear triples {seen}; sets {sorted(names)}")
        ok &= set(seen) == mus and names == {"H", "T"} and all(min(c) > 0 for c in seen.values())
    return ok


def check_polygons():
    """Rational enclosures used by the Rust program, and the control polygons in its log."""
    src = (ROOT / "rust" / "src" / "bin" / "threefold_symmetry.rs").read_text(encoding="utf-8")
    ok = True
    for name, step in (("NONAGON", 40), ("DODECAGON", 30)):
        r = [int(x.replace("_", "")) for x in re.search(rf"const {name}: \[i128; 3\] = \[([\d_, ]+)\]", src)[1].split(",")]
        # one triangle rotated by `step` degrees: distances^2 / side^2
        val = sorted(abs(1 - cmath.exp(1j * math.radians(step + 120 * k))) ** 2 / 3 for k in range(3))
        ok &= all(q < 1e7 * v < q + 1 for q, v in zip(r, val))
    # regular 9-gon and 12-gon must survive in the control runs (their palettes are irrational)
    log = LOG.read_text(encoding="utf-8")
    ok &= "UNDECIDED [0, 0, 3, 0]" in log and "UNDECIDED [0, 0, 0, 4, 0, 0]" in log
    print(f"  enclosures and control polygons {'OK' if ok else 'FAIL'}")
    return ok


def check_nonagons():
    """Two concentric regular nonagons with different radii have at least 9 distances."""
    chord = [2 - 2 * math.cos(math.radians(40 * j)) for j in range(1, 5)]
    best = 99
    for phi in (0, 20):  # not aligned: the 9 distances from a vertex to the other nonagon differ
        cs = sorted({round(math.cos(math.radians(40 * j + phi)), 12) for j in range(9)})
        # squared distances as polynomials in t = ratio of the radii
        polys = [(0, 0, c) for c in chord] + [(c, 0, 0) for c in chord] + [(1, -2 * c, 1) for c in cs]
        cand = set()
        for (a, b, c), (d, e, f) in combinations(polys, 2):
            p, q, r = a - d, b - e, c - f
            if abs(p) < 1e-12:
                if abs(q) > 1e-12:
                    cand.add(-r / q)
                continue
            disc = q * q - 4 * p * r
            if disc >= -1e-12:
                for sg in (1, -1):
                    cand.add((-q + sg * math.sqrt(max(disc, 0))) / (2 * p))
        for t in cand:
            if t <= 1e-9 or abs(t - 1) < 1e-9:
                continue
            v = sorted(a * t * t + b * t + c for a, b, c in polys)
            best = min(best, 1 + sum(1 for x, y in zip(v, v[1:]) if y - x > 1e-7))
    print(f"  aligned nonagons: at least {best} distances")
    return best >= 9


def main():
    found, undecided, blocks = read_log()
    ok = True
    for name, f in (
        ("identities", check_identities),
        ("lattice census", lambda: check_census(found)),
        ("n = 18", lambda: check_n18(found, undecided, blocks)),
        ("regular polygons", check_polygons),
        ("two nonagons", check_nonagons),
    ):
        print(name)
        ok &= f()
    print("ALL THREEFOLD-SYMMETRY CROSS-CHECKS PASSED" if ok else "CROSS-CHECK FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
