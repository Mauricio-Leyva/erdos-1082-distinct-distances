#!/usr/bin/env python3
"""Independent cross-check of rust/src/bin/central_symmetry.rs (standard library only).

1. Lattice census. For small (D, M) every centrally symmetric set of 2M points with at most
   D distances inside the triangular and square lattices (all possible centres, diameter^2
   up to a bound) is listed by a direct search that shares no code or idea with the Rust
   program. The palettes must be exactly the rational palettes that the Rust program finds.
2. The exceptional 18-point set: 8 distances, central symmetry, 48 collinear triples.
3. The inequalities used in the two-cluster lemma of N18_SYMMETRY_1082.md.
"""
import math
import re
import sys
from fractions import Fraction
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
LOG = ROOT / "results" / "central_symmetry_log.txt"


def primitive(values):
    v = sorted(values)
    g = math.gcd(*v)
    return tuple(x // g for x in v)


def census(D, M, form, bound):
    """Palettes (primitive) of centrally symmetric 2M-sets with <= D distances, centre excluded.

    Points are half lattice vectors p/2 with p in one class mod 2; |w - v|^2 = N(p - q)/4."""
    N = lambda x, y: x * x + form * x * y + y * y
    r = 2 * math.isqrt(bound) + 2
    out = set()
    for cx, cy in ((0, 0), (1, 0), (0, 1), (1, 1)):
        reps = []
        for x in range(-r, r + 1):
            for y in range(-r, r + 1):
                if (x - cx) % 2 or (y - cy) % 2 or (x, y) <= (0, 0) or N(x, y) > bound:
                    continue
                reps.append((N(x, y), x, y))
        reps.sort(reverse=True)

        def grow(chosen, dist, cand):
            if len(chosen) == M:
                out.add(primitive(dist))
                return
            for i, (n, x, y) in enumerate(cand):
                if len(chosen) + len(cand) - i < M:
                    return
                new = set(dist)
                new.add(n)
                for _, u, v in chosen:
                    new.add(N((x - u) // 2, (y - v) // 2))
                    new.add(N((x + u) // 2, (y + v) // 2))
                    if len(new) > D:
                        break
                if len(new) <= D:
                    grow(chosen + [(n, x, y)], new, cand[i + 1:])

        grow([], set(), reps)
    return out


def read_log():
    found, undecided, key = {}, {}, None
    for line in LOG.read_text(encoding="utf-8").splitlines():
        m = re.match(r"D=(\d+) M=(\d+):", line)
        if m:
            key = (int(m[1]), int(m[2]))
            found[key] = set()
        m = re.match(r"\s*FOUND palette \[([\d, ]+)\]", line)
        if m:
            found[key].add(tuple(int(x) for x in m[1].split(",")))
        m = re.match(r"undecided cells: (\d+)", line)
        if m:
            undecided[key] = int(m[1])
    return found, undecided


def check_census():
    found, undecided = read_log()
    ok = True
    for (D, M), bound in (((3, 3), 150), ((4, 4), 120), ((5, 5), 90), ((5, 6), 90), ((6, 6), 64), ((6, 7), 64), ((7, 7), 49), ((7, 8), 49)):
        cen = census(D, M, 1, bound) | census(D, M, 0, bound)
        full = {p for p in cen if len(p) == D}
        # sets with fewer distances have no single padded palette; there must be none here
        good = full == found[D, M] and full == cen
        ok &= good
        print(f"  D={D} M={M} diameter^2<={bound}: lattice palettes {sorted(cen)} {'OK' if good else 'MISMATCH ' + str(found[D, M])}")
    ok &= undecided[8, 9] == 0 and found[8, 9] == {(1, 3, 4, 7, 9, 12, 13, 16)}
    print(f"  log for n=18: undecided {undecided[8, 9]}, palettes {sorted(found[8, 9])}")
    return ok


def check_hexagon():
    pts = [(x, y) for x in range(-2, 3) for y in range(-2, 3) if abs(x + y) <= 2 and (x, y) != (0, 0)]
    N = lambda x, y: x * x + x * y + y * y
    d = {N(a - c, b - e) for (a, b), (c, e) in combinations(pts, 2)}
    col = sum((b[0] - a[0]) * (c[1] - a[1]) == (b[1] - a[1]) * (c[0] - a[0]) for a, b, c in combinations(pts, 3))
    print(f"  triangular hexagon minus centre: n={len(pts)}, distances {sorted(d)}, collinear triples {col}")
    return len(pts) == 18 and d == {1, 3, 4, 7, 9, 12, 13, 16} and col == 48


def check_lemma():
    """Two-cluster lemma, j = L = 4."""
    ok = True
    # (i) which (m_1..m_4), m_i <= i, have sum 9
    v = [m for m in ((a, b, c, d) for a in range(2) for b in range(3) for c in range(4) for d in range(5)) if sum(m) == 9]
    ok &= sorted(v) == [(0, 2, 3, 4), (1, 1, 3, 4), (1, 2, 2, 4), (1, 2, 3, 3)]
    # (ii) m_4 = 4: with A_i = sin^2(is), the values A2-A1, A3-A1, A3-A2 are distinct and new for 0<s<15deg
    for k in range(1, 3000):
        s = math.radians(15) * k / 3000
        A = [math.sin(i * s) ** 2 for i in (1, 2, 3)]
        U, V, W = A[1] - A[0], A[2] - A[0], A[2] - A[1]
        ok &= A[0] < U < A[1] < W < V < A[2]
    # (iii) (1,2,3,3): U and U/2 both in {1, y-2, y-1, y}, y = Y/X in (2+sqrt2, 4): never
    forms = [(0, 1), (1, -2), (1, -1), (1, 0)]  # p*y + q
    lo, hi = 2 + math.sqrt(2), 4
    for p, q in forms:
        for r, t in forms:  # p y + q = 2 (r y + t)
            a, b = p - 2 * r, 2 * t - q
            if a == 0:
                ok &= b != 0
            else:
                y = Fraction(b, a)
                ok &= not lo < y < hi
    print(f"  multiplicities {v}; orderings and the case (1,2,3,3): {'OK' if ok else 'FAIL'}")
    return ok


def main():
    ok = True
    for name, f in (("lattice census", check_census), ("exceptional set", check_hexagon), ("two-cluster lemma", check_lemma)):
        print(name)
        ok &= f()
    print("ALL CENTRAL-SYMMETRY CROSS-CHECKS PASSED" if ok else "CROSS-CHECK FAILED")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
