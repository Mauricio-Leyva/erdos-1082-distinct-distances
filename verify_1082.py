"""
verify_1082.py — Independent exact verification for Erdős Problem #1082
(n = 16, 17 extension modulo Theorem 1 of Amit & Claude, hexagon:2610.00534v3).

Stdlib only. Exact integer arithmetic on triangular-lattice coordinates (a, b)
representing a + b * exp(i*pi/3), where squared Euclidean distance is
  Q(da, db) = da^2 + da*db + db^2.

Checks performed (all asserted):
  1. H = {(a,b) : Q(a,b) in {0, 1, 3}} has exactly 13 points.
  2. E1 = H U {(-2,0), (-2,2), (0,-2)} and E2 = H U {(-2,0), (0,2), (2,-2)}
     both have exactly 16 points, are NOT similar (mult(4) = 20 vs 18), and
     both have exact squared-distance palette S7 = {1, 3, 4, 7, 9, 12, 13}.
  3. Up to translation and the 12 dihedral symmetries of the triangular lattice,
     E1 and E2 are the ONLY two 16-point subsets of the radius-2 hexagon H2
     with squared distances contained in S7.
  4. Both E1 and E2 contain exactly 42 collinear triples (explicit examples
     asserted).
  5. Exact branch-and-bound max no-3-collinear subset of E1 is 9, and of E2 is 9.
  6. Regular n-gon check for n = 16, 17 (and 15): no 3 collinear, and exactly
     floor(n/2) distinct distances (8 for n=16,17; 7 for n=15).
"""

from __future__ import annotations

import math
from itertools import combinations


def tri_norm(p: tuple[int, int], q: tuple[int, int]) -> int:
    da, db = p[0] - q[0], p[1] - q[1]
    return da * da + da * db + db * db


def collinear(p: tuple[int, int], q: tuple[int, int], r: tuple[int, int]) -> bool:
    return (q[0] - p[0]) * (r[1] - p[1]) == (q[1] - p[1]) * (r[0] - p[0])


def dist_mults(pts: list[tuple[int, int]]) -> dict[int, int]:
    d: dict[int, int] = {}
    for p, q in combinations(pts, 2):
        n = tri_norm(p, q)
        d[n] = d.get(n, 0) + 1
    return dict(sorted(d.items()))


def canonical_tri(pts: list[tuple[int, int]]) -> tuple[tuple[int, int], ...]:
    def sym(p: tuple[int, int], k: int) -> tuple[int, int]:
        a, b = p
        for _ in range(k % 6):
            a, b = -b, a + b
        if k >= 6:
            a, b = b, a
        return (a, b)

    best = None
    for k in range(12):
        sp = sorted(sym(p, k) for p in pts)
        ox, oy = sp[0]
        normed = tuple((a - ox, b - oy) for a, b in sp)
        if best is None or normed < best:
            best = normed
    assert best is not None
    return best


def max_no3_exact(pts: list[tuple[int, int]]) -> tuple[int, list[tuple[int, int]]]:
    n = len(pts)
    bad_mask = [[0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            for k in range(j + 1, n):
                if collinear(pts[i], pts[j], pts[k]):
                    bad_mask[i][j] |= 1 << k
                    bad_mask[i][k] |= 1 << j
                    bad_mask[j][k] |= 1 << i

    best = [0]
    best_set: list[list[int]] = [[]]

    def dfs(chosen: list[int], avail: int, sz: int) -> None:
        if sz + avail.bit_count() <= best[0]:
            return
        if not avail:
            best[0] = sz
            best_set[0] = chosen[:]
            return
        lsb = avail & -avail
        v = lsb.bit_length() - 1
        rest = avail ^ lsb
        new_avail = rest
        for u in chosen:
            new_avail &= ~bad_mask[u][v]
        chosen.append(v)
        dfs(chosen, new_avail, sz + 1)
        chosen.pop()
        dfs(chosen, rest, sz)

    dfs([], (1 << n) - 1, 0)
    return best[0], [pts[i] for i in best_set[0]]


def regular_ngon_check(n: int) -> int:
    pts = [(math.cos(2 * math.pi * k / n), math.sin(2 * math.pi * k / n)) for k in range(n)]
    min_area = min(
        abs((q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]))
        for p, q, r in combinations(pts, 3)
    )
    assert min_area > 1e-6, f"regular {n}-gon unexpectedly nearly collinear: {min_area}"
    d2s = sorted((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 for p, q in combinations(pts, 2))
    clusters = 1 + sum(1 for a, b in zip(d2s, d2s[1:]) if b - a > 1e-7 * max(1.0, b))
    assert clusters == n // 2, f"regular {n}-gon: expected {n // 2} distances, got {clusters}"
    return clusters


def main() -> None:
    S7 = [1, 3, 4, 7, 9, 12, 13]

    # 1. Exact H, E1, E2 from Amit & Claude (hexagon:2610.00534v3)
    H = {(a, b) for a in range(-3, 4) for b in range(-3, 4) if a * a + a * b + b * b in {0, 1, 3}}
    assert len(H) == 13
    E1 = sorted(H | {(-2, 0), (-2, 2), (0, -2)})
    E2 = sorted(H | {(-2, 0), (0, 2), (2, -2)})
    assert len(E1) == 16 and len(E2) == 16

    m1 = dist_mults(E1)
    m2 = dist_mults(E2)
    assert list(m1) == S7 and list(m2) == S7
    assert m1[4] == 20 and m2[4] == 18
    assert m1[12] == 4 and m2[12] == 6
    assert canonical_tri(E1) != canonical_tri(E2)
    print(f"E1: mults = {m1}")
    print(f"E2: mults = {m2}")

    # 2. H2 uniqueness check (all 8 ways to kill the 3 diameter-16 pairs in H2)
    H2 = [(a, b) for a in range(-2, 3) for b in range(-2, 3) if abs(a + b) <= 2]
    assert len(H2) == 19
    pairs16 = [(p, q) for p, q in combinations(H2, 2) if tri_norm(p, q) == 16]
    assert len(pairs16) == 3
    seen = set()
    for bits in range(8):
        rem = {pairs16[i][(bits >> i) & 1] for i in range(3)}
        sub = [p for p in H2 if p not in rem]
        assert set(dist_mults(sub)) <= set(S7)
        seen.add(canonical_tri(sub))
    assert seen == {canonical_tri(E1), canonical_tri(E2)}
    print("H2 uniqueness OK: exactly 2 canonical 16-point S7 subsets (E1 and E2)")

    # 3. Collinear triples & exact max no-3-collinear subset
    for name, E in [("E1", E1), ("E2", E2)]:
        cols = [(p, q, r) for p, q, r in combinations(E, 3) if collinear(p, q, r)]
        assert len(cols) == 42
        assert ((-1, 0), (0, 0), (1, 0)) in cols
        mx, witness = max_no3_exact(E)
        assert mx == 9
        assert all(not collinear(p, q, r) for p, q, r in combinations(witness, 3))
        print(f"{name}: 42 collinear triples (incl. (-1,0),(0,0),(1,0)); exact max no-3-collinear = {mx}")

    # 4. Regular n-gon upper bounds for n = 15, 16, 17
    for n in (15, 16, 17):
        d = regular_ngon_check(n)
        print(f"regular {n}-gon: no 3 collinear, exactly {d} = floor({n}/2) distinct distances")

    print("*** ALL ERDOS #1082 (n=16,17) CHECKS PASSED ***")


if __name__ == "__main__":
    main()
