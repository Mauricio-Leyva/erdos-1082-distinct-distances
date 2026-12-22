"""Exact verification of Harborth's H8 and the Xichuan/eigensolver 42-point set.

Uses only integer arithmetic in Q(zeta_84) (see exact_algebra.py).
Everything here is exact: distances are compared as elements of Q(zeta_84)
(actually real subfield), and collinearity determinants are exact zeros.
"""
from __future__ import annotations
import json
import sys
from itertools import combinations
from collections import defaultdict

from exact_algebra import CycloField

F = CycloField(84)
ZERO = tuple([0] * F.deg)


def sp(*terms):
    """Sparse polynomial from (exponent, coeff) pairs."""
    out = {}
    for e, c in terms:
        if c:
            e %= F.n
            out[e] = out.get(e, 0) + c
    return {e: c for e, c in out.items() if c}


def sp_add(a, b, sign=1):
    out = dict(a)
    for e, c in b.items():
        out[e] = out.get(e, 0) + sign * c
    return {e: c for e, c in out.items() if c}


def sp_scale(a, k):
    return {e: c * k for e, c in a.items() if c * k}


def sp_neg_exp(a, shift):
    """Multiply sparse polynomial by zeta^shift (mod zeta^84=1)."""
    return {(e + shift) % F.n: c for e, c in a.items() if c}


def sp_mul(a, b):
    return F.sparse_mul(a, b)


def sp_red(a):
    return F.sparse_reduce(a)


# Coordinates below are (X, Y) = (2*x, 2*y) as sparse integer polynomials in zeta_84.

def point_scaled(xdict, ydict):
    return (xdict, ydict)


def h8_points(inward=False):
    # square vertices (+-2,0),(0,+-2); apexes (+-a,+-a) with a = 1 +- sqrt(3)
    # X=2x, Y=2y.
    pts = []
    for x, y in [(2, 0), (-2, 0), (0, 2), (0, -2)]:
        pts.append((sp((0, 2 * x)), sp((0, 2 * y))))
    sq3 = sp((7, 1), (77, 1))  # zeta^7 + zeta^-7 = 2 cos(pi/6) = sqrt(3)
    a = sp_add(sp((0, 1)), sq3, +1 if not inward else -1)
    a2 = sp_scale(a, 2)  # 2a
    for sx, sy in [(1, 1), (-1, 1), (-1, -1), (1, -1)]:
        pts.append((sp_scale(a2, sx), sp_scale(a2, sy)))
    return pts


def xichuan_points(N=21):
    # zeta = zeta_84.  Outer vertex k at angle 4k*(2pi/84);
    # inner vertex k at angle (4k+2)*(2pi/84), radius r0 = 2 cos(3pi/7).
    z = F.n
    pts = []
    # outer
    for k in range(N):
        a = (4 * k) % z
        X = sp((a, 1), ((-a) % z, 1))
        Y = sp(((a - 21) % z, 1), ((-a - 21) % z, -1))
        pts.append((X, Y))
    # r0 = zeta^18 + zeta^-18 (N=21 uses pi/21 offset; r0 fixed)
    r0 = sp((18, 1), ((z - 18) % z, 1))
    for k in range(N):
        a = (4 * k + 2) % z
        cos2 = sp((a, 1), ((-a) % z, 1))  # 2 cos(theta)
        sin2 = sp(((a - 21) % z, 1), ((-a - 21) % z, -1))  # 2 sin(theta)
        X = sp_mul(r0, cos2)
        Y = sp_mul(r0, sin2)
        pts.append((X, Y))
    return pts, r0


def dist_table(pts):
    n = len(pts)
    dist = [[None] * n for _ in range(n)]
    mult = defaultdict(int)
    for i in range(n):
        for j in range(i + 1, n):
            dx = sp_add(pts[j][0], pts[i][0], -1)
            dy = sp_add(pts[j][1], pts[i][1], -1)
            d = sp_red(sp_add(sp_mul(dx, dx), sp_mul(dy, dy)))
            dist[i][j] = dist[j][i] = d
            mult[d] += 1
    return dist, mult


def det_scaled(pts, i, j, k):
    dx1 = sp_add(pts[j][0], pts[i][0], -1)
    dy1 = sp_add(pts[j][1], pts[i][1], -1)
    dx2 = sp_add(pts[k][0], pts[i][0], -1)
    dy2 = sp_add(pts[k][1], pts[i][1], -1)
    v = sp_add(sp_mul(dx1, dy2), sp_mul(dy1, dx2), -1)
    return sp_red(v)


def analyze(name, pts, local_expected=None):
    n = len(pts)
    dist, mult = dist_table(pts)
    global_count = len(mult)
    local = []
    for i in range(n):
        vals = set()
        for j in range(n):
            if i != j:
                vals.add(dist[i][j])
        local.append(len(vals))
    collinear = []
    # precompute differences for speed
    diffs = [[None] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i == j:
                diffs[i][j] = (sp(), sp())
            else:
                diffs[i][j] = (
                    sp_add(pts[j][0], pts[i][0], -1),
                    sp_add(pts[j][1], pts[i][1], -1),
                )
    for i in range(n):
        for j in range(i + 1, n):
            dx1, dy1 = diffs[i][j]
            for k in range(j + 1, n):
                dx2, dy2 = diffs[i][k]
                val = sp_red(sp_add(sp_mul(dx1, dy2), sp_mul(dy1, dx2), -1))
                if val == ZERO:
                    collinear.append((i, j, k))
    print(f"== {name}: n={n}")
    print(f"   GLOBAL distinct squared distances (exact): {global_count}")
    print(f"   multiplicities sorted by value: {sorted(mult.values())}")
    print(f"   local distance counts: min={min(local)} max={max(local)}"
          + (f" expected={local_expected}" if local_expected is not None else ""))
    print(f"   collinear triples (exact): {len(collinear)} {collinear[:5]}")
    return {
        "n": n,
        "global_distances": global_count,
        "multiplicities": sorted(mult.values()),
        "local_min": min(local),
        "local_max": max(local),
        "collinear_triples": len(collinear),
        "mult_by_value": mult,
        "dist": dist,
    }


def matching_lower_bound(edges, n):
    """Greedy maximal matching size (a valid lower bound on max matching)."""
    used = [False] * n
    m = 0
    for a, b in edges:
        if not used[a] and not used[b]:
            used[a] = used[b] = True
            m += 1
    return m


def max_independent_set(adj, n):
    """Exact max independent set on n<=64 via max clique on complement."""
    full = [(1 << n) - 1] * 1
    comp = [0] * n
    for i in range(n):
        m = 0
        for j in range(n):
            if i != j and not ((adj[i] >> j) & 1):
                m |= 1 << j
        comp[i] = m
    best = 0

    def expand(avail, size):
        nonlocal best
        if size > best:
            best = size
        if not avail:
            return
        if size + avail.bit_count() <= best:
            return
        # greedy coloring upper bound on clique in comp induced by avail
        order = []
        colors = []
        rem = avail
        color = 0
        while rem:
            color += 1
            q = rem
            while q:
                lsb = q & -q
                v = lsb.bit_length() - 1
                rem ^= lsb
                q ^= lsb
                q &= ~comp[v]
                order.append(v)
                colors.append(color)
        cur = avail
        for idx in range(len(order) - 1, -1, -1):
            if size + colors[idx] <= best:
                return
            v = order[idx]
            bit = 1 << v
            na = cur & comp[v]
            if size + 1 + na.bit_count() > best:
                expand(na, size + 1)
            cur ^= bit

    expand(full[0], 0)
    return best


def deletion_analysis(res, name="Xichuan"):
    n = res["n"]
    dist = res["dist"]
    by_val = defaultdict(list)
    for i in range(n):
        for j in range(i + 1, n):
            by_val[dist[i][j]].append((i, j))
    # exact min vertex cover = n - max independent set of the distance graph
    adj_by_val = {}
    for v, edges in by_val.items():
        adj = [0] * n
        for a, b in edges:
            adj[a] |= 1 << b
            adj[b] |= 1 << a
        adj_by_val[v] = adj
    tau = {v: n - max_independent_set(adj, n) for v, adj in adj_by_val.items()}
    D = len(by_val)
    print(f"\n-- deletion analysis for {name} (D={D}, n={n}):")
    print("   distance multiplicity -> exact min vertex cover tau (sorted):")
    print("  ", sorted((len(by_val[v]), tau[v]) for v in by_val))
    feasible_removals = []
    for t in range(0, min(30, n)):
        killable = sum(1 for v in by_val if tau[v] <= t)
        nrem = n - t
        threshold = nrem // 2 - 1
        need = D - threshold
        if killable >= need:
            feasible_removals.append((t, nrem, need, killable))
    print("   t where #classes with tau<=t >= classes that must be killed:",
          feasible_removals if feasible_removals else "NONE for t<30")
    for t in [0, 1, 2, 4, 8, 12, 16, 20, 24]:
        if t >= n:
            continue
        need = D - ((n - t) // 2 - 1)
        killable = sum(1 for v in by_val if tau[v] <= t)
        print(f"   t={t}: n'={n-t}, need dismiss >= {need} classes to beat floor(n'/2); "
              f"classes with exact tau<={t} = {killable}; "
              f"impossible by this bound? {killable < need}")


def xichuan_deletion_bound(xres):
    """Exact ring argument proving no subset with >=21 points beats floor(n'/2)."""
    n = xres["n"]
    dist = xres["dist"]
    by_val = defaultdict(list)
    for i in range(n):
        for j in range(i + 1, n):
            by_val[dist[i][j]].append((i, j))
    tau = {}
    kinds = {}
    for v, edges in by_val.items():
        adj = [0] * n
        oo = ii = cross = 0
        for a, b in edges:
            adj[a] |= 1 << b
            adj[b] |= 1 << a
            if a < 21 and b < 21:
                oo += 1
            elif a >= 21 and b >= 21:
                ii += 1
            else:
                cross += 1
        tau[v] = n - max_independent_set(adj, n)
        if cross == 0 and oo > 0 and ii == 0:
            kinds[v] = "OO"
        elif cross == 0 and ii > 0 and oo == 0:
            kinds[v] = "II"
        elif oo == 0 and ii == 0 and cross > 0:
            kinds[v] = "cross"
        else:
            kinds[v] = "mixed"
    cnt = defaultdict(int)
    for v in by_val:
        cnt[kinds[v]] += 1
    assert cnt["OO"] == 9 and cnt["II"] == 9 and cnt["cross"] == 10 and cnt["mixed"] == 1, cnt
    # Every pure internal class has tau in {11,12,14}; cross tau=21; mixed tau=27.
    assert sorted(tau[v] for v in by_val if kinds[v] in ("OO", "II")) == [11]*12 + [12]*4 + [14]*2
    assert all(tau[v] == 21 for v in by_val if kinds[v] == "cross")
    assert [tau[v] for v in by_val if kinds[v] == "mixed"] == [27]
    D = len(by_val)
    for t in range(0, 22):
        need = D - ((n - t) // 2 - 1)
        if t <= 10:
            maxkill = 0
        elif t <= 20:
            maxkill = 9  # at most one ring has >=11 deletions; crosses need 21
        else:
            maxkill = 9 + 10  # t=21: still only one ring, + at most all cross classes
        assert maxkill < need, (t, maxkill, need)
    print("   ring bound: exact tau table (9 OO + 9 II tau 11/12/14, 10 cross tau 21, 1 mixed tau 27)")
    print("   ring bound: for every t<=21, max killable classes < needed -> NO subset of size 42-t can beat floor(n'/2)")


def main():
    out = {}
    hp = h8_points(False)
    hres = analyze("Harborth H8 outward", hp, local_expected=3)
    out["H8"] = {k: hres[k] for k in ["n", "global_distances", "multiplicities",
                                      "local_min", "local_max", "collinear_triples"]}
    hp_in = h8_points(True)
    hres_in = analyze("Harborth H8 inward", hp_in, local_expected=3)
    out["H8_inward"] = {k: hres_in[k] for k in ["n", "global_distances", "multiplicities",
                                                "local_min", "local_max", "collinear_triples"]}

    xp, r0 = xichuan_points(21)
    # exact polynomial identity for r0: r0^3 - r0^2 - 2 r0 + 1 = 0
    r3 = sp_mul(sp_mul(r0, r0), r0)
    r2 = sp_mul(r0, r0)
    expr = sp_add(sp_add(r3, r2, -1), sp_scale(r0, 2), -1)
    poly_val = list(sp_red(expr))
    poly_val[0] += 1
    print("\nXichuan r0 satisfies r0^3-r0^2-2r0+1 = 0 exactly:", tuple(poly_val) == ZERO)
    xres = analyze("Xichuan/eigensolver 2 x 21-gon (half-step rotation)", xp, local_expected=20)
    out["Xichuan42"] = {k: xres[k] for k in ["n", "global_distances", "multiplicities",
                                             "local_min", "local_max", "collinear_triples"]}
    # forum equalities
    d = xres["dist"]
    # points 0..20 outer, 21..41 inner
    print("forum equality ||A1A4||=||A1B4|| exact:",
          d[0][3] == d[0][21 + 3])
    print("forum equality ||B1B10||=||B1A5|| exact:",
          d[21][21 + 9] == d[21][4])
    out["Xichuan42"]["forum_eq1"] = bool(d[0][3] == d[0][21 + 3])
    out["Xichuan42"]["forum_eq2"] = bool(d[21][21 + 9] == d[21][4])
    # Write the exact pair -> distance-class table for subset searches.
    uniq = sorted({d[i][j] for i in range(42) for j in range(i + 1, 42)})
    idmap = {v: k for k, v in enumerate(uniq)}
    with open("../results/xichuan42_pairs.txt", "w") as f:
        f.write(f"# n=42 classes={len(uniq)}\n")
        for i in range(42):
            for j in range(i + 1, 42):
                f.write(f"{i} {j} {idmap[d[i][j]]}\n")
    deletion_analysis(xres)
    xichuan_deletion_bound(xres)

    # Compare with non-half-step variant numerically? exact check of collinearity not needed.
    with open("../results/exact_constructions.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nwrote ../results/exact_constructions.json")


if __name__ == "__main__":
    main()
