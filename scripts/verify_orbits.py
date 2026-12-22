"""Independent cross-check (stdlib only) of rust/src/bin/{two,three}_orbits.rs.

For small k it recomputes, by a different and more naive method, the finite set

    Z = { z : |z| >= 1, V U zV (U centre) has <= L distances },   V = {zeta^j},

using ALL pairs of coincidence curves (no counting margin), and then tests EVERY pair
(z2, z3) from Z (no ratio filter).  It must reproduce |Z| from results/three_orbits_log.txt
and find exactly one violation up to similarity: k = 6, the 19-point triangular-lattice hexagon minus
its centre (n = 18, d = 8), which has collinear triples (checked here with integers).
"""
import cmath
import math
import os
import re
from itertools import combinations

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOL = 1e-6


def clusters(v, tol):
    v = sorted(v)
    return 1 + sum(1 for a, b in zip(v, v[1:]) if b - a > tol)


def orbit_points(k, zs, eps):
    pts = [z * cmath.exp(2j * math.pi * j / k) for z in zs for j in range(k)]
    return pts + [0j] if eps else pts


def count(k, zs, eps):
    """Distances from one representative of each orbit to all points."""
    pts = orbit_points(k, zs, eps)
    m = max(abs(z) ** 2 for z in zs)
    d = [abs(z - p) ** 2 for z in zs for p in pts]
    return clusters([x for x in d if x > 1e-10 * m], TOL * m)


def real_roots(a, b, c):
    s = max(abs(a), abs(b), abs(c))
    if abs(a) < 1e-12 * s:
        return [-c / b] if abs(b) > 1e-12 * s else []
    disc = b * b - 4 * a * c
    if disc < -1e-10 * s * s:
        return []
    q = math.sqrt(max(disc, 0.0))
    return [(-b + q) / (2 * a), (-b - q) / (2 * a)]


def meet(c1, c2):
    """Common points of p|z|^2 - 2 Re(conj(u) z) + q = 0 for two curves (p, u, q)."""
    p1, u1, q1 = c1
    p2, u2, q2 = c2
    det = u1.real * u2.imag - u1.imag * u2.real
    out = []
    if abs(det) > 1e-9:
        # u1.z = (p1 s + q1)/2, u2.z = (p2 s + q2)/2  with s = |z|^2
        def sol(r1, r2):
            return complex((r1 * u2.imag - r2 * u1.imag) / det, (u1.real * r2 - u2.real * r1) / det)
        A, B = sol(p1 / 2, p2 / 2), sol(q1 / 2, q2 / 2)
        for s in real_roots(abs(A) ** 2, 2 * (A * B.conjugate()).real - 1, abs(B) ** 2):
            out.append(A * s + B)
    else:
        # parallel gradients: eliminate the linear part, |z|^2 = s is then fixed
        w = (u1 * u2.conjugate()).real / abs(u1) ** 2 if abs(u1) > 0.5 else None
        if w is None:
            return meet(c2, c1) if abs(u2) > 0.5 else []
        den = p2 - w * p1
        if abs(den) < 1e-9:
            return []
        s = -(q2 - w * q1) / den
        x = (p1 * s + q1) / 2
        if s < 0 or s - x * x < -1e-9 * (1 + s):
            return []
        y = math.sqrt(max(s - x * x, 0.0))
        out += [u1 * complex(x, y), u1 * complex(x, -y)]
    return out


def norm(k, z):
    step = 2 * math.pi / k
    t = cmath.phase(z) % step
    if step - t < 1e-6:
        t = 0.0
    return abs(z), t


def build_Z(k, eps, L):
    h = k // 2
    ch = [2 - 2 * math.cos(2 * math.pi * j / k) for j in range(1, h + 1)] + ([1.0] if eps else [])
    root = [cmath.exp(2j * math.pi * j / k) for j in range(k)]
    cand = []
    # aligned: ray of phase 0 or pi/k against every curve
    for ph in (0.0, math.pi / k):
        ray = cmath.exp(1j * ph)
        Rs = [1.0] + [math.sqrt(a / b) for a in ch for b in ch]
        for u in root:
            c = (ray * u.conjugate()).real
            for a in ch:
                Rs += real_roots(1.0, -2 * c, 1 - a) + real_roots(1 - a, -2 * c, 1.0)
        cand += [R * ray for R in Rs if 1 - 1e-9 < R < 1e6]
    # non aligned: all pairs of curves, first X-curve rotated to j = 0
    X = [[(1.0, u, 1 - a) for a in ch] + [(1 - a, u, 1.0) for a in ch] for u in root]
    radial = [(1.0, 0j, -a / b) for a in ch for b in ch]
    for c1 in X[0]:
        for grp in X[1:] + [radial]:
            for c2 in grp:
                cand += [z for z in meet(c1, c2) if abs(z) > 1 - 1e-9]
    Z = []
    for z in cand:
        if min(abs(z - u) for u in root) < 1e-5:
            continue
        w = norm(k, z)
        if any(abs(w[0] - v[0]) < 1e-6 * w[0] and abs(w[1] - v[1]) < 1e-6 for v in Z):
            continue
        if count(k, [1 + 0j, z], eps) <= L:
            Z.append(w)
    return Z


def collinear_triples(pts):
    return sum(1 for a, b, c in combinations(pts, 3) if abs(((b - a).conjugate() * (c - a)).imag) < 1e-7)


def main():
    log = open(os.path.join(ROOT, "results", "three_orbits_log.txt"), encoding="utf-8").read()
    rust = {(int(k), int(e)): int(z) for k, e, z in re.findall(r"k=\s*(\d+) eps=(\d) .*?\|Z\|=\s*(\d+)", log)}
    violations = []
    for k in range(5, 11):
        for eps in ([False, True] if k % 2 else [False]):
            n = 3 * k + eps
            L = n // 2 - 1
            Z = build_Z(k, eps, L)
            assert len(Z) == rust[k, int(eps)], (k, eps, len(Z), rust[k, int(eps)])
            zs = [r * cmath.exp(1j * t) for r, t in Z]
            best = 10 ** 9
            for z2, z3 in combinations(zs, 2):
                d = count(k, [1 + 0j, z2, z3], eps)
                best = min(best, d)
                if d <= L:
                    violations.append((k, n, d, collinear_triples(orbit_points(k, [1 + 0j, z2, z3], eps))))
            print(f"k={k} eps={int(eps)} n={n}: |Z|={len(Z)} (matches Rust), min d over pairs of Z = {best}, floor(n/2) = {n // 2}")
    print("violations (k, n, d, collinear triples):", violations)
    assert violations and all(v[0] == 6 and v[2] == 8 and v[3] > 0 for v in violations)

    # exact integer check of that single exception
    H = [(a, b) for a in range(-2, 3) for b in range(-2, 3) if abs(a + b) <= 2 and (a, b) != (0, 0)]
    D = {(a - c) ** 2 + (a - c) * (b - d) + (b - d) ** 2 for (a, b), (c, d) in combinations(H, 2)}
    col = sum(1 for p, q, r in combinations(H, 3) if (q[0] - p[0]) * (r[1] - p[1]) == (q[1] - p[1]) * (r[0] - p[0]))
    assert len(H) == 18 and len(D) == 8 and col > 0
    print(f"exact: hexagon H2 minus centre has 18 points, squared distances {sorted(D)}, {col} collinear triples")

    # constants of the hand proofs
    for k in range(119, 2000):
        assert 2 * (k + 2 * (k // 2) - 14 - 22 - 22) >= 3 * k + 1
    for k in range(142, 2000):
        assert 2 * (3 * -(-k // 2) + 2 * (k // 2) - 140) >= 3 * k + 1 and 5 * k - 1 - 84 >= 3 * k + 1
    for k in range(85, 2000):
        assert 2 * (k // 2) + -(-k // 2) - 42 >= k
    for M in range(2, 400):
        X = (M + 1) // 2
        for k in (289 * M, 289 * M + 1, 400 * M):
            assert X * k >= M + 1 + 44 * (M + X) ** 2
    print("hand-proof constants OK")
    print("ALL ORBIT CROSS-CHECKS PASSED")


if __name__ == "__main__":
    main()
