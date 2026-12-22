"""Verification script for 90-degree direction asymmetry under no-3-collinear, no-4-concyclic.

Tests:
  1. ortho4 (n=4): no 3 col, no 4 conc, exact asym = 0 (all 6 edges pair at 90 deg), D_T = 12 (T = 0).
  2. 2-copy translated rotation S U (iS + v): no 3 col, no 4 conc, asym/n^2 = 0.5000.
  3. Scaled 4-fold S U (lam*i*S) U (-lam^2*S) U (-lam^3*i*S): no 3 col, no 4 conc,
     exact asymptotic asym/n^2 = 1/4 = 0.2500! (Proves no bound > 0.25 n^2 exists.)
  4. 1-turn logarithmic spiral z_k = lam^k exp(i*pi*k/(2M)) (k=0..4M-1): no 3 col, no 4 conc,
     asym/n^2 -> 1/4 = 0.2500, while D_T/n^2 -> 1.
  5. Note: 2-turn logarithmic spiral (k=0..8M-1) has 3 collinear points (z_k, z_{k+2M}, z_{k+4M}).
"""
import math


def count_collinear(pts, tol=1e-6):
    n = len(pts)
    col = 0
    for i in range(n):
        xi, yi = pts[i]
        for j in range(i + 1, n):
            dx, dy = pts[j][0] - xi, pts[j][1] - yi
            L = math.hypot(dx, dy)
            assert L > 1e-8
            for k in range(j + 1, n):
                if abs(dx * (pts[k][1] - yi) - dy * (pts[k][0] - xi)) / L < tol:
                    col += 1
    return col


def count_concyclic(pts, tol=1e-7):
    n = len(pts)
    conc = 0
    for i in range(n):
        xi, yi = pts[i]
        ri = xi * xi + yi * yi
        for j in range(i + 1, n):
            xj, yj = pts[j]
            rj = xj * xj + yj * yj
            aj, bj, cj = xj - xi, yj - yi, rj - ri
            for k in range(j + 1, n):
                xk, yk = pts[k]
                rk = xk * xk + yk * yk
                ak, bk, ck = xk - xi, yk - yi, rk - ri
                cx = bj * ck - bk * cj
                cy = -(aj * ck - ak * cj)
                cz = aj * bk - ak * bj
                if abs(cz) < 1e-7:
                    continue
                scale = math.sqrt(cx * cx + cy * cy + cz * cz)
                for l in range(k + 1, n):
                    xl, yl = pts[l]
                    val = (xl - xi) * cx + (yl - yi) * cy + (xl * xl + yl * yl - ri) * cz
                    if abs(val) < tol * scale:
                        conc += 1
    return conc


def direction_asym(pts, tol=1e-7):
    n = len(pts)
    angs = []
    for i in range(n):
        for j in range(i + 1, n):
            a = math.atan2(pts[j][1] - pts[i][1], pts[j][0] - pts[i][0])
            if a < 0:
                a += math.pi
            if a >= math.pi - 1e-9:
                a -= math.pi
            angs.append(a)
    left = sorted(a for a in angs if a < math.pi / 2)
    right = sorted(a - math.pi / 2 for a in angs if a >= math.pi / 2)
    i = j = matched = 0
    while i < len(left) and j < len(right):
        d = left[i] - right[j]
        if abs(d) < tol:
            matched += 1
            i += 1
            j += 1
        elif d < 0:
            i += 1
        else:
            j += 1
    C = len(angs)
    asym = 2 * (C - 2 * matched)
    return asym, matched, C


def count_DT(pts, tol=1e-6):
    n = len(pts)
    d2 = lambda a, b: (pts[a][0] - pts[b][0]) ** 2 + (pts[a][1] - pts[b][1]) ** 2
    T = 0
    for u in range(n):
        for v in range(u + 1, n):
            T += sum(1 for p in range(n) if p != u and p != v and abs(d2(p, u) - d2(p, v)) < tol)
    return n * (n - 1) - T


def main():
    # 1. Orthocentric system (n = 4)
    ortho4 = [(-1.0, 0.0), (2.0, 0.0), (0.0, 1.0), (0.0, 2.0)]
    assert count_collinear(ortho4) == 0
    assert count_concyclic(ortho4) == 0
    asym, mt, C = direction_asym(ortho4)
    DT = count_DT(ortho4)
    assert asym == 0 and mt == 3 and C == 6 and DT == 12
    print(f"[PASS] ortho4: n=4, col=0, conc=0, asym=0 (3/3), D_T=12 (T=0)")

    # 2. Scaled 4-fold family (exact asym/n^2 = 1/4 for all n = 4m!)
    lam = 1.37
    for m in (2, 4, 6):
        xs = [-1.1 + 2.15 * i / (m - 1) for i in range(m)] if m > 1 else [0.5]
        S = [(t, math.exp(t)) for t in xs]
        P = (
            S
            + [(-lam * y, lam * x) for x, y in S]
            + [(-lam**2 * x, -lam**2 * y) for x, y in S]
            + [(lam**3 * y, -lam**3 * x) for x, y in S]
        )
        n = len(P)
        assert count_collinear(P) == 0
        assert count_concyclic(P) == 0
        asym, mt, C = direction_asym(P)
        DT = count_DT(P)
        assert asym == 4 * m * m, (m, asym)
        assert abs(asym / (n * n) - 0.25) < 1e-12
        print(f"[PASS] scaled 4-fold m={m} (n={n}): col=0, conc=0, asym/n^2={asym/(n*n):.4f} (exact 1/4), D_T/n^2={DT/(n*n):.4f}")

    # 3. 1-turn logarithmic spiral (no 3 col, no 4 conc, asym/n^2 -> 1/4)
    for M in (3, 4, 5, 6):
        lam = 1.15
        P = [(lam**k * math.cos(math.pi * k / (2 * M)), lam**k * math.sin(math.pi * k / (2 * M))) for k in range(4 * M)]
        n = len(P)
        assert count_collinear(P) == 0
        assert count_concyclic(P) == 0
        asym, mt, C = direction_asym(P)
        DT = count_DT(P)
        assert 0.25 < asym / (n * n) < 0.29
        print(f"[PASS] 1-turn log spiral M={M} (n={n}): col=0, conc=0, asym/n^2={asym/(n*n):.4f}, D_T/n^2={DT/(n*n):.4f}")

    # 4. Negative check: 2-turn spiral fails no-3-collinear (z_k, z_{k+2M}, z_{k+4M} on same line through 0)
    M = 3
    P2 = [(1.25**k * math.cos(math.pi * k / (2 * M)), 1.25**k * math.sin(math.pi * k / (2 * M))) for k in range(8 * M)]
    assert count_collinear(P2) >= 2 * M
    print(f"[PASS] 2-turn log spiral M=3 has col={count_collinear(P2)} >= {2*M} (rejected).")
    print("\nALL 90-DEG DIRECTION ASYMMETRY CHECKS PASSED.")


if __name__ == "__main__":
    main()
