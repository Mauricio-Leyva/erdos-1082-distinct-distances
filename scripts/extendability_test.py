"""Numerical extendability tests (double precision, huge separation margins).

For a set P with palette V (squared distances), any new point Q whose squared
distances to all points of P lie in V must lie in the intersection of two
circles centred at any two fixed points of P with radii from V.  This finite
test enumerates those intersections and checks all distances.  It is a
numerical test with margins >> 1e-10, not an exact algebraic certificate.
"""
import math
from itertools import combinations


def pal_sq(pts, tol=1e-9):
    raw = sorted({
        (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2
        for p, q in combinations(pts, 2)
    })
    vals = []
    for v in raw:
        if not vals or v - vals[-1] > tol * max(1.0, abs(v)):
            vals.append(v)
    return vals


def test_addable(name, pts, tol=1e-6, verbose=True):
    V = pal_sq(pts)
    A0, A1 = pts[0], pts[1]
    dx, dy = A1[0] - A0[0], A1[1] - A0[1]
    D2 = dx * dx + dy * dy
    D = math.sqrt(D2)
    found = []
    best_dev = 9.0
    n_int = 0
    for d0sq in V:
        for d1sq in V:
            r0, r1 = math.sqrt(d0sq), math.sqrt(d1sq)
            if r0 + r1 < D - 1e-9 or abs(r0 - r1) > D + 1e-9:
                continue
            a = (r0 * r0 - r1 * r1 + D2) / (2 * D)
            h2 = r0 * r0 - a * a
            if h2 < -1e-9:
                continue
            h = math.sqrt(max(0.0, h2))
            xm, ym = A0[0] + a * dx / D, A0[1] + a * dy / D
            for sgn in (1, -1):
                px = xm + sgn * h * (-dy) / D
                py = ym + sgn * h * dx / D
                n_int += 1
                if min((px - q[0]) ** 2 + (py - q[1]) ** 2 for q in pts) < 1e-12:
                    continue
                dev = 0.0
                for qx, qy in pts:
                    dd = (px - qx) ** 2 + (py - qy) ** 2
                    dev = max(dev, min(abs(dd - v) for v in V))
                best_dev = min(best_dev, dev)
                if dev < tol * max(1.0, max(V)):
                    found.append((px, py, dev))
    if verbose:
        print(f"{name}: palette={len(V)}, intersections={n_int}, "
              f"new points={len(found)}, best deviation={best_dev:.3e}")
    return found, best_dev


def H8():
    s = 2.0
    a = 1.0 + math.sqrt(3.0)
    return [(s, 0), (-s, 0), (0, s), (0, -s), (a, a), (-a, a), (-a, -a), (a, -a)]


def xichuan():
    N = 21
    r = 2.0 * math.cos(3.0 * math.pi / 7.0)
    pts = []
    for k in range(N):
        th = 2.0 * math.pi * k / N
        pts.append((math.cos(th), math.sin(th)))
    for k in range(N):
        th = 2.0 * math.pi * k / N + math.pi / N
        pts.append((r * math.cos(th), r * math.sin(th)))
    return pts


def lattice_A():
    A = [(0, 0), (1, 0), (4, -6), (3, -6), (6, -4), (6, -3),
         (5, -2), (5, -3), (3, -5), (2, -5), (1, -1), (0, -1)]
    s3 = math.sqrt(3.0) / 2.0
    return [(a + 0.5 * b, s3 * b) for a, b in A]


if __name__ == "__main__":
    test_addable("Harborth H8", H8())
    test_addable("Xichuan 42", xichuan())
    test_addable("Lattice 12-point A", lattice_A())
