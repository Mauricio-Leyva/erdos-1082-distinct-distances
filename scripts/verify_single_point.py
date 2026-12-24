"""Checks for SINGLE_POINT_1082.md: two regular m-gons, 4 | m, radii 1 and r = cos b + sqrt(1 + cos^2 b), b an odd multiple of pi/m.
With 60-digit arithmetic: how many distances each point sees, and whether three points are collinear.
For m = 2^s it also checks the 2-adic valuations used in the proof, through the norms of 2cos and 2sin."""
import math
from decimal import Decimal as D, getcontext

getcontext().prec = 60
PI = D("3.14159265358979323846264338327950288419716939937510582097494459")
EPS = D(10) ** -40


def cos_sin(k, m):
    x = PI * k / m
    s = t = x
    i = 1
    while abs(t) > D(10) ** -58:
        t = -t * x * x / ((i + 1) * (i + 2)); s += t; i += 2
    c = t = D(1)
    i = 0
    while abs(t) > D(10) ** -58:
        t = -t * x * x / ((i + 1) * (i + 2)); c += t; i += 2
    return c, s


def test(m, j):
    c = cos_sin(j, m)[0]
    r = c + (1 + c * c).sqrt()
    P = [cos_sin(2 * i, m) for i in range(m)] + [tuple(r * t for t in cos_sin(2 * i + 1, m)) for i in range(m)]
    seen, collinear = [], 0
    for i in (0, m):  # by symmetry one point of each polygon is enough
        d = sorted((P[i][0] - q[0]) ** 2 + (P[i][1] - q[1]) ** 2 for l, q in enumerate(P) if l != i)
        seen.append(1 + sum(b - a > EPS for a, b in zip(d, d[1:])))
        v = [(q[0] - P[i][0], q[1] - P[i][1]) for l, q in enumerate(P) if l != i]
        a = sorted((math.atan2(y, x) % math.pi, l) for l, (x, y) in enumerate(v))
        for u in range(len(a)):
            p, q = v[a[u][1]], v[a[(u + 1) % len(a)][1]]
            collinear += abs(p[0] * q[1] - p[1] * q[0]) < EPS
    return seen, collinear


for m in range(4, 88, 4):
    R = {j: test(m, j) for j in range(1, m // 2, 2)}
    good = [j for j in R if R[j] == ([m - 1, m - 1], 0)]
    bad = [j for j in R if j not in good]
    assert all(4 * j == m and m % 3 == 0 for j in bad) and good, (m, bad)  # only b = pi/4 with 3 | m
    if m & (m - 1) == 0:
        assert not bad
    print(f"n={2*m}: {len(good)} of {len(R)} radii give no three collinear and exactly n/2-1 = {m-1} distances from every point")

for s in range(2, 7):
    m = 2 ** s
    val = lambda f, k: math.log2(abs(math.prod(2 * f(math.pi * k * t / m) for t in range(1, 2 * m, 2))))
    for k in range(1, m):
        assert abs(val(math.sin, k) - 2 * (k & -k)) < 1e-6
        if k != m // 2:
            h = k + m // 2
            assert abs(val(math.cos, k) - 2 * (h & -h)) < 1e-6
print("valuations of 2sin(k pi/m) and 2cos(k pi/m) as in the proof, m = 4, ..., 64")

worst = -10 ** 9
for m in range(4, 64, 4):  # partial sums of e_d - v_d from the largest distance down (Conjecture 4)
    for j in range(1, m // 2, 2):
        if 4 * j == m and m % 3 == 0:
            continue
        c = math.cos(math.pi * j / m)
        r = c + math.sqrt(1 + c * c)
        P = [(math.cos(2 * i * math.pi / m), math.sin(2 * i * math.pi / m)) for i in range(m)]
        P += [(r * math.cos((2 * i + 1) * math.pi / m), r * math.sin((2 * i + 1) * math.pi / m)) for i in range(m)]
        total, last, group = 0, None, []
        pairs = sorted(((math.dist(P[a], P[b]), a, b) for a in range(2 * m) for b in range(a)), reverse=True)
        for d, a, b in pairs + [(-1.0, 0, 0)]:
            if last is not None and last - d > 1e-9:
                total += len(group) - len({x for e in group for x in e})
                worst = max(worst, total - m)
                group = []
            group.append((a, b))
            last = d
assert worst == 0
print("Conjecture 4 on the sets of section 1, n <= 120: largest partial sum = n/2")

s3 = D(3).sqrt()
# n = 8: the radius ratio is 2 cos 15 degrees, as in Harborth's set
assert abs(cos_sin(1, 4)[0] + (1 + cos_sin(1, 4)[0] ** 2).sqrt() - 2 * cos_sin(1, 12)[0]) < EPS
# The 9-point set of Erdos and Fishburn: triangles of circumradius 1, sqrt3 - 1 and 2 - sqrt3, the last two turned by 180 degrees
Q = []
for rad, k0 in ((D(1), 3), (s3 - 1, 9), (2 - s3, 9)):  # angles k0 * 30 degrees + 120 degrees * t
    for t in range(3):
        cs = cos_sin(k0 + 4 * t, 6)
        Q.append((rad * cs[0], rad * cs[1]))
counts = []
for i, p in enumerate(Q):
    d = sorted((p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2 for l, q in enumerate(Q) if l != i)
    counts.append(1 + sum(b - a > EPS for a, b in zip(d, d[1:])))
assert counts == [3, 3, 3, 4, 4, 4, 3, 3, 3] and sum(counts) == 30 < D("31.5")
assert all(abs(Q[i][0]) < EPS for i in (0, 3, 6))  # three points on the axis x = 0
print("Erdos-Fishburn 9-point set: sum of D(x) = 30 < 31.5, with three points on each axis of symmetry")
print("ALL CHECKS PASSED")
