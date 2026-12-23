"""Checks for RICH_CIRCLE_1082.md (a few seconds).

1. thresholds(): the inequality of section 4, on boxes covering every configuration of circle sizes.
   uniform():    the same for the bound (5/2) n^(7/8), largest circle >= n/10, and the constants used below n/10.
2. counting():   Lemma 1 and the bound of Lemma 2 on concentric lattice circles, in exact integer arithmetic.
3. curves():     two shifts of a curve cos y = A + B cos x meet at most four times; at most four marks have an angle 0 or pi.
4. adversary():  random configurations of circle sizes, checked without the monotonicity used in thresholds().
"""
import math
import random
from collections import Counter

STATED = [(1 / 2, 4e4), (2 / 5, 5e5), (1 / 3, 2e6), (1 / 4, 3e7), (1 / 5, 2e8), (1 / 10, 5e10)]
GEN = 232 ** (1 / 3)          # Lemma 2, A != 0: marks <= GEN (W^2/L)^(1/3) + 8
EQ = 2 * 58 ** (1 / 3)        # Lemma 2, A = 0:  marks <= EQ (W^2/L)^(1/3) + 2
SAFE = 1 + 1e-6


def contradiction(x1, x2, m1, m2, q):
    """m1 tables to circle 1 and m2 to circle 2 are incompatible with 2k + 1 <= q."""
    if m2 and min(x1 * x2, x2 * x2) * q < 9.7:      # Lemma 2 needs L >= 9.7 q
        return False
    same1, same2, mixed = m1 * (m1 - 1) // 2, m2 * (m2 - 1) // 2, m1 * m2
    cost = same1 * GEN * x1 ** (-2 / 3)
    if m2:
        equal = min(m1, m2)                          # pairs of tables with equal sums of squared radii
        cost += same2 * GEN * x2 ** (-2 / 3) + ((mixed - equal) * GEN + equal * EQ) * (x1 * x2) ** (-1 / 3)
    pairs = same1 + same2 + mixed
    return q * (m1 * x1 + m2 * x2 - 1) > (1 + 4 * pairs + q ** (2 / 3) * cost / 2) * SAFE


def excluded(x1, x2, circles, q):
    return any(contradiction(x1, x2, m1, m2, q)
               for m1 in range(1, min(circles, 14) + 1)
               for m2 in range(0, (min(circles - 1, 8) if x2 > 0 else 0) + 1))


def thresholds():
    for c, n0 in STATED:
        q, step, x, boxes = n0 - 1, 1e-3, c, 0
        assert x * x * q > 9.7
        while x < 1:
            y = min(1.0, x + step)
            least = max(2, math.ceil(1 / y - 1e-12))
            for circles in range(least, least + 16):
                assert excluded(x, max(0.0, (1 - y) / (circles - 1)) * (1 - 1e-12), circles, q), (c, x, circles)
                boxes += 1
            assert least + 16 >= 14 and excluded(x, 0.0, 10 ** 6, q), (c, x)
            x = y
        assert excluded(1.0, 0.0, 2, q)
        print(f"a circle with at least {c:.4g} n points: excluded for n >= {n0:.0e} ({boxes} boxes)")


def uniform(constant=2.5):
    x, step, boxes = 0.1, 1e-3, 0
    while x < 1:
        y = min(1.0, x + step)
        q = (constant / y) ** 8                      # x1 <= y forces n - 1 >= q
        assert x * x * q > 9.7
        least = max(2, math.ceil(1 / y - 1e-12))
        for circles in range(least, least + 16):
            assert excluded(x, max(0.0, (1 - y) / (circles - 1)) * (1 - 1e-12), circles, q), (x, circles)
            boxes += 1
        assert excluded(x, 0.0, 10 ** 6, q), x
        x = y
    # x1 < 1/10: total weight of the tables is at most 2.53 / x1 (rho = circles * x1 in [1, 2])
    h, top = 1e-5, 0.0
    for i in range(100000):
        lo, hi = 1 + i * h, 1 + (i + 1) * h
        s = hi + (hi - 1) / 9
        top = max(top, hi + ((2 - lo) * s + 0.1) * s ** (1 / 3))
    main = GEN / 4 * 2.53 ** 2 / constant ** (8 / 3)
    assert top < 2.53 and main < 0.86
    print(f"(5/2) n^(7/8): {boxes} boxes for x1 >= 1/10; below, weight {top:.4f} < 2.53 and main term {main:.4f} < 0.86")


def lattice_circle(r2):
    r = math.isqrt(r2)
    return [(a, b) for a in range(-r, r + 1) for b in range(-r, r + 1) if a * a + b * b == r2]


def counting():
    rng, worst, tests = random.Random(1), 0.0, 0
    radii = [325, 425, 650, 725, 845, 850, 925, 1105, 1625, 1885, 2210, 5525, 27625]
    full = {r: lattice_circle(r) for r in radii}
    for _ in range(400):
        chosen = rng.sample(radii, rng.randint(2, 4))
        circ = {r: rng.sample(full[r], rng.randint(max(4, len(full[r]) // 2), len(full[r]))) for r in chosen}
        pts = [p for r in chosen for p in circ[r]]
        dist = {(a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 for i, a in enumerate(pts) for b in pts[:i]}
        k = len(dist)
        lists, seen = [], set()
        for r in chosen:
            for s in chosen:
                if frozenset((r, s)) in seen or rng.random() < 0.3:
                    continue
                seen.add(frozenset((r, s)))
                pin = rng.choice(circ[r])
                h = Counter((pin[0] - b[0]) ** 2 + (pin[1] - b[1]) ** 2 for b in circ[s] if b != pin)
                assert max(h.values()) <= 2
                lists.append((h, r + s, len(circ[s])))
        total, marks = sum(sum(h.values()) for h, _, _ in lists), 0
        for i, (h, sh, u) in enumerate(lists):
            for g, sg, v in lists[:i]:
                e = sum(h[d] * g[d] for d in h if d in g)
                marks += e
                bound = max(27.8 * (2 * k + 1) ** 2 / (u * v), (EQ if sh == sg else GEN) * ((2 * k + 1) ** 4 / (u * v)) ** (1 / 3)) + 8
                assert e <= bound
                worst = max(worst, e / bound)
        assert 4 * k >= 2 * total - marks
        tests += 1
    print(f"counting: {tests} sets on lattice circles, Lemma 1 holds; marks at most {worst:.2f} of the bound of Lemma 2")


def angle(x):
    x %= 2 * math.pi
    return 0 if min(x, 2 * math.pi - x) < 1e-7 else round(x, 6)


def curves():
    rng, best, special = random.Random(2), 0, 0
    grid = 4000
    for _ in range(1500):
        a, b = rng.uniform(-1.5, 1.5), math.exp(rng.uniform(-2, 2))
        s, t = rng.uniform(-math.pi, math.pi), rng.uniform(-math.pi, math.pi)
        if rng.random() < 0.5:
            s, t = s / 20, t / 20
        meets = 0
        for sign in (1, -1):
            prev = None
            for i in range(grid + 1):
                x = 2 * math.pi * i / grid
                v = a + b * math.cos(x)
                if abs(v) > 1:
                    prev = None
                    continue
                g = math.cos(sign * math.acos(v) - t) - a - b * math.cos(x - s)
                if prev is not None and (g > 0) != (prev > 0):
                    meets += 1
                prev = g
        best = max(best, meets)
        ends = set()
        for cx, cy in [(1, a + b), (-1, a - b), ((1 - a) / b, 1), ((-1 - a) / b, -1)]:
            if abs(cx) <= 1 and abs(cy) <= 1:
                X, Y = math.acos(cx), math.acos(cy)
                ends |= {(angle(e * X), angle(f * Y)) for e in (1, -1) for f in (1, -1)}
        special = max(special, len(ends))
    assert best <= 4 and special <= 4
    print(f"curves: at most {best} intersections of two shifts, at most {special} marks with an angle 0 or pi")


def adversary():
    rng = random.Random(3)
    for c, n0 in STATED:
        for _ in range(4000):
            circles = rng.choice([2, 3, 4, 5, 6, 8, 12, 20])
            w = [rng.random() ** rng.choice([0.05, 1, 4]) for _ in range(circles)]
            x = sorted((v / sum(w) for v in w), reverse=True)
            if x[0] < c:
                continue
            assert excluded(x[0], x[1], circles, n0 - 1), (c, x)
    print("adversary: random circle sizes never escape")


if __name__ == "__main__":
    thresholds()
    uniform()
    counting()
    curves()
    adversary()
    print("RICH CIRCLE CHECKS PASSED")
