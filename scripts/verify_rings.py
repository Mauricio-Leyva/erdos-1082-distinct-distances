"""Checks for RINGS_1082.md (about 5 seconds).

1. numbers():     the final inequalities of the three theorems (constants only).
2. energy():      counts of equal segments on concentric rings, against the bounds of sections 1 and 2.
3. two_circles(): Lemma 3 and the bad incidences of section 5 for circles of the lattice that are not concentric, in exact
                  integers. Only common points of the lattice are seen, not every intersection of the curves.
"""
import itertools
import math
import random
from collections import Counter


def numbers():
    # Theorem 1: c <= n^(1/4)/8 rings, every ring with less than n/2 points. Divide by n^2: the slack grows with n.
    slack = lambda n: 2 * (n - 1) * (n - 2) / n ** 2 - 1.5 - 35.8 / 64 / n ** 0.5 - 7.75 / 16
    assert 2 * 58 ** (1 / 3) < 7.75 and 232 ** (1 / 3) < 7.75
    assert slack(65536) > 0 and all(slack(65536 * 2 ** i) < slack(65536 * 2 ** (i + 1)) for i in range(40))
    # Theorem 1, second part: c <= n^(1/4)/4 and rings with less than (5/2) n^(7/8) points, n >= 10^9
    slack2 = lambda n: 2 * (n - 1) * (n - 2) / n ** 2 - 10 / n ** 0.125 - 35.8 / 16 / n ** 0.5 - 7.75 * 0.25 ** (4 / 3)
    assert slack2(1e9) > 0 and all(slack2(1e9 * 2 ** i) < slack2(1e9 * 2 ** (i + 1)) for i in range(40))
    # Theorem 2: the coefficient of N^2/n is at least 1.4 (N, n >= 4096), so N^2 < 10/1.4 n^(15/8) < 9 n^(15/8)
    assert 2 * (1 - 1 / 4096) ** 2 - 7.75 / 16 - 35.8 / 64 / 4096 ** 0.5 > 1.4 and 10 / 1.4 < 9
    # Theorem 3 (m >= 4 n^(3/4), n >= 256, so m >= 256) and the corollary
    assert 232 ** (1 / 3) < 6.15 and 2 * 4 ** (4 / 3) > 12.6 and 6.15 + 53.8 / 256 ** (2 / 3) < 7.5
    assert 6 ** 16 < 3e12
    # the convexity step: 4x^2 - 2x^3 <= 3x/2 on [0, 1/2]
    assert all(4 * x * x - 2 * x ** 3 <= 1.5 * x + 1e-15 for x in (i / 2000 for i in range(1001)))
    print(f"numbers: slack {slack(65536):.4f} at n=65536, {slack2(1e9):.4f} at n=10^9")


def energy():
    rng = random.Random(7)
    worst_same = worst_other = 0.0
    for trial in range(60):
        c = rng.randint(1, 6)
        m = rng.choice([12, 24, 30, 36, 48])
        radii = rng.sample([1.0, 0.5, 2.0, 3 ** 0.5, 2 ** 0.5, 2 * math.cos(math.pi / 5), 1.5, 0.7], c)
        rings = []
        for r in radii:
            keep = range(m) if trial % 2 else rng.sample(range(m), rng.randint(m // 3, m))
            ph = rng.choice([0, 0, 0.5])
            rings.append([(r * math.cos(2 * math.pi * (i + ph) / m), r * math.sin(2 * math.pi * (i + ph) / m)) for i in keep])
        t = [len(x) for x in rings]
        cnt = {}
        for i, j in itertools.product(range(c), repeat=2):
            cnt[i, j] = Counter(round((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2, 7) for a in rings[i] for b in rings[j] if a is not b)
        same = other = 0
        for (i, j), (u, v) in itertools.product(cnt, repeat=2):
            q = sum(x * cnt[u, v][d] for d, x in cnt[i, j].items())
            if {i, j} == {u, v}:
                assert q <= 2 * t[i] * t[j] * min(t[i], t[j])
                same += q
            else:
                w, l = t[j] * t[v], t[i] * t[u]
                b = 7.75 * (w * l) ** (2 / 3) + 27.8 * w + 8 * l
                assert q <= b
                worst_other = max(worst_other, q / b)
                other += q
        n = sum(t)
        bound = 4 * n * sum(x * x for x in t) - 2 * sum(x ** 3 for x in t)
        assert same <= bound
        worst_same = max(worst_same, same / bound)
        k = len(set().union(*cnt.values()))
        assert (same + other) * k >= (n * (n - 1)) ** 2
    print(f"energy: 60 ring sets; same rings reach {worst_same:.2f} of the bound, different rings {worst_other:.2f}")


def two_circles():
    d = lambda p, q: (p[0] - q[0]) ** 2 + (p[1] - q[1]) ** 2
    centres = [(0, 0), (3, 4), (5, 0), (1, 0), (4, 7), (-1, 1), (7, 1)]      # some of them lie on other circles
    circ = {(o, r): [(x + o[0], y + o[1]) for x in range(-10, 11) for y in range(-10, 11) if x * x + y * y == r]
            for o in centres for r in (25, 50, 65, 85)}
    pairs = most = tested = 0
    worst = 0.0
    for (I, A), (J, B) in itertools.product(circ.items(), repeat=2):
        o = J[0]
        if I[0] == o or (I[0] > o and I[1] != J[1]):
            continue
        good, bad = [], 0
        for a, a2 in itertools.product(A, repeat=2):
            mask = 0
            for i, b in enumerate(B):
                e = d(a, b)
                for j, b2 in enumerate(B):
                    if e == d(a2, b2):
                        mask |= 1 << (i * len(B) + j)
            x, y = d(a, o), d(a2, o)
            if x and y and x != y:
                good.append(mask)
            else:
                bad += bin(mask).count("1")
        m, l = len(A), len(B)
        assert bad <= 8 * m * l + l * l                                      # 9 m^2 when both circles have m points
        worst = max(worst, bad / (8 * m * l + l * l))
        for p, q in itertools.combinations(good, 2):
            most = max(most, bin(p & q).count("1"))
        assert most <= 4, (I, J)
        pairs += len(good) * (len(good) - 1) // 2
        tested += 1
    print(f"two circles: {tested} pairs of circles, {pairs} pairs of good curves, at most {most} common points; bad incidences reach {worst:.2f} of the bound")


if __name__ == "__main__":
    numbers()
    energy()
    two_circles()
    print("RING CHECKS PASSED")
