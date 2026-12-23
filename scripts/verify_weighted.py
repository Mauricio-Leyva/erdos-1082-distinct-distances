"""Second implementation of the formulas of WEIGHTED_1082.md (standard library only).

Not a proof: the proof uses rust/weighted (verify). This script
 1. evaluates W, O and R of every certificate at random points and compares with w0, o0, R;
 2. checks Lemma 1, Lemma 2 and inequality (2) on real point sets, with the certificates.
"""
import math, random, itertools, os, sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
FILE = os.path.join(HERE, '..', 'results', 'weighted_certificates.txt')
SUMMARY = os.path.join(HERE, '..', 'results', 'weighted_verify.txt')
random.seed(1082)


class Cert:
    def __init__(self, head, body):
        self.kappa, self.alpha, self.t0, self.t1, L, M = [float(x) for x in head.split()]
        self.L, self.M = int(L), int(M); v = [float(x) for x in body.split()]; p = 0
        def take(n):
            nonlocal p; p += n; return v[p - n:p]
        nu, nz = self.L + 1, self.M + 1
        self.A, self.B, self.C = [[take(nz) for _ in range(nu)] for _ in range(3)]
        self.l1, self.l2, self.l3, self.nu = [take(nz) for _ in range(4)]
        self.e1, self.e2 = take(nu), take(nu); self.G = []
        for _ in range(8):
            F = [take(nz) for _ in range(nz)]
            self.G.append([[sum(a * b for a, b in zip(r, s)) for s in F] for r in F])
        assert p == len(v)

    def hat(self, phi):
        x = phi / math.pi * self.M; k = min(int(x), self.M - 1); return k, x - k

    def lay(self, d):
        x = math.atan(d / 1.3) * 2 / math.pi * self.L; k = min(int(x), self.L - 1); return k, x - k

    @staticmethod
    def one(f, h): return f[h[0]] * (1 - h[1]) + f[h[0] + 1] * h[1]

    def two(self, f, u, h): return self.one(f[u[0]], h) * (1 - u[1]) + self.one(f[u[0] + 1], h) * u[1]

    def ker(self, q, h, g):
        G = self.G[q]; a, x = h; b, y = g
        return (1 - x) * ((1 - y) * G[a][b] + y * G[a][b + 1]) + x * ((1 - y) * G[a + 1][b] + y * G[a + 1][b + 1])

    def linear(self, d, p1, p2, th):      # the part of W with A, B, C
        u, h, g = self.lay(d), self.hat(p1), self.hat(p2); z, w, s, t = -math.cos(p1), -math.cos(p2), math.sin(p1), math.sin(p2)
        return (self.two(self.A, u, h) + self.two(self.A, u, g) + self.two(self.B, u, h) * w + self.two(self.B, u, g) * z
                + (self.two(self.C, u, h) * t + self.two(self.C, u, g) * s) * math.cos(th))

    def W(self, d, p1, p2, th, tau):
        h, g = self.hat(p1), self.hat(p2); z, w, s, t = -math.cos(p1), -math.cos(p2), math.sin(p1), math.sin(p2); o = self.one
        return (self.linear(d, p1, p2, th) - .5 * (o(self.l1, g) * z + o(self.l1, h) * w + o(self.l2, g) * (z * z - tau) + o(self.l2, h) * (w * w - tau)
                + (o(self.l3, g) * s + o(self.l3, h) * t) * math.cos(th)) - self.kappa / 2 * (o(self.nu, h) + o(self.nu, g))
                - sum(self.ker(q, h, g) * math.cos(q * th) for q in range(8)))

    def q(self, u, h):
        A = self.two(self.A, u, h)
        return max(2 * A * j - j * j for j in range(30)) + self.two(self.B, u, h) ** 2 + self.two(self.C, u, h) ** 2

    def O(self, d, p, tau):
        u, h, z = self.lay(d), self.hat(p), -math.cos(p)
        return -self.q(u, h) + self.one(self.e1, u) * z + self.one(self.e2, u) * (z * z - tau) + self.one(self.nu, h)

    def R(self, p, tau):
        h, z = self.hat(p), -math.cos(p)
        return self.one(self.l1, h) * z + self.one(self.l2, h) * (z * z - tau) + self.one(self.l3, h) * math.sin(p) + sum(self.ker(q, h, h) for q in range(8))


def balance(P):
    n = len(P); ax = sum(p[0] for p in P) / n; ay = sum(p[1] for p in P) / n
    t = (sum((p[0] - ax) ** 2 + (p[1] - ay) ** 2 for p in P) / n) ** .5
    for _ in range(100000):
        w = [1 / ((x - ax) ** 2 + (y - ay) ** 2 + t * t) for x, y in P]; s = sum(w)
        a, b, c = sum(u * p[0] for u, p in zip(w, P)) / s, sum(u * p[1] for u, p in zip(w, P)) / s, (n / 2 / s) ** .5
        e = abs(a - ax) + abs(b - ay) + abs(c - t); ax, ay, t = a, b, c
        if e < 1e-15 * t: break
    return [((x - ax) / t, (y - ay) / t) for x, y in P]


def on_set(name, P, key, certs, data):
    """key(i, j) identifies the distance exactly."""
    n = len(P); Q = balance(P); f = [1 + x * x + y * y for x, y in Q]
    S = [(2 * x / g, 2 * y / g, (g - 2) / g) for (x, y), g in zip(Q, f)]
    assert max(abs(sum(s[i] for s in S)) for i in range(3)) < 1e-6 * n
    phi = [2 * math.atan(math.hypot(*q)) for q in Q]; lon = [math.atan2(q[1], q[0]) for q in Q]
    tau = sum(s[2] ** 2 for s in S) / n; T = defaultdict(list); val = {}
    for i in range(n):
        for j in range(n):
            if i != j: d = key(i, j); T[i, d].append(j); val[d] = math.dist(Q[i], Q[j])
    sigma = sum(len(t) ** 2 + sum(sum(S[j][c] for j in t) ** 2 for c in range(3)) for t in T.values()); k = len(val)
    assert sigma <= 4 * n * n - 6 * n + 1e-6 * n * n, name                                  # Lemma 2
    c, (w0, o0, R) = next((c, d) for c, d in zip(certs, data) if c.t0 - 1e-12 <= tau <= c.t1 + 1e-12)
    pairs = [(i, j) for i in range(n) for j in range(n) if i != j]
    lin = sum(c.linear(val[key(i, j)], phi[i], phi[j], lon[i] - lon[j]) for i, j in pairs)
    cost = sum(c.q(c.lay(d), c.hat(p)) for d in val.values() for p in phi)
    assert sigma >= lin - cost - 1e-6 * n * n, name                                         # inequality (2)
    nus = sum(c.one(c.nu, c.hat(p)) for p in phi)
    low = n * (n - 1) * w0 - n * R + c.kappa * (n - 1) * nus
    assert lin >= low - 1e-6 * n * n and -cost >= k * (n * o0 - nus) - 1e-6 * n * n, name    # Proposition 3
    print('  %-24s n=%3d k=%4d tau=%.3f  Sigma=%.0f <= %d,  bound (2) = %.0f' % (name, n, k, tau, sigma, 4 * n * n - 6 * n, lin - cost))


def main():
    t = open(FILE).read().split('\n'); certs = [Cert(a, b) for a, b in zip(t[0::2], t[1::2])]
    data = [tuple(float(l.split(k + ' ')[1].split()[0]) for k in ('w0', 'o0', 'R')) for l in open(SUMMARY) if l.startswith('kappa')]
    assert len(certs) == len(data) and certs[0].t0 == 0 and certs[-1].t1 == 1
    assert all(a.t1 == b.t0 for a, b in zip(certs, certs[1:])), 'the intervals do not cover [0,1]'
    assert all(c.kappa == certs[0].kappa and c.alpha == 1 for c in certs); kap = certs[0].kappa
    gam = min(w + kap * o - 4 for w, o, _ in data); top = max(R for _, _, R in data)
    print('%d certificates, kappa %.6f, smallest gamma %.6f, largest R %.4f' % (len(certs), kap, gam, top))
    assert kap >= 4 / 11 and gam > 0 and top <= 2, 'the certificates do not prove Theorem 1'
    # corollary: consequences of k >= floor(4(n-1)/11) + 1
    low = lambda n: 4 * (n - 1) // 11 + 1
    assert [n for n in range(2, 5000) if 100 * low(n) < 35 * n] == [3, 6, 9] and all(100 * low(n) >= 36 * n for n in range(65, 5000))
    worst = [9, 9, 9]
    for c, (w0, o0, R) in zip(certs, data):
        for i in range(700):
            p1, p2, th = (random.uniform(0, math.pi) for _ in range(3))
            if i % 3 == 0: p2 = min(math.pi - 1e-9, abs(p1 + random.gauss(0, .1))); th = min(math.pi, abs(random.gauss(0, .1)))
            if i % 3 == 1: p1 = math.pi - 10 ** random.uniform(-6, -.5)
            a, b = math.tan(p1 / 2), math.tan(p2 / 2); d = math.sqrt(max(0, a * a + b * b - 2 * a * b * math.cos(th)))
            for tau in (c.t0, c.t1):
                worst[0] = min(worst[0], c.W(d, p1, p2, th, tau) - w0); worst[2] = min(worst[2], R - c.R(p1, tau))
                worst[1] = min(worst[1], c.O(math.tan(random.uniform(0, math.pi / 2)), p1, tau) - o0)
    print('random points: smallest W - w0 = %.4f, O - o0 = %.4f, R - R(z) = %.4f' % tuple(worst)); assert min(worst) > -1e-6
    print('real sets:')
    sq = lambda P: (lambda i, j: (P[i][0] - P[j][0]) ** 2 + (P[i][1] - P[j][1]) ** 2)
    ok = lambda P, q: all((a[0] - q[0]) * (b[1] - q[1]) != (a[1] - q[1]) * (b[0] - q[0]) for a, b in itertools.combinations(P, 2))
    for N, n in ((12, 18), (30, 40)):
        P = []
        while len(P) < n:
            q = (random.randrange(N), random.randrange(N))
            if q not in P and ok(P, q): P.append(q)
            elif random.random() < .001: P = []
        on_set('lattice %dx%d' % (N, N), P, sq(P), certs, data)
    e = lambda m, r=1.0, s=0.0: [(r * math.cos(2 * math.pi * (i + s) / m), r * math.sin(2 * math.pi * (i + s) / m)) for i in range(m)]
    rd = lambda P: (lambda i, j: round(sq(P)(i, j), 9))
    for m in (21, 60): on_set('regular %d-gon' % m, e(m), rd(e(m)), certs, data)
    for m, r in ((25, .7), (31, .3)): P = e(m) + e(m, r, .5); on_set('two %d-gons' % m, P, rd(P), certs, data)
    P = e(21) + [(0.0, 0.0)]; on_set('21-gon and its centre', P, rd(P), certs, data)
    P = [(random.gauss(0, 1), random.gauss(0, 1)) for _ in range(48)] + [(1e4, 3e3), (-2e5, 1e5)]; on_set('random, two far points', P, sq(P), certs, data)
    print('ALL CHECKS PASSED')


if __name__ == '__main__':
    main()
