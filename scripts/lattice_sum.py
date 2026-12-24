"""Exact local search for SINGLE_POINT_1082.md, section 2.1 (Theorem 6). Not a proof.
Usage: python scripts/lattice_sum.py <zeta8|sqrt-2|gauss|sqrt-7|eisenstein> <seconds> <seed>
Over subsets with no three collinear of a lattice palette, it reports the smallest value found of sum_x D(x) - n^2/2."""
import sys, random, time, math
name, secs, seed = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
R = 2.6
pts = []
if name == "zeta8":   # Z[zeta_8]: x = p + u sqrt2/2, y = r + w sqrt2/2, u = w mod 2; scaled by 2
    D = 2
    for p in range(-3, 4):
        for r in range(-3, 4):
            for u in range(-3, 4):
                for w in range(-3, 4):
                    if (u - w) % 2 == 0: pts.append((2 * p, u, 2 * r, w))
elif name == "sqrt-2":  # Z[sqrt -2]: (x, y sqrt2)
    D = 2; pts = [(x, 0, 0, y) for x in range(-4, 5) for y in range(-3, 4)]
elif name == "gauss":   # Z[i]
    D = 2; pts = [(x, 0, y, 0) for x in range(-4, 5) for y in range(-4, 5)]
elif name == "sqrt-7":  # Z[(1 + sqrt -7)/2]: (x, y sqrt7)/2, x = y mod 2
    D = 7; pts = [(x, 0, 0, y) for x in range(-6, 7) for y in range(-3, 4) if (x - y) % 2 == 0]
elif name == "eisenstein":  # Z[omega]: (x, y sqrt3)/2, x = y mod 2
    D = 3; pts = [(x, 0, 0, y) for x in range(-5, 6) for y in range(-4, 5) if (x - y) % 2 == 0]
val = lambda q: math.hypot(q[0] + q[1] * math.sqrt(D), q[2] + q[3] * math.sqrt(D))
s = sorted({val(q) for q in pts}); scale = s[len(s) // 3]
pts = [q for q in pts if val(q) <= R * scale]
M = len(pts)
mul = lambda a, b, c, d: (a * c + D * b * d, a * d + b * c)
def dist(i, j):
    a, b = pts[i][0] - pts[j][0], pts[i][1] - pts[j][1]; c, d = pts[i][2] - pts[j][2], pts[i][3] - pts[j][3]
    x, y = mul(a, b, a, b), mul(c, d, c, d); return (x[0] + y[0], x[1] + y[1])
def cross(i, j, k):
    a, b = pts[j][0] - pts[i][0], pts[j][1] - pts[i][1]; c, d = pts[j][2] - pts[i][2], pts[j][3] - pts[i][3]
    e, f = pts[k][0] - pts[i][0], pts[k][1] - pts[i][1]; g, h = pts[k][2] - pts[i][2], pts[k][3] - pts[i][3]
    x, y = mul(a, b, g, h), mul(c, d, e, f); return (x[0] - y[0], x[1] - y[1]) == (0, 0)
ids = {}; dd = [[0] * M for _ in range(M)]
for i in range(M):
    for j in range(M):
        if i != j: dd[i][j] = ids.setdefault(dist(i, j), len(ids))
line = [[-1] * M for _ in range(M)]; nl = 0
for i in range(M):
    for j in range(i + 1, M):
        if line[i][j] < 0:
            on = [i, j] + [k for k in range(M) if k not in (i, j) and cross(i, j, k)]
            for a in on:
                for b in on:
                    if a != b: line[a][b] = nl
            nl += 1
rng = random.Random(seed)
def ok(S, x, skip=-1):
    seen = set()
    for t, y in enumerate(S):
        if t == skip: continue
        if y == x: return False
        l = line[x][y]
        if l in seen: return False
        seen.add(l)
    return True
def total(S): return sum(len({dd[x][y] for y in S if y != x}) for x in S)
best = {}
t0 = time.time()
while time.time() - t0 < secs:
    n = rng.randint(3, 14); S = []
    for _ in range(4000):
        if len(S) == n: break
        x = rng.randrange(M)
        if ok(S, x): S.append(x)
    if len(S) < n: continue
    v = total(S); bv = v
    for it in range(1500):
        i, x = rng.randrange(n), rng.randrange(M)
        if not ok(S, x, i): continue
        o = S[i]; S[i] = x; w = total(S)
        if w <= v or rng.random() < math.exp((v - w) / (2.0 * (1 - it / 1500) + 0.05)): v = w; bv = min(bv, v)
        else: S[i] = o
    e = bv - n * n / 2
    if n not in best or e < best[n]: best[n] = e
print(name, "palette", M, "| min over found sets of sum D - n^2/2, by n:", " ".join(f"{n}:{best[n]:g}" for n in sorted(best)))
