# Exhaustive search for Theorem 4 of RINGS_1082.md: all two-ring sets with angles in Z_N, N <= NMAX, and every radius ratio that creates one coincidence. Usage: python two_rings_search.py 8
import math, itertools, sys
NMAX = int(sys.argv[1])
def ndist(pts):
    v = sorted(abs(p - q) ** 2 for p, q in itertools.combinations(pts, 2)); c = 1
    for x, y in zip(v, v[1:]):
        if y - x > 1e-9 * max(1, y): c += 1
    return c
def gp(pts): return not any(abs(((q - p).conjugate() * (s - p)).imag) < 1e-9 for p, q, s in itertools.combinations(pts, 3))
def stab(G, N): return sum(1 for h in range(N) if all((g + h) % N in G for g in G))
res = {}
for N in range(3, NMAX + 1):
    w = [complex(math.cos(2 * math.pi * j / N), math.sin(2 * math.pi * j / N)) for j in range(N)]
    c = [math.cos(2 * math.pi * g / N) for g in range(N)]; s = [4 * math.sin(math.pi * d / N) ** 2 for d in range(N)]
    rhos = set()
    for g in range(N):
        for d in range(1, N):
            for (A2, B1, C0) in ((1, -2 * c[g], 1 - s[d]), (s[d] - 1, 2 * c[g], -1)):
                if abs(A2) < 1e-12:
                    if abs(B1) > 1e-12: rhos.add(-C0 / B1)
                    continue
                D = B1 * B1 - 4 * A2 * C0
                if D >= 0: rhos |= {(-B1 + e * math.sqrt(D)) / (2 * A2) for e in (1, -1)}
            for d2 in range(1, N): rhos.add(math.sqrt(s[d2] / s[d]))
    rhos = sorted({round(x, 10) for x in rhos if 1.0001 < x < 50}) + [1.7171717]
    necks = {min(tuple(sorted((x + t) % N for x in S)) for t in range(N)) for r in range(1, N + 1) for S in itertools.combinations(range(N), r)}
    for A in necks:
        for r in range(1, N + 1):
            for B in itertools.combinations(range(N), r):
                n = len(A) + len(B)
                if n < 6: continue
                G = {(x - y) % N for x in A for y in B}; k = stab(G, N)
                for rho in rhos:
                    pts = [w[j] for j in A] + [rho * w[j] for j in B]
                    e = ndist(pts) - n // 2
                    key = (k > 1, e)
                    if e <= 0 and key not in res: res[key] = (N, A, B, rho, n, k, gp(pts))
                    if e < 0: print("BELOW n/2:", N, A, B, rho, "n", n, "stabilizer", k, "GP", gp(pts), flush=True)
for kk in sorted(res): print(kk, res[kk])
