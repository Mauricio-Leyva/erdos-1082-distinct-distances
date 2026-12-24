# Random test of Theorem 4 of RINGS_1082.md: two-ring sets with angles in Z_N, no centre, radius ratios that create coincidences.
import random, math, itertools
def dists(pts, tol=1e-9):
    v = sorted(abs(p - q) ** 2 for p, q in itertools.combinations(pts, 2)); c = 1
    for x, y in zip(v, v[1:]):
        if y - x > tol * max(1, y): c += 1
    return c
def stab(G, N): return [h for h in range(N) if all((g + h) % N in G for g in G)]
random.seed(1); bad = 0; worst = {}; tested = 0
for trial in range(60000):
    N = random.randint(5, 30); a = random.randint(1, min(N, 9)); b = random.randint(1, min(N, 9))
    A = random.sample(range(N), a); B = random.sample(range(N), b)
    w = lambda j: complex(math.cos(2 * math.pi * j / N), math.sin(2 * math.pi * j / N))
    # radius ratios that create a coincidence between a cross distance and a chord of A or B
    g = random.randrange(N); d = random.randrange(1, N); c = (2 * math.sin(math.pi * d / N)) ** 2
    disc = math.cos(2 * math.pi * g / N) ** 2 - (1 - c)
    rhos = [random.uniform(1.05, 3)]
    if disc >= 0: rhos += [x for x in (math.cos(2*math.pi*g/N) + math.sqrt(disc), math.cos(2*math.pi*g/N) - math.sqrt(disc)) if x > 1.0001]
    d2 = random.randrange(1, N); s = math.sin(math.pi * d / N) / max(1e-12, math.sin(math.pi * d2 / N))
    if s > 1.0001: rhos.append(s)
    for rho in rhos:
        pts = [w(j) for j in A] + [rho * w(j) for j in B]; n = a + b
        G = {(x - y) % N for x in A for y in B}; H = stab(G, N); k = len(H)
        cross = len({round(math.cos(2 * math.pi * x / N), 9) for x in G})
        assert cross >= len(G) / 2 - 1e-9
        D = dists(pts); tested += 1
        if k == 1:
            assert len(G) >= a + b - 1          # Kneser, trivial stabilizer
            if D < n // 2: bad += 1; print("FAIL", N, A, B, rho)
        else:
            key = k; e = D - n // 2
            if key not in worst or e < worst[key][0]: worst[key] = (e, N, sorted(A), sorted(B), round(rho, 6))
print(tested, "sets tested; aperiodic failures:", bad)
for k in sorted(worst): print("stabilizer of order", k, ": smallest d - floor(n/2) =", worst[k])
