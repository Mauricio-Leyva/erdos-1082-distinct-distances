# Random test of the three-ring conjecture of RINGS_1082.md section 9: with every pair of rings aperiodic, are the cross distances alone at least floor(n/2)?
# Question: is the number of cross distances alone (pairs of points on different rings) always >= floor(n/2)?
import random, math, itertools
def nd(v):
    v = sorted(v); return 1 + sum(1 for x, y in zip(v, v[1:]) if y - x > 1e-9 * max(1, y)) if v else 0
def stab(G, N): return sum(1 for h in range(N) if all((g + h) % N in G for g in G))
random.seed(3); worst_cross = 99; worst_all = 99; ex = None; tested = 0
for t in range(30000):
    N = random.randint(3, 16)
    S = [random.sample(range(N), random.randint(1, min(N, 7))) for _ in range(3)]
    r = [1.0, 1 + random.random() * 2, 0]; 
    # third radius: make a cross distance of pair (1,3) equal to one of pair (1,2) or (2,3)
    c = lambda g: math.cos(2 * math.pi * g / N)
    g1, g2 = random.randrange(N), random.randrange(N)
    target = 1 + r[1] ** 2 - 2 * r[1] * c(g1) if random.random() < .5 else 2 * r[1] ** 2 * (1 - c(g1))
    # solve 1 + r3^2 - 2 r3 c(g2) = target
    disc = c(g2) ** 2 - (1 - target)
    if disc < 0: continue
    r3 = c(g2) + math.sqrt(disc)
    if r3 <= r[1] + 1e-6: continue
    r[2] = r3
    P = [(i, r[i] * complex(math.cos(2 * math.pi * x / N), math.sin(2 * math.pi * x / N))) for i in range(3) for x in S[i]]
    n = len(P)
    cross = [abs(p - q) ** 2 for (i, p), (j, q) in itertools.combinations(P, 2) if i != j]
    allv = [abs(p - q) ** 2 for (i, p), (j, q) in itertools.combinations(P, 2)]
    aper = all(stab({(x - y) % N for x in S[i] for y in S[j]}, N) == 1 for i, j in ((0, 1), (0, 2), (1, 2)))
    tested += 1
    e1, e2 = nd(cross) - n // 2, nd(allv) - n // 2
    if aper and e1 < worst_cross: worst_cross = e1; ex = (N, S, [round(x, 6) for x in r], nd(cross), n)
    worst_all = min(worst_all, e2)
print(tested, "sets; all pairs aperiodic: smallest (cross distances - floor(n/2)) =", worst_cross, ex)
print("smallest (all distances - floor(n/2)) over every set:", worst_all)
