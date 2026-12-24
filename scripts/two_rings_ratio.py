# Random test of the large-ratio lemma of RINGS_1082.md section 8: if R > 3r, d >= ceil((a-1)/2) + ceil(b/2).
import random, math, itertools
def nd(v):
    v = sorted(v); return 1 + sum(1 for x, y in zip(v, v[1:]) if y - x > 1e-9 * max(1, y))
random.seed(2); worst = 99
for t in range(20000):
    N = random.randint(3, 24); a = random.randint(1, min(N, 10)); b = random.randint(1, min(N, 10))
    A = random.sample(range(N), a); B = random.sample(range(N), b); rho = random.choice([3.0001, 3.5, 4, 3 + random.random() * 5])
    w = lambda j, s: s * complex(math.cos(2 * math.pi * j / N), math.sin(2 * math.pi * j / N))
    P = [w(j, 1) for j in A] + [w(j, rho) for j in B]
    d = nd([abs(p - q) ** 2 for p, q in itertools.combinations(P, 2)])
    worst = min(worst, d - (a + b) // 2)
    assert d >= -(-(a - 1) // 2) - (-b // 2), (N, A, B, rho)
print("checked; smallest d - floor(n/2):", worst)
