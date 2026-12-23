"""Control of the corona tables: random real coronas with symmetry; the order of their lengths must occur in the table of the generator.
python ctl_corona.py TABLE N K SAMPLES"""
import sys, math, random
from itertools import combinations
def order_type(n, r):   # smallest order pattern (dense ranks) under rotations and reflections
    best = None
    for s in range(n):
        for f in (1, -1):
            v = tuple(r[tuple(sorted(((s+f*i) % n, (s+f*j) % n)))] for j in range(1, n) for i in range(j))
            if best is None or v < best: best = v
    return best
def dense(d):
    s = sorted(set(d.values())); return {k: s.index(v) for k, v in d.items()}
def lengths(P):
    n = len(P); raw = {(i, j): math.dist(P[i], P[j]) for i, j in combinations(range(n), 2)}
    s = sorted(raw.values()); rep = []
    for x in s:
        if not rep or x-rep[-1] > 1e-9: rep.append(x)
        elif x-rep[-1] > 1e-11: return None
    if any(b-a < 1e-5 for a, b in zip(rep, rep[1:])): return None   # avoid near coincidences
    return {k: min(range(len(rep)), key=lambda t: abs(rep[t]-v)) for k, v in raw.items()}
def star(n, th):    # odd corona: unit steps, vertex k -> k+m; the direction turns by pi - th
    m = n//2; p = (0.0, 0.0); a = 0.0; P = [None]*n; k = 0
    for t in range(n):
        P[k] = p; p = (p[0]+math.cos(a), p[1]+math.sin(a)); k = (k+m) % n; a += math.pi-th[(t+1) % n]
    return (P if math.hypot(*p) < 1e-12 else None)
def convex(P):
    n = len(P); s = [(P[(i+1)%n][0]-P[i][0])*(P[(i+2)%n][1]-P[(i+1)%n][1])-(P[(i+1)%n][1]-P[i][1])*(P[(i+2)%n][0]-P[(i+1)%n][0]) for i in range(n)]
    return all(x > 1e-6 for x in s) or all(x < -1e-6 for x in s)
def sample(n):
    if n == 9:
        x = [random.random()+0.05 for _ in range(3)]; s = sum(x); th = [y/s*math.pi/3 for y in x]*3
        return star(9, th)
    if n == 7:      # symmetric about an axis: th = (a, b, c, d, d, c, b), one closing condition solved for by bisection
        a, b, c = [random.random()+0.05 for _ in range(3)]
        def f(t):
            th = [a, b, c, t, t, c, b]; s = sum(th); th = [y/s*math.pi for y in th]
            p = (0.0, 0.0); u = 0.0
            for i in range(7): p = (p[0]+math.cos(u), p[1]+math.sin(u)); u += math.pi-th[(i+1) % 7]
            # closing vector; by symmetry it has one free component
            return p, th
        def g(t): p, th = f(t); ax = -(th[0])/2; return p[0]*math.cos(ax)+p[1]*math.sin(ax), p[0]*-math.sin(ax)+p[1]*math.cos(ax)
        for comp in (0, 1):
            lo, hi = 1e-3, 5.0
            if g(lo)[comp]*g(hi)[comp] > 0: continue
            for _ in range(200):
                mid = (lo+hi)/2
                if g(lo)[comp]*g(mid)[comp] <= 0: hi = mid
                else: lo = mid
            p, th = f(lo)
            if math.hypot(*p) < 1e-12: return star(7, th)
        return None
    if n in (8, 10):   # two regular n/2-gons with one centre, or a centrally symmetric ... with opposite vertices at the same distance
        h = n//2; R = random.uniform(0.6, 1.0); u = random.uniform(0.02, 2*math.pi/h-0.02)
        if h % 2 == 0: R = 1.0
        P = [None]*n
        for i in range(h):
            P[2*i] = (math.cos(2*math.pi*i/h), math.sin(2*math.pi*i/h)); P[2*i+1] = (R*math.cos(2*math.pi*i/h+u), R*math.sin(2*math.pi*i/h+u))
        return P
def main():
    f, n, K, N = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]); random.seed(1)
    tab = set()
    prs = [(i, j) for j in range(1, n) for i in range(j)]
    for l in open(f): tab.add(order_type(n, dense(dict(zip(prs, map(int, l.split()))))))
    seen = {}; used = 0; miss = 0
    for _ in range(N):
        P = sample(n)
        if P is None or not convex(P): continue
        r = lengths(P)
        if r is None or max(r.values())+1 > K: continue
        top = max(r.values()); opp = [(i, (i+n//2) % n) for i in range(n)]
        if any(r[tuple(sorted(e))] != top for e in opp): continue
        used += 1; o = order_type(n, r); seen[o] = seen.get(o, 0)+1
        if o not in tab: miss += 1
    print(f"{f}: {len(tab)} orders in the table; {used} random coronas with at most {K} lengths, {len(seen)} orders, {miss} missing", "CONTROL PASSED" if used and not miss else "CHECK")
main()
