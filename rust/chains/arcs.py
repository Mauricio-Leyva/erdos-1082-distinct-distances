"""Coronas all of whose points lie on one circle: exact solution of the arcs.   python arcs.py TABLE N OUT
1. Four vertices i<j<k<l of a convex polygon with |ij|=|kl| and |ik|=|jl| form an isosceles trapezoid (the triangles ijk, lkj are congruent,
   so i and l are symmetric about the bisector of jk): they are concyclic.  The same with the roles moved round the quadrilateral.
   Circles through three common points are equal; the closure must contain all vertices.
2. s_0..s_{N-1} > 0 are the arcs between neighbours, with sum 1.  Equal chords: the arcs are equal or add up to 1.  A choice in which
   one set of arcs is strictly inside the other is impossible.  Linear equations over Q; all branches are followed."""
import sys
from fractions import Fraction as F
from itertools import combinations
def main(path, n, out):
    res, tot = [], 0
    pats = {}
    for l in open(path):
        r = list(map(int, l.split())); R = [[0]*n for _ in range(n)]; z = 0
        for j in range(1, n):
            for i in range(j): R[i][j] = R[j][i] = r[z]; z += 1
        best = None
        for s in range(n):
            for f in (1, -1):
                o = [(s+f*i) % n for i in range(n)]; m = {}
                q = tuple(m.setdefault(R[o[i]][o[j]], len(m)) for j in range(1, n) for i in range(j))
                if best is None or q < best: best = q
        pats[best] = 1
    for p in pats:
        c = lambda i, j: p[max(i, j)*(max(i, j)-1)//2 + min(i, j)]
        quads = [q for q in combinations(range(n), 4) if (c(q[0], q[2]) == c(q[1], q[3])) and (c(q[0], q[1]) == c(q[2], q[3]) or c(q[1], q[2]) == c(q[0], q[3]))]
        S = set(quads[0]); more = True
        while more:
            more = False
            for q in quads:
                if len(S & set(q)) == 3: S |= set(q); more = True
        assert len(S) == n, "not on one circle"
        cls = {}
        for j in range(1, n):
            for i in range(j): cls.setdefault(c(i, j), []).append((i, j))
        full = frozenset(range(n)); arc = lambda e: frozenset(range(e[0], e[1]))
        # equations: choices as (row, rhs)
        forced, open_ = [([F(1)]*n, F(1))], []
        for v in cls.values():
            I = arc(v[0])
            for e in v[1:]:
                K = arc(e); ch = []
                if not (I < K or K < I): ch.append(([F((t in I) - (t in K)) for t in range(n)], F(0)))
                Kc = full - K
                if not (I < Kc or Kc < I): ch.append(([F((t in I) - (t in Kc)) for t in range(n)], F(0)))
                if len(ch) == 1: forced.append(ch[0])
                elif not ch: open_.append([])
                else: open_.append(ch)
        def red(sys_, row, rhs):
            row = row[:]
            for pv, r, b in sys_:
                if row[pv]: f = row[pv]; row = [x-f*y for x, y in zip(row, r)]; rhs -= f*b
            return row, rhs
        def add(sys_, row, rhs):
            row, rhs = red(sys_, row, rhs); pv = next((t for t in range(n) if row[t]), None)
            if pv is None: return sys_ if rhs == 0 else None
            f = row[pv]; row = [x/f for x in row]; rhs /= f
            new = []
            for q, r, b in sys_:
                g = r[pv]; new.append((q, [x-g*y for x, y in zip(r, row)], b-g*rhs) if g else (q, r, b))
            return new+[(pv, row, rhs)]
        sols = set()
        def go(sys_, left):
            if sys_ is None: return
            if len(sys_) == n:
                s = [None]*n
                for q, r, b in sys_: s[q] = b
                if min(s) <= 0: return
                for ch in left:
                    if not any(sum(x*y for x, y in zip(r, s)) == b for r, b in ch): return
                a = {}
                for k, v in cls.items():
                    for e in v:
                        t = sum(s[e[0]:e[1]]); a.setdefault(k, set()).add(min(t, 1-t))
                if any(len(x) > 1 for x in a.values()) or len({next(iter(x)) for x in a.values()}) < len(a): return
                sols.add(tuple(s)); return
            assert left, "arcs not determined"
            for r, b in left[0]: go(add(sys_, r, b), left[1:])
        sys_ = []
        for r, b in forced:
            sys_ = add(sys_, r, b)
            if sys_ is None: break
        go(sys_, open_); tot += 1
        for s in sols:
            m = 1
            for x in s: m = m*x.denominator//__import__('math').gcd(m, x.denominator)
            pos = [0]
            for x in s[:-1]: pos.append(pos[-1]+int(x*m))
            res.append((m, pos, p))
    print(tot, "patterns, all on one circle;", len(res), "solutions; denominators", {m: sum(r[0] == m for r in res) for m in sorted({r[0] for r in res})})
    with open(out, "w") as f:
        for m, pos, p in res: f.write(f"{m} {' '.join(map(str, pos))} {' '.join(map(str, p))}\n")
main(sys.argv[1], int(sys.argv[2]), sys.argv[3])
