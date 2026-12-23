#!/usr/bin/env python3
"""Independent checks for the n = 18 theorem (N18_GENERAL_1082.md).  Standard library only, no code shared with Rust.

  1  Lemma 2 (a matching or an odd cycle) on every diameter graph with at most 10 vertices
  2  the rank tables of 7 consecutive vertices (case b), counted again by a different recursion
  3  the 5-point patterns: candidates enumerated from all partitions of the 10 pairs into at most 6 classes; every
     candidate outside the certified list is refuted again, modulo another prime, and a sample of the list is not
  4  7-point subsets of known sets must be in the certified list results/n18_patterns7.txt, and that list must not
     contain a pattern that violates the elementary incidence rules
  5  the log of n18_proof: every case ends with ALL DECIDED and the counts add up; in the positive controls exactly the
     known sets survive (their labelled completions are counted here)

usage: verify_n18_general.py [STEP]     (part 3 tries to refute every STEP-th certified pattern; default 60)
"""
import math
import os
import re
import sys
from itertools import combinations, permutations

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
failures = []


def check(name, ok, info=""):
    print(f"{'OK  ' if ok else 'FAIL'} {name} {info}", flush=True)
    if not ok:
        failures.append(name)


# ---------------------------------------------------------------- 1. diameter graphs
def meet(a, b):
    return bool(set(a) & set(b)) or (a[0] < b[0] < a[1]) != (a[0] < b[1] < a[1])


def matching(edges):
    if not edges:
        return 0
    a = edges[0]
    return max(matching(edges[1:]), 1 + matching([e for e in edges[1:] if not set(e) & set(a)]))


def cover(edges):
    if not edges:
        return 0
    return 1 + min(cover([e for e in edges if v not in e]) for v in edges[0])


def odd_cycle(edges):
    """length of the cycle left after removing vertices of degree 1 again and again (0 if none)"""
    edges = set(edges)
    while True:
        deg = {}
        for e in edges:
            for v in e:
                deg[v] = deg.get(v, 0) + 1
        rest = {e for e in edges if deg[e[0]] > 1 and deg[e[1]] > 1}
        if rest == edges:
            return len(edges) if all(d == 2 for d in deg.values()) else -1
        edges = rest


def part1():
    for m in range(3, 11):
        chords = list(combinations(range(m), 2))
        total = bad = 0
        stack = [(0, [])]
        while stack:
            i, cur = stack.pop()
            if i == len(chords):
                if len({v for e in cur for v in e}) < m:
                    continue
                total += 1
                c, nu, cyc = cover(cur), matching(cur), odd_cycle(cur)
                bad += not (nu >= c or (nu == c - 1 and cyc == 2 * c - 1))
                continue
            left = {v for e in chords[i:] for v in e} | {v for e in cur for v in e}
            if len(left) < m:
                continue
            stack.append((i + 1, cur))
            if all(meet(chords[i], e) for e in cur):
                stack.append((i + 1, cur + [chords[i]]))
        check(f"Lemma 2, {m} vertices", bad == 0, f"{total} diameter graphs")


# ---------------------------------------------------------------- 2. rank arrays
def rank_arrays(big, s):
    """number of rank tables on 7 consecutive vertices of a convex big-gon, filled gap by gap"""
    r = big // 2
    gap = lambda i, j: min(abs(i - j), big - abs(i - j))
    top = r if big % 2 else r - 1  # distances from a vertex increase strictly up to this gap
    pairs = sorted(combinations(range(7), 2), key=lambda e: (gap(*e), e))
    rules = {e: [] for e in pairs}
    for v in range(7):
        for a in range(7):
            b = a + 1
            if b > 6 or v in (a, b):
                continue
            lo, hi = sorted((a, b), key=lambda x: gap(v, x))
            if gap(v, lo) < gap(v, hi) <= top:
                rules[tuple(sorted((v, hi)))].append(tuple(sorted((v, lo))))
    val = {}

    def go(t):
        if t == len(pairs):
            return 1
        e = pairs[t]
        g = gap(*e)
        rng = [s] if g == r else range(g, s - (top - g) + 1)
        n = 0
        for x in rng:
            if all(val[f] < x for f in rules[e]):
                val[e] = x
                n += go(t + 1)
        return n

    return go(0)


def part2():
    for (big, s), want in {(11, 7): 36893, (12, 7): 40469, (13, 8): 40469, (14, 8): 40898}.items():
        got = rank_arrays(big, s)
        check(f"rank tables for {big} vertices, {s} distances", got == want, f"{got}")


# ---------------------------------------------------------------- 3. patterns of 5 points
def index(n):
    return {frozenset(e): i for i, e in enumerate((i, j) for j in range(1, n) for i in range(j))}


def normal(p):
    m = {}
    return tuple(m.setdefault(x, len(m)) for x in p)


def legal(p, n, ix):
    """two circles share at most two points, a bisector holds at most two, no four points at one distance"""
    c = lambda a, b: p[ix[frozenset((a, b))]]
    for a, b in combinations(range(n), 2):
        seen = {}
        for z in range(n):
            if z not in (a, b):
                k = (c(z, a), c(z, b))
                seen[k] = seen.get(k, 0) + 1
        if any(v > 2 for v in seen.values()) or sum(v for (x, y), v in seen.items() if x == y) > 2:
            return False
    return all(len({c(a, b) for a, b in combinations(q, 2)}) > 1 for q in combinations(range(n), 4))


P = 2**31 - 1


class Span:
    def __init__(self, n):
        self.n, self.rows = n, {}

    def reduce(self, v):
        for j in range(self.n):
            c = v[j]
            if c and j in self.rows:
                v = [(x - c * y) % P for x, y in zip(v, self.rows[j])]
        return v

    def add(self, v):
        v = self.reduce(v)
        for j, c in enumerate(v):
            if c:
                i = pow(c, -1, P)
                self.rows[j] = [x * i % P for x in v]
                return True
        return False


def monomials(k, d):
    if k == 1:
        return [(d,)]
    return [(a,) + m for a in range(d, -1, -1) for m in monomials(k - 1, d - a)]


def times(f, g):
    h = {}
    for a, x in f.items():
        for b, y in g.items():
            m = tuple(i + j for i, j in zip(a, b))
            h[m] = h.get(m, 0) + x * y
    return {m: c for m, c in h.items() if c}


def refuted(p, n, ix, deg=4):
    """is there no set with this pattern?  Ideal of the Gram minors, saturated by the non-degenerate forms, modulo P"""
    k = max(p) + 1
    e = lambda c: tuple(int(i == c) for i in range(k))
    c = lambda a, b: p[ix[frozenset((a, b))]]
    mons = [monomials(k, d) for d in range(deg + 1)]
    pos = [{m: i for i, m in enumerate(ms)} for ms in mons]

    def lin(items):
        f = {}
        for col, x in items:
            f[e(col)] = f.get(e(col), 0) + x
        return {m: x for m, x in f.items() if x}

    gram = [[lin([(c(0, i), 2)] if i == j else [(c(0, i), 1), (c(0, j), 1), (c(i, j), -1)]) for j in range(1, n)] for i in range(1, n)]
    gens = [[] for _ in range(deg + 1)]
    for a in combinations(range(n - 1), 3):
        for b in combinations(range(n - 1), 3):
            f = {}
            for q in permutations(range(3)):
                sign = (-1) ** sum(q[i] > q[j] for i, j in combinations(range(3), 2))
                for m, x in times(times(gram[a[0]][b[q[0]]], gram[a[1]][b[q[1]]]), gram[a[2]][b[q[2]]]).items():
                    f[m] = f.get(m, 0) + sign * x
            gens[3].append(f)
    forms = [lin([(a, 1)]) for a in range(k)] + [lin([(a, 1), (b, -1)]) for a, b in combinations(range(k), 2)]
    for a, b, d in combinations(range(n), 3):
        x, y, z = (lin([(t, 1)]) for t in (c(a, b), c(a, d), c(b, d)))
        f = {}
        for u, v, w in ((x, y, 2), (y, z, 2), (z, x, 2), (x, x, -1), (y, y, -1), (z, z, -1)):
            for m, t in times(u, v).items():
                f[m] = f.get(m, 0) + w * t
        forms.append({m: t for m, t in f.items() if t})
    vec = lambda f, d: [f.get(m, 0) % P for m in mons[d]]
    while True:
        spans = []
        for d in range(deg + 1):
            s = Span(len(mons[d]))
            for f in gens[d]:
                s.add(vec(f, d))
            if d:
                for row in list(spans[-1].rows.values()):
                    f = {m: x for m, x in zip(mons[d - 1], row) if x}
                    for a in range(k):
                        s.add(vec({tuple(i + j for i, j in zip(m, e(a))): x for m, x in f.items()}, d))
            if len(s.rows) == s.n:
                return True
            spans.append(s)
        grew = False
        for f in forms:
            df = sum(next(iter(f)))
            for d in range(max(3, df), deg + 1):
                # h with f h in the ideal: kernel of h -> normal form of f h
                size = len(mons[d - df])
                ker = Span(spans[d].n + size)
                for i, m in enumerate(mons[d - df]):
                    full(spans[d], ker, vec(times(f, {m: 1}), d) + [int(i == j) for j in range(size)])
                for j, row in ker.rows.items():
                    if j >= spans[d].n and spans[d - df].add(row[spans[d].n:]):
                        gens[d - df].append({m: x for m, x in zip(mons[d - df], row[spans[d].n:]) if x})
                        grew = True
            if grew:
                break
        if not grew:
            return False


def full(span, ker, v):
    """reduce the first part of v modulo span until it is a normal form, then store it in ker"""
    ker.add(span.reduce(v[:span.n]) + v[span.n:])


def part3(step):
    n, ix = 5, index(5)
    partitions = []

    def grow(p):
        if len(p) == 10:
            partitions.append(tuple(p))
            return
        for x in range(min(max(p, default=-1) + 2, 6)):
            grow(p + [x])

    grow([])
    order = [[ix[frozenset((q[i], q[j]))] for j in range(1, 5) for i in range(j)] for q in permutations(range(5))]
    cand = {min(normal([p[i] for i in o]) for o in order) for p in partitions if legal(p, 5, ix)}
    with open(os.path.join(ROOT, "results", "n18_patterns5.txt")) as f:
        kept = {min(normal([p[i] for i in o]) for o in order) for p in (decode(int(x), 5) for x in f)}
    # n18_proof starts from 1150 candidates: it applies the rules of legal() only to triples that contain the last point
    check("5-point candidates", len(cand) == 1015 and len(kept) == 794 and kept <= cand, f"{len(cand)}, certified {len(kept)}")
    rest = sorted(cand - kept)
    left = [p for p in rest if not refuted(p, 5, ix)]
    check(f"the other {len(rest)} refuted modulo {P}", not left, f"{left[:3]}")
    sample = sorted(kept)[::step]
    wrong = [p for p in sample if refuted(p, 5, ix)]
    check(f"{len(sample)} certified patterns not refuted", not wrong, f"{wrong[:3]}")


# ---------------------------------------------------------------- 4. known sets
def decode(c, n):
    e = n * (n - 1) // 2
    return tuple(c >> 3 * (e - 1 - i) & 7 for i in range(e))


def signature(p, n, ix):
    """canonical form of a pattern: the lexicographically least numbering, vertex orders restricted by an invariant"""
    c = lambda a, b: p[ix[frozenset((a, b))]]
    size = {}
    for x in p:
        size[x] = size.get(x, 0) + 1
    key = [tuple(sorted((size[c(v, w)], sum(c(v, w) == c(v, z) for z in range(n) if z != v)) for w in range(n) if w != v)) for v in range(n)]
    groups = [[v for v in range(n) if key[v] == k] for k in sorted(set(key))]
    best = None
    orders = [()]
    for g in groups:
        orders = [o + q for o in orders for q in permutations(g)]
    for o in orders:
        w = normal([c(o[i], o[j]) for j in range(1, n) for i in range(j)])
        if best is None or w < best:
            best = w
    return tuple(sorted(key)), best


def part4():
    ix = index(7)
    with open(os.path.join(ROOT, "results", "n18_patterns7.txt")) as f:
        pats = [decode(int(x), 7) for x in f]
    check("7-point list obeys the incidence rules", all(legal(p, 7, ix) for p in pats), f"{len(pats)} patterns")
    table = {signature(p, 7, ix) for p in pats}
    phi = (1 + 5**0.5) / 2
    ring = lambda m, r=1.0, t=0.0: [(r * math.cos(2 * math.pi * (i + t) / m), r * math.sin(2 * math.pi * (i + t) / m)) for i in range(m)]
    tri = [(a + b / 2, b * 3**0.5 / 2) for a in range(-2, 3) for b in range(-2, 3) if abs(a + b) <= 2]
    sets = {f"{m}-gon": ring(m) for m in (9, 11, 12, 13, 15, 16, 17)}
    sets |= {"13-gon and centre": ring(13) + [(0.0, 0.0)], "two pentagons": ring(5) + ring(5, phi, 0.5), "triangular lattice": tri,
             "two squares": ring(4) + ring(4, (2 + 3**0.5) ** 0.5, 0.5), "square lattice": [(a, b) for a in range(4) for b in range(4)]}
    for name, pts in sets.items():
        n, seen, missing = len(pts), set(), 0
        d = {(i, j): round((pts[i][0] - pts[j][0]) ** 2 + (pts[i][1] - pts[j][1]) ** 2, 8) for i in range(n) for j in range(n)}
        flat = {q for q in combinations(range(n), 3) if abs((pts[q[1]][0] - pts[q[0]][0]) * (pts[q[2]][1] - pts[q[0]][1]) - (pts[q[2]][0] - pts[q[0]][0]) * (pts[q[1]][1] - pts[q[0]][1])) < 1e-9}
        for q in combinations(range(n), 7):
            if len({d[a, b] for a, b in combinations(q, 2)}) > 6:
                continue
            p = normal([d[q[i], q[j]] for j in range(1, 7) for i in range(j)])
            if p in seen or any(t in flat for t in combinations(q, 3)):
                continue
            seen.add(p)
            missing += signature(p, 7, ix) not in table
        check(f"subsets of: {name}", missing == 0, f"{len(seen)} labelled patterns, {missing} missing")


def completions():
    """labelled ways to complete a 7-point pattern with at most 6 distances to one of the known 14-point sets with 7"""
    pairs = [(i, j) for j in range(1, 7) for i in range(j)]
    table = {}
    for m, centre in ((15, False), (14, False), (13, True)):
        pts = list(range(m)) + [-1] * centre  # -1: the centre
        col = lambda a, b: 0 if -1 in (a, b) else min((a - b) % m, (b - a) % m)
        act = lambda u, t, x: x if x < 0 else (u * x + t) % m
        maps = [(u, t) for u in range(1, m) if math.gcd(u, m) == 1 for t in range(m)]  # they permute the distances
        colours = {col(a, b) for a, b in combinations(pts, 2)}
        for s in combinations(sorted(pts), 7):
            if len({col(a, b) for a, b in combinations(s, 2)}) > 6 or min(tuple(sorted(act(u, t, x) for x in s)) for u, t in maps) != s:
                continue
            words = {}
            for q in permutations(s):
                name = {}
                words.setdefault(tuple(name.setdefault(col(q[i], q[j]), len(name)) for i, j in pairs), []).append((q, name))
            best = min(words)
            rest = [x for x in pts if x not in s]
            for q, name in words[best]:
                new = sorted(colours - set(name))
                for added in combinations(rest, 7):
                    forms = []
                    for perm in permutations(range(len(name), len(name) + len(new))):
                        f = {**name, **dict(zip(new, perm))}
                        order = sorted((tuple(f[col(x, y)] for y in q), x) for x in added)
                        forms.append((tuple(v for v, _ in order), tuple(f[col(a[1], b[1])] for a, b in combinations(order, 2))))
                    table.setdefault(best, set()).add(min(forms))
    return sum(map(len, table.values()))


# ---------------------------------------------------------------- 5. the log
def part5():
    with open(os.path.join(ROOT, "results", "n18_proof_log.txt"), encoding="utf-8") as f:
        text = f.read()
    runs = re.split(r"^== ", text, flags=re.M)[1:]
    names = {r.split("\n", 1)[0].strip(): r for r in runs}
    want = [f"18 points, 8 distances: case {x}" for x in ("a", "b11", "b12", "b13", "b14")]
    want += [f"16 points, 7 distances: case {x}" for x in ("a", "b11", "b12")]
    for w in want:
        r = names.get(w, "")
        ok = r.rstrip().endswith("ALL DECIDED")
        blocks = re.findall(r"^\d+ points: (\d+) patterns.*\n((?:   +\d+ .*\n)*)", r, flags=re.M)
        for total, body in blocks:
            parts = [int(x) for x, s in re.findall(r"^ +(\d+) (.*)$", body, flags=re.M) if "sets enclosed" not in s]
            ok &= sum(parts) == int(total)
        check(f"log, {w}", ok and bool(blocks), f"{len(blocks)} levels")
    r = names.get("15 points, 7 distances: case a", "")  # positive control: 7 consecutive vertices of the 15-gon + j others
    left = [int(x) for x in re.findall(r"^ +(\d+) open: 7 distances, extension not excluded$", r, flags=re.M)][-5:]
    check("log, the regular 15-gon survives", left == [math.comb(8, j) for j in range(3, 8)] and "OPEN" in r, f"{left}")
    r = names.get("14 points, 7 distances: case a", "")
    found = re.search(r"^14 points: (\d+) patterns", r, flags=re.M)
    want = completions()
    check("log, exactly the known 14-point sets survive", found is not None and int(found[1]) == want, f"{want} labelled completions")


if __name__ == "__main__":
    part1()
    part2()
    part3(int(sys.argv[1]) if len(sys.argv) > 1 else 60)
    part4()
    part5()
    print("ALL N=18 CHECKS PASSED" if not failures else f"FAILED: {failures}")
    sys.exit(1 if failures else 0)
