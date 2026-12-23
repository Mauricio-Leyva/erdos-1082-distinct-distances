"""Independent pieces of N20_25_GENERAL_1082.md (standard library only, no code in common with rust/chains).

1. Side case S1 for 24 points, in floating point: the 17- and 18-coronas are vertices of regular polygons (results/n20_25/arcs_*.txt,
   checked here), and only few further points are possible.
2. The 6-point subsets with at most 7 distances of known sets are in the certified list results/n20_25/patterns6.txt.gz.
3. The logs in results/n20_25/: all branches done, the counts of every stage add up, every case ends decided; the two controls of the
   whole chain end with the numbers of patterns counted here in the regular polygons.
4. The sizes of the chains.
"""
import gzip
import math
import os
import re
from itertools import combinations, permutations

DATA = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "results", "n20_25")
CHAIN = {20: [(6, 7), (7, 10), (8, 14), (9, 20)], 22: [(7, 9), (8, 12), (9, 16), (10, 22)], 24: [(8, 9), (9, 12), (10, 16), (11, 24)]}
LARGE = {20: (13, 14), 22: (13, 14), 24: (17, 18)}
SIDE = {20: (6, 4, 3), 22: (6, 4, 3), 24: (8, 4, 3)}


def polygon(m, pos=None):
    return [(math.cos(2 * math.pi * a / m), math.sin(2 * math.pi * a / m)) for a in (range(m) if pos is None else pos)]


def collinear(a, b, c):
    return abs((a[0] - c[0]) * (b[1] - c[1]) - (a[1] - c[1]) * (b[0] - c[0])) < 1e-9


def chains():
    for n, c in CHAIN.items():
        c = c[::-1]                                   # from the whole set down
        assert c[0] == (n // 2 - 1, n)
        for (d, m), (e, k), t in zip(c, c[1:], SIDE[n]):
            assert e == d - 1 and k == m - t          # without a corona of 2t+2 or 2t+1 points, t points meet all longest distances
        assert LARGE[n] == (2 * SIDE[n][0] + 1, 2 * SIDE[n][0] + 2)
    print("chains: sizes and numbers of distances agree with the reduction")


def large_coronas():
    """X has 24 points and at most 11 distances and contains the given 17 or 18 vertices.  A further point p other than the centre has
    each distance to at most two vertices, so it sees them with at least 9 distances; at most 11 - k are new (k distances between the
    vertices, k >= 8).  So some distance is an old one, and two vertices are at the same distance: p is one of finitely many points."""
    for n in (17, 18):
        worst, count = 0, 0
        for line in open(os.path.join(DATA, f"arcs_{n}.txt")):
            v = list(map(int, line.split()))
            m, pos, pat = v[0], v[1:n + 1], v[n + 1:]
            V, count = polygon(m, pos), count + 1
            # the pattern of the rank table is the pattern of these vertices
            name, t = {}, 0
            for j in range(1, n):
                for i in range(j):
                    a = min(pos[j] - pos[i], m - pos[j] + pos[i])
                    assert name.setdefault(a, pat[t]) == pat[t]
                    t += 1
            assert len(set(name.values())) == len(name)
            half = n // 2                             # opposite vertices are at the largest distance
            for i in range(n):
                a = abs(pos[i] - pos[(i + half) % n])
                assert min(a, m - a) == max(name)
            old = [2 * math.sin(math.pi * a / m) for a in name]
            free = 11 - len(old)
            assert free <= 3 and n > 11
            found = set()
            axes = {(round(math.cos(math.pi * (a + b) / m), 12), round(math.sin(math.pi * (a + b) / m), 12)) for a, b in combinations(pos, 2)}
            points = [(0.0, 0.0)]
            for u in axes:
                for w in V:
                    b = u[0] * w[0] + u[1] * w[1]
                    for r in old:
                        q = b * b - 1 + r * r
                        if q > -1e-12:
                            q = math.sqrt(max(q, 0.0))
                            points += [((b + q) * u[0], (b + q) * u[1]), ((b - q) * u[0], (b - q) * u[1])]
            for p in points:
                d = [math.dist(p, w) for w in V]
                if min(d) < 1e-9 or (round(p[0], 8), round(p[1], 8)) in found:
                    continue
                new = []
                for x in d:
                    if min(abs(x - y) for y in old) > 1e-8 and all(abs(x - y) > 1e-8 for y in new):
                        new.append(x)
                if len(new) <= free and not any(collinear(a, b, p) for a, b in combinations(V, 2)):
                    found.add((round(p[0], 8), round(p[1], 8)))
            worst = max(worst, len(found))
        assert worst < 24 - n
        print(f"{n}-coronas: {count} sets of vertices of regular polygons, at most {worst} further points possible, {24 - n} needed")


PAIRS = [(i, j) for j in range(1, 6) for i in range(j)]
AT = {}
for _z, (_i, _j) in enumerate(PAIRS):
    AT[_i, _j] = AT[_j, _i] = _z
MOVES = [[AT[q[i], q[j]] for i, j in PAIRS] for q in permutations(range(6))]


def names(p):
    m = {}
    return tuple(m.setdefault(c, len(m)) for c in p)


def invariant(p):
    size = [p.count(c) for c in range(8)]
    return tuple(sorted(tuple(sorted((size[p[AT[v, w]]], sum(p[AT[v, u]] == p[AT[v, w]] for u in range(6) if u != v))
                                     for w in range(6) if w != v)) for v in range(6)))


def six_points():
    listed, n = set(), 0
    for line in gzip.open(os.path.join(DATA, "patterns6.txt.gz"), "rt"):
        c, d = int(line.strip()[:-1], 16), []
        while c > 1:
            d.append(c & 15)
            c >>= 4
        listed.add(tuple(d[::-1]))
        n += 1
    assert n == len(listed) == 369553 and all(len(p) == 15 and max(p) <= 6 for p in listed)
    sets = {f"regular {m}-gon": polygon(m) for m in range(9, 20)}
    sets.update({f"regular {m}-gon and centre": polygon(m) + [(0.0, 0.0)] for m in (9, 11, 13, 15, 17)})
    tri = [(x + y / 2, y * math.sqrt(3) / 2) for x in range(4) for y in range(4)]
    sets["triangular lattice"] = tri
    sets["square lattice"] = [(float(x), float(y)) for x in range(4) for y in range(4)]
    done, total = {}, 0
    for title, S in sets.items():
        ds = sorted({round(math.dist(a, b), 9) for a, b in combinations(S, 2)})
        idx = {d: i for i, d in enumerate(ds)}
        D = [[idx.get(round(math.dist(a, b), 9)) for b in S] for a in S]
        bad = {t for t in combinations(range(len(S)), 3) if collinear(*(S[i] for i in t))}
        for q in combinations(range(len(S)), 6):
            p = [D[q[i]][q[j]] for i, j in PAIRS]
            if len(set(p)) > 7 or bad and any(t in bad for t in combinations(q, 3)):
                continue
            total += 1
            p = names(p)
            if p not in done:
                done[p] = any(names([p[t] for t in m]) in listed for m in MOVES)
            assert done[p], (title, q)
    print(f"6-point list: {n} patterns; {total} subsets of {len(sets)} known sets, all in the list")


def same_pattern(p, q):
    """is there a bijection of the points that turns equal distances into equal distances and different ones into different ones?"""
    n = len(p)

    def signature(m, v):
        return tuple(sorted(sum(m[v][w] == m[v][u] for w in range(n) if w != v) for u in range(n) if u != v))
    a, b = [signature(p, v) for v in range(n)], [signature(q, v) for v in range(n)]
    if sorted(a) != sorted(b):
        return False

    def go(k, image, f, g):
        if k == n:
            return True
        for v in range(n):
            if v in image or a[k] != b[v]:
                continue
            f2, g2, ok = dict(f), dict(g), True
            for u in range(k):
                x, y = p[k][u], q[v][image[u]]
                if f2.setdefault(x, y) != y or g2.setdefault(y, x) != x:
                    ok = False
                    break
            if ok and go(k + 1, image + [v], f2, g2):
                return True
        return False
    return go(0, [], {}, {})


def controls():
    """The whole chain run for sets that exist: 15 points, 7 distances (the regular 15-gon) and 14 points, 7 distances (15-gon without a
    vertex, 14-gon, 13-gon and centre).  For every size k the program must keep the k-subsets of these sets, up to numbering, that
    contain 6 points with at most 5 distances (its starting patterns), and from 11 points on nothing else."""
    sets = {15: [polygon(15)], 14: [polygon(15), polygon(14), polygon(13) + [(0.0, 0.0)]]}
    for n, known in sets.items():
        text = open(os.path.join(DATA, f"control_{n}.log")).read()
        kept, k = {}, 0
        for s in text.splitlines():
            m = re.match(r"(\d+) points: (\d+) patterns", s)
            if m:
                k = int(m[1])
                assert k not in kept
                kept[k] = {"all": int(m[2])}
            m = re.match(r"\s+(\d+) (.*)", s)
            if m and k:
                kept[k][m[2]] = int(m[1])
        want = {}
        for size in range(n, 9, -1):
            reps = {}
            for S in known:
                ds = sorted({round(math.dist(a, b), 9) for a, b in combinations(S, 2)})
                D = [[-1 if a == b else ds.index(round(math.dist(a, b), 9)) for b in S] for a in S]
                centre = len(S) == 14 and S[-1] == (0.0, 0.0)
                m = len(S) - centre
                seen = set()
                for q in combinations(range(len(S)), size):
                    if q in seen:
                        continue
                    for r in range(m):
                        for e in (1, -1):
                            seen.add(tuple(sorted(v if v == m else (e * v + r) % m for v in q)))
                    if not any(len({D[a][b] for a, b in combinations(t, 2)}) <= 5 for t in combinations(q, 6)):
                        continue
                    M = [[D[a][b] for b in q] for a in q]
                    key = tuple(sorted(tuple(sorted(row.count(x) for x in set(row) - {-1})) for row in M))
                    if not any(same_pattern(M, x) for x in reps.setdefault(key, [])):
                        reps[key].append(M)
            want[size] = sum(map(len, reps.values()))
        for size in want:
            assert kept[size].get("open: set, SET", 0) == want[size], (n, size, kept[size], want[size])
            assert size < 11 or kept[size]["all"] == want[size]
        assert text.rstrip().endswith("OPEN") and max(kept) == n
        print(f"control with {n} points and 7 distances: patterns kept with 10, ..., {n} points:", *(want[k] for k in sorted(want)))


def stages(text, name):
    """every growing stage: the counts by verdict add up to the number of patterns; the next stage exists while something is open"""
    n = 0
    for run in text.split("== ")[1:]:
        lines = run.splitlines()
        if lines[0].startswith("corona"):
            a, b = re.search(r"(\d+) of (\d+) branches", run).groups()
            assert a == b and "STOPPED" not in run, name
        if not lines[0].startswith("patgrow"):
            continue
        cur = None
        for s in lines[1:] + ["0 points: 0 patterns"]:
            m = re.match(r"(\d+) points: (\d+) patterns", s)
            if m:
                if cur:
                    assert cur[1] == cur[2], (name, cur)
                    n += 1
                    if int(m[1]) and not cur[3]:
                        raise AssertionError((name, cur))
                cur = [int(m[1]), int(m[2]), 0, 0]
            else:
                m = re.match(r"\s+(\d+) (open|no such set|sets, not in a chain)", s)
                if m and cur and "ways" not in s:
                    cur[2] += int(m[1])
                    cur[3] += int(m[1]) if m[2] == "open" else 0
    return n


def logs():
    for n in CHAIN:
        w = os.path.join(DATA, f"n{n}")
        s = open(os.path.join(w, "summary.txt")).read()
        done = set(re.findall(rf"{n} points, (\w+)(?:, (\d+)-coronas with \d+ distances)?.*: DECIDED", s))
        want = {("main case", "")} | {("s1", str(m)) for m in LARGE[n]} | {("s2", "9"), ("s2", "10"), ("s3", "7"), ("s3", "8")}
        done |= {("main case", "")} if re.search(rf"{n} points, main case: DECIDED", s) else set()
        assert want <= done and ": OPEN" not in s, (n, want - done)
        k = sum(stages(open(os.path.join(w, f)).read(), f) for f in sorted(os.listdir(w)) if f.endswith(".log"))
        print(f"{n} points: the main case and the six corona cases are decided; counts of {k} growing stages add up")


if __name__ == "__main__":
    chains()
    large_coronas()
    six_points()
    controls()
    logs()
    print("N20_25 CHECKS PASSED")
