"""Independent Python exact branch-and-bound for the lattice palette problem.

Used to cross-check rust/src/bin/lattice.rs on selected palettes.  The
algorithm is deliberately written differently (Python ints as bitsets,
recursive include/exclude with greedy colouring bound and fundamental-wedge
symmetry breaking), and uses only exact integer arithmetic.
"""
from __future__ import annotations
import sys
from itertools import combinations

TRI = "tri"
SQUARE = "square"


def norm(lat, dx, dy):
    if lat == TRI:
        return dx * dx + dx * dy + dy * dy
    return dx * dx + dy * dy


def shell(lat, n):
    out = []
    if lat == TRI:
        B = int((4 * n / 3) ** 0.5) + 2
        A = int(n ** 0.5) + B + 1
        for a in range(-A, A + 1):
            for b in range(-B, B + 1):
                if norm(lat, a, b) == n:
                    out.append((a, b))
    else:
        A = int(n ** 0.5) + 1
        for a in range(-A, A + 1):
            for b in range(-A, A + 1):
                if norm(lat, a, b) == n:
                    out.append((a, b))
    return out


def in_wedge(lat, a, b):
    if lat == TRI:
        return a > 0 and b >= 0
    return a > 0 and b >= 0


def greedy_clique_guess(V, adj, m):
    # quick lower bound: greedy clique
    best = []
    for start in range(m):
        cur = [start]
        cand = adj[start]
        while cand:
            # pick vertex with largest degree inside cand
            bestv = -1
            bestd = -1
            x = cand
            while x:
                lsb = x & -x
                v = lsb.bit_length() - 1
                x ^= lsb
                d = (adj[v] & cand).bit_count()
                if d > bestd:
                    bestd = d
                    bestv = v
            cur.append(bestv)
            cand &= adj[bestv]
        if len(cur) > len(best):
            best = cur
    return best


def max_no3_clique(lat, palette, verbose=False):
    V = []
    for n in palette:
        V.extend(shell(lat, n))
    m = len(V)
    pal_set = set(palette)
    adj = [0] * m
    for i in range(m):
        ai, bi = V[i]
        for j in range(i + 1, m):
            aj, bj = V[j]
            if ai * bj - bi * aj == 0:
                continue
            dx, dy = aj - ai, bj - bi
            if norm(lat, dx, dy) in pal_set:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    # lazy line masks
    line_cache = {}

    def line_mask(i, j):
        key = (i, j) if i < j else (j, i)
        if key in line_cache:
            return line_cache[key]
        ai, bi = V[i]
        aj, bj = V[j]
        dx, dy = aj - ai, bj - bi
        mask = 0
        for k in range(m):
            if k == i or k == j:
                continue
            ak, bk = V[k]
            if dx * (bk - bi) - dy * (ak - ai) == 0:
                mask |= 1 << k
        line_cache[key] = mask
        return mask

    best = 0
    best_set = []
    nodes = 0

    def color_sort(avail):
        order = []
        colors = []
        rem = avail
        color = 0
        while rem:
            color += 1
            q = rem
            while q:
                lsb = q & -q
                v = lsb.bit_length() - 1
                rem ^= lsb
                q &= ~lsb
                q &= ~adj[v]
                order.append(v)
                colors.append(color)
        return order, colors

    def expand(chosen, avail):
        nonlocal best, best_set, nodes
        nodes += 1
        sz = len(chosen)
        if sz > best:
            best = sz
            best_set = chosen[:]
        if not avail or sz + avail.bit_count() <= best:
            return
        order, colors = color_sort(avail)
        cur = avail
        for idx in range(len(order) - 1, -1, -1):
            if sz + colors[idx] <= best:
                return
            v = order[idx]
            na = cur & adj[v]
            for u in chosen:
                na &= ~line_mask(u, v)
            chosen.append(v)
            expand(chosen, na)
            chosen.pop()
            cur &= ~(1 << v)

    # symmetry breaking via wedge representatives
    cmask = 0
    for i, (a, b) in enumerate(V):
        if in_wedge(lat, a, b):
            cmask |= 1 << i
    reps = [i for i in range(m) if (cmask >> i) & 1]
    for w in reps:
        expand([w], adj[w])
    return best + 1, [V[i] for i in best_set], nodes


if __name__ == "__main__":
    lat = sys.argv[1] if len(sys.argv) > 1 else TRI
    if len(sys.argv) > 2:
        pal = [int(x) for x in sys.argv[2:]]
        mx, pts, nodes = max_no3_clique(lat, pal)
        print(f"lat={lat} palette={pal} max={mx} nodes={nodes}")
        print("points", [(0, 0)] + pts)
    else:
        norms = [1, 3, 4, 7, 9, 12, 13, 16, 19, 21, 25, 27, 28, 31, 36, 37, 39, 43, 48, 49,
                 52, 57, 61, 63]
        if lat == SQUARE:
            norms = [1, 2, 4, 5, 8, 9, 10, 13, 16, 17, 18, 20, 25, 26, 29, 32, 34, 36, 37, 40]
        # standard nested palettes first k norms
        print("nested palettes:")
        for k in range(1, 9):
            mx, pts, nodes = max_no3_clique(lat, norms[:k])
            print(f"  k={k} palette={norms[:k]} max={mx} nodes={nodes}")
        # selected nonstandard palettes
        tests = (
            [[1, 3, 7, 9, 12, 13, 19], [1, 3, 12, 13, 19, 21, 27, 28],
             [3, 4, 7, 9, 13, 19, 25, 28], [1, 3, 4, 7, 9, 13, 19, 25, 28]]
            if lat == TRI
            else [[1, 2, 4, 5, 8, 9, 10], [1, 2, 4, 5, 8, 10, 13, 17, 18, 26]]
        )
        for pal in tests:
            if all(n in norms for n in pal):
                mx, pts, nodes = max_no3_clique(lat, pal)
                print(f"  palette={pal} max={mx} nodes={nodes}")
