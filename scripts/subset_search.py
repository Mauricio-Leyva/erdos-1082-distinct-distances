"""Heuristic search for subsets of the 42-point Xichuan configuration with few global distances.

Reads results/xichuan42_pairs.txt (exact distance-class table), uses bitmasks.
For every kept size n' it tries to minimize the number of distance classes
present in the subset.  Any subset with D <= floor(n'/2)-1 would be an exact
counterexample to Erdos #1082 (the full 42-point set has NO collinear triple,
so every subset does too).
"""
import random
import sys
import os

HERE = os.path.dirname(os.path.abspath(__file__))
PATH = os.path.join(HERE, "..", "results", "xichuan42_pairs.txt")


def load():
    n = 42
    edges_by_class = {}
    with open(PATH) as f:
        for line in f:
            if line.startswith("#"):
                continue
            i, j, c = map(int, line.split())
            edges_by_class.setdefault(c, []).append((i, j))
    classes = sorted(edges_by_class)
    adj = []
    for c in classes:
        a = [0] * n
        for i, j in edges_by_class[c]:
            a[i] |= 1 << j
            a[j] |= 1 << i
        adj.append(a)
    return n, adj


def count_classes(S, adj):
    d = 0
    for a in adj:
        x = S
        present = False
        while x:
            lsb = x & -x
            v = lsb.bit_length() - 1
            if a[v] & S:
                present = True
                break
            x ^= lsb
        if present:
            d += 1
    return d


def anneal(n, adj, keep, iterations=20000, seed=1):
    rng = random.Random(seed)
    S = 0
    verts = list(range(n))
    rng.shuffle(verts)
    for v in verts[:keep]:
        S |= 1 << v
    D = count_classes(S, adj)
    bestD, bestS = D, S
    T0, T1 = 1.5, 0.02
    for it in range(iterations):
        T = T0 * (T1 / T0) ** (it / max(1, iterations - 1))
        if keep == n:
            break
        if keep == 0:
            D = 0
            bestD = 0
            bestS = 0
            break
        # swap a random kept and random deleted vertex
        ins = S
        outs = ((1 << n) - 1) ^ S
        # pick
        kv = (ins & -ins).bit_length() - 1
        dv = (outs & -outs).bit_length() - 1
        # random selection by sampling bits
        def pick(mask):
            k = rng.randrange(mask.bit_count())
            x = mask
            for _ in range(k):
                x &= x - 1
            return (x & -x).bit_length() - 1

        v_out = pick(S)
        v_in = pick(((1 << n) - 1) ^ S)
        S2 = (S ^ (1 << v_out)) | (1 << v_in)
        D2 = count_classes(S2, adj)
        if D2 <= D or rng.random() < pow(2.718281828, -(D2 - D) / T):
            S, D = S2, D2
            if D < bestD:
                bestD, bestS = D, S
    return bestD, bestS


def main():
    n, adj = load()
    print("loaded", n, "vertices,", len(adj), "distance classes")
    # sanity check full set
    full = (1 << n) - 1
    assert count_classes(full, adj) == 29
    results = {}
    for keep in range(4, 43):
        best = (999, 0)
        seeds = 3 if keep not in (30, 32) else 8
        iters = 12000 if keep not in (30, 32) else 40000
        for s in range(seeds):
            D, S = anneal(n, adj, keep, iterations=iters, seed=1000 * keep + s)
            if D < best[0]:
                best = (D, S)
        results[keep] = best
        thr = keep // 2 - 1
        mark = "  <-- COUNTEREXAMPLE CANDIDATE" if best[0] <= thr else ""
        print(f"n'={keep:2d}: best D={best[0]:2d} (need <= {thr:2d}){mark}", flush=True)
        if best[0] <= thr:
            pts = [i for i in range(n) if (best[1] >> i) & 1]
            print("   kept indices:", pts)
            with open(os.path.join(HERE, "..", "results", "xichuan_subset_candidate.txt"), "w") as f:
                f.write(f"n={keep} D={best[0]} indices={pts}\n")
    import json
    with open(os.path.join(HERE, "..", "results", "xichuan_subset_search.json"), "w") as f:
        json.dump({str(k): [v[0], [i for i in range(n) if (v[1] >> i) & 1]] for k, v in results.items()}, f)


if __name__ == "__main__":
    main()
