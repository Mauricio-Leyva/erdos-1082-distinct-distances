# Equality in Q1 for odd $n$: the regular polygon — Erdős #1082

Date: 2026-12-23 (case $n=15$ added on 2026-12-24).

For odd $n=2k+1$, Q1 says that $n$ points with no three collinear determine at least $k$ distances. The regular $n$-gon has exactly $k$, so the bound is sharp. Here we ask which sets attain it.

> **Theorem E.** Let $n=2k+1\in\{7,9,11,13,15\}$. Every set of $n$ points in the plane with no three collinear and at most $k$ distinct distances is the vertex set of a regular $n$-gon.

| Part | Rigour |
|---|---|
| The only possible pattern of equal distances is that of the regular polygon | Computer: the programs of [`N20_25_GENERAL_1082.md`](N20_25_GENERAL_1082.md) (exact algebra over $\mathbb Z$ and intervals with outward rounding), with the cap on the number of distances set to $k$ |
| That pattern forces the regular polygon | Short written proof (§2) |
| $n=7$ and $n=13$ | Also follow from published classifications (§3). We use them as controls |

The computations are not formalized, and no outside person has reviewed this work.

---

## 1. The computation

Let $X$ be such a set. Every 6 points of $X$ determine at most $k$ distances. So:

1. `classify6` lists every pattern of 6 points with at most $k$ distances that it cannot refute, with an enclosure of its realizations when there are finitely many. A pattern says which pairs are at equal distance.
2. `patgrow` takes all of them and adds points one at a time, choosing for each new point the labels of its distances to the old points, old or new. A partial pattern is dropped only when it is proved impossible: by the incidence rules (no three collinear, at most two points on a perpendicular bisector, at most two points at given distances from two points), because one of its 6-point subsets is not in the list, by a rank certificate showing that its equations force all distances to be 0, or because its enclosed realizations do not extend. Undecided patterns are kept.
3. The patterns left at $n$ points are compared with the pattern of the regular $n$-gon.

| $n$ | distances | 6-point patterns kept | 7 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 | time (12 threads) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 7 | 3 | 5 | **1** | | | | | | | | | 1 s |
| 9 | 4 | 56 | 7 | 1 | **1** | | | | | | | 1 s |
| 11 | 5 | 1016 | 117 | 12 | 2 | 1 | **1** | | | | | 10 s |
| 13 | 6 | 13 866 | 1869 | 151 | 17 | 3 | 1 | 1 | **1** | | | 6 min |
| 15 | 7 | 369 553 | 2 254 771 | 1924 | 202 | 54 | 19 | 7 | 3 | 1 | **1** | 9 h |

In each case the single pattern left is the regular polygon's: there is a cyclic order of the points in which the label of a pair depends only on the cyclic distance between its two points. Logs in `results/odd_gons/` (`grow_13.log.gz` is compressed).

The case $n=15$ was run on another computer (a 6-core desktop processor): 1 h 49 min for the list and 7 h 15 min for the growth. Its list of 6-point patterns is the list $E$ of [`N20_25_GENERAL_1082.md`](N20_25_GENERAL_1082.md) §2, and the counts agree with it: 359 862 patterns enclosed and 9691 left open, 369 553 in all. Its last levels (7, 3, 1 and 1 patterns at 12 to 15 points) agree with the earlier partial run `results/n20_25/control_15.log`. The summary and the end of the classification log are in `results/odd_gons/`; the full log of the growth (36 MB) was not copied.

## 2. The pattern forces the polygon

Let $p_0,\dots,p_{n-1}$ have the pattern of the regular $n$-gon: $|p_ip_j|$ depends only on $\min(|i-j|,\,n-|i-j|)$. Then the map $p_i\mapsto p_{i+1}$ (indices mod $n$) preserves all the distances. A distance-preserving map between finite subsets of the plane extends to an isometry $T$ of the plane. $T^n$ fixes three non-collinear points, so $T^n$ is the identity. An isometry of finite order $n\ge3$ is a rotation, by an angle $2\pi m/n$ about some point $c$. The points $p_i=T^i(p_0)$ are distinct, so $m$ and $n$ are coprime and they are the vertices of a regular $n$-gon with centre $c$. $\square$

## 3. Literature and controls

- **$n=5$** ($k=2$): the regular pentagon is the only 5-point 2-distance set in the plane (classical).
- **$n=7$**: Shinohara classified the planar 3-distance sets (*Europ. J. Combin.* 25, 2004). The maximum size is 7. As far as we know, the sets of that size are the regular heptagon and the regular hexagon with its centre, which has three collinear points.
- **$n=13$**: Szöllősi and Östergård classified the planar 6-distance sets with 13 points (*Constructions of maximum few-distance sets in Euclidean spaces*, [arXiv:1804.06040](https://arxiv.org/abs/1804.06040), Theorem 4.6). According to that classification they are the regular 13-gon, the regular 12-gon with its centre and a regular hexagram with its centre; only the first has no three collinear points.
- **$n=9$, $n=11$ and $n=15$**: we have not found them in the literature. The maximum sizes of planar 4- and 5-distance sets are 9 and 12 (Erdős–Fishburn), but we did not find a classification of the 9-point 4-distance sets or of the 11-point 5-distance sets with no three collinear.

So the computation agrees with the literature for $n=7$ and $n=13$. In addition, the same programs, run on sets that exist (14 and 15 points with 7 distances, [`N20_25_GENERAL_1082.md`](N20_25_GENERAL_1082.md) §8), keep exactly those sets.

## 4. What is missing

- **$n\ge17$**: the 6-point patterns with 8 distances are mostly flexible (about 97 % of a sample), which makes the method much heavier.
- **Even $n$**: there are many extremal sets (for example the regular $2k$-gon, and the regular $(2k+1)$-gon minus a vertex), and Theorem E says nothing about them.

**Question.** For every odd $n\ge5$, is the regular $n$-gon the only set of $n$ points with no three collinear and $\frac{n-1}2$ distances?

## 5. Reproducing

```powershell
cd rust\chains
python odd_gons.py 3 12 work_e7
python odd_gons.py 4 12 work_e9
python odd_gons.py 5 12 work_e11
python odd_gons.py 6 12 work_e13      # about 6 minutes
python odd_gons.py 7 12 work_e15      # 9 to 11 hours
```

The script copies the crate into the work folder, changes only the cap on the number of distances and the chain, builds it, and runs the three steps. `summary.txt` must end in `ONLY THE REGULAR POLYGON`.
