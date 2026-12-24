# Equality in Q1 for odd $n$: the regular polygon — Erdős #1082

Date: 2026-12-23 (case $n=15$, the second proof and the corrected literature section added on 2026-12-24).

For odd $n=2k+1$, Q1 says that $n$ points with no three collinear determine at least $k$ distances. The regular $n$-gon has exactly $k$, so the bound is sharp. Here we ask which sets attain it.

> **Theorem E.** Let $n=2k+1\in\{7,9,11,13,15\}$. Every set of $n$ points in the plane with no three collinear and at most $k$ distinct distances is the vertex set of a regular $n$-gon.

| Part | Rigour |
|---|---|
| The only possible pattern of equal distances is that of the regular polygon | Computer: the programs of [`N20_25_GENERAL_1082.md`](N20_25_GENERAL_1082.md) (exact algebra over $\mathbb Z$ and intervals with outward rounding), with the cap on the number of distances set to $k$ |
| That pattern forces the regular polygon | Short written proof (§2) |
| A second, much shorter proof (§4): either the set is convex, or it contains $k+1$ points with $k-1$ distances, and the computer finds no set of the second kind | Short written reduction, and the same programs |
| Comparison with the literature | **The theorem is not new.** Every case follows from published classifications of few-distance sets, the case $n=15$ from an unreviewed preprint (§3). What is ours is an independent computer proof, and the reduction of §4 |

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

## 3. Literature: the theorem is not new

The first version of this note (23 December 2026) said that we had not found the cases $n=9,11,15$ in the literature. That was wrong. The planar sets of $2k+1$ points with $k$ distances have been classified for every $k\le7$, and in each list the regular polygon is the only set with no three collinear points:

- **$n=5$** ($k=2$): the regular pentagon is the only 5-point 2-distance set (classical).
- **$n=7$**: M. Shinohara, classification of planar 3-distance sets (*Europ. J. Combin.* 25, 2004): the regular heptagon and the regular hexagon with its centre.
- **$n=9$**: P. Erdős and P. C. Fishburn, *Maximum planar sets that determine $k$ distances*, Discrete Math. 160 (1996), classify the 9-point 4-distance sets: the regular 9-gon and three other sets. We have not read that paper (it is behind a paywall), so we have not checked ourselves that the three others have collinear points.
- **$n=11$**: X. Wei, *Classification of eleven-point five-distance sets in the plane*, Ars Combin. 102 (2011): the regular 11-gon and three pieces of the triangular lattice, as reported in the preprint below. Not read by us.
- **$n=13$**: X. Wei (Electron. J. Combin. 19(4), 2012) and F. Szöllősi and P. R. J. Östergård ([arXiv:1804.06040](https://arxiv.org/abs/1804.06040), Theorem 4.6): the regular 13-gon, the regular 12-gon with its centre and a piece $H$ of the triangular lattice.
- **$n=15$**: A. Amit and Claude, *The Largest Planar Seven-Distance Sets* ([hexagon:2610.00534v3](https://hexagonmath.org/2610.00534v3), December 2026, unreviewed), Theorem 16: exactly sixteen sets, namely the regular 15-gon, fourteen sets obtained by deleting a point from two 16-point pieces $E_1$, $E_2$ of the triangular lattice, and a piece $F$ of the triangular lattice. All but the first contain three collinear points (for $F$: $(0,0),(1,0),(2,0)$ in its triangular coordinates).
- **Convex sets**: E. Altman (Amer. Math. Monthly 70, 1963; Canad. Math. Bull. 15, 1972) proved that a convex $n$-gon determines at least $\lfloor n/2\rfloor$ distances, and that for odd $n$ only the regular $n$-gon attains this. This is the convex case of §4.

So Theorem E is a known result, and our computations are an independent check of it: for $n=15$ they do not rely on the preprint of Amit and Claude, which has not been reviewed. The same programs, run on sets that exist (14 and 15 points with 7 distances, [`N20_25_GENERAL_1082.md`](N20_25_GENERAL_1082.md) §8, and the controls of §4), keep exactly those sets.

## 4. A shorter proof, and the way to $n=17$

**Reduction.** Let $X$ have $n=2k+1$ points, no three collinear and at most $k$ distances, and let $G$ be the graph of the pairs at the maximum distance $D$, with vertex cover number $\tau$.
- If $\tau\ge k+1$, Lemma 3 of [`N18_GENERAL_1082.md`](N18_GENERAL_1082.md) gives a corona of $2k+2$ or $2k+1$ points in $X$, so $X$ itself is a $(2k+1)$-corona: a convex polygon $u_0,\dots,u_{2k}$ with $|u_iu_{i+k}|=D$. By Lemma 4 of the same note, $|u_iu_{i+g}|$ increases strictly with $g=1,\dots,k$, so every vertex sees $k$ different distances, which are then all the distances of $X$, in the same order. So $|u_iu_j|$ depends only on the cyclic distance of $i$ and $j$, and §2 gives the regular polygon. (This is Altman's theorem for this case.)
- If $\tau\le k$, removing a cover leaves at least $k+1$ points without the distance $D$: a set $Y$ of $k+1$ points with at most $k-1$ distances.

**Computation.** `odd_gons2.py` grows all 6-point patterns with at most $k-1$ distances first inside $Y$, up to $k+1$ points, then inside $X$, up to $2k+1$ points. Nothing is left:

| $n$ | $Y$ | 6-point patterns | patterns of $Y$ | last level with patterns | left at $n$ points | time |
|---|---|---|---|---|---|---|
| 11 | 6 points, 4 distances | 56 | 56 | 9 points: 2 | **0** | 2 s |
| 13 | 7 points, 5 distances | 1016 | 117 | 9 points: 10 | **0** | 7 s |
| 15 | 8 points, 6 distances | 13 866 | 149 | 10 points: 18 | **0** | 3 min |

So for $n\le15$ every extremal set is convex, and Theorem E follows without the 9-hour run of §1. The two proofs share the programs, but not the computation.

**Controls**, which must keep sets: with $Y$ of 7 points and 6 distances inside 13 points and 6 distances, the search keeps exactly the regular 13-gon; with $Y$ of 8 points and 6 distances inside 14 points and 7 distances, it keeps exactly one pattern, that of the regular 13-gon with its centre (8 vertices of the 13-gon have 6 distances).

**$n=17$.** The same search, with $Y$ of 9 points and 7 distances inside 17 points and 8 distances, starts from the list $E$ of 369 553 patterns ([`N20_25_GENERAL_1082.md`](N20_25_GENERAL_1082.md) §2). Its first level is the same as in the 15-point run of §1, about 7 hours on a 6-core desktop. A variant that starts only from the 13 866 patterns with 6 distances (and needs the coronas of 7 and 8 points separately) filters less: after 25 minutes it had produced 3.7 million patterns of 7 points, so we did not follow it. The planar 8-distance sets have not been classified as far as we know, so the case $n=17$ would be new.

## 5. Why the equality case matters: it implies Q1

> **Proposition R.** Let $m\ge2$. Suppose that Q1 holds for $2m-1$ points, and that every set of $2m-1$ points with no three collinear and $m-1$ distances lies on a circle. Then Q1 holds for $2m$ and $2m+1$ points.

*Proof.* Let $P$ have $2m$ points, no three collinear and at most $m-1$ distances. For every $x\in P$, the set $P\setminus\{x\}$ has $2m-1$ points, so by Q1 at least $m-1$ distances; it has at most those of $P$, so exactly $m-1$, and it lies on a circle $C_x$. Take $x\ne y$. The $2m-2\ge2$ points of $P\setminus\{x,y\}$ lie on $C_x$ and on $C_y$; if $m\ge3$ there are at least 4 of them, so $C_x=C_y$ and all of $P$ lies on one circle. Points on a circle see each distance at most twice, so $2m-1$ points need $m$ distances, which contradicts $d(P)\le m-1$. (For $m=2$, Q1 for 4 points is immediate.) For $2m+1$ points, deleting a point gives $2m$ points with at most as many distances. $\square$

**Consequence.** Q1 holds for every $n$ if, for every odd $N$, the sets of $N$ points with no three collinear and $\frac{N-1}2$ distances are concyclic. By Altman's theorem they are then regular $N$-gons. In particular **Q1 for $n=26$ and $n=27$ follows from Theorem E for $N=25$**. Theorem E is therefore not a side question: proving it for all odd $N$ proves Q1. (The argument is elementary, and it may well be known.)

**The even case, for comparison.** The same programs, run with $X$ of $n=2k$ points and $k$ distances, leave:

| $n$ | patterns left | identified as |
|---|---|---|
| 8 | 4 | regular 8-gon; regular 9-gon minus a vertex; regular 7-gon with its centre; Harborth's set (two squares, ratio of radii $2\cos15^\circ$) |
| 10 | 3 | regular 10-gon; regular 11-gon minus a vertex; regular 9-gon with its centre |
| 12 | 3 | regular 12-gon; regular 13-gon minus a vertex; regular 11-gon with its centre |
| 14 | 3 | the same three types (`results/n20_25/control_14.log`) |

The identification compares a fingerprint of each pattern (the multiset of label multiplicities seen from each point and the sizes of the distance classes) with those of the candidate sets; it is not a proof of isomorphism. Apart from $n=8$, every extremal set is a regular polygon with one point added (its centre) or removed. So in all cases computed, every extremal set has all its points but at most one on a circle.

### 5.1 A smallest counterexample, and why this does not yet make $n=26$ cheaper

**Lemma (robustness).** Let $P$ be a counterexample to Q1 with $n=26$ points and 12 distances, and suppose Q1 holds below 26 points (it does: §1 of [`N20_25_GENERAL_1082.md`](N20_25_GENERAL_1082.md) and earlier notes). Removing $r$ points leaves at least $13-\lceil r/2\rceil$ distances, so at most $\lceil r/2\rceil-1$ of the 12 are lost. Hence removing any two points keeps all 12 distances, and destroying $c$ of the distances requires removing at least $2c+1$ points: the union of the graphs of any $c$ distances has vertex cover number at least $2c+1$. Moreover every 25-point subset is an extremal set (12 distances), and none of them is convex: a convex one would be the regular 25-gon, and a 26th point off its centre sees at least 13 distances to its vertices, while the centre adds the circumradius, which is not a chord of the 25-gon.

This is strong, but the regular polygons satisfy the same conditions (in the regular $(2k+1)$-gon each distance is a union of cycles, which needs $k+1$ points to cover), so it gives no contradiction by itself. And in the search it can only be checked on complete sets, so it does not prune the growth.

**Towards an induction.** For a set $X$ of $2k+1$ points with $k$ distances, let $j=\tau$ of its diameter graph. If $j\ge k+1$, $X$ is the regular polygon (§4). Otherwise removing $j$ points leaves $2k+1-j$ points with at most $k-1$ distances, that is, $\lfloor j/2\rfloor-1$ more than Q1 requires. For $j=2,3$ this is again an extremal set, smaller; for larger $j$ one needs the sets with one, two, … distances more than the minimum. We classified the first of these with the same programs (`results/odd_gons/near_extremal/`):

| points | distances | patterns | what they are |
|---|---|---|---|
| 9 | $\le5$ | 5 | regular 9-gon; pieces of the regular 10- and 11-gon; regular 9-gon minus a vertex, with its centre; **a one-parameter family** of three concentric equilateral triangles (threefold symmetry, label multiplicities 6, 9, 6, 9, 6) |
| 10 | $\le6$ | 15 | the extremal sets of 10 points; pieces of the regular 11-, 12- and 13-gon, with or without centre; **three sets made of two concentric regular pentagons** |
| 11 | $\le6$ | 4 | regular 11-gon; regular 12-gon minus a vertex; regular 13-gon minus two vertices; regular 11-gon minus a vertex, with its centre |

(The identification is by fingerprints and by numerical realization, not a proof.) So with one distance more than the minimum, sets that are far from a circle already appear: two or three concentric rings, and even a continuous family. A stability statement of the form "all but $c(e)$ points lie on a circle" can therefore only hold from some size on, and the induction does not close with the small cases alone.

## 6. What is missing

- **$n\ge17$**: §4. Without the reduction, the 6-point patterns with 8 distances would be needed, and they are mostly flexible (about 97 % of a sample).
- **Even $n$**: there are many extremal sets (for example the regular $2k$-gon, and the regular $(2k+1)$-gon minus a vertex), and Theorem E says nothing about them.

**Question.** For every odd $n\ge5$, is the regular $n$-gon the only set of $n$ points with no three collinear and $\frac{n-1}2$ distances?

## 7. Reproducing

```powershell
cd rust\chains
python odd_gons.py 3 12 work_e7
python odd_gons.py 4 12 work_e9
python odd_gons.py 5 12 work_e11
python odd_gons.py 6 12 work_e13      # about 6 minutes
python odd_gons.py 7 12 work_e15      # 9 to 11 hours
python odd_gons2.py 4 6 5 11 12 work_r11
python odd_gons2.py 5 7 6 13 12 work_r13
python odd_gons2.py 6 8 7 15 12 work_r15     # about 6 minutes
python odd_gons2.py 6 7 6 13 12 work_c13     # control: keeps the regular 13-gon
python odd_gons2.py 6 8 7 14 12 work_c14     # control: keeps the 13-gon with its centre
python odd_gons2.py 7 9 8 17 12 work_r17 six.txt   # n = 17, with six.txt from `classify6 12 six.txt`
python odd_gons2.py 4 6 4 8 12 work_x8         # even extremal sets (section 5); also 5 6 5 10 and 6 6 6 12
python odd_gons2.py 5 6 5 9 12 work_y9         # one distance above the minimum (section 5.1); also 5 6 5 8, 6 6 6 10, 6 6 6 11
```

Each script copies the crate into the work folder, changes only the cap on the number of distances and the chain, builds it, and runs its steps. `odd_gons.py` must end in `ONLY THE REGULAR POLYGON`, and `odd_gons2.py` in `NOTHING LEFT` for the cases $n=11,13,15,17$.
