# $n=18$ and $n=19$: computer-assisted proof — Erdős #1082

Date: 2026-12-22.

> **Theorem.** Every set of 18 points in the plane with no three collinear determines at least 9 distances.

> **Corollary.** Question Q1 of #1082 has an affirmative answer for $n=18$ and $n=19$: $\lfloor18/2\rfloor=\lfloor19/2\rfloor=9$, and a set of 19 points contains one of 18.
> The regular polygons with 18 and 19 vertices attain 9.

The same program also gives:

> **Theorem (bis).** Every set of 16 points with no three collinear determines at least 8 distances. This settles $n=16$ and $n=17$ without using the classification of Amit and Claude.

**The general conjecture remains open.** This result is not the first: Puniru ([`erdos-1082-note`](https://github.com/Puniru01/erdos-1082-note), 16-12-2026, not reviewed) announces Q1 for all $n\le23$, also by computer. The proof given here is independent:
it was done without knowledge of that one and by another method. The continuation, for $20\le n\le25$, is in [`N20_25_GENERAL_1082.md`](N20_25_GENERAL_1082.md).

| Part | Rigour |
|---|---|
| Reduction to five cases (§1, §2) | Written proof, self-contained (it uses only Kőnig's theorem) |
| Classification of patterns and solutions (§3) | Computer: exact algebra over $\mathbb Z$ and intervals with outward rounding |
| Extension to 18 points (§4) | Written proof of the method + computer with intervals; it uses $g(t)\le2t+1$ for $t\le4$ (Erdős–Fishburn) |
| Independent check (§6) | Python, with no common code; **partial**: it does not repeat the whole computation |

It does not depend on the theorems of Altman and of Fishburn on convex polygons, nor on `H_BOUND_1082.md`. It **does** use one external fact: a plane set with $t=1,2,3,4$ distances has at most
$g(t)=3,5,7,9$ points (Erdős–Fishburn, 1996). Lemmas 1 to 4 are verified in Lean 4 (`lean/chains/`); the computation is not. No outside person has reviewed it.

Notation: *GP* = no three collinear. Sets are finite. $G(Y)$ is the graph of the pairs of $Y$ at the maximum distance $D$ of $Y$; $\tau$ is the
minimum size of a vertex cover of $G(Y)$ and $\nu$ that of a maximum matching.

---

## 1. Reduction

**Lemma 1.** The endpoints of edges of $G(Y)$ are in strictly convex position, and two edges with no common endpoint cross.

*Proof.* If $|xy|=D$, then $Y$ lies in the disc with centre $x$ and radius $D$, and $y$ is on its boundary: it is an extreme point of the convex hull. If $ab$ and $cd$ were disjoint edges that do not
cross, they would be opposite sides of the convex quadrilateral that they form, and its diagonals would add up to more than $|ab|+|cd|=2D$. $\square$

**Lemma 2.** Either $\nu\ge\tau$, or $G(Y)$ contains a cycle of length $2\tau-1$.

*Proof.* If $G$ has no odd cycles, it is bipartite and $\nu=\tau$ (Kőnig). Let $C$ be an odd cycle, of length $2r+1$.
- *Every edge $xy$ has an endpoint in $C$.* Otherwise each edge of $C$ crosses $xy$, and the vertices of $C$ alternate sides with respect to the line $xy$: impossible in an odd cycle.
- *$C$ has no chords in $G$.* A chord $xy$ splits $C$ into a path of even length, which together with $xy$ forms an odd cycle $C'$, and another of odd length, at least 3, whose second edge does not touch $C'$. This contradicts the previous item.
- *A vertex $y\notin C$ has at most one neighbour.* Its neighbours are in $C$. If $x,z$ were two of them, the odd path of $C$ between them forms with $xyz$ an odd cycle $C'$. The even path, if it has length 4 or more, has a second edge that does not touch $C'$.
  If it has length 2, it is $xpz$, and $xpzy$ is a rhombus of side $D$; since $|xz|^2+|py|^2=4D^2$, one diagonal exceeds $D$.

Thus $G$ is $C$ with some pendant edges. If there are none, $\tau=r+1$ and $C$ has length $2\tau-1$. If there is one, $pq$ with $p\in C$, then $G-p$ is bipartite and $q$ is isolated in it:
$\tau(G)\le1+\tau(G-p)=1+\nu(G-p)\le\nu(G)$. $\square$

We call **$N$-corona** a set of $N$ points $u_0,\dots,u_{N-1}$ in strictly convex position, in that order, with $|u_iu_{i+r}|=D$ for all $i$, where $r=\lfloor N/2\rfloor$ and $D$ is its maximum distance.

**Lemma 3.** If $\tau(G(Y))\ge t\geq 2$, then $Y$ contains a $2t$-corona or a $(2t-1)$-corona.

*Proof.* If $\nu\ge t$, there are $t$ disjoint edges, which cross pairwise; each one leaves $t-1$ endpoints on each side, so it joins opposite points of the $2t$. Otherwise, $\nu<t\le\tau$. By Lemma 2, $G$ has a cycle
of length $2\tau-1$, which contains $\tau-1$ disjoint edges; thus $\tau-1\le\nu<t$ and $\tau=t$. Let $xy$ be an edge of the cycle. The rest of the path from $y$ to $x$ has $2t-3$ vertices, which
alternate sides with respect to $xy$: there are $t-1$ on one side and $t-2$ on the other. Hence the $2t-1$ edges of the cycle are the $2t-1$ pairs $u_iu_{i+t-1}$. $\square$

**Proposition 1.** Let $X$ be a GP set of 18 points with at most 8 distances. Then $X$ contains one of these subsets:
- **(a)** 7 points with at most 6 distances;
- **(b14)**, **(b13)** a 14-corona or a 13-corona, with at most 8 distances;
- **(b12)**, **(b11)** a 12-corona or an 11-corona, with at most 7 distances.

*Proof.* If $\tau(G(X))\ge7$, Lemma 3 gives (b14) or (b13). Otherwise, removing a cover leaves 12 points or more, $X'$, without the maximum distance of $X$: at most 7 distances. If $\tau(G(X'))\ge6$, Lemma 3 gives (b12) or (b11).
Otherwise, removing another cover leaves at least $18-6-5=7$ points with at most 6 distances. $\square$

For 16 points and 7 distances one step is enough: either there is a 12-corona or an 11-corona, or at least $16-5=11$ points with at most 6 distances are left, and we are in (a).

## 2. Coronas: rank tables

Give rank $s$ to the maximum distance of an $N$-corona with at most $s$ distances, $s-1$ to the next one, etc. Let $g$ be the cyclic distance between $i$ and $j$ ($1\le g\le r$).

**Lemma 4.** When $u_j$ is moved one step away from $u_i$, $|u_iu_j|$ strictly increases, provided that the new cyclic distance is $\le r$ if $N$ is odd, or $\le r-1$ if $N$ is even.

*Proof.* Compare $|u_0u_j|$ with $|u_0u_{j+1}|$. The point $w=u_{j+1+r}$ satisfies $|wu_{j+1}|=D\ge|wu_j|$, so it is not strictly on the side of $u_{j+1}$ of the perpendicular bisector $m$ of $u_ju_{j+1}$. The line $m$ meets the side $u_ju_{j+1}$ of the
polygon and one other point of the boundary, located between $u_{j+1}$ and $w$. The vertices strictly after $w$, up to $u_j$, are strictly on the side of $u_j$. One of them is $u_0$ if $j+1+r<N$, that is, $j+1\le r$ for $N$ odd and $j+1\le r-1$ for $N$ even. $\square$

Therefore the rank of $|u_iu_j|$ is $s$ if $g=r$, and otherwise it is between $g$ and $g+e$, with $e=s-r$ ($N$ odd) or $e=s-r+1$ ($N$ even). **In all four cases $e=2$.** There are few rank tables for 7 consecutive vertices:

| Case | (b11) | (b12) | (b13) | (b14) |
|---|---|---|---|---|
| Tables | 36 893 | 40 469 | 40 469 | 40 898 |

Each table fixes the pattern (which distances are equal) of the 7 points. If it has at most 6 distances, it is case (a). If it is not decided, the next vertex of the corona is added, with all its possible ranks.

## 3. Patterns: which sets there are

A *pattern* is a colouring of the pairs of $n$ points with $k$ colours; the colour $c$ has an unknown $x_c$, the squared distance.
First we discard the patterns that violate incidence rules (two circles meet in at most 2 points; a perpendicular bisector contains at most 2; there are no 4 equidistant points) or contain a pattern already discarded.

**Equations.** The $3\times3$ minors of the Gram matrix are cubic forms in $x_0,\dots,x_{k-1}$ that vanish on every plane set with the pattern. There are forms that do **not** vanish: $x_a$, $x_a-x_b$ and $16\,\text{area}^2$ of each triangle.
If $\ell h\in I$ with $\ell$ nonvanishing, then $h$ also vanishes and is added to the ideal $I$ (saturation).

**Refutations.** A pattern has no set if one of these things happens:
- *Rank:* the equations generate all monomials of some degree. This is checked modulo a prime, and it is valid because the rank modulo $p$ does not exceed the rank over $\mathbb Q$.
- *Certificate:* a product $L$ of nonvanishing forms satisfies $L\cdot R_e\subset I$, with $R_e$ all the monomials of degree $e$. This is checked on an exact basis of the dual of $I_d$: integer vectors that vanish on all generators times monomials, and that are as many
  as the rank modulo $p$ allows. Everything in 128-bit integers with overflow checks.

**Solutions.** If the ideal has finitely many solutions, each one gives a solution of an eigenvalue problem $y(P-tQ)=0$ built with the dual. After an approximate change of basis, $P$ is almost diagonal and $Q$ almost the identity. Looking at the largest coordinate of $y$, the
Gershgorin discs enclose $t$, then $y$, and then each $x_c$. No solution is lost, because the change of basis only has to be invertible, and diagonal dominance guarantees it. When the eigenvalues are too close together, subdivision with interval Newton is used.

**Classification with at most 6 distances** (those that are left contain all the realizable ones, and perhaps some that is not):

| Points | Candidates | Refuted by rank | Refuted by certificate | Left |
|---|---|---|---|---|
| 5 | 1150 | 356 (rank or saturation) | | 794 |
| 6 | 375 037 | 234 065 | 126 232 | 14 740 |
| 7 | 7337 | 5189 | 216 | **1932** |

## 4. Extension to 18 points

Let $S=\{p_1,\dots,p_n\}\subset X$ be a seed with $k$ distances, known up to an interval error, and $b=8-k$ the number of new distances that may appear. Always $n\ge b+2$.

**Lemma 5 (candidates).** Each $q\in X\setminus S$ is
1. an intersection of two circles with centre in $S$ and radius a distance of $S$; or
2. an intersection of one of those circles with the perpendicular bisector of a pair of $S$; or
3. the circumcentre of three points of $S$; or
4. if $n\le2b$, the intersection of two different bisectors of disjoint pairs of $S$, or a point of an axis common to $n-b$ or more disjoint pairs of $S$. Each axis contains at most 2 points of $X$.

*Proof.* According to how many distances from $q$ to $S$ are old: if two or more, (1). If one, the other $n-1>b$ use at most $b$ values and two coincide: (2). If none and a value is repeated three times, (3). If none and there are no triple values, $n\le2b$ and there are at
least $n-b\ge2$ disjoint pairs equidistant from $q$: (4). $\square$

The axes are recognised by the pattern: $p_i,p_j$ and $p_s,p_t$ can have the same bisector only if $|p_ip_s|=|p_jp_t|$ and $|p_ip_t|=|p_jp_s|$. In that case, exchanging $p_i\leftrightarrow p_j$ and $p_s\leftrightarrow p_t$ is an isometry:
a reflection (there is a common axis) or a half turn, and then the bisectors meet at the midpoint of $p_ip_j$, which cannot be in $X$ because it would be collinear with them. If there are several axes, the points that each one admits are added up, and two axes are only
identified when the midpoints of the pairs are different, which rules out the half turn.

Candidates whose boxes overlap are joined into *clusters*. A cluster is discarded if it sees $S$ with more than $b$ distances
that are certainly new (number of intervals disjoint from one another and from the old distances).

**Lemma 6 (clusters at a point $p$ of $S$).** If the box is small and $n-2>2(b-1)$, it contains no other point $q$ of $X$.

*Proof.* $|qp|$ is smaller than all the other distances, hence new. For $p_j\ne p$, $|qp_j|$ is equal to $|pp_j|$ or new. The former happens for at most one $j$: with two, $q$ would be the reflection of $p$ in $p_ip_j$, which is far away. The same new value is not repeated three
times: $q$ would be the circumcentre of three points $p_j$. The distances from $p$ to those three points are old and differ from one another by less than the separation between old distances, so they are equal, $p$ is also the circumcentre and $q=p$. Thus there are at least $1+\frac{n-2}2$ new distances, and $n-2\le2(b-1)$. $\square$

**One point per cluster.** We search for sets of clusters that together with $S$ (and the possible points of the axes) reach 18, with at most $b$ new distances in total. Again only disjoint intervals are counted, which is a lower bound.

**Two points $q,q'$ in a cluster.** Let $t\ge1$ be the number of distances inside the clusters. They are new and smaller than all the others; a cluster has at most $g(t)=2t+1$ points if $t\le4$. At most two points $r\in X$ are equidistant from $q$ and $q'$. For the others,
$|qr|\ne|q'r|$ are in the same interval, which meets at most one old distance, so one of the two is new. After removing two points from $S$, the intervals to the others form disjoint groups: one that meets an old distance costs at least one new distance, and one that does not, two.
Let $c$ be the total cost and $m$ the number of groups of the first type.
- If $c+t>b$ for every choice of the two removed points, the cluster has only one point. Otherwise, it can have up to $2t+1$.
- *Reduced budget.* Let $\omega$ be the largest width of an interval between boxes. In a group that meets an old distance $y$ there is a new distance less than $\omega$ away from $y$. Every interval that contains it is less than $\omega$ away from $y$. Therefore the new distances of the
  intervals that are *farther* from every old distance are other ones: at most $b-t-m$ are left for them, and only those intervals are counted in the search.
- *Exceptions.* If $c+t=b$, all the new distances are already located: $t$ inside the clusters and $c$ inside the groups. Each $r\in X$ that is not equidistant from $q$ and $q'$ has a new distance to one of them, so it is seen from the cluster inside a group. Only those that are
  equidistant escape, 2 at most. If some point of $S$ lies outside the groups, it is one of them.

The search is repeated with each cluster in the role of the double one, with these restrictions and with weight $2t+1$ for the clusters that can have several points.

The "small box" conditions are checked with intervals. If they fail, the pattern is left undecided.

**Undecided patterns** (with infinitely many solutions, or whose extension is not ruled out). In (b), another vertex of the corona is added. In (a) we proceed as follows:
1. An eighth point is added with all the possible distances that respect the incidence rules and the list of patterns: 1 357 602 ways. If the seed has finitely many solutions, its coordinates are known up to an interval, and the ways that are incompatible with all of them are eliminated
   (the point is determined by two of its distances, or by one distance and one bisector, or by two bisectors, and the others have to agree). There remain 666 319, and each one is decided.
2. Every point of $X$ outside the seed has one of the positions still undecided for that seed. The patterns of 9, 10, … points are formed by combining only those positions, with the same filter. From 10 points on, it is also required that each pair of added points form with the seed an undecided pattern of 9 points.
3. This is repeated until none is left.

## 5. Result

| Case | Points | Patterns | No sets | Finite, not extendible to 18 | Undecided |
|---|---|---|---|---|---|
| (a) | 7 | 1932 | 0 | 1847 | 85 |
|  | 8 | 666 319 | 656 699 | 9029 | 591 |
|  | 9 | 17 531 | 15 290 | 1693 | 548 |
|  | 10 | 249 | 19 | 17 | 213 |
|  | 11 | 40 | 0 | 0 | 40 |
|  | 12 | 8 | 0 | 0 | 8 |
|  | 13 | 0 | 0 | 0 | **0** |
| (b11) | 7 | 6993 | 6911 | 74 | 8 |
|  | 8 | 3 | 3 | 0 | **0** |
| (b12) | 7 | 7341 | 7232 | 94 | 15 |
|  | 8 | 49 | 27 | 22 | **0** |
| (b13) | 7 | 12 109 | 11 835 | 164 | 110 |
|  | 8 | 859 | 831 | 28 | **0** |
| (b14) | 7 | 12 109 | 11 835 | 164 | 110 |
|  | 8 | 933 | 883 | 44 | 6 |
|  | 9 | 64 | 48 | 16 | **0** |

(The rows of one case are refinements: the undecided patterns of a row are extended by one more point in the next one.)

With 16 points and 7 distances, cases (a), (b11) and (b12) are also decided, in less than a minute.

In all five cases no pattern is left, and this proves the theorem. Full log: `results/n18_proof_log.txt`. $\square$

## 6. Checks

- **Positive control** (`n18_proof control`). In nine known sets with at most 8 distances (regular polygons with 12 to 17 vertices, with and without centre, and others), none of their subsets of 7 points with at most 6 distances is refuted or declared not extendible to the size of the set.
- **Control of the whole chain.** With 15 points and 7 distances case (a) must **not** close, because of the regular 15-gon. The patterns left undecided with 10, 11, 12, 13 and 14 points are 56, 70, 56, 28 and 8 (plus a flexible one with 10): exactly $\binom83,\dots,\binom87$, the ways to
  complete 7 consecutive vertices of the 15-gon with the other 8.
  With 14 points and 7 distances, 28 patterns of 14 points are left. A separate count in Python gives exactly $8+5+15=28$ ways to complete a seed to the 15-gon minus one vertex, the 14-gon and the 13-gon with its centre.
  That is, the program keeps the sets that exist and nothing else.
- **Independent Python** (`scripts/verify_n18_general.py`, with no code in common with Rust):
  - Lemma 2 on the 5684 diameter graphs with up to 10 vertices;
  - the four numbers of rank tables of §2, with another recursion;
  - the patterns of 5 points, from all the partitions of the 10 pairs: this gives 1015 candidates (Rust starts from 1150 because it applies the incidence rules only to triples with the last point), and the 221 that are not in the certified list are refuted again, modulo another prime;
  - the subsets of 7 points of twelve known sets (polygons, triangular and square lattices…) are in the certified list;
  - in the log, the counts add up, all the cases end decided and the two controls of the whole chain give the expected numbers.
- **Review of the code and of the note** by a second AI agent, without access to the previous reasoning and with the task of looking for gaps. It found none that would let a counterexample escape. Its tests: 260 000 comparisons of Lemma 4 in random coronas, 13 806 actual extensions to 8 points (all generated) and about 2 million sets with almost
  coincident points, without any wrong exclusion. It does not replace a human review.
- **Earlier numerical search** (`seed_search.rs`, `results/seed_search_log.txt`): another program, with floating point and random starts, found 788, 13 863 and 1730 realizable patterns of 5, 6 and 7 points. All of them are in the certified lists (794, 14 740 and 1932), and no seed extended to 18 points.

**What has to be trusted.** The program (about 2000 lines of Rust), the compiler and IEEE-754 double-precision arithmetic. The Python check covers the parts; it does not repeat the extension of §4 or all the refutations. A second complete implementation, or an external review, would be the
natural next step before citing the result as definitive.

## 7. What is missing for $n\ge20$

The same scheme for $n=20$ and 9 distances: without coronas of 13 to 16 points, removing two covers leaves $20-7-6=7$ points with at most **7** distances, not 6. Those patterns would have to be classified, and there are many more of them. This method gives nothing for general $n$.

**Note.** [`N20_25_GENERAL_1082.md`](N20_25_GENERAL_1082.md) settles $20\le n\le25$ with longer chains, which reach 6 points with at most 7 distances.

## 8. Reproducing

```powershell
cd rust
$env:RUSTFLAGS="-C target-cpu=native"; $env:CARGO_PROFILE_RELEASE_OVERFLOW_CHECKS="true"
cargo build --release --locked --bin n18_proof
.\target\release\n18_proof.exe 18 8 a b11 b12 b13 b14 --threads 12
.\target\release\n18_proof.exe 16 7 a b11 b12 --threads 12
.\target\release\n18_proof.exe control
.\target\release\n18_proof.exe 15 7 a; .\target\release\n18_proof.exe 14 7 a   # controls: they must end in OPEN
cd ..; python scripts\verify_n18_general.py
```

The first command takes about 30 minutes with 12 threads (18 of those minutes in case (a)); the second, one minute plus the classification (3 minutes); Python, less than a minute.
