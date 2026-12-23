# Neighbouring problems and an idea that can be borrowed — Erdős #1082

Date: 2026-12-22.

**This does not solve Q1.** It is a review of similar problems, a technique from one of them extended to non-convex sets (§2, with proof) and a list of what is missing.

## 1. The neighbours

| Problem | Status | What it gives us |
|---|---|---|
| [#93](https://www.erdosproblems.com/93): distances in convex position | Solved (Altman, 1963) | The proof is a chain of increasing distances. It is already used in [`H_BOUND_1082.md`](H_BOUND_1082.md) |
| **Directions** between $n$ points | Solved for every $n$ ([Ungar 1982; Jamison 1986 with no three collinear](https://arxiv.org/abs/1811.01055)) | The closest one: same hypothesis and same optimum, the regular polygon. It is solved by counting **order exchanges** |
| [#982](https://www.erdosproblems.com/982): some vertex of a convex polygon sees $\lfloor n/2\rfloor$ distances | Open. $0.41n$ for every $n$ ([Puniru](https://github.com/Puniru01/erdos-982-note)); $n/2$ announced for $n\ge2^{366.55}$ ([a draft](https://hexagonmath.org/2612.03846v1) that its authors describe as unchecked) | Order exchanges, §2. Also a model of a proof with an explicit threshold, §4 |
| The $j$ largest distances ([Erdős–Lovász–Vesztergombi 1989](https://link.springer.com/content/pdf/10.1007/BF02187746.pdf)) | Open even in convex position. The best result is $(2j-1)n$ ([Morić–Pritchard](https://arxiv.org/abs/1103.0412)) | It would imply Q1, §3 |
| [#1081](https://www.erdosproblems.com/1081): sums of two numbers | Solved in the negative | Nothing: it is number theory |

## 2. Order exchanges, without convexity

Let $P$ be a set of $n$ points and $D(p)$ the number of distinct distances from $p$ to the others. For $p\ne q$ in $P$:

- $I(p,q)$ is the number of pairs $\{x,y\}\subset P$ whose perpendicular bisector strictly separates $p$ from $q$. These are the pairs that change their order of closeness when going from $p$ to $q$;
- $s(p,q)$ is the number of pairs whose bisector is the line $pq$.

> **Lemma 1.** $D(p)+D(q)+I(p,q)+s(p,q)\ge n-1$.

*Proof.* Assign to each $x\in P$ the cell $(|px|,|qx|)$. Two points share a cell only if they are symmetric about $pq$, so there are $n-s$ different cells. They lie in a table with $D(p)+1$ rows and $D(q)+1$ columns.
A pair changes order exactly when one coordinate goes up and the other goes down. Removing one cell for each of those pairs leaves a chain that increases in both coordinates, which has at most $D(p)+D(q)+1$ cells. Hence $n-s-I\le D(p)+D(q)+1$. $\square$

> **Corollary.** If $P$ has fewer than $\lfloor n/2\rfloor$ distances, then $I(p,q)+s(p,q)\ge1$ for **every** pair of points. That is: if there are two points of $P$ that no bisector separates and whose line is not the bisector of any pair, Q1 holds for $P$.

*Proof.* With $k$ distances and $n\ge2k+2$, the lemma gives $I+s\ge n-1-2k\ge1$. $\square$

Now let $p_1,\dots,p_n$ be a closed path through all the points of $P$, with no three collinear. A *contact* of a bisector with the path is a vertex it passes through, or a side it strictly separates. Let $c$ be the mean number of contacts per bisector and $s=\sum_i s(p_i,p_{i+1})$.

> **Theorem 2.** The mean of $D(p)$ over $P$ is at least $\dfrac{(6-c)(n-1)}{10}-\dfrac{s}{5n}$.

*Proof.* A circle centred at $p$ with $a$ points contributes $\binom a2\ge2a-3$ bisectors through $p$. So at least $2(n-1)-3D(p)$ pass through $p$. Each side contributes, by Lemma 1, at least $n-1-D(p_i)-D(p_{i+1})-s(p_i,p_{i+1})$ contacts.
Adding up, $c\binom n2\ge3n(n-1)-5\sum D(p)-s$. $\square$

- **Convex set.** With the path along the boundary, $c=2$ and $s=0$, so some vertex sees at least $\frac25(n-1)$ distances. **This is not a record:** Puniru has $0.41n$ with the same idea, used there for convex polygons.
- **Arbitrary set.** If there is a path with $c<2.5$ and small $s$, then $0.35n$ is exceeded. Puniru's general bound for #1082 ($0.345n$, and $0.35n$ for $n\ge510\,000$) does not use order exchanges. We have not seen the non-convex version written down.

**Limit.** The method works if the points run more or less along a curve. If they fill a region, a typical bisector crosses any path many times (of the order of $\sqrt n$) and Theorem 2 says nothing. And even along a curve it has a ceiling: each bisector separates two vertices of the path, so it touches the path at least twice. Hence $c\ge2$, and Theorem 2 never exceeds $0.4(n-1)$.
Applied only to the $h$ vertices of the hull it gives less than Altman ($h/2$).

## 3. The largest distances

> **Question.** With no three points collinear, do the $j$ largest distances appear at most $jn$ times, for every $j$?

With $j=D$ it would give $\binom n2\le Dn$, that is, **Q1 for every $n$**. The advantage would be that one could argue by induction on $j$ and not on $n$. The drawback is that it contains the conjecture of Erdős, Lovász and Vesztergombi for convex polygons, open since 1989.

We looked for counterexamples with `rust/src/bin/large_distances.rs`: 214 992 local search starts, $5\le n\le24$, $j\le11$, on lattices, diagonals of polygons and sums of roots of unity. **None appeared.** Equality is reached, for example by regular polygons.
This is weak evidence: for $j\ge6$ the search stays far from the limit.

## 4. What is missing

The pieces suggest separating two cases:

1. **Points along a curve** (there is a path with few contacts). Order exchanges give at most $0.4n$ (§2). Another idea is needed here too.
2. **Points spread over a region.** In practice this is the easy case. It is reduced to a concrete conjecture on isosceles triangles (§5.2).

Another concrete goal: prove that a counterexample has a circle with at least $\frac52n^{7/8}$ points. With [`RICH_CIRCLE_1082.md`](RICH_CIRCLE_1082.md) that would settle Q1. The draft on #982 follows that route for convex polygons (first concentrating the points on one or two circles) and announces a threshold with 111 digits. We have not checked it, and it is still out of reach for a computer.

## 5. The region case: mirror pairs

With no three collinear, the bisector of a pair $\{x,y\}\subset P$ contains 0, 1 or 2 points of $P$. Let $N_0,N_1,N_2$ be the numbers of pairs of each type.
A pair is of type 2 when $x$ and $y$ are symmetric about the line joining two points of $P$. We call it a **mirror pair**. In the notation of §2, $N_2=\sum_{p<q}s(p,q)$.

> **Lemma 3.** $\displaystyle\sum_{x\in P}D(x)\ \ge\ \binom n2-\frac{N_2-N_0}{3}$. In particular, if $N_2-N_0<\tfrac32n$, Q1 holds for $P$.

*Proof.* We count the isosceles triangles: an apex $x$ and two points at the same distance from it. Each pair contributes as many as there are points on its bisector, so there are $N_1+2N_2$.
On the other hand, if $x$ sees $a_d$ points at distance $d$, it contributes $\sum_d\binom{a_d}2\ge\sum_d(2a_d-3)\ge2(n-1)-3D(x)$, because $\binom a2\ge2a-3$ for every integer $a$. Subtracting $N_0+N_1+N_2=\binom n2$ gives the inequality.
If there were fewer than $\lfloor n/2\rfloor$ distances, we would have $\sum D(x)\le n(n/2-1)$, and the lemma would give $\sum D(x)>n(n/2-1)$ when $N_2-N_0<\frac32n$. $\square$

In other words: $N_2-N_0$ is the number $T$ of isosceles triangles minus $\binom n2$, and Q1 holds if $T<\frac{n(n+2)}2$. The trivial count gives $T\le n(n-1)$, so it has to be brought down to half.

This is the classical count of isosceles triangles (that of Ágoston and Bhowmick), written so as to separate the two types of pairs. What happens on specific sets (`mirror()` in `scripts/verify_exchange.py`):

| Set | $n$ | distances / $n$ | $N_0$ | $N_2$ |
|---|---|---|---|---|
| Harborth | 8 | 0.50 | 0 | 28 |
| Xichuan (two 21-gons) | 42 | 0.69 | 273 | 420 |
| regular 21-gon | 21 | 0.48 | 0 | 0 |
| regular 21-gon and its centre | 22 | 0.50 | 21 | 210 |
| two concentric 13-gons | 26 | 0.73 | 169 | 156 |
| three concentric 9-gons, rotated | 27 | 1.44 | 243 | 0 |
| no three in line, 20×20 grid | 30 | 4.70 | 383 | 14 |
| no three in line, 10×10 grid, perturbed | 16 | 7.44 | 120 | 0 |

- **Spread points** (grids): there are almost no mirror pairs, and they have between 4 and 15 times more distances than needed. Lemma 3 settles them with a wide margin.
- **Few distances** (regular polygons and their aligned unions): there are as many mirror pairs as pairs with an empty bisector, or more. The equality cases are there, and it is the zone treated by [`RICH_CIRCLE_1082.md`](RICH_CIRCLE_1082.md) and [`SYMMETRY_THEOREM_1082.md`](SYMMETRY_THEOREM_1082.md).
- Lemma 3 is only a sufficient condition: the 21-gon with its centre has $N_2-N_0=189$ and satisfies Q1.

### 5.1 Heavily repeated bisectors are not the problem

> **Proposition 4.** There is a constant $C$ such that, in every counterexample with $n$ points and for every $t\ge1$, the pairs whose bisector is shared by at least $t$ pairs number at most $C\,n^{23/8}/t$.

*Proof.* By [`RICH_CIRCLE_1082.md`](RICH_CIRCLE_1082.md), in a counterexample no circle has $M=\frac52n^{7/8}$ points, and no line has more than 2. [Lund, Sheffer and de Zeeuw](https://arxiv.org/abs/1411.6868) (Theorem 2.1) then bound the ordered quadruples with a common bisector: $E=O(M^{2/5}n^{12/5+\varepsilon}+Mn^2)$. With $\varepsilon=\frac18$ this gives $E\le 4C\,n^{23/8}$. If $b(\ell)$ is the number of pairs with bisector $\ell$, then $E=4\sum b(\ell)^2\ge4t\sum_{b(\ell)\ge t}b(\ell)$. $\square$

With $t=Kn^{7/8}$ and $K$ large, those pairs are as small a fraction of $n^2$ as we like. A counterexample has $T\ge\frac{n(n+2)}2$, and therefore at least $\frac{n^2}4$ pairs whose bisector passes through points of $P$. **Almost all of them use bisectors that are not much repeated**, shared by $O(n^{7/8})$ pairs. The constant $C$ is not explicit, so this gives no threshold for $n$.

### 5.2 What is missing

> **Conjecture 5.** If $n\ge11$, no three points are collinear and no circle contains more than $\max(4,n/3)$ points, then $T<\frac{n(n+2)}2$.

With Lemma 3 and the rich circle theorem for $n/3$ points, the conjecture would give Q1 for **every $n\ge2\cdot10^6$**. It is not proved. For points on few circles, Q1 is proved by another route: [`RINGS_1082.md`](RINGS_1082.md), which also gives a weaker version of what is missing (its Conjecture 4).

We tested it with a local search (`rust/src/bin/mirror_pairs.rs`) over lattices and rings of polygons: 43 279 starts with $8\le n\le42$, split among four caps for the circles, and 45 275 more with $9\le n\le16$ and the cap $n/3$. Largest value found of $T-\frac{n(n+2)}2$:

| Points per circle, at most | $n=8$ | 9 | 10 | 11 | 12 | 14 | 16 | 20 | 24 | 30 | 36 | 42 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $\max(4,n/2)$ | 16 | 8 | 14 | 3 | 2 | 2 | 32 | 40 | 48 | 18 | −10 | 0 |
| $\max(4,n/3)$ | 16 | 8 | 3 | −3 | −4 | −4 | −23 | −60 | −112 | −169 | −239 | −345 |

- **For $n=8$, 9 and 10 it is false.** In Harborth's set all 28 pairs are mirror pairs, and 16 of its 20 axes carry a single pair. Those $n$ are already settled in the repository.
- **With $n/2$ instead of $n/3$ it is also false:** two concentric polygons with $n/2$ sides reach the limit, and Xichuan's set exceeds it ($N_2-N_0=147$, and the limit is $\frac32n=63$). The condition on the circles is necessary.
- With $n/3$ the margin grows with $n$: from $n=24$ on, the best sets found stay between 57 % and 78 % of the limit.
- A local search does not rule out better sets outside these families.

### 5.3 Spread points: layers of distances

A point at the centre of $P$ never sees the large distances, and one on the boundary does. So the distances seen by the two cannot all be the same.

> **Proposition 6.** Suppose that no three points are collinear. Split the $k$ distances into layers (intervals) $\ell$, and let $V_p(\ell)$ be the number of points whose distance to $p$ is in layer $\ell$. Then
> $$k\ \ge\ \frac{1}{3n(n-1)}\Big(\sum_\ell\sqrt{W_\ell}\Big)^2,\qquad W_\ell=\sum_{p\in P}V_p(\ell)^2 .$$

*Proof.* Let $a_p(d)$ be the number of points at distance $d$ from $p$. Each pair has at most 2 points of $P$ on its bisector, so $\sum_{p,d}\binom{a_p(d)}2\le n(n-1)$ and $\sum_{p,d}a_p(d)^2\le3n(n-1)$. If layer $\ell$ has $k_\ell$ distances, $\sum_{d\in\ell}a_p(d)^2\ge V_p(\ell)^2/k_\ell$. Adding up, $\sum_\ell W_\ell/k_\ell\le3n(n-1)$. By Cauchy–Schwarz, $(\sum\sqrt{W_\ell})^2\le\sum k_\ell\cdot\sum W_\ell/k_\ell\le 3n(n-1)\,k$. $\square$

With a single layer it is the classical bound $k\ge\frac{n-1}3$. With two layers, "farther than $r$" and "not farther", it gives
$$k\ \ge\ \frac{n-1}3\,(1+4\sigma^2),$$
where $\sigma^2$ is the variance, as $p$ varies, of the fraction of points that are farther than $r$ from $p$.

**How much is gained.** If the points are spread uniformly over a figure, the bound tends to $\beta n$ as $n$ grows. For the disc it is computed with an integral; the rest are simulations with 1500 points and 40 layers:

| Figure | disc | square | $1\times4$ rectangle | Gaussian bell | annulus, inner radius 0.7 | circle |
|---|---|---|---|---|---|---|
| $\beta$ | 0.388 | 0.39 | 0.41 | 0.42 | 0.36 | 0.333 |

The best general bound we know is $\tfrac4{11}(n-1)$ ([`WEIGHTED_1082.md`](WEIGHTED_1082.md)), so for well spread points this is an improvement. We have not checked whether it is published.

**How far it goes.** It does not reach $\frac n2$. For the disc, a linear program that also uses that the $a_p(d)$ are integers and that the two points lie on the bisector gives 0.39 (numerical), so that is the ceiling of using only these conditions. On a circle nothing is gained, because all the points see the same.

**Search.** `rust/src/bin/spread_sets.rs` looks for sets with no three collinear, spread over many circles, with as few distances as possible (6281 starts, $42\le n\le156$). The best values of $k/n$ in the range $40\le n<60$, where the search is most reliable:

| Points per circle, at most | $n/4$ | $n/6$ | $n/9$ | $n/14$ |
|---|---|---|---|---|
| $k/n$ | 1.33 | 1.90 | 2.42 | 4.09 |
| distances seen from a point, on average, over $n$ | 0.76 | 0.80 | 0.77 | 0.85 |

Larger $n$ give higher values, but there the search gets worse and it is not possible to know how much is due to that.

## 6. Checks

`python scripts/verify_exchange.py` (20 seconds, exact integers except where stated):

- the cell step on the 71 273 families of cells of seven small tables;
- Lemma 1 on 205 655 pairs of lattice points. In 10 509 of them the lemma forces order exchanges, and it holds there too;
- the inequality of Theorem 2 on 39 083 closed paths;
- Proposition 6 on 60 lattice sets with no three collinear, and the integral for the disc;
- Lemma 3 on the sets of the table in §5. The grids, with integers; the others, in floating point.

The last two counts depend on the speed of the machine, because the tests have a fixed time. Proposition 4 has no computer check: it is a short deduction from the cited theorem. It is not in Lean and nobody external has reviewed it.
