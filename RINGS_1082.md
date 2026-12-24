# Points on few circles — Erdős #1082

Date: 2026-12-22. $P$ is a set of $n$ points in the plane. Three collinear points are allowed here.

> **Theorem 1.** If $P$, possibly after removing one point $O$, lies on at most $\frac18n^{1/4}$ circles centred at $O$, then $P$ determines at least $\lfloor n/2\rfloor$ distances. This holds for every $n$. For $n\ge10^9$, $\frac14n^{1/4}$ circles are enough.

> **Theorem 2.** In a counterexample to Q1, for **every** point $O$ of the plane, the circles centred at $O$ with at least $8n^{3/4}$ points contain fewer than $3n^{15/16}$ points in total. (This says something from $n=3^{16}\approx4.3\cdot10^7$ on.)

> **Theorem 3.** In a counterexample to Q1, any two circles with at least $4n^{3/4}$ points each are **concentric**. (This says something from $n\approx4\cdot10^3$ on.)

> **Theorem 4** (§8, added 2026-12-24)**.** Let $P$ be a set of $n$ points on two concentric circles, with angle sets $A$ (inner circle) and $B$ (outer circle). If the difference set $A-B$ is not invariant under any nontrivial rotation, then $P$ determines at least $\lfloor n/2\rfloor$ distances, for **every** $n$ and even with collinear points. The same holds with the centre added, if $n$ is odd.

> **Corollary.** In a counterexample to Q1:
> 1. all circles with at least $8n^{3/4}$ points have the same centre, and removing fewer than $3n^{15/16}$ points leaves none of them;
> 2. if $n\ge3\cdot10^{12}$, more than $\frac1{16}n^{1/4}$ circles, with any centres, are needed to cover the points.

**The general conjecture remains open.** A counterexample need not lie on few circles. Theorem 1 says something only from $n=65\,536$ on, which is when $\frac18n^{1/4}$ reaches 2. For more rings than that, this method says nothing.

**What it adds.** [`RICH_CIRCLE_1082.md`](RICH_CIRCLE_1082.md) already settled up to about $\frac25n^{1/8}$ rings, because then one of them has $\frac52n^{7/8}$ points. Here the exponent goes from $1/8$ to $1/4$. And after removing fewer than $3n^{15/16}$ points, the circles allowed drop from $n^{7/8}$ to $n^{3/4}$ points. A single circle with $n^{0.8}$ points is still not excluded.

**What is new and what is not.** The method is known: count pairs of equal segments and bound them with incidences between points and curves. Theorem 3, with an uncomputed constant in place of 4, is an immediate consequence of [Pach and de Zeeuw](https://arxiv.org/abs/1308.0177), who bound the distances between two curves; here only the constant is computed. They exclude concentric circles, and that is the case of Theorems 1 and 2.
[Sheffer, Zahl and de Zeeuw](https://arxiv.org/abs/1308.5620) have a similar result, that no circle has $\Omega(n^{5/6})$ points, but for sets with $o(n)$ distances, not with $n/2$. We have not found Theorems 1 and 2 published, and we have only made a brief search.

| Part | Rigour |
|---|---|
| Theorems 1 and 2 | Written proof. They use Theorems 1 and 2 of `RICH_CIRCLE_1082.md`, which depend in part on a computer, and Ackerman's crossing lemma |
| Theorem 3 | Written proof. It uses only the crossing lemma on the torus, proved in `RICH_CIRCLE_1082.md` §3 from Ackerman's |
| Review | A second AI agent redid all the proofs step by step and found no serious errors; its corrections are included. No external person has reviewed the note, and it is not in Lean |

---

## 1. Counting equal segments

Let $k$ be the number of distances and suppose $k<\lfloor n/2\rfloor$, that is, $k\le\frac{n-2}2$. Let $S\subset P$ have $N$ points, distributed on circles $C_1,\dots,C_c$ centred at $O$, with $O\notin S$. Let $S_i=S\cap C_i$, $r_i$ the radius of $C_i$, $t_i=|S_i|$ and $t=\max t_i$.

Let $Q$ be the number of quadruples $(a,b,a',b')\in S^4$ with $a\ne b$, $a'\neq b'$ and $|ab|=|a'b'|$. There are $N(N-1)$ ordered pairs and $k$ distances, so
$$Q\ \ge\ \frac{N^2(N-1)^2}{k}\ \ge\ \frac{2N^2(N-1)^2}{n-2}.\tag{1}$$

We bound $Q$ from above according to the circles $(C_i,C_j,C_{i'},C_{j'})$ of $a,b,a',b'$. The quadruple of circles is **degenerate** if $\{r_i,r_j\}=\{r_{i'},r_{j'}\}$.

**The degenerate ones** are $(i,j,i,j)$ and $(i,j,j,i)$. Once three of the four points are fixed, the fourth has at most 2 positions, because its distance to a point other than $O$ is fixed. They add up to at most $4\sum_{i,j}t_it_j\min(t_i,t_j)-2\sum t_i^3$. With $F(u)=\sum_{t_i>u}t_i\le N$ we have $\sum_{i,j}t_it_j\min(t_i,t_j)=\int F^2\le N\int F=N\sum t_i^2$. Hence
$$Q_{\deg}\ \le\ 4N\sum t_i^2-2\sum t_i^3\ \le\ 4tN^2.\tag{2}$$

## 2. Concentric rings: the non-degenerate ones

With $\{r_i,r_j\}\ne\{r_{i'},r_{j'}\}$ and angles $\alpha,\beta,\alpha',\beta'$, the condition $|ab|=|a'b'|$ says that $(\alpha-\beta,\alpha'-\beta')$ lies on a curve $\Gamma:\cos y=A+B\cos x$ with $B>0$ and $(A,B)\ne(0,1)$. These are the curves of `RICH_CIRCLE_1082.md` §2.
In other words, the point $(\beta,\beta')$ lies on the translate $\Gamma+(\alpha,\alpha')$. There are $W=t_jt_{j'}$ points and $L=t_it_{i'}$ translates on the torus. We repeat the drawing of Lemma 2 of that note, with these points in place of the grid. Each curve loses at most 8 incidences when passing to edges ($8L$ in total). We keep the alternative $27.8\,W$ of the crossing lemma, so its condition $L\ge9.7q$ is not needed. If $A=0$ the two graphs are taken separately, because the translation $(\pi,\pi)$ swaps them, and if moreover $B>1$ the axes are swapped. The result is:

- if $A\ne0$, the incidences $I$ satisfy $(I-8L)^3\le232\,(WL)^2$ or $I-8L\le27.8\,W$;
- if $A=0$, each of the two graphs satisfies $(I_0-L)^3\le58\,(WL)^2$ or $I_0-L\le13.9\,W$.

Since $2\cdot58^{1/3}<7.75$, in both cases $I\le7.75\,(WL)^{2/3}+27.8\,W+8\,L$. Adding over the $c^4$ quadruples, and with $\sum t_i^{2/3}\le c^{1/3}N^{2/3}$ (Hölder),
$$Q-Q_{\deg}\ \le\ 7.75\,c^{4/3}N^{8/3}+35.8\,c^2N^2.\tag{3}$$

## 3. Theorem 1

Let $S=P\setminus\{O\}$, so $N\in\{n-1,n\}$, and let $c\le\frac18n^{1/4}$. If $c=1$, Q1 holds by `RICH_CIRCLE_1082.md` §1. If $c\ge2$, then $n\ge65\,536$. If some ring has at least $n/2$ points, Theorem 2 of that note applies ($n\ge4\cdot10^4$).

The case $t<n/2$ remains. The function $4x^2-2x^3$ is convex on $[0,\frac12]$ and equals $\frac34$ at $\frac12$, so there $4x^2-2x^3\le\frac32x$. With $x=t_i/n$, (2) gives $Q_{\deg}\le\frac32n^2N$. Dividing (1) and (3) by $Nn^2$,
$$\frac{2(n-1)(n-2)}{n^2}\ \le\ \frac32+\frac{7.75}{16}+\frac{35.8}{64\sqrt n}.$$
For $n=65\,536$ the left-hand side exceeds the right-hand side by $0.013$, and the difference grows with $n$. Contradiction.

For $n\ge10^9$ and $c\le\frac14n^{1/4}$: by Theorem 1 of that note, $t<\frac52n^{7/8}$, and $Q_{\deg}\le4tN^2$. This leaves $\frac{2(n-1)(n-2)}{n^2}\le10n^{-1/8}+\frac{7.75}{4^{4/3}}+\frac{35.8}{16\sqrt n}$, which also fails. $\square$

## 4. Theorem 2

Let $S$ be the set of points on the circles centred at $O$ with at least $8n^{3/4}$ points. If there is any, then $n\ge4096$ and $N\ge8n^{3/4}$. Moreover $c\le N/(8n^{3/4})$ and $t<\frac52n^{7/8}$. Dividing by $N^2$,
$$\frac{2(N-1)^2}{n}\ <\ 10\,n^{7/8}+\frac{7.75}{16}\cdot\frac{N^2}{n}+\frac{35.8}{64}\cdot\frac{N^2}{n^{3/2}}.$$
With those sizes this gives $1.4\,N^2<10\,n^{15/8}$, and therefore $N<3n^{15/16}$. $\square$

## 5. Theorem 3

Let $C_1,C_2$ be two non-concentric circles with at least $4n^{3/4}$ points of $P$ each. Then $n\ge256$. Let $m=\lceil4n^{3/4}\rceil$, and let $S_1\subset P\cap C_1$ and $S_2\subset P\cap C_2$ have $m$ points each (they may share up to 2). Let $Q$ be the number of $(a,b,a',b')$ with $a,a'\in S_1$, $b,b'\in S_2$ and $|ab|=|a'b'|$. Counting the distance $0$ there are at most $k+1\le\frac n2$ values, so
$$Q\ \ge\ 2m^4/n.\tag{4}$$

Let $o,\rho$ be the centre and the radius of $C_2$. For $a,a'\in S_1$ let $\gamma_{a,a'}=\{(b,b')\in C_2\times C_2:|ab|=|a'b'|\}$. With $b=o+\rho u$, $b'=o+\rho u'$, $p=a-o$ and $p'=a'-o$, it is
$$p\cdot u-p'\cdot u'=\tfrac1{2\rho}\big(|p|^2-|p'|^2\big).\tag{5}$$
The curve is **good** if $p,p'\ne0$ and $|p|\ne|p'|$. Measuring the angles $x$ of $u$ and $y$ of $u'$ from $p$ and $p'$, it is $\cos y=A+B\cos x$ with $B>0$.

> **Lemma 3.** Two different good curves ($(a_1,a_1')\ne(a_2,a_2')$) meet in at most 4 points.

*Proof.*
- *$p_1,p_2$ independent, and $p_1',p_2'$ too.* The two equations give $u=Mu'+v$ with $M$ invertible, and $v\ne0$ because the constant terms of (5) are not zero. As $u'$ runs over the unit circle, $u$ runs over an ellipse with centre $v\neq0$, which is not the unit circle and meets it in at most 4 points.
- *$p_2=\lambda p_1$ and $p_2'=\lambda p_1'$ with the same $\lambda$.* Subtracting gives $\lambda^2(|p_1|^2-|p_1'|^2)=\lambda(|p_1|^2-|p_1'|^2)$ if there is any common point. Since $\lambda\ne0$, $\lambda=1$ and the curves are the same.
- *Remaining cases.* One of the variables is eliminated and a non-trivial linear equation in the other remains: at most 2 values. Each leaves at most 2 for the first one. $\square$

**Bad incidences.** Since $C_1$ is not centred at $o$, for a given $a$ there are at most 2 points $a'$ with $|p'|=|p|$. So there are at most $2m$ bad curves with $|p|=|p'|\ne0$, at most $2m$ with exactly one of $p,p'$ equal to zero, and perhaps the curve $a=a'=o$. All of those curves except the last ($4m$ at most) have at most $2m$ points each, because once $b$ (or $b'$) is fixed 2 positions remain for the other. The last one has at most $m^2$. In total there are at most $9m^2$ incidences.
The relation $|ab|=|a'b'|$ does not change when $C_1$ and $C_2$ swap roles. Therefore the bad points $(b,b')$ (defined in the same way, with the centre of $C_1$) contribute at most another $9m^2$, and at most 4 curves pass through two different good points.

**Good incidences.** There are at most $L=m^2$ curves and $W=m^2$ points on the torus. Each curve is $\cos y=A+B\cos x$ with $A\ne0$ in its coordinates, so it has at most 4 special points and 4 arcs, as in Lemma 2 of `RICH_CIRCLE_1082.md`. With multiplicity 4 and at most $2L^2$ crossings, there are at most $6.15\,(WL)^{2/3}+27.8\,W+8L$.

Adding everything, $Q\le6.15\,m^{8/3}+53.8\,m^2$. With (4) and $m\ge4n^{3/4}$,
$$12.6\ <\ 2\cdot4^{4/3}\ \le\ \frac{2m^{4/3}}n\ \le\ 6.15+\frac{53.8}{m^{2/3}}\ <\ 7.5,$$
because $m\ge256$. Contradiction. $\square$

**Corollary.** Part 1 combines Theorems 2 and 3. For part 2, suppose that $c\le\frac1{16}n^{1/4}$ circles cover $P$. Those with at least $8n^{3/4}$ points cover fewer than $3n^{15/16}$, which is at most $\frac n2$ if $n\ge6^{16}$ ($\approx2.8\cdot10^{12}$). The others cover fewer than $8cn^{3/4}\le\frac n2$. Together they do not cover the $n$ points. $\square$

## 6. What remains for Q1

The points removed by the Corollary are a negligible fraction of $n$. So, to prove Q1 for large $n$, the following conjecture is **enough**. (Puniru announces Q1 for large $n$ by another route, unreviewed and without a useful threshold.)

> **Conjecture 4.** There is $\delta>0$ such that, if $n$ is large, no three points are collinear and no circle has $9n^{3/4}$ points, then there are at least $(\frac12+\delta)n$ distances.

We put 9 instead of 8 because, after removing points, the set that remains is slightly smaller than $n$.

Compared with Conjecture 5 of [`NEIGHBOURS_1082.md`](NEIGHBOURS_1082.md), here more is assumed about the circles ($9n^{3/4}$ points instead of $n/3$) and in exchange a margin $\delta$ is asked for. That margin does appear in the searches of that note. It is not proved.

The best bound we know for sets with no three collinear is $\tfrac4{11}(n-1)$ ([`WEIGHTED_1082.md`](WEIGHTED_1082.md)), and about $0.39n$ if the points are spread uniformly over a disc or a square ([`NEIGHBOURS_1082.md`](NEIGHBOURS_1082.md) §5.3), so what is missing is still a lot.

## 7. Checks

`python scripts/verify_rings.py` (about 5 seconds):

- the numerical inequalities of §3, §4 and §5;
- the bound (2), and the one of §2 for each quadruple of rings, on 60 sets in floating point. Bound (2) is almost exact (regular polygons reach 99 %). For the other one the test is weak: it never exceeds 16 % of the bound;
- Lemma 3 and the count of bad incidences on pairs of non-concentric circles of $\mathbb Z^2$, with integers. It only sees the intersections that fall on lattice points, not all those of the curves.

The reviewer also counted the intersections on the whole torus for 144 682 pairs of good curves of §5, with small integer vectors $p,p'$, and there were never more than 4. They were counted by sign changes, so tangencies are not seen.

---

## 8. Two concentric circles, for every $n$ (Theorem 4)

Let the circles have radii $r<R$ and centre $0$, let $A,B\subset\mathbb T=\mathbb R/2\pi\mathbb Z$ be the angles of the points on them, $a=|A|$, $b=|B|$, $a,b\ge1$ (with one circle the bound is classical: from one point, each distance occurs at most twice), and $G=A-B$.

**Cross distances depend only on the angle.** For $x=re^{i\theta}$ and $y=Re^{i\varphi}$,
$$|x-y|^2=r^2+R^2-2rR\cos(\theta-\varphi).$$
So the distances between the two circles are the values of $\cos$ on $G$, and $\cos\gamma=\cos\gamma'$ only if $\gamma'=\pm\gamma$. Their number is
$$X=\tfrac12\bigl(|G|+|G\cap\{0,\pi\}|\bigr)\ \ge\ \tfrac12|G|.$$

**Kneser's theorem** (for finite subsets of any abelian group): if $H$ is the stabilizer of $G$, the group of rotations $h$ with $G+h=G$, then $|A-B|\ge|A+H|+|B+H|-|H|$. In $\mathbb T$, $H$ is the group $\mu_k$ of rotations by multiples of $2\pi/k$.

**Proof of Theorem 4.** If $H$ is trivial, $|G|\ge a+b-1$. Without the centre, $n=a+b$ and $X\ge\frac{n-1}2$, so $X\ge\lceil\frac{n-1}2\rceil=\lfloor n/2\rfloor$. With the centre, $n=a+b+1$ and $X\ge\frac{n-2}2$, which is $\lfloor n/2\rfloor$ after rounding up when $n$ is odd. $\square$

Only the distances between the two circles were used. Nothing about collinearity or the ratio $R/r$ was used.

**Lean.** `lean/chains/TwoRings.lean` proves, with the standard axioms only, that the points determine at least $|A-B|/2$ distances and hence at least $\lfloor n/2\rfloor$ whenever $|A-B|\ge a+b-1$ (case without the centre). Kneser's theorem, which gives that inequality for aperiodic $A-B$, is not in Mathlib: there it is a hypothesis.

**The periodic case.** Suppose $H=\mu_k$ with $k\ge2$, there is no centre, and $d(P)<\lfloor n/2\rfloor$. Let $E$ be the number of distances of $P$ that are not cross distances, and $\delta=(|A+H|-a)+(|B+H|-b)$, the number of points missing to make $P$ invariant under $\mu_k$. Then
$$|A+H|+|B+H|-k\ \le\ |G|\ \le\ 2X\ \le\ 2\bigl(\lfloor n/2\rfloor-1-E\bigr)\ \le\ n-2-2E,$$
so $\delta\le k-2-2E$. In words, $P$ is obtained from a set with rotational symmetry of order $k$ (and the same cross distances) by removing at most $k-2$ points, and at most $\frac{k-2}2$ of its distances are not cross distances. Moreover $3\le k\le n-2$:
- $k=2$ would give $\delta=E=0$, so $B$ would contain two opposite points, and their distance $2R$ is larger than every cross distance ($\le R+r$) and every chord of the inner circle ($\le2r$): then $E\ge1$, a contradiction;
- $k\le|G|\le n-2$ because $G$ is a union of cosets of $\mu_k$.

Two more facts. First, write $\alpha=|A+H|/k$ and $\beta=|B+H|/k$ for the numbers of cosets of $\mu_k$ met by $A$ and $B$, and $G_1$ for the image of $G$ under $\theta\mapsto k\theta$, so that $|G|=k|G_1|$. Kneser's theorem in the quotient gives $|G_1|\ge\alpha+\beta-1$, and the chain above gives $k|G_1|\le k(\alpha+\beta)-2$, so $|G_1|=\alpha+\beta-1$ **exactly**: the images of $A$ and $B$ form a critical pair with trivial stabilizer. Second, for sets with no three collinear points Q1 is known for $n\le25$, so for them only $n\ge26$ matters.

**Lemma (large ratio).** If $R>3r$, every set on the two circles, periodic or not, determines at least $\lfloor n/2\rfloor$ distances. *Proof.* The chords of the inner circle are at most $2r<R-r$, and every cross distance is at least $R-r$. The $a$ points of the inner circle determine at least $\lceil\frac{a-1}2\rceil$ chords (from one of them, each length occurs at most twice). One inner point sees the $b$ outer points at $b$ angles, so with at least $\lceil b/2\rceil$ cross distances. In total $d\ge\frac{a-1}2+\frac b2=\frac{n-1}2$. $\square$ (Checked on 20 000 random sets by `scripts/two_rings_ratio.py`.)

So a counterexample on two circles must be **almost symmetric**, with $R\le3r$, and with $n\ge26$ if no three of its points are collinear. This is the case where the known extremal sets live: Harborth's 8 points (two squares, $k=4$) and the sets of `SINGLE_POINT_1082.md` that refute Q2. Closing it would need the cyclotomic arguments of `SYMMETRY_THEOREM_1082.md`, adapted to sets with a few points missing. **It is not done.** The structure of critical pairs (Kemperman's theorem) splits it further: one of the rings meets a single coset ($\alpha=1$ or $\beta=1$); or the images of $A$ and $B$ are arithmetic progressions with a common difference, so that $P$ is, up to missing points, a stack of regular $k$-gons turned by equal steps; or the sum set is a finite subgroup minus one element. The first subcase is now closed:

> **Proposition 5.** Let $A$ be a set of vertices of a regular $k$-gon of radius $r$ and $B$ a set of vertices of a regular $k$-gon of radius $R\ne r$ with the same centre, $k\ge3$, such that $A-B$ is a whole coset of $\mu_k$. Then $A\cup B$ determines at least $\lfloor n/2\rfloor$ distances. (No hypothesis on collinearity.)

*Proof.* We may take $r=1$, $R=\rho\in(1,3]$ (Lemma above), and the outer polygon turned by $c$. The cross distances are the $X\ge\lceil k/2\rceil$ values of $1+\rho^2-2\rho\cos(c+2\pi m/k)$. Let $J_A$, $J_B$ be the sets of gaps $j\in\{1,\dots,\lfloor k/2\rfloor\}$ present in $A$ and in $B$; $|J_A|\ge\lceil\frac{a-1}2\rceil$ and $|J_B|\ge\lceil\frac{b-1}2\rceil$. Let $T(c,\rho)$ be the number of coincidences: gaps whose inner chord $4\sin^2(\pi j/k)$ is a cross distance, gaps whose outer chord $4\rho^2\sin^2(\pi j/k)$ is a cross distance, and pairs $(i,j)$ with $\sin^2(\pi i/k)=\rho^2\sin^2(\pi j/k)$. Then
$$d\ \ge\ X+|J_A|+|J_B|-T\ \ge\ \lceil k/2\rceil+\lfloor n/2\rfloor-1-T,$$
so $T\le\lceil k/2\rceil-1$ is enough.
- **$k\ge117$.** The three families of values are the sets $E(1,1;1)$, $E(\rho,\rho;1)$ and $E(1,\rho;e^{-ic})$ of Lemma 1 of `SYMMETRY_THEOREM_1082.md`, with three different pairs of radii, so $T\le22+22+14=58\le\lceil k/2\rceil-1$. This uses Beukers–Smyth, with the caveat of that note (the statement was taken from the abstract).
- **$3\le k\le116$.** `rust/src/bin/two_gons.rs` finds every point $(c,\rho)$ where two of the curves $\{T\text{ has a coincidence}\}$ meet (scanning $\rho$ on a grid and bisecting), adds the lines $\rho=\sin(\pi i/k)/\sin(\pi j/k)$, the lines $c=0$, $c=\pi$ and a point on every curve, and evaluates $T$ there; between these points $T$ is smaller. For 108 values of $k$ the maximum of $T$ is at most $\lceil k/2\rceil-1$. For $k=4,5,6,8,10,12$ it is not, and at every point where it is too large the program tries every pair of gap sets (with the largest sets having them): $d\ge\lfloor n/2\rfloor$ always, with equality for $k=4,6,12$ (for $k=4$ these include Harborth's set). The largest $T$ found is 17 ($k=60$, $c=0$, $\rho$ the golden ratio). Runs with grids of 4000 and 16 000 steps give the same maxima (`results/two_gons_log.txt`). Double precision, tolerance $10^{-9}$; a tangency of two curves between grid points could be missed, which is why two grids are used. $\square$

> **Proposition 6.** Let $A$ and $B$ meet $\alpha$ and $\beta$ cosets of $\mu_k$, let $M=\alpha+\beta$, and suppose that $A-B$ is invariant under $\mu_k$. If $k\ge110M+46$, then $A\cup B$ determines at least $\lfloor n/2\rfloor$ distances.

*Proof.* Take the largest group $\mu_{k'}\supseteq\mu_k$ that leaves $A-B$ invariant; it is enough to prove the claim for it, since $k'\ge k$ and the numbers of cosets can only drop, so we may assume that $\mu_k$ is the whole stabilizer. Then $A-B$ is a union of $L\ge M-1$ cosets (Kneser), so $X\ge kL/2$, and the cross distances lie in $L$ sets $E(1,\rho;\omega)$ of Lemma 1 of `SYMMETRY_THEOREM_1082.md`. Fix $x\in A$ and $y\in B$. The distances from $x$ to the rest of $A$ are at least $\lceil\frac{a-1}2\rceil$ and lie in $\alpha$ sets $E(1,1;\omega)$, one per coset; those from $y$ to the rest of $B$ are at least $\lceil\frac{b-1}2\rceil$ and lie in $\beta$ sets $E(\rho,\rho;\omega)$. The three kinds have different pairs of radii, so by Lemma 1 any two of these sets share at most 44 values. Hence
$$d\ \ge\ \frac{kL}2+\Bigl\lfloor\frac n2\Bigr\rfloor-1-44\,(\alpha L+\beta L+\alpha\beta),$$
and $L\bigl(\frac k2-44M\bigr)\ge44\alpha\beta+1$ follows from $L\ge M-1$, $\alpha\beta\le M^2/4$ and $k\ge110M+46$. $\square$

In a counterexample, $n\ge k(M-1)+2$ (at most $k-2$ points are missing), so $M\le\frac{n-2}k+1$, and Proposition 6 applies as soon as $k\ge78+\sqrt{6084+110n}$, that is, $k$ of order at least $10.5\sqrt n$. Like Theorem 1 of `SYMMETRY_THEOREM_1082.md`, it uses Beukers–Smyth, but it does not need the set to be symmetric: a few points may be missing. It says something only for large $n$ (from about $n=300$, when that bound falls below $n-2$).

> **Proposition 7** (rational angles)**.** If the points of each circle are vertices of a regular $N$-gon centred at $0$ (the same $N$ for both circles, the two polygons turned by any angle), and one circle carries at least 117 points, then $d\ge\lfloor n/2\rfloor$. (No hypothesis on collinearity; $N$ is arbitrary.)

*Proof.* Now the inner chords, the outer chords and the cross distances lie in one set each, $E(1,1;1)$, $E(\rho,\rho;1)$ and $E(1,\rho;\omega)$, with $\xi\in\mu_N$. By Lemma 1 of `SYMMETRY_THEOREM_1082.md` they share at most $14+22+22=58$ values. From one inner point and one outer point there are at least $\lceil\frac{a-1}2\rceil$ and $\lceil\frac{b-1}2\rceil$ chords, and one point of the smaller circle sees the larger one at $\lceil\max(a,b)/2\rceil\ge59$ cross distances. So $d\ge\lfloor n/2\rfloor-1+59-58$. $\square$

**Exhaustive search with rational angles.** `rust/src/bin/two_rings_zn.rs` takes every pair $A,B\subseteq\mathbb Z_N$ for $N\le14$ (with $0\in A$). When $X<\lfloor n/2\rfloor$ it tries every radius ratio at which some chord equals a cross distance or an inner chord equals an outer one (with the angles fixed, every ratio with a coincidence is a root of one of these equations), and one ratio without coincidences. Collinear points are allowed. **No set has fewer than $\lfloor n/2\rfloor$ distances.** Among the sets with $X<\lfloor n/2\rfloor$, the only extremal ones with $n\ge10$ are two regular pentagons with $R/r=\varphi^2$ and two regular hexagons with $R/r=\sqrt3$ (a piece of the triangular lattice). `results/two_rings_zn_log.txt`; $N=15$ did not finish in 50 minutes.

**Summary for two circles.** A counterexample on two concentric circles (without the centre) must have all of the following: $A-B$ invariant under $\mu_k$ with $3\le k<78+\sqrt{6084+110n}$; all but at most $k-2$ points of a set with that rotational symmetry; at most $\frac{k-2}2$ distances that are not cross distances; $R\le3r$; at least one ring meeting two or more cosets of $\mu_k$. By Theorem 1, two circles are already settled for $n\ge65\,536$, so the open part is **finite in $n$**: $26\le n<65\,536$ for sets with no three collinear points. What is left is **low symmetry**: $k$ small compared with $\sqrt n$, where the constants of the overlap lemma are too large for this counting. That needs a different idea. One candidate: in the main case of Kemperman's theorem the angles form a two-dimensional progression $\{(i\theta+2\pi m)/k\}$, and each coincidence is a solution of a four-term equation in the multiplicative group generated by $e^{i\theta/k}$ and the roots of unity. If $\theta$ is a rational multiple of $\pi$, Proposition 7 applies. Otherwise the theorem of Evertse, Schlickewei and Schmidt bounds the number of non-degenerate solutions by an absolute constant, but that constant is astronomically large, far above 65 536. Neither is the case with the centre and $n$ even, where the bound above is one short; closing that one would use the structure of the pairs with $|A-B|=|A|+|B|-1$ (Kemperman).

**Checks.**
- `scripts/two_rings_random.py` tests 113 069 two-ring sets with angles in $\mathbb Z_N$, $N\le30$, and radius ratios chosen to create coincidences. None with a trivial stabilizer has fewer than $\lfloor n/2\rfloor$ distances, and Kneser's inequality holds in all of them.
- `scripts/two_rings_search.py 8` tries **all** two-ring sets with angles in $\mathbb Z_N$ for $N\le8$ and $n\ge6$, with every radius ratio that makes a cross distance equal to a chord, or two chords equal. Collinear points are allowed. None has fewer than $\lfloor n/2\rfloor$ distances. The only ones with exactly $\lfloor n/2\rfloor$ are periodic (for example two equilateral triangles with $R/r=1+\sqrt3$).

**What is new.** We have not found Theorem 4 in the literature, but the argument is elementary, so it may well be known. Unlike Theorem 1, it needs no lower bound on $n$.

---

## 9. More than two circles

Let the points lie on $m\ge2$ circles centred at $0$, with radii $r_1<\dots<r_m$, angle sets $A_i$ and $a_i=|A_i|$. The distances between circles $i$ and $j$ are the values of $F_{ij}(\gamma)=r_i^2+r_j^2-2r_ir_j\cos\gamma$ on $A_i-A_j$.

> **Proposition 8** (rational angles)**.** Suppose each $A_i$ is contained in a turned copy $\omega_i\mu_N$ of the $N$-th roots of unity (the same $N$ for all circles, any $N$). If $\frac{m-1}{2m}\,n\ \ge\ \frac m2+14\binom m2+22\,m\binom m2+44\binom{\binom m2}2$, then $d\ge\lfloor n/2\rfloor$. This holds for $n\ge236$ when $m=2$, $n\ge1121$ when $m=3$, $n\ge3398$ when $m=4$, and in general for $n$ of order $11m^4$, against $4096\,m^4$ for Theorem 1. Collinear points are allowed.

*Proof.* The chords of circle $i$ lie in $E(r_i,r_i;1)$ and the distances between circles $i$ and $j$ in $E(r_i,r_j;\omega_i\bar\omega_j)$, with $\xi\in\mu_N$. These $m+\binom m2$ sets have pairwise different pairs of radii, so by Lemma 1 of `SYMMETRY_THEOREM_1082.md` two chord sets share at most 14 values, a chord set and a cross set at most 22, and two cross sets at most 44. From one point of each circle there are at least $\lceil\frac{a_i-1}2\rceil$ chords, $\frac{n-m}2$ in total, and if circle $L$ is the largest, one point of each other circle sees it at at least $a_L/2\ge\frac n{2m}$ distances. So $d\ge\frac{n-m}2+\frac{(m-1)n}{2m}-(\text{overlaps})$. $\square$

**Arbitrary angles: the obstacle.** For two circles, Theorem 4 used only the cross distances. For three circles, Kneser's theorem gives $|F_{ij}(A_i-A_j)|\ge\frac{a_i+a_j-1}2$ for every pair whose difference set is aperiodic, so the three cross sets add up to at least $n-\frac32$. Fewer than $\lfloor n/2\rfloor$ distances would need about $n/2$ coincidences between cross sets of *different* pairs. A coincidence between pairs $(1,2)$ and $(1,3)$ is a solution of
$$\cos\gamma'=\lambda\cos\gamma+\mu,\qquad \gamma\in A_1-A_2,\ \gamma'\in A_1-A_3,\qquad \lambda=\frac{r_2}{r_3},\ \mu=\frac{r_3^2-r_2^2}{2r_1r_3}.$$
When the angles are rational, Beukers–Smyth bounds the solutions by a constant (that is Proposition 8). For arbitrary angles this is a sum–product question: an affine image of the cosines of one difference set meeting the cosines of another. Expansion theorems of Elekes–Rónyai type bound such coincidences by $o(n)$, but only for large $n$ and without useful constants. We have not proved anything here.

> **Conjecture (three circles).** If the difference sets of all three pairs are aperiodic, the cross distances alone number at least $\lfloor n/2\rfloor$.

`scripts/three_rings_random.py` tests 15 240 sets with angles in $\mathbb Z_N$, $N\le16$, and radii chosen so that a cross distance of one pair equals one of another pair. In every set with three aperiodic pairs the cross distances number at least $\lfloor n/2\rfloor$, with equality only for $n=4$. This is weak evidence: random sets have few coincidences.
