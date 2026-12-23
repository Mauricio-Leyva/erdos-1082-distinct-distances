# Points on few circles — Erdős #1082

Date: 2026-12-22. $P$ is a set of $n$ points in the plane. Three collinear points are allowed here.

> **Theorem 1.** If $P$, possibly after removing one point $O$, lies on at most $\frac18n^{1/4}$ circles centred at $O$, then $P$ determines at least $\lfloor n/2\rfloor$ distances. This holds for every $n$. For $n\ge10^9$, $\frac14n^{1/4}$ circles are enough.

> **Theorem 2.** In a counterexample to Q1, for **every** point $O$ of the plane, the circles centred at $O$ with at least $8n^{3/4}$ points contain fewer than $3n^{15/16}$ points in total. (This says something from $n=3^{16}\approx4.3\cdot10^7$ on.)

> **Theorem 3.** In a counterexample to Q1, any two circles with at least $4n^{3/4}$ points each are **concentric**. (This says something from $n\approx4\cdot10^3$ on.)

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

The best bound we know for sets with no three collinear is of the order of $0.35n$ ([Puniru](https://github.com/Puniru01/erdos-1082-note), unreviewed), and about $0.39n$ if the points are spread uniformly over a disc or a square ([`NEIGHBOURS_1082.md`](NEIGHBOURS_1082.md) §5.3), so what is missing is still a lot.

## 7. Checks

`python scripts/verify_rings.py` (about 5 seconds):

- the numerical inequalities of §3, §4 and §5;
- the bound (2), and the one of §2 for each quadruple of rings, on 60 sets in floating point. Bound (2) is almost exact (regular polygons reach 99 %). For the other one the test is weak: it never exceeds 16 % of the bound;
- Lemma 3 and the count of bad incidences on pairs of non-concentric circles of $\mathbb Z^2$, with integers. It only sees the intersections that fall on lattice points, not all those of the curves.

The reviewer also counted the intersections on the whole torus for 144 682 pairs of good curves of §5, with small integer vectors $p,p'$, and there were never more than 4. They were counted by sign changes, so tangencies are not seen.
