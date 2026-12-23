# Sets with many points on a circle — Erdős #1082

Date: 2026-12-22.

> **Theorem 1.** Let $P$ be a set of $n$ points in the plane. If some circle contains at least $\tfrac52\,n^{7/8}$ points of $P$, then $P$ determines at least $\lfloor n/2\rfloor$ distances. This holds for every $n$, and three collinear points are allowed.

> **Theorem 2.** The same holds if some circle contains at least $cn$ points and $n\ge n_0(c)$:
>
> | $c$ | $1/2$ | $2/5$ | $1/3$ | $1/4$ | $1/5$ | $1/10$ |
> |---|---|---|---|---|---|---|
> | $n_0(c)$ | $4\cdot10^4$ | $5\cdot10^5$ | $2\cdot10^6$ | $3\cdot10^7$ | $2\cdot10^8$ | $5\cdot10^{10}$ |

Put the other way round: in a counterexample to Q1, **every** circle has fewer than $\tfrac52n^{7/8}$ points.

**The general conjecture remains open.** A counterexample need not have many points on a circle. Moreover, Theorem 1 says nothing for $n<(5/2)^8\approx1526$, where $\tfrac52n^{7/8}>n$. In particular it does not help with $n=26$.

**What is new and what is not.** The method and the exponent $7/8$ are **not** ours. They are due to Puniru ([`orbitcircle.tex`](https://github.com/Puniru01/erdos-1082-note/blob/main/papers/05_orbits/orbitcircle.tex), 2026, unreviewed), who follows [Yu](https://zenodo.org/records/24730456). Puniru's theorem with $k\le(1-c)n$ asks for $7c^{-3/8}n^{7/8}$ points, that is, about $9.08\,n^{7/8}$ when $k<n/2$.
Here only the constants improve:

| | Puniru | Here |
|---|---|---|
| Points needed | $9.08\,n^{7/8}$ | $2.5\,n^{7/8}$ |
| First $n$ for which it says something | $\approx4.6\cdot10^7$ | $\approx1.5\cdot10^3$ |
| Circle with half of the points | $n\gtrsim1.2\cdot10^{10}$ | $n\ge4\cdot10^4$ |

The improvement comes from using Ackerman's constant in the crossing lemma, carried over to the torus with coverings (§3), and from taking into account the actual size of the circles (§4).
Puniru also has, for every $n$, the case of a circle with more points than distances. It is not used here.

| Part | Rigour |
|---|---|
| §1–§3 and the rest of §5 | Written proof. It uses the crossing lemma of [Ackerman](https://arxiv.org/abs/1509.01932) (published) |
| §4, the part $x\ge1/10$ of §5 and the constants $2.53$ and $0.86$ | Computer: inequalities in one variable, by boxes, in floating point with relative margin $10^{-6}$ |
| Review | A second AI agent redid it step by step and found no serious errors; its corrections are included. No external person has reviewed it, and it is not in Lean |

---

## 1. Preparation

Let $k$ be the number of distances and suppose $k<\lfloor n/2\rfloor$, that is, $2k+2\le n$. Put $q=n-1$, so $2k+1\le q$. Let $O$ be the centre of the rich circle.
The points of $P\setminus\{O\}$ are distributed on $R$ circles centred at $O$, with $t_1\ge t_2\ge\dots\ge t_R$ points and radii $r_i$, and $\sum t_i\ge q$. We write $x_i=t_i/q$, so that $\sum x_i\ge1$.

**$R\ge2$.** If $R=1$, let $U$ be the set of the $N\ge n-1$ angles. Each distance gives at most two differences $\pm\delta\ne0$, so $N\le|U-U|\le2k+1\le n-1$. Then equality holds throughout: $N=n-1$ is odd, $O\in P$ and $U$ is a regular polygon with $N$ sides.
The radius is also a distance, and it has to be one of the chords because the $k=(N-1)/2$ chords are already all the distances. That requires $6\mid N$, a contradiction.

**Tables.** A *table* $j\to i$ is obtained by choosing a point of circle $j$ and writing down its distances to the points of circle $i$ (without counting the distance $0$ if $i=j$). It has $t_i$ entries, or $t_i-1$ if $i=j$, and each distance appears at most twice.
We will use tables with different pairs of radii $\{r_i,r_j\}$. For two tables, a *mark* is a pair formed by one entry of each with the same distance.

**Lemma 1** (Puniru). If the tables have $S$ entries in total and there are $M$ marks, adding over all pairs of tables, then $2k\ge S-M/2$.

*Proof.* For a fixed distance, let $h_\rho\le2$ be its number of appearances in each table, $h=\sum h_\rho$ and $p=\sum_{\rho<\sigma}h_\rho h_\sigma$. It is enough to see that $h-2\le p/2$. For $h\le2$ it is clear and for $h=3$ we have $p\ge2$. For $h\ge4$, $p=\frac12(h^2-\sum h_\rho^2)\ge\frac12h(h-2)\ge2(h-2)$. $\square$

## 2. The curves

Take two tables whose target circles have sizes $u,v$ and angles $U,V$. A mark is a point $(x,y)$, where $x,y$ are the relative angles of the two target points. It lies on the curve of the torus
$$\Gamma:\ \cos y=A+B\cos x,\qquad B>0,\ (A,B)\ne(0,1).$$
We have $A=0$ exactly when the two sums of squares of radii coincide. Different marks are different points.

**Two translates of $\Gamma$ meet at most 4 times**, except if $A=0$ and the translation is $(\pi,\pi)$, which gives the same curve (Puniru). With the shifts placed at $\pm(\alpha,\beta)$, adding and subtracting the equations gives
$$(\cos\beta\cos y,\ \sin\beta\sin y)=(A+B\cos\alpha\cos x,\ B\sin\alpha\sin x).$$
These are two different ellipses, which meet in at most 4 points. If one of them degenerates into a segment there are also at most 4:

- if $\sin\beta=0$, then $\sin\alpha\ne0$ and $\sin x=0$: 2 values of $x$, and at most 2 of $y$ for each. If $\sin\alpha=0$ it is the same, with $x,y$ swapped;
- if $\cos\beta=0$ and $\cos\alpha\ne0$, then $\cos x$ is fixed, and each $x$ fixes $\sin y$: at most $2\cdot2$. If $\cos\alpha=0$ and $\cos\beta\ne0$ it is the same;
- if $\cos\alpha=\cos\beta=0$, there are no solutions unless $A=0$, which is the exception in the statement.

## 3. Number of marks

**Crossing lemma on the torus.** A multigraph without loops drawn on the torus, with $W$ vertices, $E$ edges, multiplicity $\le\mu$ and $E\ge6.95\,\mu W$, has at least $E^3/(29\mu W^2)$ crossings.

*Proof.* In the plane and for simple graphs it is Theorem 6 of Ackerman. The proof there gives $\mathrm{cr}\ge5m/p^2-\frac{139}6w/p^3$ for every $0<p\le1$, which is linear in $m$. For multiplicity $\mu$, from each bundle of $j$ parallel edges one is chosen with probability $j/\mu$ and expectations are taken: the edges are divided by $\mu$ and the crossings by $\mu^2$.
For the torus, take its covering with $T\times T$ sheets and cut along two generic lines. This leaves a plane drawing with $T^2W$ vertices, $T^2E-O(T)$ edges and at most $T^2X$ crossings. Divide by $T^2$ and let $T\to\infty$. $\square$

**Lemma 2.** Let $L=uv\ge9.7\,q$. The number of marks between the two tables is at most
$$(232\,q^4/L)^{1/3}+8\quad(A\ne0),\qquad 2\,(58\,q^4/L)^{1/3}+2\quad(A=0).$$

*Proof.* We translate $\Gamma$ by $(-u',-v')$ for each $u'\in U$, $v'\in V$. These are $L$ curves, and all the translated marks fall on one and the same grid, a translate of $(U-U)\times(V-V)$, with $W\le(2k+1)^2\le q^2$ points.

*Case $A\ne0$.* At most 4 marks have an angle $0$ or $\pi$: the allowed interval of $\cos x$ has two endpoints, and each gives at most two. Without those points, $\Gamma$ consists of at most 4 simple open arcs. On each translated arc we join the consecutive points of the grid. If there are $s$ marks, $E\ge(s-8)L$.
At most 4 translates pass through two different points (again by §2), so $\mu=4$. There are at most $4\binom L2\le2L^2$ crossings. The crossing lemma gives $(s-8)^3\le29\cdot4\cdot2\,W^2/L$, or else $s-8\le27.8\,W/L$. The latter is smaller than the bound in the statement when $L\ge9.7q$.

*Case $A=0$.* Swapping the axes, $0<B<1$. $\Gamma$ consists of two disjoint graphs that are swapped by the translation by $(\pi,\pi)$. By that symmetry, each one meets its translates at most 2 times. For a single graph with $s_0$ marks: $E\ge(s_0-1)L$, $\mu=2$ and at most $L^2$ crossings, so $(s_0-1)^3\le58\,W^2/L$. Add the two. $\square$

## 4. Theorem 2

We take $m_1\le R$ tables $j\to1$ and $m_2\le R-1$ tables $j\to2$ with $j\ge2$. All the pairs of radii are different and at most 2 entries are lost. Since $2k\le q-1$, Lemmas 1 and 2 give
$$q\,(m_1x_1+m_2x_2-1)\ \le\ 1+\sum_{\text{pairs}}\Big(4+\tfrac12\,(232)^{1/3}\kappa\,q^{2/3}(x_ax_b)^{-1/3}\Big),\tag{1}$$
where $x_a,x_b$ are the sizes of the target circles. We have $\kappa=1$, except for the pairs with equal sums of squares, where $\kappa=2\,(58/232)^{1/3}=2^{1/3}$. Those pairs have different targets, and there are at most $\min(m_1,m_2)$ of them. To use Lemma 2 we also need $x_ax_b\,q\ge9.7$ for all the pairs; the program checks this too.

If (1) fails for some $(m_1,m_2)$, there is no counterexample. The failure of (1), and the condition $x_ax_b\,q\ge9.7$, are preserved when $q$, $x_1$ or $x_2$ grows. Moreover $x_2\ge(1-x_1)/(R-1)$ and $R\ge1/x_1$. So it is enough to check $q=n_0-1$ with $x_1$ in boxes of width $10^{-3}$ and $R$ between $\lceil1/x_1\rceil$ and 15 more. For larger $R$ only tables to circle 1 are used.
This is done by `thresholds()` in [`scripts/verify_rich_circle.py`](scripts/verify_rich_circle.py). $\square$

## 5. Theorem 1

Now $x=x_1\ge\frac52n^{7/8}/(n-1)\ge\frac52q^{-1/8}$.

**$x\ge1/10$.** Repeat §4 on each box $[x,y]$ with $q=(5/(2y))^8$, which is the smallest possible value (`uniform()`).

**$x<1/10$.** Let $X=1/x>10$. We have $X\le\frac25q^{1/8}$ and $q>25^8$. We give weight $1$ to each table to circle 1, and $y_2^{-1/3}$ to each table to circle 2, with $y_2=t_2/t_1$. There are tables with at least $(2-x)q$ target points and total weight $w\le2.53X$:

- If $R\ge2X$, take $\lceil2X\rceil\le2.1X$ tables to circle 1.
- If $R<2X$, take the $R$ tables to circle 1 and $\min(R-1,\lceil(2X-R)/y_2\rceil)$ to circle 2. If all of them are used, the targets add up to at least $R+(X-1)\ge2X-1$ in units of $t_1$. Since $1/y_2\le(R-1)/(X-1)$, with $\rho=R/X\in[1,2]$ and $\rho'=\rho+(\rho-1)/9$ the weight satisfies
$$w/X\le\rho+\big((2-\rho)\rho'+\tfrac1{10}\big)\rho'^{1/3}<2.53 .$$

The sum of $\kappa w_aw_b$ over the pairs is at most $w^2/2$. Indeed, each table is in at most one pair with $\kappa\ne1$, and the excess $0.26\,w_aw_b$ fits in the squares $\frac12\sum w_a^2$ that are left over. The condition $L\ge9.7q$ holds because $y_2\ge9/19$. Then the right-hand side of (1) is at most
$$1+2w^2+\tfrac14(232)^{1/3}w^2X^{2/3}q^{2/3}\ \le\ 1+2.1\,q^{1/4}+0.86\,q\ <\ 0.9\,q ,$$
and the left-hand side is at least $(1-x)q>0.9q$. Contradiction. $\square$

## 6. Checks

`python scripts/verify_rich_circle.py` takes a few seconds. Besides the computations of §4 and §5 it tests:

- Lemma 1 and the bound of Lemma 2 on 400 sets on circles of $\mathbb Z^2$, with integers. For Lemma 2 it is a weak test: the marks never exceed 1 % of the bound;
- the "at most 4" statements of §2 and §3 on 1500 random curves;
- (1) with random circle sizes, without using the boxes.

## 7. Limit of the method

The exponent $7/8$ comes from the bound of Lemma 2, and improving constants does not change it. With these same tables the coefficient could drop from $2.5$ to a little over $2$, and $n_0(1/2)$ to about $3.3\cdot10^4$.
To lower the exponent, a better bound on the marks would be needed. If the angles are those of a regular polygon it is already known: there are at most 44 marks per pair, and $8.3\sqrt n$ points are enough (Puniru, with Beukers–Smyth).
