# Distances seen from a single point — Erdős #1082

Date: 2026-12-23. $P$ is a set of $n$ points in the plane with **no three collinear**, $k$ is its number of distinct distances, and $D(x)$ is the number of distinct distances from $x\in P$ to the other points.

Problem #1082 has a second, stronger question: must some point satisfy $D(x)\ge\lfloor n/2\rfloor$? The answer is known to be no. The counterexamples we found in the literature are single sets: 8 points that see 3 distances each (Harborth, published by [Erdős and Fishburn, 1997](https://doi.org/10.1016/S0012-365X(96)00145-8); [Fishburn, 2002](https://doi.org/10.1016/S0012-365X(01)00134-0) proves that it is the only set of 8 points with this property), and 42 points that see 20 each (Xichuan). See the [Formal Conjectures page](https://google-deepmind.github.io/formal-conjectures/doc/FormalConjectures/ErdosProblems/1082.html).

| Statement | Rigour |
|---|---|
| Theorem 1: counterexamples for infinitely many $n$ | Written proof. A separate AI agent checked it and found no error, only missing details, now added. No review by a person |
| Conjecture 2: the average of $D(x)$ is at least $\frac n2-1$ | True for $n\le8$, by a theorem of Erdős and Fishburn. Open for larger $n$. Supported by a computer search |
| Conjecture 4: the same, distance by distance from the largest one | Not proved. Supported by a computer search |
| Theorem 6: Q1 and Q2 for points in fields with a suitable 2-adic valuation | Written proof, extending Wu and Peng. Checked by a separate AI agent. No review by a person |

For $n=8$ the family of §1 is exactly Harborth's set: two concentric squares turned by $45°$, with ratio $2\cos15°$. **Prior credit:** as noted in the *Erdős Problem a Day* review [`m5n27b`](https://erdosproblemaday.com/submission/m5n27b) (2026-12-25), this family is preceded by Yifan Guo, Zenodo record [`24564247`](https://zenodo.org/records/24564247) (26 November 2026). The proof in §1 below is our independent write-up (checked numerically for $n = 8, 16, 32$ in that review).

## 1. Infinitely many counterexamples

> **Theorem 1.** For every $n=2^t\ge8$ there are $n$ points in the plane, no three collinear, with $D(x)=\frac n2-1$ for **every** point $x$.

**Construction.** Let $m=n/2=2^s$ with $s\ge2$, and let $b$ be an odd multiple of $\frac\pi m$ with $0<b<\frac\pi2$. Let
$$r=\cos b+\sqrt{1+\cos^2b},\qquad\text{so that}\qquad r-\frac1r=2\cos b.\tag{1}$$
$P$ consists of the regular $m$-gon of radius 1 with vertices at the even multiples of $\frac\pi m$, and the regular $m$-gon of radius $r$ with vertices at the odd multiples. For $n=8$ they are two squares, with $r=1.9318\ldots$

**Upper bound.** A vertex of the first polygon sees $\frac m2$ distances in its own polygon. One of them is $\sqrt2$, because $4\mid m$. The squares of the distances to the other polygon are $1+r^2-2r\cos\beta$ with $\beta$ an odd multiple of $\frac\pi m$, which gives $\frac m2$ values. By (1), $\beta=b$ gives $1+r^2-2r\cos b=2$. So one value is repeated and $D(x)\le m-1$.
For the second polygon, divide by $r$. This changes $r$ into $\frac1r$, and (1) becomes $\frac1r-r=2\cos(\pi-b)$, where $\pi-b$ is also an odd multiple of $\frac\pi m$. The argument is the same: it uses only (1) and that $b$ is an odd multiple of $\frac\pi m$, not $b<\frac\pi2$ or $r>1$. The same holds for the rest of the proof.

**Valuations.** Let $\zeta=e^{i\pi/m}$, of order $2^{s+1}$. Let $v$ be the 2-adic valuation, normalized so that $v(1-\zeta)=1$, with any extension to $\mathbb Q(\zeta,r)$ fixed. If $\omega$ has order $2^a$ with $a\ge1$, then $v(1-\omega)=2^{s+1-a}$. Since $1-\zeta^{2k}=-i\,\zeta^k\cdot2\sin\frac{k\pi}m$, they have the same valuation. As $2\cos\frac{k\pi}m=2\sin\frac{(k+m/2)\pi}m$ with $\frac m2$ even, the nonzero values satisfy:

- if $k$ is odd, $2\sin\frac{k\pi}m$ and $2\cos\frac{k\pi}m$ have valuation $2$;
- if $k$ is even, their valuations are powers of 2, and at least $4$.

Also, $r$ is a root of $X^2-2\cos b\,X-1$, so it is a unit and $v(r)=0$.

**No three collinear.** A line contains at most two vertices of each polygon. So three collinear points would be two vertices of one polygon and one of the other. Let $2v_0$ be the arc between the two vertices, and $u$ the angle between the third point and the direction of the midpoint of the arc. All are multiples of $\frac\pi m$. If the two vertices are at $i\frac\pi m$ and $j\frac\pi m$, the midpoint is at $\frac{i+j}2$ and $v_0$ is $\frac{i-j}2$, in units of $\frac\pi m$; these two numbers have the same parity for the first polygon and different parity for the second one. In both cases it follows that $u$ and $v_0$ have **different parity**. The three points are collinear exactly when
$$\cos v_0=r\cos u\quad\text{(first polygon)}\qquad\text{or}\qquad r\cos v_0=\cos u\quad\text{(second polygon)}.$$
If both cosines are 0, then $u$ and $v_0$ are both equal to $\frac m2$ modulo $m$, with the same parity, which is impossible. If exactly one is 0, the equality fails because $r\ne0$. If neither is 0, one of $2\cos u$, $2\cos v_0$ has valuation 2, the other one at least 4, and $v(r)=0$, so the equality is impossible.

**Exactly $m-1$.** Another repeated value would give $1+r^2-2r\cos\beta=2-2\cos\alpha$ with $\alpha$ an even multiple of $\frac\pi m$ and $\beta\ne\pm b$ odd. Using (1), this is $r\,(2\cos\beta-2\cos b)=2\cos\alpha$. The left side is not 0, and
$$2\cos\beta-2\cos b=-\Big(2\sin\tfrac{\beta+b}2\Big)\Big(2\sin\tfrac{\beta-b}2\Big),$$
where $\frac{\beta+b}2$ and $\frac{\beta-b}2$ are multiples of $\frac\pi m$ whose sum is $\beta$, which is odd. So one is odd and the other even, and the valuation of the product is $2+2^e$ with $e\ge2$. The right side has valuation $2^f$ with $f\ge2$. But $2+2^e=2(1+2^{e-1})$ is not a power of 2. The second polygon is the same case after dividing by $r$, with $\pi-b$ in place of $b$. $\square$

**Other values of $n$.** The upper bound only uses $4\mid m$, that is, $8\mid n$. With 60-digit arithmetic we checked every multiple of 8 up to $n=168$ and every $b$: there are no three collinear, and every point sees exactly $\frac n2-1$ distances, in all cases except $b=\frac\pi4$ with $n=24,72,120,168$. There $r=2\cos\frac\pi{12}$ and $r\cos\frac{5\pi}{12}=\cos\frac\pi3$, which gives three collinear points (and the points see $\frac n2-3$ distances). Those $n$ have other valid values of $b$. So every multiple of 8 up to 168 has an example. The search of §3 found others with $n=20$ and $n=42$.

## 2. How low can it go?

> **Conjecture 2.** If no three points of $P$ are collinear, $\displaystyle\sum_{x\in P}D(x)\ge n\Big(\frac n2-1\Big)$.

By Theorem 1 it would be best possible for infinitely many $n$. It is also almost the original problem:

> **Proposition 3.** Conjecture 2 implies $k\ge\lfloor n/2\rfloor$ for every odd $n$. For even $n$ it implies $k\ge\frac n2$, except if every point sees exactly the same $\frac n2-1$ distances.

*Proof.* $k\ge D(x)$ for every $x$, so $k\ge\frac n2-1$. If $n$ is odd, $k$ is an integer and $k\ge\frac{n-1}2$. If $n$ is even and $k=\frac n2-1$, then $D(x)\le k$ for all $x$ and the sum forces equality everywhere, so every point sees all the $k$ distances of $P$. $\square$

In the sets of Theorem 1 the points do not all see the same distances: the total is at most $\frac34n-2$, and only $\frac n2-1$ are seen from each point.

**Small $n$.** Erdős and Fishburn (Theorem 1 of the 1997 paper) find the minimum of $\sum D(x)$ over **all** sets of $n\le8$ points, with no condition on collinear points: $3,6,10,15,19,24$ for $n=3,\dots,8$. These are at least $n(\frac n2-1)$, so Conjecture 2 holds for $n\le8$. For $n=8$ there is equality, and by Fishburn (2002) only Harborth's set attains it.

**The hypothesis is needed.** Without it the inequality fails from $n=9$ on. Erdős and Fishburn give 9 points with $\sum D(x)=30<31.5$: the vertices of an equilateral triangle of circumradius 1, and of two triangles turned by $180°$ with circumradii $\sqrt3-1$ and $2-\sqrt3$. The points see $3$, $4$ and $3$ distances on the three triangles. Each axis of symmetry contains three of the points. Their sets with $10\le n\le13$ are pieces of the triangular lattice, also with three points on a line, and they are below $n(\frac n2-1)$ as well.

**What is known.** For points with **rational** coordinates, [Wu and Peng](https://hexagonmath.org/2612.00264v1) (December 2026, not reviewed) prove more than Conjecture 2: $\sum D(x)\ge\frac{n^2}2$. So Q1 and Q2 hold for rational coordinates. We read their proof and checked each step. After a similarity, the points split into two classes such that squared distances inside a class are even integers and between the classes odd ones. So every point sees disjoint sets of distances in the two classes, and an induction on $n$ follows. Their cases of equality have $n=2$, $4$ and $8$; the one with $n=8$ is not Harborth's set, which has $\sum D=24$.
By Theorem 1, $\frac{n^2}2$ is false for real coordinates, and Conjecture 2 asks what remains true there. In the sets of Theorem 1 each point has exactly one coincidence between the distances to its own polygon and to the other one, and that is exactly the difference $n$ from $\frac{n^2}2$. A possible route, which we have not tried: their induction, with two classes that share few distances. It also follows that no set of Theorem 1 is similar to one with rational coordinates.
As Wu and Peng quote him, Fishburn conjectured $\sum D(x)\ge\binom n2$ for convex polygons. Conjecture 2 is the analogue for no three collinear, with $\frac n2$ less, which Theorem 1 forces.
Without restrictions on the coordinates, some point has $D(x)>(\frac13+\eta)n$ for a constant $\eta>0$ that is not explicit ([Lean proof](lean/README.md)). The weighted count of [`WEIGHTED_1082.md`](WEIGHTED_1082.md) uses that all the points share the same $k$ distances. Without that, in our numerical tests it does not reach $0.335\,n$ in all cases, so it is of little use here.

**A simpler statement that is false.** It is tempting to bound the number of isosceles triangles by $\frac{n^2}2+Cn$, which would give $k\ge\frac n2-C'$. A regular polygon with its centre has almost $n^2$ of them.

### 2.1 Beyond rational coordinates

The proof of Wu and Peng uses rational coordinates in one step only: the split into two classes. That step works in many other fields. Identify the plane with $\mathbb C$.

> **Theorem 6.** Let $L\subset\mathbb C$ be a field with $\bar L=L$, and let $v$ be a valuation of $L$ with $v(\bar z)=v(z)$ and residue field $\mathbb F_2$. If $P\subset L$ has $n\ge2$ points and no three collinear, then $\sum_{x\in P}D(x)\ge\frac{n^2}2$. In particular some point sees at least $\frac n2$ distances, and $P$ satisfies Q1 and Q2.

> **Lemma 7.** If $P\subset L$ and $|P|\ge2$, then $P=A\cup B$ with $A,B$ nonempty and such that, from every point of $P$, no distance to a point of $A$ equals a distance to a point of $B$.

*Proof.* Let $k$ be the smallest value of $v(z-w)$ for $z\ne w$ in $P$, attained at $z_1,w_1$, and let $t=z_1-w_1$. Fix $z_0\in P$. For $z\in P$ the number $(z-z_0)/t$ has valuation at least 0, so it has a residue in $\mathbb F_2$: residue 0 puts $z$ in $A$, residue 1 in $B$. Then $z,w$ are in the same part exactly when $v(z-w)>k$, and otherwise $v(z-w)=k$. Since $|z-w|^2=(z-w)\overline{(z-w)}$ and $v(\bar u)=v(u)$, its valuation is $2v(z-w)$: more than $2k$ inside a part and exactly $2k$ between parts. So the squared distances inside a part and between parts are different. $z_1$ and $w_1$ are in different parts. $\square$

*Proof of Theorem 6.* It is the proof of Theorem 1 of Wu and Peng, with Lemma 7 in place of their Lemma 2. Apart from that lemma it uses only that no three points are collinear, and it applies the induction to one of the parts, which again lies in $L$. $\square$

**Examples.**
- $L=\mathbb Q(i)$: the theorem of Wu and Peng.
- $L=\mathbb Q(\sqrt{-d})$ with $d$ squarefree and $d\equiv1,2\pmod4$: points $(x,y\sqrt d)$ with $x,y$ rational. There is one prime above 2, of residue field $\mathbb F_2$.
- $L=\mathbb Q(\zeta_{2^s})$: the prime $(1-\zeta_{2^s})$. This includes the vertices of the regular $2^s$-gon, which give equality, so the classification of equality of Wu and Peng (only $n=2,4,8$) is particular to rational coordinates.
- $L=K(i)$ for any real field $K$ that embeds as a field into the 2-adic numbers $\mathbb Q_2$, for example $\mathbb Q(\sqrt{17})$ or $\mathbb Q(\sqrt[3]3)$: compose the 2-adic valuation with the embedding $L\to\mathbb Q_2(i)$ that sends $i$ to $i$. Complex conjugation then corresponds to the automorphism of $\mathbb Q_2(i)$ over $\mathbb Q_2$. For number fields the exact condition is a prime of $L$ above 2 with residue field $\mathbb F_2$ that conjugation fixes.
- It does not apply to $\mathbb Q(\sqrt{-3})$, where 2 is inert and the residue field is $\mathbb F_4$, and the bound is false there: an equilateral triangle has $\sum D=3<4.5$. Nor to $\mathbb Q(\sqrt{-7})$, where 2 splits and conjugation swaps the two primes; whether the bound holds there is open.
- For the sets of Theorem 1, $\sum D=\frac{n^2}2-n$. So no subfield of $\mathbb C$ that contains them has such a valuation. For $n=8$ this can be seen directly: the points generate $\mathbb Q(\zeta_{12})$, where the only prime above 2 has residue field $\mathbb F_4$.

`scripts/lattice_sum.py` runs an exact search (integer arithmetic in $\mathbb Z[\sqrt D]$) over five lattices, about a minute each. In $\mathbb Z[i]$, $\mathbb Z[\sqrt{-2}]$ and $\mathbb Z[\zeta_8]$ it finds no set below $\frac{n^2}2$ (it reaches 0 for $n=4$ and, in $\mathbb Z[i]$, for $n=8$). In the Eisenstein lattice it finds them at once, as it should. In $\mathbb Z[\frac{1+\sqrt{-7}}2]$, where the theorem does not apply, it found none.

A separate AI agent checked the proof of Wu and Peng and this generalization step by step and found no error. It is a short step from their paper: their Remark 5 already explains the role of the prime 2. What it adds is the wider class of fields and the equality cases of the regular $2^s$-gons. We have not seen it written down.

## 3. The search

`rust/src/bin/pinned_sum.rs` is a local search over lattices and rings of polygons, including rings with the coincidences of §1. It looks for a positive value of $n(n-2)-2\sum D(x)$, which would refute Conjecture 2.

| Search | Starts | Result |
|---|---|---|
| $6\le n\le48$, seed 1 | 165 714 | no positive value; 0 for $n=8,16,20,24,32,40,42$ |
| $6\le n\le20$, seed 7 | 227 768 | no positive value; 0 for $n=8,16,20$ |

For all the other $n\le24$ the best value found is at most $-5$. For $n\ge43$ the search gets clearly worse and says little.

A local search does not rule out better sets outside these families.

## 4. Distance by distance

For each distance $d$ let $e_d$ be the number of pairs of $P$ at distance $d$, and $v_d$ the number of points of $P$ that have another one at distance $d$. Then $\sum_de_d=\binom n2$ and $\sum_dv_d=\sum_xD(x)$, so Conjecture 2 is equivalent to
$$\sum_d(e_d-v_d)\ \le\ \frac n2.$$
In the graph of the pairs at distance $d$, $e_d-v_d$ is the number of independent cycles minus the number of components.

> **Conjecture 4.** If no three points are collinear, then $\displaystyle\sum_{d\ge t}(e_d-v_d)\le\frac n2$ for every $t$.

- For the largest distance, a theorem of Hopf and Pannwitz gives more: $e_d\le v_d$.
- With $t$ equal to the smallest distance it is Conjecture 2.
- Since $v_d\le n$, it would imply that the $j$ largest distances appear at most $jn+\frac n2$ times. This is the question of [`NEIGHBOURS_1082.md`](NEIGHBOURS_1082.md) §3, except for the term $\frac n2$.
- The advantage over Conjecture 2 is that one could try induction on the distances, starting with the largest one.
- We have not tested the version that starts with the smallest distance.

`rust/src/bin/partial_sums.rs` looks for counterexamples: 324 033 starts with $6\le n\le48$, most of them with $n\le30$. None appeared. The value $\frac n2$ is reached for $n=8,10,14,16,22,26$. For the sets of §1 with $n\le120$ the largest partial sum is exactly $\frac n2$.

**A warning.** For two concentric regular polygons these conjectures limit how many coincidences there can be between distances. That is an arithmetic property of roots of unity. So a purely geometric argument is unlikely to give the exact constant, and a weaker form, with $Cn$ or $o(n^2)$ in place of $\frac n2$, may be a better goal.

## 5. Checks

`python scripts/verify_single_point.py` checks the sets of §1 up to $n=168$, the valuations used in the proof, the 9-point set of Erdős and Fishburn, and Conjecture 4 on those sets up to $n=120$ (this last part in floating point).
