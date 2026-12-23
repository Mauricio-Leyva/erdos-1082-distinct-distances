# Distances seen from a single point — Erdős #1082

Date: 2026-12-23. $P$ is a set of $n$ points in the plane with **no three collinear**, $k$ is its number of distinct distances, and $D(x)$ is the number of distinct distances from $x\in P$ to the other points.

Problem #1082 has a second, stronger question: must some point satisfy $D(x)\ge\lfloor n/2\rfloor$? The answer is known to be no. The counterexamples we found in the literature are single sets: 8 points that see 3 distances each (Harborth, in a paper of Erdős and Fishburn), and 42 points that see 20 each (Xichuan). See the [Formal Conjectures page](https://google-deepmind.github.io/formal-conjectures/doc/FormalConjectures/ErdosProblems/1082.html).

| Statement | Rigour |
|---|---|
| Theorem 1: counterexamples for infinitely many $n$ | Written proof. A separate AI agent checked it and found no error, only missing details, now added. No review by a person |
| Conjecture 2: the average of $D(x)$ is at least $\frac n2-1$ | Not proved. Supported by a computer search |

We did not find the infinite family published, but we have not been able to read the paper of Erdős and Fishburn.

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

**What is known.** Some point has $D(x)>(\frac13+\eta)n$ for a constant $\eta>0$ that is not explicit ([Lean proof](lean/README.md)). The weighted count of [`WEIGHTED_1082.md`](WEIGHTED_1082.md) uses that all the points share the same $k$ distances. Without that, in our numerical tests it does not reach $0.335\,n$ in all cases, so it is of little use here.

**A simpler statement that is false.** It is tempting to bound the number of isosceles triangles by $\frac{n^2}2+Cn$, which would give $k\ge\frac n2-C'$. A regular polygon with its centre has almost $n^2$ of them.

## 3. The search

`rust/src/bin/pinned_sum.rs` is a local search over lattices and rings of polygons, including rings with the coincidences of §1. It looks for a positive value of $n(n-2)-2\sum D(x)$, which would refute Conjecture 2.

| Search | Starts | Result |
|---|---|---|
| $6\le n\le48$, seed 1 | 165 714 | no positive value; 0 for $n=8,16,20,24,32,40,42$ |
| $6\le n\le20$, seed 7 | 227 768 | no positive value; 0 for $n=8,16,20$ |

For all the other $n\le24$ the best value found is at most $-5$. For $n\ge43$ the search gets clearly worse and says little.

A local search does not rule out better sets outside these families.

## 4. Checks

`python scripts/verify_single_point.py` checks the sets of §1 up to $n=168$ and the valuations used in the proof.
