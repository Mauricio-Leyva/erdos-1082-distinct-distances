# A weighted count of isosceles triangles — Erdős #1082

Date: 2026-12-23. $P$ is a set of $n$ points in the plane with **no three collinear**, and $k$ is its number of distinct distances.

> **Theorem 1 (computer-assisted).** For every $n\ge2$, $k>\frac4{11}(n-1)$.

> **Corollary.** $k\ge0.35\,n$ for every $n\ge4$, and $k\ge0.36\,n$ for every $n\ge65$.

There is no minimum number of points, and no earlier result on small sets is used, except for $n=6$ and $n=9$ in the corollary.

**The conjecture ($k\ge\lfloor n/2\rfloor$) remains open.** The best general bounds we knew were $0.345\,n$ for $n\ge4$ and $0.35\,n$ for $n\ge510\,000$ ([Puniru](https://github.com/Puniru01/erdos-1082-note), 2026, unreviewed). For all sufficiently large $n$ there is an unreviewed claim of the full conjecture without a threshold (see the README). The method of this note cannot reach $n/2$: Proposition 3 cannot give more than $0.384\,n$ (§6).

| Part | Rigour |
|---|---|
| §1–§4 | Written proof |
| §5 | Computer: 36 certificates, checked over the whole domain with interval arithmetic in Rust. It assumes that `sin`, `cos`, `tan` and `atan` of the standard library are accurate to the margins written in the code |
| Review | One adversarial check by a separate AI agent. It found no error in §1–§4 and two defects in `verify` (a rounding margin that was too small, and no check for incomplete files). Both were fixed. The certificates for $\frac4{11}$ were found after that check (it saw an earlier version, with $0.361$ and $n\ge642$); the proof and the method of verification are the same. No review by a person |

**The idea.** The classical bound $n/3$ counts isosceles triangles: each pair $\{y,z\}$ is the base of at most two, because its bisector contains at most two points of $P$. For $k$ to be near $n/3$, almost every pair must be used twice.
Here each triangle is counted with a weight $K(y,z)\ge0$ that is larger when $y$ and $z$ are close to each other on the sphere of §1. The upper bound still holds pair by pair, so if almost every pair is used twice, the pairs at the same distance from a point must be as far apart, on average, as all the pairs. But two points at the same distance from $x$ tend to be on the same side of the set, for instance when that distance is small. This contradiction is what improves the constant.
Weights in a count of this kind are a standard device, and Puniru's proof also uses quadratic averages of the positions. What we have not seen elsewhere is the normalization on the sphere (§1), which makes the weight bounded and treats all scales at once, and the certificates of §4.

---

## 1. Balancing the set on a sphere

For $u\in\mathbb R^2$ let $\sigma(u)=\frac1{1+|u|^2}\,(2u,\ |u|^2-1)$ be the inverse stereographic projection onto the unit sphere $S^2$.

> **Lemma 1.** If $n\ge3$, there are $a\in\mathbb R^2$ and $t>0$ such that the points $X=\sigma((x-a)/t)$, $x\in P$, satisfy $\sum_{x\in P}X=0$.

*Proof.* Let $\Phi(a,t)=\sum_{x\in P}\log\frac{|x-a|^2+t^2}t$ for $t>0$. With $u=(x-a)/t$, its derivatives are
$$\partial_a\Phi=-\frac1t\sum\frac{2u}{1+|u|^2},\qquad \partial_t\Phi=-\frac1t\sum\frac{|u|^2-1}{1+|u|^2},$$
so at a critical point $\sum X=0$. It is enough to see that $\Phi$ has a minimum, that is, $\Phi\to\infty$ when $(a,t)$ leaves every compact set of $\mathbb R^2\times(0,\infty)$. Every term is at least $\log t$, which settles $t\to\infty$. If $t$ is bounded and $|a|\to\infty$, every term tends to $\infty$. If $a$ is bounded and $t\to0$, at most one point $x$ is within half the minimum distance of $a$. Its term is at least $\log t$, and each of the other $n-1\ge2$ terms is at least $\log(c/t)$ with $c>0$ fixed. The sum is at least $(n-2)\log(1/t)-O(1)$. $\square$

Similarities do not change $k$, so we assume $a=0$, $t=1$. We write $X$ for the image of $x$, $z_x=X_3\in[-1,1)$ for its height, $s_x=\sqrt{1-z_x^2}$, and $\theta_x$ for its longitude. In the plane, $|x|=\rho_x=\tan(\varphi_x/2)$ with $z_x=-\cos\varphi_x$, $\varphi_x\in[0,\pi)$. The balance condition gives
$$\sum_x z_x=0,\qquad \sum_x s_x\cos(\theta_x-\beta)=0\ \text{ for every }\beta.\tag{1}$$
Let $\tau=\frac1n\sum_x z_x^2\in[0,1]$.

## 2. The weighted count

For $x\in P$ and a distance $d$, let $T=T(x,d)$ be the set of points of $P$ at distance $d$ from $x$. Consider
$$\Sigma=\sum_{x\in P}\sum_d\sum_{y,z\in T(x,d)}(1+Y\cdot Z)=\sum_{x,d}\Big(|T|^2+\Big|\sum_{y\in T}Y\Big|^2\Big).$$

> **Lemma 2.** $\Sigma\le4n^2-6n$.

*Proof.* The weight $1+Y\cdot Z$ is never negative. The pairs with $y=z$ have weight 2, and each $y$ is counted once for each $x\ne y$: they give $2n(n-1)$. If $y\ne z$, the pair is counted once for each $x\in P$ on the bisector of $yz$, at most twice. So these pairs give at most
$$2\sum_{y\ne z}(1+Y\cdot Z)=2\Big(n^2+\Big|\sum Y\Big|^2-2n\Big)=2n^2-4n.\qquad\square$$

## 3. Lower bound for each circle

For real $A$ let $q_0(A)=\max_{j\in\mathbb Z_{\ge0}}(2Aj-j^2)\ge0$. Since $|T|$ is an integer, $|T|^2\ge2A|T|-q_0(A)$ for every $A$.
Let $h(x,y)=s_y\cos(\theta_x-\theta_y)$, the component of $Y$ in the horizontal direction of $X$ (any fixed direction if $x=0$). For real $B$, $C$,
$$\Big|\sum_{y\in T}Y\Big|^2\ge\Big(\sum_{y\in T}z_y\Big)^2+\Big(\sum_{y\in T}h(x,y)\Big)^2\ge2B\sum z_y-B^2+2C\sum h(x,y)-C^2 .$$

We choose $A$, $B$, $C$ as functions of the distance $d$ and of the height of $x$. Writing $q_d(z)=q_0(A_d(z))+B_d(z)^2+C_d(z)^2\ge0$,
$$\Sigma\ \ge\ \sum_{x\ne y}2\big(A_d(z_x)+B_d(z_x)z_y+C_d(z_x)h(x,y)\big)-\sum_d\sum_xq_d(z_x),\qquad d=|x-y|.\tag{2}$$

## 4. Certificates

A **certificate** for $\kappa>0$ and an interval $J\subset[0,1]$ consists of functions $A_d,B_d,C_d,\lambda_1,\lambda_2,\lambda_3,\nu$ of the height, numbers $e_d,e'_d$ for each $d>0$, and symmetric positive semidefinite kernels $\Lambda_0,\dots,\Lambda_7$ in two heights. For two points at distance $d$, with heights $z,z'$ and difference of longitudes $\theta$, let
$$\begin{aligned}W_\tau=\ &A_d(z)+A_d(z')+B_d(z)z'+B_d(z')z+\big(C_d(z)s'+C_d(z')s\big)\cos\theta\\&-\tfrac12\big[\lambda_1(z')z+\lambda_1(z)z'+\lambda_2(z')(z^2-\tau)+\lambda_2(z)(z'^2-\tau)+(\lambda_3(z')s+\lambda_3(z)s')\cos\theta\big]\\&-\tfrac\kappa2\big(\nu(z)+\nu(z')\big)-\sum_{q=0}^7\Lambda_q(z,z')\cos q\theta,\end{aligned}$$
$$O_\tau(d,z)=-q_d(z)+e_dz+e'_d(z^2-\tau)+\nu(z),\qquad R_\tau(z)=\lambda_1(z)z+\lambda_2(z)(z^2-\tau)+\lambda_3(z)s+\sum_q\Lambda_q(z,z).$$

> **Proposition 3.** Suppose that for every $\tau\in J$ we have $W_\tau\ge w_0$ for every pair of points of the plane, $O_\tau\ge o_0$ for all $d$ and $z$, and $R_\tau\le R$, with $\gamma=w_0+\kappa o_0-4>0$. If $P$ has $\tau\in J$, $n\ge3$ and $(n-1)\gamma>R-2$, then $k>\kappa(n-1)$. In particular, if $R\le2$ this holds for every $n\ge3$.

*Proof.* Suppose $k\le\kappa(n-1)$. Add over all ordered pairs $x\neq y$. By (1) and the definition of $\tau$, the square bracket adds up to 0 over all ordered pairs including $x=y$. The kernels satisfy $\sum_{x,y}\Lambda_q(z_x,z_y)\cos q(\theta_x-\theta_y)\ge0$, also including $x=y$. So the first sum of (2) is at least
$$n(n-1)w_0+\kappa(n-1)\sum_x\nu(z_x)-nR .$$
Adding the bound for $O_\tau$ over $x$ gives, for each $d$, $-\sum_xq_d(z_x)\ge n\,o_0-\sum_x\nu(z_x)$. Since $q_d\ge0$, the term $-\sum_d\sum_xq_d(z_x)$ of (2) does not increase if some distance that does not occur is added with a weight, until the total weight is exactly $\kappa(n-1)$. So that term is at least $\kappa(n-1)\big(n\,o_0-\sum_x\nu(z_x)\big)$. The sums of $\nu$ cancel, and with Lemma 2
$$4n^2-6n\ \ge\ \Sigma\ \ge\ n(n-1)(w_0+\kappa o_0)-nR=n(n-1)(4+\gamma)-nR .$$
Hence $(n-1)\gamma\le R-2$. $\square$

## 5. The computation

`rust/weighted/` contains two programs. `optimize` looks for certificates numerically and is not part of the proof. `verify` checks them.
All the functions are piecewise linear: in $\varphi$ on 24 equal intervals of $[0,\pi]$, and in $\frac2\pi\arctan(d/1.3)$ on 60 equal intervals of $[0,1]$. Each kernel is $\sum_{i,j}N_i(\varphi)N_j(\varphi')G_{ij}$, where $N_i$ are the hat functions and $G=FF^{\mathsf T}$, so it is positive semidefinite by construction.

- **$W_\tau\ge w_0$** is checked for all $(\varphi,\varphi',\theta)\in[0,\pi]^2\times[0,\pi]$ by splitting into boxes. In each box, $W$ is bounded by its value at the centre minus the size of its derivatives times the size of the box, with interval arithmetic. A fixed allowance of $10^{-9}$ covers the few operations that are not rounded outwards, such as the products $FF^{\mathsf T}$. A second bound treats the distance as an independent variable, and the better of the two is used. Near $\varphi=\varphi'=\pi$ (points very far away), where the box does not determine the distance, only the second one is used.
- **$O_\tau\ge o_0$**: between two nodes, $O_\tau$ is concave as a function of $\arctan(d/1.3)$, so it is enough to check the nodes. In $\varphi$ intervals are used.
- $W_\tau$, $O_\tau$ and $R_\tau$ are linear in $\tau$, so it is enough to check both ends of $J$.

There are 36 intervals $J$, which cover $[0,1]$, all with $\kappa=\frac4{11}$ and $\gamma\ge10^{-4}$. In all of them $R\le 1.971<2$, so Proposition 3 gives $k>\frac4{11}(n-1)$ for every $n\ge3$. For $n=2$ it is trivial, and Theorem 1 follows. (The program uses the floating-point number closest to $\frac4{11}$, which is slightly larger.) $\square$

*Proof of the corollary.* Since $k$ is an integer, $k\ge\lfloor\frac4{11}(n-1)\rfloor+1$. This is at least $0.35n$ except for $n=3,6,9$, and at least $0.36n$ for $n\ge65$: write $n-1=11a+b$ with $0\le b\le10$ and compare for each $b$. For $n=6$ and $n=9$ the minimum number of distances is known, $3$ and $4$. $\square$

To repeat the check (about 30 seconds with 12 threads):

```bash
cd rust/weighted && cargo build --release
./target/release/verify ../../results/weighted_certificates.txt n=3 12
```

`python scripts/verify_weighted.py` is a second implementation written from the formulas of this note. It is not a proof: it evaluates $W$, $O$ and $R$ at random points, and it checks Lemma 2 and inequality (2) on lattice sets, regular polygons and random sets.

## 6. How far this can go

> **Proposition 4.** If a certificate with $0\in J$ satisfies the hypotheses of Proposition 3, then $\kappa<\frac{1+\sqrt{13}}{12}<0.384$.

*Proof.* Take $\tau=0$ and points on the unit circle, so $z=z'=0$ and $d=2\sin(\theta/2)$, and average $W_0\ge w_0$ over uniform $\theta$. The terms with $\lambda_1,\lambda_2,\lambda_3$ have average 0 and the kernels leave $-\Lambda_0(0,0)\le0$. So $w_0\le\mathbb E_\theta[2A_d(0)+2C_d(0)\cos\theta]-\kappa\nu(0)$. From $O_0(d,0)\ge o_0$ we get $o_0\le\nu(0)-\mathbb E_\theta[q_0(A_d(0))+C_d(0)^2]$. Adding,
$$4<w_0+\kappa o_0\le\mathbb E_\theta\big[2A-\kappa q_0(A)\big]+\mathbb E_\theta\big[2C\cos\theta-\kappa C^2\big]\le\kappa E(1/\kappa)+\frac1{2\kappa},$$
where $E$ is the linear interpolation of $j\mapsto j^2$ between integers, because $\max_A(2At-q_0(A))=E(t)$ for $t\ge0$. For $\frac13\le\kappa\le\frac12$ the right side is $5-6\kappa+\frac1{2\kappa}$, which is greater than 4 only if $12\kappa^2-2\kappa-1<0$. For $\kappa>\frac12$ it is at most 3. $\square$

The following numbers come from optimization on grids, and they are not proved.

- With the weight $1+Y\cdot Z$ and one parameter $\tau$, the certificates seem to stop near $0.367$. So $\frac4{11}=0.3636\ldots$ is close to the most that they can give.
- We tried a free weight $1+\sum_jf_j(z_y)f_j(z_{y'})\cos q_j(\theta_y-\theta_{y'})$, optimized together with the other functions. With $\tau$ alone it also stops near $0.367$. If the second moments $|\frac1n\sum z_xs_xe^{i\theta_x}|$ and $|\frac1n\sum s_x^2e^{2i\theta_x}|$ are also fixed, it reaches about $0.373$ when both are 0, and more for elongated sets, but it goes back to $0.364$–$0.368$ when the first one is not 0. So more complex weights gain little without certificates that are not rotationally symmetric.
- Without the simplifications of §3–§4, that is, for the best weight of the form $e^{-s|y-z|^2}$ and arbitrary functions, the worst distribution found is a round spot, denser in the middle, with about $0.39\,n$. Searches from discs, clusters, ellipses and several scales all ended there. So with weights of this kind the ceiling seems to be near $0.39\,n$.
- To go beyond that for points that fill a region, this kind of count would need to show that few pairs $\{y,z\}$ have two points of $P$ on their bisector. This is the same obstacle as in [`NEIGHBOURS_1082.md`](NEIGHBOURS_1082.md) §5.
