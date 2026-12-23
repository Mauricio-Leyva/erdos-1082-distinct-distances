# Sets with rotational symmetry — Erdős #1082

Date: 2026-12-21.

**Status.** #1082 (Q1) is still **open**. Here Q1 is proved for one class of sets: those
invariant under a rotation whose order is large relative to their size. Consequence for the frontier
$n=18$: an 18-point counterexample can only have rotational symmetry of order 1, 2 or 3.
**Update:** orders 2 and 3 are now excluded too; see `N18_SYMMETRY_1082.md`. Later, `N18_GENERAL_1082.md`
proved Q1 for $n=18$ without assuming symmetry.

| Result | Rigour |
|---|---|
| Theorem 1: order $k\ge 17\sqrt n$ $\Rightarrow d(P)\ge\lfloor n/2\rfloor$ | Written proof, modulo Beukers–Smyth (§1) |
| Theorem 2: at most 3 rotation orbits (and $n\ge18$) $\Rightarrow d(P)\ge\lfloor n/2\rfloor$ | Written proof for large $k$ (modulo Beukers–Smyth) + exhaustive double-precision computation for small $k$ |
| Corollary $n=18$ | Follows from the computational part; does **not** use Beukers–Smyth |
| Search in cyclotomic modules (§6) | Heuristic: proves nothing |

It has not been checked whether these theorems are already in the literature.

Notation: $d(P)$ = number of distinct distances; $\mu_k$ = $k$-th roots of unity;
$\zeta=e^{2\pi i/k}$. $P$ is finite and invariant under the rotation of order $k\ge3$ with centre $O=0$.
Let $\varepsilon=1$ if $O\in P$ and $0$ otherwise. $P\setminus\{O\}$ is a union of $M$ orbits of size $k$,
so $n=Mk+\varepsilon$. Let $\rho_1,\dots,\rho_s$ be the distinct radii, and $m_tk$ the number of points
of $P$ on the circle $C_t$ of radius $\rho_t$; $\sum_t m_t=M$.

---

## 1. Overlap lemma

**External input (Beukers–Smyth, *Cyclotomic points on curves*, 2002).** A plane curve $f=0$ over
$\mathbb C$ contains infinitely many points with both coordinates roots of unity, or at most
$22\,V(f)$, where $V(f)$ is the area of the Newton polygon of $f$.
*(Honesty note: the statement was taken from the abstract of the paper; the PDF could not be opened.
It should be checked against the paper before it is cited formally.)*

For $\rho,\rho'>0$ and $|\omega|=1$ let
$$E(\rho,\rho';\omega)=\{\rho^2+\rho'^2-\rho\rho'(\omega\xi+\overline{\omega\xi}) : \xi\in\mu_k\}\setminus\{0\},$$
the set of squared distances between a point of one circle and an orbit of the other.

**Lemma 1.** If $\{\rho,\rho'\}\ne\{\sigma,\sigma'\}$, then
$|E(\rho,\rho';\omega)\cap E(\sigma,\sigma';\omega')|\le44$. Moreover:
- (a) if $\omega^2,\omega'^2$ are roots of unity, the bound drops to $14$;
- (b) if only $\omega'=1$ and $\omega^{2}\notin\mu_k$, and $\sigma=\sigma'$, the bound drops to $22$.

*Proof.* Let $A=\rho^2+\rho'^2$, $B=\rho\rho'$ and let $A',B'$ be the analogues. The pair $(A,B)$ determines
$\{\rho,\rho'\}$, so $(A,B)\ne(A',B')$. Each common element gives at least one point
$(\xi,\xi')$ with root-of-unity coordinates on
$$f(X,Y)=A-A'-B(\omega X+\omega^{-1}X^{-1})+B'(\omega'Y+\omega'^{-1}Y^{-1})=0 ,$$
whose Newton polygon is $\operatorname{conv}\{\pm e_1,\pm e_2\}$, of area $2$. It is enough to exclude the
infinite case. In that case (Ihara–Serre–Tate, Lang) the curve contains
$\{(c_1\tau^a,c_2\tau^b)\}$ with $c_1,c_2$ roots of unity and $(a,b)\ne(0,0)$ coprime.
If $|a|\ne|b|$, the coefficient of $\tau^{\max(|a|,|b|)}$ is nonzero, impossible. If $|a|=|b|=1$, the
vanishing of the coefficient of $\tau$ gives $B=B'$ on taking absolute values, and the constant term gives $A=A'$,
a contradiction. So there are at most $22\cdot2=44$ points.

(a) If $\omega^2$ is a root of unity, $\xi\mapsto\omega^{-2}\xi^{-1}$ preserves the value and sends roots of
unity to roots of unity; the same holds for $\xi'$. Each common value comes from 4 points, except at most
4 extreme values ($\omega\xi=\pm1$ or $\omega'\xi'=\pm1$), which come from at least 1. Total
$\le4+40/4=14$.
(b) Each common value comes from at least 2 points ($\xi'$ and $\xi'^{-1}$), except perhaps that of $\xi'=-1$:
total $\le(44+1)/2$, that is $\le22$. $\square$

**Lemma 2.** A point $p\ne O$ sees $N$ points of a circle centred at $O$ (distinct from $p$) at
$\ge N/2$ distinct distances. *Proof:* each circle centred at $p$ meets the other one in
$\le2$ points. $\square$

**Lemma 3 (a single circle).** If $P\setminus\{O\}$ lies on a circle centred at $O$,
then $d(P)\ge\lfloor n/2\rfloor$ (with no symmetry hypothesis).
*Proof.* Let $N=|P\setminus\{O\}|$. By Lemma 2, $d\ge\lceil(N-1)/2\rceil=\lfloor N/2\rfloor$. Only the case
$\varepsilon=1$ with $N$ odd remains. If $d=(N-1)/2$, from each $p$ every distance is realised exactly
twice, so $P\setminus\{O\}$ is symmetric about each line $Op$; by reflection the minimum angular
separation propagates to all of them and the result is a regular $N$-gon. The radius would have to be a chord:
$2\sin(\pi j/N)=1$, i.e. $6\mid N$, impossible with $N$ odd. $\square$

---

## 2. Theorem 1

> **Theorem 1.** If $P$ is invariant under a rotation of order $k\ge17\sqrt n$, then
> $d(P)\ge\lfloor n/2\rfloor$. (The non-collinearity hypothesis is not needed.)

*Proof.* If $s=1$, this is Lemma 3. Let $s\ge2$, so $M\ge2$, and number so that $m_1=\max_t m_t$.

*Families.* For each $t$, let $F_t$ be the set of distances from a point of $C_t$ to the other points of
$C_t$: it is a union of $m_t$ sets $E(\cdot)$ and $|F_t|\ge(m_tk-1)/2$. For $t\ge2$, take a point of
$C_t$ and $c_t\le m_1$ orbits of $C_1$: its distances form a set $G_t$, a union of $c_t$ sets
$E(\cdot)$, with $|G_t|\ge c_tk/2$. Since $(s-1)m_1\ge\max(M-m_1,m_1)\ge M/2$, the $c_t$ can be chosen
with $\sum c_t=X:=\lceil M/2\rceil$.

*Counting.* The families correspond to distinct pairs of radii. By Lemma 1 two families of weights
$w,w'$ (number of sets $E$) share at most $44ww'$ values. With $W=M+X$,
$$d(P)\ \ge\ \frac{Mk-s}2+\frac{Xk}2-44\cdot\frac{W^2}2 .$$
Since $\lfloor n/2\rfloor\le(Mk+1)/2$, it is enough that $Xk\ge s+1+44W^2$. We have $X\ge M/2$, $s\le M$ and
$W\le(3M+1)/2\le\frac74M$, so $k\ge270M+3$ is enough. Finally, $k^2\ge289n\ge289Mk$ gives
$k\ge289M\ge270M+3$. $\square$

---

## 3. Two orbits ($M\le2$)

> **Proposition.** If $M\le2$ and $k\ge3$, then $d(P)\ge\lfloor n/2\rfloor$.

For $M=1$ this is Lemma 3. Let $M=2$; we must show $d\ge k$ (this works with or without the centre). With $s=1$ it is Lemma 3.
After scaling, $P\supset V\cup zV$ with $V=\mu_k$, $|z|\ne1$. Let $I$, $I'$ be the chords of $V$ and of $zV$, and
$X=\{|z-\zeta^j|\}$.

- If $z^k\notin\mathbb R$, the $k$ numbers in $X$ are distinct: $d\ge k$.
- If $z^k\in\mathbb R$ (*aligned* orbits), $|I|=|I'|=\lfloor k/2\rfloor$ and $|X|\ge\lceil k/2\rceil$, so without
  coincidences $d\ge k$. By Lemma 1(a), $d\ge2\lfloor k/2\rfloor+\lceil k/2\rceil-42\ge k$ for $k\ge85$.
  For $k\le84$, $d\le k-1$ forces some coincidence among $I,I',X$, which is an equation of degree
  $\le2$ in $R=|z|$: finitely many $R$ remain, and `rust/src/bin/two_orbits.rs` checks **all** of them (up to
  $k=120$: 727 837 candidates, 0 violations; `results/two_orbits_log.txt`). $\square$

The bound is attained outside the regular polygons: $k=3$ ($n=6$, $d=3$) and $k=4$ ($n=8$, $d=4$, the
Harborth set), with no collinear triples; and $k=5,6,12$ ($n=24$, $d=12$) with collinear triples.

---

## 4. Three orbits ($M=3$)

> **Theorem 2.** Let $P$ have no three collinear points, with $n\ge18$, invariant under a rotation of order $k$
> with $M\le3$ orbits (plus, perhaps, the centre). Then $d(P)\ge\lfloor n/2\rfloor$.

Here the non-collinearity hypothesis **is** needed: the 19-point hexagon of the triangular lattice
minus its centre has $k=6$, $n=18$ and $d=8$ (48 collinear triples). The computation shows that it is the only
exception with $M=3$, $k\ge5$.

*Proof.* What remains is $M=3$, $k\ge6$. Let $L=\lfloor n/2\rfloor-1$.

**Large $k$.** With $s=1$ this is Lemma 3.
- Two non-aligned orbits of distinct radii: $|X|=k$ and $|I|,|I'|\ge(k-1)/2$; by Lemma 1,
  $d\ge2k-1-14-22-22\ge(3k+1)/2$ if $k\ge119$.
- Otherwise, every non-aligned pair has equal radius; since alignment is transitive and $s\ge2$, all three
  are aligned. If $s=3$, using the three cross families and two internal ones,
  $d\ge\frac{3k}2+(k-1)-10\cdot14\ge(3k+1)/2$ if $k\ge142$. If $s=2$, two orbits form a
  regular $2k$-gon and $d\ge k+\frac{k-1}2+k-3\cdot14\ge(3k+1)/2$ if $k\ge43$.

**Small $k$ (exhaustive, `rust/src/bin/three_orbits.rs`).** We scale so that the first orbit is $V$ and
has the smallest radius. Every pair of orbits has $\le L$ distances, so $z_2,z_3$ and $z_3/z_2$ are in
$$Z=\{z:\ |z|\ge1,\ zV\ne V,\ d(V\cup zV\,(\cup\,O))\le L\}.$$

- *$Z$ is finite and is enumerated completely.* If $z$ is aligned, counting gives at least one coincidence, an
  equation of degree $\le2$ in $|z|$. If it is not, $X$ has $k$ values and the count gives at least
  `margin` values of $X$ that are chords of $V$ or of $zV$ (or radii, if $O\in P$). Each one is a
  circle (or line) $p|z|^2-2\operatorname{Re}(\bar\zeta^{\,j}z)+q=0$; two of them, one with $j=0$ after rotating,
  determine $z$. The two curves can only coincide if $4\mid k$ (chord$^2$ $=2$ and opposite $j$), and then
  `margin` $\ge3$ allows another pair to be chosen; the program checks this in each case.
- *Non-aligned case with $|z|=1$.* This is treated separately: no distance in $X$ is a chord of $V$ (the contrary
  would make them aligned), so $d\ge\lfloor k/2\rfloor+k>L$, except if $O\in P$, $k$ is odd and $z=e^{\pm i\pi/3}$ (modulo rotation);
  those two $z$ are added by hand in the program.
- *Separation.* Two distinct orbits of $Z$ cannot be less than $10^{-5}$ apart: all the curves above
  would pass through $1$, where they meet at an angle that is a multiple of $\pi/k$, so their other common point is at distance from $1$ at
  least $\frac23\sin^2(\pi/k)>2\cdot10^{-4}$ for $k\le150$. (In the aligned case, $|R-1|\ge\frac13\sin^2(\pi/k)>10^{-4}$.)
  This justifies discarding numerically equal orbits.
- *Rounding.* Distances are grouped with relative tolerance $10^{-6}$. Grouping can only **lower** the
  count, so no violation can be missed.
- *Centre.* If $k$ is even, the centre does not change $\lfloor n/2\rfloor$ and only adds distances; if $k$ is odd
  both cases are run.

Result (`results/three_orbits_log.txt`, 212 cases; aligned up to $k=145$ and non-aligned up to $k=119$):
the only violation is the lattice hexagon mentioned above. `scripts/verify_orbits.py` recomputes $Z$ for
$5\le k\le10$ by another method, without the `margin` argument or the filter $z_3/z_2\in Z$, and agrees. $\square$

---

## 5. Consequences

**Corollary 1 ($n=18$).** If $|P|=18$, with no three collinear and $d(P)\le8$, the rotation group of $P$
has order $1$, $2$ or $3$. *Proof:* the order $k$ divides $18$ (centre not in $P$) or $17$ (centre in
$P$). $k=17,18$: Lemma 3; $k=9$: §3; $k=6$: §4. $\square$

The cases $k=6,9$ are in the range of the computation, so the corollary does not depend on Beukers–Smyth, nor on Altman, nor on Fishburn.
It combines with the hull restrictions of `H_BOUND_1082.md` ($h\le15$, etc.).

**Corollary 2.** Every counterexample to #1082 with $n\ge18$ and rotational symmetry of order $k$ satisfies
$k\le n/4$ and $k<17\sqrt n$.

In particular, increasing the size of the rings in Xichuan-type constructions (2 rings of
21) cannot give counterexamples to Q1: at least 4 orbits would be needed, and more and more as $k$ grows.

---

## 6. Search in cyclotomic modules (heuristic)

`rust/src/bin/orbit_search.rs` searches for unions of orbits of $D_k$ or $C_k$ inside sums of up to $W$
$N$-th roots of unity, with no three collinear, minimising $d-n/2$ (beam search). 48
combinations $(N,k)$ were run with $N\in\{5,\dots,84\}$, $1\le k\le13$ and $n\le78$
(`results/orbit_search_log.txt`). **No candidate with $d<\lfloor n/2\rfloor$.** With points on more than one
circle centred at $O$, the only ties $d=\lfloor n/2\rfloor$ appeared with $n\le8$; for
$n\ge9$ all the ties were subsets of a single circle.

---

## 7. What is missing

1. ~~$n=18$ with $k=3$ and $k=2$~~: **solved** in `N18_SYMMETRY_1082.md`. An 18-point counterexample has
   no rotational symmetry.
2. **Sets without symmetry**: nothing above applies. The best general bound we know is
   about $0.35n$ (Puniru, not reviewed), and going from there to $n/2$ requires a new idea.
3. The exponent $\sqrt n$ of Theorem 1 is the limit of this method: with pairwise overlaps bounded by a
   constant, no more than $O(k^2)$ distances are guaranteed, and $Mk/2$ are needed.

## 8. Reproducing

```powershell
cd rust; cargo build --release --locked
.\target\release\two_orbits.exe 120 8
.\target\release\three_orbits.exe 5 92 92 8
.\target\release\three_orbits.exe 93 119 119 8
.\target\release\three_orbits.exe 120 119 145 8
.\target\release\orbit_search.exe 24 6 3 3 2000 48 d 8 600
cd ..; python scripts\verify_orbits.py
```

Arguments of `three_orbits`: `KMIN KMAX_GENERIC KMAX_ALIGNED THREADS`.
