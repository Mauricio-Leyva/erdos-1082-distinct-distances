# Verified Partial Results for Erdos Problem #1082

## Problem Statement

Let $P \subset \mathbb{R}^2$ be a finite set of $n$ points with **no three collinear**, and let
$$d(P) = \bigl|\{|p-q| : p,q\in P,\ p\ne q\}\bigr|$$
be the number of distinct distances determined by $P$.

**Erdos Problem #1082.**
- **Q1 (open):** Is $d(P) \ge \lfloor n/2\rfloor$ for every such $P$?
- **Q2 (disproved):** Must some single point $p\in P$ determine at least $\lfloor n/2\rfloor$ distinct distances? (No: Harborth's $8$-point set and Xichuan's $42$-point set are counterexamples.)

The full conjecture Q1 remains **open**. This note summarizes the proved partial results on the linear lower bound and on small $n$; Q1 is settled for $n\le25$ (`N18_GENERAL_1082.md` and `N20_25_GENERAL_1082.md`, computer-assisted). Detailed proofs, verifications and references are in the companion markdown files.

---

## 1. Exact Defect Identity

For $p\in P$ and a global distance $\ell_j$ ($1\le j\le d=d(P)$), let
$$r_{p,j} = \#\{q\in P\setminus\{p\} : |p-q|=\ell_j\},$$
and let $a_p = r_{p,d}$ be the number of points at the diameter distance from $p$ (non-zero only for hull vertices $p\in H$, where $h=|H|$). Let $m_\Delta$ be the number of unordered diameter pairs. Define
$$T=\sum_{p\in P}\sum_{j=1}^{d}\binom{r_{p,j}}2,\qquad D_T=n(n-1)-T,$$
$$S_r=\sum_{p\in P}\sum_{j=1}^{d-1}(r_{p,j}-3)(r_{p,j}-4),\qquad
S_a=\sum_{p\in H}(a_p-2)(a_p-3),$$
$$F(P)=2D_T+S_a+S_r.$$

**Lemma 1 (Exact defect identity).** For every planar set $P$ with no three collinear,
$$\boxed{F(P)=4n(3d-n)-8n+4m_\Delta+6h.}$$

*Proof sketch.* Put $Q=\sum_{p\in P}\bigl(a_p^2+\sum_{j<d}r_{p,j}^2\bigr)$. On one hand
$Q=\sum_{p,j}r_{p,j}^2=\sum_{p,j}r_{p,j}(r_{p,j}-1)+\sum_{p,j}r_{p,j}=2T+n(n-1)=3n(n-1)-2D_T$.
On the other hand, using $\sum_{j<d}r_{p,j}=n-1-a_p$ and
$r^2=(r-3)(r-4)+7r-12$,
$$Q=7n(n-1)-12n(d-1)+\sum_{p\in P}(a_p^2-7a_p)+S_r.$$
Since $a_p=0$ off the hull, $a_p^2-7a_p=(a_p-2)(a_p-3)-2a_p-6$ on $H$, and $\sum_{p\in H}a_p=2m_\Delta$, one gets
$Q=7n(n-1)-12n(d-1)-4m_\Delta-6h+S_a+S_r$. Equating the two expressions for $Q$ gives the identity. $\square$

In particular, under no three collinear, every unordered pair has at most two apexes on its perpendicular bisector, hence $T\le n(n-1)$ and $D_T\ge0$. Also $(r-3)(r-4)\ge0$ for every integer $r\ge0$ and $(a-2)(a-3)\ge0$ for every integer $a\ge0$, so
$$F(P)\ge0.$$

### 1.1 Equivalence with the Quadratic Defect Lemma (LDC)

**Proposition 1.** Let $\alpha>0$, $\beta\ge0$.
- If $F(P)\ge\alpha n^2-\beta n$ for all $P$ with no three collinear, then
  $$d(P)\ge\Bigl(\frac13+\frac{\alpha}{12}\Bigr)n-O(1).$$
- Conversely, if $d(P)\ge(\frac13+c)n$ for all $n\ge n_0$, then $F(P)\ge12c\,n^2-8n$.

*Proof.* From Lemma 1, $m_\Delta\le h$ (diameter pairs lie on the hull and the planar diameter graph has at most $h$ edges) and Altman's theorem $h\le 2d+1$; also $d\le n$. Hence
$$F=12n\Bigl(d-\frac n3\Bigr)-8n+4m_\Delta+6h
 \le 12n\Bigl(d-\frac n3\Bigr)+20d-8n+10.$$
Inserting $F\ge\alpha n^2-\beta n$ gives
$12n(d-n/3)\ge\alpha n^2-(\beta+28)n-10$, and the first claim follows. The converse follows from $F\ge12n(d-n/3)-8n$ since $m_\Delta,h\ge0$. $\square$

So proving any linear improvement over $n/3$ is equivalent to the **Quadratic Defect Lemma (LDC):**
$$F(P)\ge \alpha n^2-O(n)\qquad(\alpha>0).$$

---

## 2. Priority 1: Conditional LDC under No Four Concyclic

Under the additional hypothesis that no four points of $P$ are concyclic, every circle centred at a point of $P$ contains at most three points of $P$.

**Theorem 1 (McKenna 2026, exact certificate).** Let $P$ have $n\ge10^4$ points, no three collinear and no four concyclic. Then
$$d(P)>\Bigl(\frac13+\frac{1}{40}\Bigr)n.$$

This is proved in A. McKenna, *Distinct distances in general position: an explicit improvement of the bound $n/3$* (2026, DOI `10.5281/zenodo.23680960`), by a 60-case exact rational Farkas certificate. The certificate and independent exact verifier are included under `results/mckenna_verify/`; re-running the verifier gives `VERIFIED` with smallest exact gap $3.2604\cdot10^{-6}$.

**Corollary 1 (Conditional LDC).** Under no three collinear and no four concyclic,
$$F(P)\ge\frac{3}{10}n^2-3000n\qquad\text{for all }n\ge2.$$

*Proof.* For $n\ge10^4$, Theorem 1 gives $3d-n>\frac{3}{40}n$, hence by Lemma 1
$$F=4n(3d-n)-8n+4m_\Delta+6h>\frac{3}{10}n^2-8n\ge\frac{3}{10}n^2-3000n.$$
For $2\le n<10^4$, $F\ge0$ and $\frac{3}{10}n^2-3000n\le0$ since $\frac{3}{10}n\le3000$. $\square$

This gives the explicit linear bound $d(P)\ge(\frac13+\frac{1}{40})n-\frac{1501}{6}$ for all $n\ge2$, and $d(P)\ge(\frac13+\frac{1}{40})n-\frac56$ for $n\ge10^4$.

---

## 3. Priority 2: Unconditional Linear Improvement and LDC

The hypothesis “no four concyclic” can be removed completely by the following pinned-distance theorem.

**Theorem 2 (Davis / Solved Conjectures, `erdos_1987_general_position`).** There exist absolute constants $\eta>0$ and $N$ such that every finite planar set $P$ with $n=|P|\ge N$ and **no three collinear** (with arbitrary concyclicities) satisfies
$$\sum_{p\in P} d_P(p)>\Bigl(\frac13+\eta\Bigr)n^2,
\qquad
\exists p\in P:\ d_P(p)>\Bigl(\frac13+\eta\Bigr)n,$$
where $d_P(p)=|\{|p-q|:q\in P\setminus\{p\}\}|$.

Since the global distance set is the union of the pinned distance sets, $d(P)\ge d_P(p)$ for every $p$, and therefore
$$\boxed{d(P)>\Bigl(\frac13+\eta\Bigr)n\qquad(n\ge N).}$$

**Corollary 2 (Unconditional LDC).** For every set $P$ of $n\ge2$ points with no three collinear,
$$F(P)\ge12\eta\,n^2-Cn,\qquad C=\max\{8,12\eta N\}.$$

*Proof.* For $n\ge N$, Theorem 2 gives $d(P)>(\frac13+\eta)n$, so $3d-n>3\eta n$ and Lemma 1 yields
$F>12\eta n^2-8n\ge12\eta n^2-Cn$. For $2\le n<N$, $F\ge0\ge12\eta n^2-Cn$ because $12\eta n\le C$. $\square$

Thus the Quadratic Defect Lemma holds unconditionally with $\alpha=12\eta>0$, and every sufficiently large set with no three collinear determines more than $(\frac13+\eta)n$ distinct distances.

### 3.1 Outline of the proof of Theorem 2

The full written proof is in `results/pinned_distance_audit/PROOF.md`, with an independent review in `REVIEW.md`. Its main steps:

1. **Radius-class double count.** For each pin $x$ and occupied radius class of size $t$, $\sum t=n(n-1)$ and $\sum t(t-1)\le2n(n-1)$ because at most two pins lie on the perpendicular bisector of a pair (no three collinear). Hence
   $$0\le\sum(t-3)^2=\sum t(t-1)-5\sum t+9\sum_x d_P(x)\le 9\sum_x d_P(x)-3n(n-1).$$
   A counterexample with $\sum_x d_P(x)\le(\frac13+o(1))n^2$ would force almost all pin-base pairs to belong to radius classes of size exactly $3$.
2. **Good quadruples.** Ordered good quadruples $(x;y_1,y_2,y_3)$ (all three points of a size-3 class around $x$) have count $2n^2-o(n^2)$; every two-coordinate marginal is within $o(1)$ of the product of the uniform empirical measures on $P$.
3. **Smallest disk compactness.** A minimal-radius disk $B$ containing at least $2n/3$ points is normalized to the unit disk. The triangle inequality implies that all but $o(n)$ points lie in $3B$. Passing to a weak limit gives a probability measure $\mu$ on a compact set $K$ and a law of $(X,Y_1,Y_2,Y_3)$ with pairwise-product marginals $\mu\otimes\mu$ and $|X-Y_1|=|X-Y_2|=|X-Y_3|$, where $K$ is not a single point and every half-unit disk has mass at most $3/4$.
4. **Distinct bases and support obstructions.** Diagonal collisions force all four coordinates equal, so the three bases are distinct almost surely when $X\ne Y_1$. A finite support $K$ would force every diameter endpoint to have at least three diameter neighbours, impossible by the planar diameter lemma. A support contained in a circle together with its centre is also impossible.
5. **Paraboloid lift and normality.** Let $F(y)=(y_1,y_2,\|y\|^2)$, $m=\mathbb E_\mu F(Y)$, $\Sigma=\operatorname{Cov}_\mu F(Y)\succ0$, $T=\Sigma^{1/2}$, $G=T^{-1}(F-m)$, $a_x=(-2x_1,-2x_2,1)$. Equal pinned distances give equal projections of $G(Y_i)$ onto $e_X=Ta_X/\|Ta_X\|$. For $U=(G(Y_1)+G(Y_2)+G(Y_3))/3$ one has $\mathbb E\|U\|^2=1$ and $\mathbb E(U\cdot e_X)^2=1$, hence $U\parallel e_X$ a.s. Passing to the diagonal yields
   $$\Sigma^{-1}(F(x)-m)\parallel a_x\quad\Longleftrightarrow\quad \nabla q(x)=0,\qquad q(x)=(F(x)-m)^{\mathsf T}\Sigma^{-1}(F(x)-m)$$
   for every $x\in K$.
6. **Critical-point classification.** After translating to eliminate the cubic term of the quartic $q$, the critical equations have the form
   $$(s-b)x+my=u,\qquad mx+(s-c)y=v,\qquad s=x^2+y^2.$$
   With $D(s)=(s-b)(s-c)-m^2$, every critical point satisfies
   $$sD(s)^2-(u(s-c)-mv)^2-(v(s-b)-mu)^2=0,$$
   a monic degree-$5$ polynomial in $s$. The critical locus is finite or a circle together with its centre, contradicting step 4. Hence no counterexample sequence exists.

### 3.2 Lean 4 verification

The 22-module Lean 4 closure of Theorem 2 (Lean `v4.35.0`, Mathlib `v4.35.0`, commit `7ab4f7d87840` of `1337isnot1337/solved-conjectures`) is provided under `lean/`. In this workspace it was rebuilt from source:

- `lake build Conjectures.ErdosPinnedDistance` completed successfully (`3617 jobs`, exit `0`);
- `#print axioms ErdosPinnedDistances.erdos_1987_general_position` reports only `[propext, Classical.choice, Quot.sound]`;
- the quantified theorem statement contains `NoThreeCollinear P` and does not contain `NoFourCocircular`;
- the 22 source files match the archived receipt hashes exactly and contain no `sorry`, `admit`, `native_decide` or custom axioms.

Theorem 2 is an external, non-peer-reviewed result at the time of writing; its written proof, independent review, receipt and finite checker are included in `results/pinned_distance_audit/`. The constants $\eta$ and $N$ are not numerically estimated.

---

## 4. Finite Cases and Convex-Hull Reduction for $n=18$

**Q2 is false:** Harborth's 8-point configuration has no three collinear and only 3 distinct distances from each point; Xichuan's 42-point configuration has 20 distinct distances from each point. Both are verified exactly in $\mathbb{Q}(\zeta_{84})$ by `scripts/verify_constructions_exact.py`.

**Known exact values.** The baseline literature (Erdos–Fishburn, Shinohara, Wei) gives $\min d(P)=\lfloor n/2\rfloor$ for $n\le15$. For $n=16,17$, modulo Theorem 1 of Amit–Claude (`hexagon:2610.00534v3`) and exact integer checks (`verify_1082.py`), the minimum is also $\lfloor n/2\rfloor$ (regular $16$- and $17$-gons attain it). A computer-assisted proof in `N18_GENERAL_1082.md` gives $n=16,17$ without that classification, and also $n=18,19$. Puniru ([`erdos-1082-note`](https://github.com/Puniru01/erdos-1082-note), 2026-12-16, not reviewed) claims all $n\le23$, also computer-assisted. `N20_25_GENERAL_1082.md` proves $20\le n\le25$ by another method, also with a computer. The first open case is $n=26$, $d=12$.

**Convex-hull bounds (`H_BOUND_1082.md`, `LOWER_BOUND_1082.md`).** Let $H$ be the convex hull vertices of $P$, $h=|H|$, $d=d(P)$, $d(H)=d(\text{vertices of }H)$. Modulo Altman's theorem on convex polygons and Fishburn's classification of convex polygons with few distances, one has for all relevant parameters:
- $h\ne2d+1$;
- $h\le2d-1$ (for $d\ge4$, $n\ge2d+1$);
- $(h,d(H))\ne(2d-1,d-1)$ (for $d\ge3$, $n\ge2d+1$);
- $(h,d(H))\ne(2d-2,d-1)$ (for $d\ge5$, $n\ge2d$).

**Corollary for $n=18$, $d=8$** (superseded: `N18_GENERAL_1082.md` excludes every counterexample, without using these bounds). Any hypothetical counterexample satisfies
$$h\le15,$$
and if $h=15$ then $d(H)=8$ and $H$ is **not cyclic**; if $h=14$ then $d(H)=8$. The cases $h=17,16$, $(h,d(H))=(15,7)$ and $(14,7)$ are excluded, and the cyclic $h=15$ case is excluded unconditionally by the circle-count/diameter argument in `LOWER_BOUND_1082.md` §I.4. This argument alone leaves $h\le14$, and $h=15$ non-cyclic with $d(H)=8$.

---

## 5. Refutation of the $A_{90}$ Route

For a finite set $P$ with no three collinear, let $n_\theta$ be the number of unordered pairs with direction $\theta$ and define
$$A_{90}(P)=\sum_{\theta\in[0,\pi)}|n_\theta-n_{\theta+\pi/2}|=2\Bigl(\binom n2-2\operatorname{matched}(P)\Bigr).$$
Under no four concyclic one has $A_{90}(P)\le2D_T\le12\varepsilon n^2+O(n)$ when $d=(\frac13+\varepsilon)n$, so a bound $A_{90}\ge cn^2$ would have implied linear improvement. That sufficient condition is **false**:

- **Exact $n=5$ witness** in $\mathbb{Z}[\sqrt5]^2$ (`scripts/verify_a90.py`, independently rechecked):
  $$P_5=\{(0,0),(45,0),(0,-9\sqrt5),(-30,30\sqrt5),(-20,-10\sqrt5)\}.$$
  It has no 3 collinear, no 4 concyclic, $10$ distinct directions paired into $5$ orthogonal pairs, hence $A_{90}(P_5)=0$; also $D_T=19$ ($T=1$), $d=9$.
- **Numerical $n=8$ witness** with $A_{90}=0$, $T=0$, $d=28$ (105-digit Newton solution with two exact universal syzygies; high-precision numerical, not an exact algebraic certificate).
- **Infinite families** with $A_{90}<n^2/4$ and $T=0$, $D_T=n(n-1)$, $d=\binom n2$; e.g. for $n=16k$, a $3:1$ mixture of spiral windows $\{0,1,2,3\}$ and $\{0,1,4,5\}$ gives $A_{90}=\frac7{32}n^2=0.21875n^2<\frac14 n^2$.

These constructions have $D_T\sim n^2$ and are not counterexamples to the defect bound; they only show that direction near-symmetry is not a viable route to LDC. Details are in `A90_ANALYSIS_1082.md` and `LDC_ATTACK_1082.md` §10.

---

## 6. What Remains Open

1. **Finite frontier $n=26$:** decide whether 26 points with no three collinear can determine only 12 distances. For $n=24,25$ the only proof is the one in this repository; an independent one is desirable.
2. **Global conjecture $d(P)\ge\lfloor n/2\rfloor$:** the unconditional bounds, $d(P)>(\frac13+\eta)n$ here and the explicit $d(P)>0.345n$ of Puniru (2026, not reviewed), are far from $n/2$. The same author's working paper claims $n/2$ for all sufficiently large $n$ without a numerical threshold; it is unreviewed and we have not verified it. Even if it is correct, every $26\le n<N_0$ stays open. In defect language, $d\ge n/2$ roughly corresponds to $F\ge2n^2-O(n)$ ($\alpha=2$), which is sharp for regular polygons; a much stronger structural theorem would be required.
3. **Explicit constants:** the pinned-distance proof gives no numerical value of $\eta$ or $N$; Puniru's certificates give explicit constants by another route ($0.345n$ for $n\ge4$, $0.35n$ for $n\ge510\,000$).

---

## 7. Verification Summary

| Check | Script / artifact | Result |
| --- | --- | --- |
| Exact finite witnesses (H8, Xichuan42, regular polygons, lattice records) | `scripts/verify_constructions_exact.py`, `verify_lattice.py` | PASS |
| Defect identity, stability, structural lemmas | `scripts/stability_audit.py`, `scripts/ldc_attack_checks.py` | PASS |
| Hull bounds for $n=18$ | `scripts/verify_h_bound.py`, `scripts/verify_hull_n18.py` | PASS |
| $n=16,\dots,19$: pieces of the computer proof | `scripts/verify_n18_general.py` (the proof itself: `rust/src/bin/n18_proof/`) | PASS |
| $n=20,\dots,25$: pieces of the computer proof | `scripts/verify_n20_25.py` (the proof itself: `rust/chains/`); reduction: `lean/chains/` | PASS |
| $A_{90}$ exact $n=5$ and families | `scripts/verify_a90.py` | PASS |
| Priority 1: 60-case exact Farkas certificate + constants | `scripts/priority1_ldc_check.py` | PASS (`VERIFIED`, smallest gap $3.2604\cdot10^{-6}$) |
| Priority 2: 22 Lean source hashes + algebra + implication | `scripts/priority2_audit.py` | PASS |
| Pinned-distance finite checker (4x4 grid subsets) | `results/pinned_distance_audit/verify_finite.py` | 4675 sets / 4944 quadruples, PASS |
| Lean 4.35.0 rebuild of Theorem 2 | `lean/` + logs in `results/` | Build `3617 jobs`, exit 0; axioms `[propext, Classical.choice, Quot.sound]` |

All external results used here are clearly marked; no claim of a complete solution of Erdos Problem #1082 is made.
