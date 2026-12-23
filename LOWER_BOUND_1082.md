# Erdős #1082 — lower bound analysis and attack on n=18 by hull size

Date: 2026-12-21. The HAL preprint was not downloaded, because `hal.science`
blocks automated access.

This document contains:

1. **Objective 2 (n=18, d=8, hull size h):** *(Audit-corrected 2026-12-21)*
   rigorous result **h ≤ 15** (modulo the Altman–Fishburn classification
   for h=17,16) and **h=15 with cyclic hull impossible** (unconditional: if H
   is cyclic and h=15, the diameter lemma and the circle count give
   2·7=14<15). The initial version of I.4 did not make explicit the hypothesis
   that H is cyclic ("circumscribed circle of H"); for a **non-cyclic** convex
   15-gon with d(H)=8, the circle count on a single
   circle does not apply. Combined with `H_BOUND_1082.md`: **h ≤ 15**; if
   h=15 then **d(H)=8 and H is not cyclic**; if h=14 then **d(H)=8**.
2. **Objective 1 (linear improvement):** complete derivation of the exact
   “defect” identity, of the equivalence between a linear improvement and a
   quadratic defect bound, and of the stability analysis with explicit
   constants. The only missing lemma is identified precisely
   (**Quadratic Defect Lemma**), examples are proved that break the
   overly naive versions of that lemma (H8, odd polygon + centre,
   equilateral triangle + centre), and the honest conclusion is that **no
   complete independent proof of the linear improvement was obtained**.

Exact scripts added:
- `scripts/verify_hull_n18.py` (Q(ζ16), Q(ζ17), Q(ζ68), exact integers).
- `scripts/stability_audit.py` (identity, examples, linear consequences).

---

# PART I — Objective 2: n=18, d=8, and the convex hull

## I.1 Setup

Let A ⊂ R², |A|=18, with no three points collinear, with D(A)≤8. We want a
contradiction. Let H be the set of vertices of the convex hull of A and
h=|H|. Let D(H) be the number of distances between points of H. Since H⊂A,
D(H)≤D(A)≤8.

External facts used (they are marked as such; they are not reproved here):
- **Altman (1963)**: every strictly convex h-gon satisfies D(H)≥⌊h/2⌋; if h
  is odd and D(H)=(h-1)/2, then H is similar to the regular h-gon R_h.
- **Fishburn (1995), Theorem 2**: for h even ≥8, a convex h-gon with
  exactly h/2 distances is similar to R_h or to R_{h+1} minus one vertex
  (R_{h+1}−1).
- Altman: D(H)≥⌊h/2⌋ and if H is convex, the diameter of A has both
  endpoints in H (already used in the report/1082).

From Altman: ⌊h/2⌋≤D(H)≤8 ⇒ **h≤17**.

## I.2 h=17 (closed)

h=17 is odd. D(H)≤8 and Altman ⇒ D(H)≥⌊17/2⌋=8, so D(H)=8. By Altman
(odd uniqueness), H∼R_17.

Let x∈A\H. Since H is the set of all hull vertices, x is strictly
inside conv(H) (if it were on an edge, there would be three collinear points).

Claim: **there is no x∈R²\H with all its distances to the 17 vertices
of R_17 in the palette S_17 of the 8 chords of R_17.**

Proof:
- S_17 = {2 sin(πj/17): j=1,...,8}; equivalently, in squares,
  Q_17 = {2−2cos(2πj/17): j=1,...,8} (8 values).
- If x=O (centre of the circumscribed circle), all distances to
  the vertices equal the radius R. If R were a chord, 2sin(πj/17)=1, that
  is, sin(πj/17)=1/2, which would require j/17=1/6 (or 5/6), impossible for
  an integer j in 1..8. So x=O does not work.
- If x≠O, for each value r∈S_17, the circle centred at x with radius r meets
  the circumscribed circle of R_17 in at most 2 points. Therefore 8
  values cover at most 16 vertices, and they cannot cover the 17 vertices
  of H. Contradiction.

Exact verification of “1∉Q_17”: `verify_hull_n18.py` reduces
2−ζ^j−ζ^{−j} and 1 in Q(ζ17) and checks that no j=1..8 gives 1; it also
checks that the 8 chords are distinct and their multiplicities (17 pairs
in each class in R_17). ∎

## I.3 h=16 (closed)

h=16 is even. D(H)≤8 and Altman ⇒ D(H)≥8, so D(H)=8. Fishburn Theorem 2
(h=16≥8) ⇒ H∼R_16 or H∼R_17−1. Both options are excluded.

### Case h=16, H=R_16

S_16 has 8 values; the diameter of R_16 is 2 (square 4), which belongs
to the palette (chord j=8: 2sin(8π/16)=2). The radius 1 does not belong to the palette:
2sin(πj/16)=1 ⇒ sin(πj/16)=1/2 ⇒ j/16=1/6 (or 5/6), j=8/3, impossible.

Let x∈A\H; x is strictly inside the unit disc (conv(H)⊂open unit
disc for interior points). If x=O, all distances to the
vertices are 1∉S_16, impossible. If x≠O, the 8 values of the palette cover at
most 2 vertices each; since there are 16 vertices, **each of the 8
values must be realised exactly twice**, and in particular the diameter
value 2 must be |x−v| for some vertex v. But |x−v|≤|x|+1<2 because
|x|<1. Contradiction. ∎

### Case h=16, H=R_17−1

We normalise R_17 with vertices ζ^k (k=0,...,16), ζ=e^{2πi/17}, and
H={ζ^k: k=1,...,16} (the vertex ζ^0=(1,0) is missing). The palette of H is
exactly Q_17 (8 values; `verify_hull_n18.py` checks that the 8
classes appear, each with multiplicity 15: 8·15=120=C(16,2)).

Let x∈A\H. Again x is strictly inside conv(H), so |x|<1.

- If x=O: all distances are 1∉Q_17 (already verified exactly), impossible.
- Suppose x≠O. Since x is not the centre of the circumscribed circle,
  each circle centred at x meets that circle in ≤2 points. With 8
  values and 16 vertices, each value is realised exactly 2 times.
  Therefore, for each v∈H, the other point of H at distance |x−v| from x is its
  reflection in the line Ox. So **H is invariant under the reflection
  σ in the line Ox**.

  Axis lemma: the only reflection of the circle that preserves H is the reflection
  in the real axis (the line through the missing vertex ζ^0 and O).
  Proof: if σ(θ)=2φ−θ (in angles) and we take the vertices ζ^1,ζ^2∈H,
  their images are vertices ζ^a,ζ^b with a,b∈{1,...,16} (indices mod17).
  Subtracting, 2π/17≡2π(a−b)/17 (mod 2π), and from 2φ−2π/17≡2πa/17 we get
  2φ≡2πs/17 with s=a+1∈Z/17. So σ(ζ^k)=ζ^{s−k} for all k (it is a
  symmetry of the regular 17-gon). Since σ(H)=H and H omits only ζ^0, we must
  have σ(ζ^0)=ζ^0, that is, s=0. So φ≡0 mod π and Ox is the real axis. ∎

  Therefore x=(t,0) with t∈R. The intersection of conv(H) with the real axis is
  the segment
  \[
  [-\cos(\pi/17),\ \cos(2\pi/17)]
  \]
  (edge between ζ^8 and ζ^9 on the negative side, and edge between ζ^1 and ζ^{16}
  on the positive side). In particular |t|≤cos(π/17).

  The maximum value of the palette is the chord of step 8:
  L_max = 2 sin(8π/17) = 2 cos(π/34). Put c=cos(π/34)∈(0,1).
  Since cos(π/17)=cos(2·π/34)=2c²−1,
  \[
  1+\cos(\pi/17) = 2c^2 < 2c = L_{\max}.
  \]
  But for any vertex v of H,
  |x−v|≤|t|+1≤1+cos(π/17)<L_max,
  so the maximum value L_max of the palette cannot be realised from x.
  This contradicts that each of the 8 values is realised exactly
  twice. ∎

(`verify_hull_n18.py` verifies exactly in Q(ζ68) the identity
(2cos(π/34))²=2+2cos(π/17) and in Q(ζ17) the palette data.)

## I.4 h=15 **cyclic** (closed; the non-cyclic case with d(H)=8 remains open)

> **Audit correction (2026-12-21):** The first draft assumed without
> proof that every convex 15-gon H has a circumscribed circle
> (that is, that it is cyclic). For H **non-cyclic**, a circle centred at
> an interior point x can meet H in more than 2 vertices, so the
> counting argument 2·7=14<15 **only excludes cyclic hulls**. The case
> h=15 with d(H)=7 is already excluded by `H_BOUND_1082.md` (Part 3); the only
> subcase of h=15 that remains open is **d(H)=8 and H non-cyclic**.

**Proposition (corrected).** If |A|=18, with no three collinear, D(A)≤8, h=15 and
**H is cyclic** (all its vertices lie on one circle C),
then there is a contradiction.

Proof. We need 3 points of A\H, all strictly interior to
conv(H). Let Δ be the diameter of A. Its endpoints are vertices of H (the diameter
of a finite set is attained on the hull), so Δ∈D(H)⊂D(A).
Elementary lemma: if x is strictly inside conv(H) and v∈H, then
|x−v|<Δ. Indeed, x is a convex combination of at least two vertices of H
with positive weights; the strictly convex function y↦|y−v|² satisfies
|x−v|² < max_{w∈H}|w−v|² ≤ Δ² (the maximum of |w−v| over conv(H) is
attained at a vertex w, and |w−v|≤diameter(H)=Δ). Therefore **no interior
point x can realise the value Δ with any vertex of H**.

Now let x∈A\H. All distances from x to the 15 vertices of H
belong to D(A), which has at most 8 values, and none of them is Δ. This leaves
at most 7 possible values.

- If x is not the centre O of the circle C of H, each circle centred
  at x meets C in ≤2 points, so 7 values cover at most 14
  vertices of H, fewer than 15. Impossible.
- So every point of A\H would have to be O. But A\H has 3 distinct
  points and there is only one O. Contradiction. ∎

(Verified arithmetically: 2·(8−1)=14<15 in `verify_hull_n18.py`. In
general, the same argument proves that **no cyclic convex h-gon**
with h≥2d−1 can be the hull of a set of n≥h+2 points with no 3
collinear and d distances.)

## I.5 Conclusion of the attack on n=18 and what remains

Combining I.2–I.4 *(audit-corrected 2026-12-21)*:

\[
\boxed{\text{If }|A|=18,\ \text{no 3 collinear and }D(A)\le 8,\ \text{then }h\le 15,\text{ and if }h=15\text{ then }H\text{ is not cyclic},}
\]
**modulo** the classification of Altman (h=17) and Fishburn Theorem 2 (h=16).
For cyclic h=15 the obstruction is unconditional (only the diameter lemma
and circle counting on C).

**Note (2026-12-22):** `N18_GENERAL_1082.md` closes n=18 and n=19 by another route.

This argument does not close n=18: h=3,...,14 and non-cyclic h=15 (with d(H)=8) remain. Honest comments:

- **Parallel work in the same directory:** `H_BOUND_1082.md` +
  `scripts/verify_h_bound.py` (contributed by the parallel session) prove,
  modulo Altman and Fishburn, that in general one cannot have h=2d+1,
  h=2d, (h,d(H))=(2d−1,d−1) or (h,d(H))=(2d−2,d−1). For n=18,d=8:
  they exclude h=17, h=16, (h=15,d(H)=7) and (h=14,d(H)=7). Our independent
  proof of h=17 and h=16 in I.2–I.3 is self-contained (with the same
  external inputs); our obstruction in I.4 also excludes **cyclic h=15
  even when d(H)=8**. Combining both: **h≤15; if h=15
  then d(H)=8 and H is not cyclic; if h=14 then d(H)=8**.
- For **cyclic** h=14, the argument of I.4 gives: each interior point x that is not
  the circumcentre must realise exactly 7 values on the 14 vertices, each
  of them twice; therefore H must be invariant under reflection in the line
  Ox. Since there are 4 interior points and at most one is O, at least 3 are
  different from O; they cannot all be on the same line Ox (3 collinear),
  so H would have **at least 2 distinct axes of symmetry** (nontrivial
  dihedral group). For non-cyclic h=14 and for d(H)=8 in general there is no
  classification of convex 14-gons with 8 distances (Fishburn 1995 does not give it;
  only a conjecture for odd ≥9).
- For h≤13 the circle count allows 2·7=14≥h vertices, so there is no
  immediate contradiction. The “peeling” of the hull (removing H and repeating
  Altman/Fishburn on the inner layers) does not give a strong enough bound on
  global distances: the distances of different layers can
  coincide; no exclusion of h≤14 was obtained this way.
- The Ágoston–Bhowmick / isosceles inequalities for n=18,d=8 do not
  exclude any h≤14 (already seen in QWEN_NOTES: margins 180/173 against
  306). The diameter graph only contributes m_Δ≤h and the diameter degrees
  on H; with d=8>n/3 the main inequality is trivial.

---

# PART II — Objective 1: attempt at a linear improvement (1/3+c)n

## II.1 Exact defect identity

Let P be a set of n points with no three collinear, with d distinct
distances ℓ_1<⋯<ℓ_d=Δ. For p∈P and 1≤j≤d let
r_{p,j}=|{q≠p: |p−q|=ℓ_j}|. Then:
- r_{p,j} are integers ≥0; Σ_{j=1}^d r_{p,j}=n−1 for all p.
- Σ_{p,j} r_{p,j}=n(n−1).
- T:=Σ_{p,j} C(r_{p,j},2) counts isosceles triangles with a distinguished apex
  (equilateral ones three times). Each base {u,v} has its apices on the perpendicular bisector
  of uv; since no three points are collinear there are at most 2 points of P on that
  bisector, so
  \[
  T\le 2\binom n2=n(n-1).
  \]
  We define the bisector defect D_T:=n(n−1)−T≥0.
- Let Q:=Σ_{p,j} r_{p,j}². Then Q=2T+n(n−1)=3n(n−1)−2D_T.
- For each integer r we have exactly
  \[
  r^2=7r-12+(r-3)(r-4),\quad (r-3)(r-4)\ge0,
  \]
  and for the diameter degrees a_p:=r_{p,d}:
  \[
  a_p^2-7a_p=(a_p-2)(a_p-3)-2a_p-6,\quad (a_p-2)(a_p-3)\ge0.
  \]
- Let m_Δ be the number of pairs at distance Δ, H the convex hull, h=|H|.
  All endpoints of a diameter are in H (if |p−q|=Δ, the disc with
  centre q and radius Δ contains P and its tangent at p supports P), and
  Σ_{p∈H} a_p=2m_Δ (a_p=0 outside H).

We define the nonnegative defects
\[
S_r:=\sum_{p\in P}\sum_{j=1}^{d-1}(r_{p,j}-3)(r_{p,j}-4)\ge0,
\]
\[
S_a:=\sum_{p\in H}(a_p-2)(a_p-3)\ge0,
\]
\[
F:=2D_T+S_a+S_r\ge0.
\]

**Lemma 1 (exact defect identity).**
\[
\boxed{F=4n(3d-n)-8n+4m_\Delta+6h.}
\]

Line-by-line proof:
\[
\begin{aligned}
Q&=\sum_{p\in P}\Big[a_p^2+\sum_{j<d}r_{p,j}^2\Big]\\
&=\sum_{p\in P}\Big[a_p^2+7(n-1-a_p)-12(d-1)
  +\sum_{j<d}(r_{p,j}-3)(r_{p,j}-4)\Big]\\
&=7n(n-1)-12n(d-1)+\sum_{p\in P}(a_p^2-7a_p)+S_r\\
&=7n(n-1)-12n(d-1)-4m_\Delta-6h+S_a+S_r.
\end{aligned}
\]
The last step uses Σ_{p∈H}a_p=2m_Δ and that only the p∈H have a_p≠0,
applying a_p²−7a_p=(a_p−2)(a_p−3)−2a_p−6 term by term on H.
On the other hand Q=3n(n−1)−2D_T. Equating:
\[
3n(n-1)-2D_T=7n(n-1)-12n(d-1)-4m_\Delta-6h+S_a+S_r,
\]
hence
\[
2D_T+S_a+S_r=-4n(n-1)+12n(d-1)+4m_\Delta+6h
=4n(3d-n)-8n+4m_\Delta+6h.
\]
∎

Immediate consequence (the Ágoston–Bhowmick proof): since F≥0,
\[
6h+4m_\Delta\ \ge\ 4n(n-3d+2). \tag{1}
\]
The planar diameter theorem on H gives m_Δ≤h, so 10h≥6h+4m_Δ≥4n(n−3d+2).
Together with Altman h≤2d+1 this recovers exactly their theorem (d≥⌊n/3⌋+1).
(All of this is verified in `stability_audit.py`.)

## II.2 Exact equivalence with a quadratic defect

**Proposition 2.** Let α>0, β≥0. If for every P with no three collinear and
n large we have
\[
F(P)\ \ge\ \alpha n^2-\beta n, \tag{D}
\]
then
\[
D(P)=d\ \ge\ \Big(\frac13+\frac{\alpha}{12}\Big)n-O(1).
\]
Conversely, if D(P)≥(1/3+c)n for all large n, then
F(P)≥12c n²−8n=Ω(n²).

Proof. From the identity, m_Δ≤h and Altman h≤2d+1:
\[
F=4n(3d-n)-8n+4m_\Delta+6h
\le 4n(3d-n)-8n+10h
\le 4n(3d-n)-8n+10(2d+1).
\]
That is,
\[
F\le 12n(d-n/3)+20d-8n+10. \tag{2}
\]
Comparing (D) with (2):
\[
\alpha n^2-\beta n \le 12n(d-n/3)+20d-8n+10,
\]
and since d≤n,
\[
12n(d-n/3)\ge \alpha n^2-(\beta+20-8)n-10,
\]
so
\[
d-\frac n3\ge \frac{\alpha}{12}n-O(1),
\]
i.e. d≥(1/3+α/12)n−O(1). Conversely, if d≥(1/3+c)n, the identity gives
F=4n(3d−n)−8n+4m_Δ+6h≥12c n²−8n (since m_Δ,h>0). ∎

**Logical conclusion:** proving a linear improvement (with a constant) is
**exactly equivalent** to proving the

> **Quadratic Defect Lemma (LDC):** there exists α>0 such that, for every
> set P of n points with no three collinear,
> F(P)=2D_T+S_a+S_r ≥ α n² − O(n).

No algebraic manipulation of the counting identities can give
α>0: F is the exact slack; new geometry is needed. What follows explains
what can and cannot be obtained from stability and where the
exact gap is.

## II.3 Quantitative stability of the proof (explicit constants)

Let d=(1/3+ε)n (ε>0 fixed and small). By (2):
\[
F\le 12\varepsilon n^2+\Big(20\varepsilon-\frac43\Big)n+10. \tag{3}
\]
From F=2D_T+S_a+S_r, with each term ≥0:

- **Bisector defect.** D_T≤F/2≤6εn²+O(n). Each base with <2 apices
  contributes 1 or 2 to D_T; therefore the fraction of pairs {u,v} whose bisector
  does NOT contain exactly 2 points of P is
  \[
  \le \frac{D_T}{\binom n2}\le 12\varepsilon+O(1/n).
  \]
  Equivalently, at least a fraction 1−12ε−O(1/n) of the C(n,2)
  bisectors contains exactly two points of P.
- **Degree defect.** S_r≤F≤12εn²+O(n). Each entry (p,j), j<d, with
  r_{p,j}∉{3,4} contributes at least 2 to S_r ((r−3)(r−4) equals 12,6,2,0,0,2,6,...).
  The total number of entries is n(d−1)≈n²/3, so the fraction of pairs
  (p,j) with r_{p,j}=3 or 4 is at least
  \[
  1-18\varepsilon-O(1/n).
  \]
  In particular, for 1−O(ε) of the entries, each point sees 3 or 4 points at
  each global non-diametral distance.
- **Hull and interior.** Altman h≤2d+1=(2/3+2ε)n+1, so
  \[
  |P\setminus H|=n-h\ge \Big(\frac13-2\varepsilon\Big)n-1. \tag{4}
  \]
  Moreover S_a≤F=O(εn²)+O(n). This bounds Σ_{p∈H}(a_p−2)(a_p−3), but it does not
  force most diameter degrees on H to be 2 or 3, because H has only O(n) points.
- **Diameter.** The interior points are not endpoints of a diameter
  (a_p=0). The diameter graph has m_Δ≤h edges (planar diameter
  theorem). The bound of Vesztergombi (1987) for the second largest distance is
  m_2≤3n/2, i.e. average degree ≤3 in the second-distance graph.

These are exactly the stability claims of the statement, now
with explicit constants (12,18,...). On their own they do not contradict anything for
fixed small ε: (3) allows O(εn²) defect.

## II.4 Why the naive routes fail (exact counterexamples)

### (a) T close to its maximum does not give quadratic defect

The regular polygon with m sides (m odd≥5) together with its centre gives a
set P of n=m+1 points with no three collinear (the axis through a vertex does not
contain another opposite vertex because m is odd; the radius is not a chord
because m is not divisible by 6). It has:
- d=(m+1)/2=n/2 distances;
- T=m(m−1)=n(n−1)−2(n−1), so **D_T=2(n−1)=O(n)**;
- S_r=2m²+2m−6=Ω(n²) (the centre contributes one class of size m and the
  vertices do not see all the classes);
- S_a=0, F=2m²+6m−6=Ω(n²).

Verified exactly in `stability_audit.py` for all odd m with 5≤m<100.
Conclusion: **it is false** that T≤n(n−1)−c n² for every set with no three
collinear; in fact D_T=o(n²) is possible for infinitely many n. Therefore
Kelly's problem (“when does every bisector contain 2 points?”) and a
possible quadratic gap in T **are not enough**; one must also use S_r (or
S_a).

### (b) H8: exact maximum T with large S_r

The Harborth configuration H8 (8 points: square + 4 equilateral
apices) has no three collinear and satisfies **T=n(n−1)=56** (every
bisector of a pair contains exactly two points of P), D_T=0. But its
degree rows (d=4, diameter column=4th) are
\[
(4,1,2,0)^4,\qquad (2,0,4,1)^4,
\]
hence S_r=88, S_a=8, **F=96=1.5 n²** (verified exactly in
`stability_audit.py`, and the identity 96=4·8·(12−8)−64+8+24 holds).
H8 is the 8-point exception of Erdős–Purdy/Kelly; it is not meaningful
near n/3 (d=4>n/3) and its defect F is quadratic because of S_r.

### (c) Vesztergombi's interior degree 2 lemma: care with the 2-core

The known structural lemma for the second-distance graph (Vesztergombi
1987; we do not reproduce its proof here, it is external literature) says that after
iteratively deleting vertices of degree ≤1, in the 2-core every interior
point has degree exactly 2, and the exterior degrees are bounded.
It cannot be used without the 2-core hypothesis: the 4-point set
“equilateral triangle + centre” (no three collinear) has an interior
point of degree 3 in the second-distance graph (the centre is at
distance r from the three vertices, and the vertices are at √3r>r from each other;
the centre is the only interior point). In that example the exterior
vertices have degree 1, so the 2-core becomes empty; the degree 2
conclusion does not apply to the original graph.

Even granting the 2-core lemma, its effect on S_r is concentrated in a
single column (j=d−1): if all n vertices of the 2-core are interior with
degree 2, the cost in S_r is 2n=O(n), not Ω(n²). Vesztergombi's numerical
bound m_2≤3n/2 is moreover compatible with r_{p,d−1}=3 for all p
(sum 3n), which contributes 0 to S_r. Therefore the second distance on its own
does not give the LDC.

### (d) Bisectors/reflections/rhombi

Geometric translation of small D_T: for most pairs {u,v},
the bisector L_{uv} contains two points p,q∈P; the reflection in the line pq
swaps u and v and fixes p,q (a kite/rhombus with perpendicular diagonals
where one bisects the other). Conversely, each line L determined by
two points of P (no three are collinear, so there are C(n,2) lines) can
be the bisector of k_L pairs symmetric about L, with k_L≤(n−2)/2.
Counting only these incidences gives exactly T and D_T; it does not give a quadratic
bound (see (a)). Moreover the edges of the convex hull cannot be
bisectors of any pair of P (a supporting line cannot reflect a point
of P outside P), which forces “collisions” k_L≥2 or defect; H8 realises
those collisions through its axes of symmetry. Going from here to a
quantitative prohibition of almost symmetric configurations is precisely
the open quantitative Kelly problem, made worse by the need to
control S_r; no proof was obtained.

## II.5 Exact statement of the gap and honest status

What is proved in this session (without citing HAL):
- The exact identity F=4n(3d−n)−8n+4m_Δ+6h.
- The equivalence: LDC (F≥αn²−O(n)) ⇔ linear improvement
  d≥(1/3+α/12)n−O(1).
- The explicit stability bounds of II.3.
- The counterexamples (a),(b),(c), which show that:
  1. D_T alone cannot give αn² (odd polygon+centre).
  2. Exact maximum T exists (H8) and does not imply small F.
  3. The degree 2 argument for the 2-core of the second distance only
     controls one column (O(n)), not Ω(n²), and fails without the 2-core.
- Therefore the exact point where the attempt stops is:

> **The Quadratic Defect Lemma remains to be proved**: no
> geometric/combinatorial argument was found that rules out F=o(n²). The counting
> tools (isosceles triangles, bisectors, diameter degrees) and the structure of the
> convex hull leave free abstract configurations with
> r_{p,j}∈{3,4} and almost every bisector with 2 points; ruling them out
> quantitatively requires the fine geometric part of Bhowmick's
> preprint (large subset almost on a circle + quartic angular
> majorant), which could not be consulted because of the restriction not to
> evade the HAL anti-bot and which has not been reproduced here.

Therefore no new constant c>0 is claimed for the linear bound.
The Ágoston–Bhowmick bound d≥⌊n/3⌋+1 and the literature citations of
QWEN_NOTES remain the current bounds.

## II.6 New unconditional structural lemmas on F (2026-12-21)

Although they do not yet close LDC (F ≥ αn² − O(n)) in general, the following five
exact lemmas (verified in `scripts/stability_audit.py`) constrain much
more strongly any hypothetical set P with d = (1/3 + ε)n and F ≤ 12εn² + O(n):

1. **Exact rigidity at degree 3 (improves II.3).** Since (r−3)² = (r−3)(r−4) + (r−3),
   summing over all p ∈ P and j < d:
   \[
   \sum_{p\in P}\sum_{j=1}^{d-1}(r_{p,j}-3)^2
   = S_r + n(n-3d+2) - 2m_\Delta \le 9\varepsilon n^2 + 2n.
   \]
   Therefore at least a fraction **1 − 27ε − O(1/n)** of the entries
   (p,j) with j < d satisfies **r_{p,j} = 3 exactly** (not only r ∈ {3,4}).

2. **Circle Defect Lemma.** Let C = C(O,R)
   be any circle with |P ∩ C| = cn (no 3 collinear):
   - **If O ∈ P:** r_{O,R} ≥ cn contributes directly to S_r (if R < Δ) or to S_a
     (if R = Δ; in both cases (r−2)(r−3) ≥ (r−3)(r−4) for r ≥ 3), so
     \[
     F \ge (cn - 3)(cn - 4) = c^2 n^2 - O(n).
     \]
     In particular, if d = (1/3 + ε)n, then **max_{p,j} r_{p,j} ≤ √(12ε)·n + 4**.
   - **If O ∉ P and c > 1/2:** since no 3 points are collinear, the lines through O that
     contain ≥ 2 points of P have disjoint pairs, so there are at most
     ⌊n/2⌋ such lines. Each one bisects at most ⌊cn/2⌋ pairs of Q = P ∩ C.
     Therefore at least C(cn,2) − cn²/4 = c(2c−1)n²/4 − O(n) pairs of Q have
     ≤ 1 apex in P, giving
     \[
     F \ge 2D_T \ge c\Big(c - \frac12\Big)n^2 - O(n).
     \]
     (Moreover, if c > 2/3, directly d ≥ cn/2 − 1/2 because every p ∈ P\{O}
     meets C in ≤ 2 points per distance.)
   - **Quantitative corollary:** to beat Bhowmick (1/3 + 1/4400) it would be enough
     to prove that some circle centred in P contains ≥ 0.06n points (α = 0.0036
     ⇒ α/12 = 0.0003 > 1/4400), or that some general circle contains ≥ 0.506n
     points.

3. **Identity for axes / isosceles trapezoids.** For each pair {p,q} ⊂ P
   (with no 3 collinear, the C(n,2) lines L = pq are distinct), let k_L be the
   number of pairs {u,v} ⊂ P\{p,q} whose bisector is L. Let N_0 = #{L : k_L = 0}
   and D_bad the number of pairs {u,v} with < 2 apices (D_T/2 ≤ D_bad ≤ D_T).
   Since ∑_L k_L = C(n,2) − D_bad:
   \[
   \sum_{L:\,k_L\ge 2}(k_L - 1) = N_0 - D_{\mathrm{bad}}.
   \]
   Each line with k_L ≥ 2 generates C(k_L,2) isosceles trapezoids (concyclic
   quadruples). If moreover **no 4 points are concyclic**, then k_L ∈ {0,1} for
   every line L and N_0 = D_bad.

4. **Arc lemma for large radii (R > Δ/√3).** If p ∈ P has r_{p,j} ≥ 3
   at distance R = ℓ_j > Δ/√3, then p ∉ conv(N_j(p)) (if it were in
   conv, by Carathéodory it would be in a triangle △uvw of N_j(p) with some
   central angle ≥ 2π/3, giving |u−v| ≥ √3·R > Δ, a contradiction). Therefore
   all the neighbours in N_j(p) lie in a single open arc of C(p,R) of
   angle ≤ 2 arcsin(Δ/(2R)) < 2π/3.

5. **Disc separation lemma (Empty-Slab Bisector Lemma).** If A,B ⊂ P
   fit in closed discs B(a,r_A) and B(b,r_B) with |a−b| > 3(r_A+r_B)
   (|a−b| > 2(r_A+r_B) is enough when r_A = r_B), then for all (u,v) ∈ A×B
   and all w ∈ A∪B we have |w−u| ≠ |w−v|, so L_{uv} ∩ (A∪B) = ∅. If
   A∪B = P, each pair (u,v) ∈ A×B contributes 2 to D_T, giving
   \[
   F \ge 2D_T \ge 4|A||B|.
   \]

---

# PART III — Summary of scripts and exact verifications

- `scripts/verify_hull_n18.py`: verifies in Q(ζ16), Q(ζ17), Q(ζ68)
  (1) exact palettes of R16, R17, R17−1, 8 distinct values;
  (2) 1 is not a chord in R16 or R17; 4 (diameter squared) is in R16;
  (3) multiplicities: R17 8×17 pairs; R17−1 8×15 pairs; R16 16×7+8 pairs;
  (4) exact identity (2cos(π/34))²=2+2cos(π/17);
  (5) 2·(8−1)=14<15 for h=15.
- `scripts/stability_audit.py`: verifies the degree table of H8 and
  F=96; the exact formulas for the odd polygon+centre for m<100; the
  inequality F≤12n(d−n/3)+20d−8n+10 and the linear consequence.
- `scripts/run_all_checks.py` also runs both scripts.
- Files of the parallel session in the same directory (not created here):
  `H_BOUND_1082.md`, `scripts/verify_h_bound.py`; their general hull
  results are cited in I.5.
