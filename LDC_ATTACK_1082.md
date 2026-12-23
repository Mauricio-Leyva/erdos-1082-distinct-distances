# Attack on the Quadratic Defect Lemma (LDC) — Erdős #1082

Date: 2026-12-21. Corrected on 2026-12-22.

**Status (2026-12-22).** This is a dated log. §0–§10 describe the state before
§11 and §12, which obtain the LDC from external theorems. The case \(n=18\),
pending here, was closed later: `N18_GENERAL_1082.md` and
`N20_25_GENERAL_1082.md` prove Q1 for \(16\le n\le25\). The full conjecture is
still open.

This document is additive with respect to `LOWER_BOUND_1082.md` §II.1–II.6
(nothing there is overwritten). Verification scripts:
- `scripts/stability_audit.py` (identity, examples, Lemmas 1–5 of §II.6);
- `scripts/ldc_attack_checks.py` (new: improved conditional constants,
  implications of “no 4 concyclic”, short chord lemma on arcs,
  axis identity).

## 0. Honest summary (before §11 and §12)

- **We did not obtain** an unconditional proof of
  \(F(P)\ge \alpha n^2-O(n)\) with \(\alpha>0\).
- **Nor did we obtain** a complete conditional proof under “no 4
  concyclic” (although there the degrees are greatly reduced; see §4).
- **We did obtain** rigorous quantitative improvements of the already existing
  sufficient conditions (§2–§3) and an exact reduction of the case with no 4
  concyclic to a problem of symmetry of directions / non-bisector lines
  (§4). All with explicit verified constants.
- The **exact gap** is still the Quadratic Defect Lemma. We indicate
  the precise points where the routes of arcs, Vesztergombi,
  reflections/perpendicular bisectors and the abstract 3-regular model fail.

---

## 1. Reminder of the exact reduction

For \(P\) with \(n\) points and no three collinear, with \(d\) distances,
\(r_{p,j}\), \(T=\sum\binom{r_{p,j}}2\), \(D_T=n(n-1)-T\), \(S_r=\sum_{j<d}
(r_{p,j}-3)(r_{p,j}-4)\), \(S_a=\sum_{p\in H}(a_p-2)(a_p-3)\) and
\(F=2D_T+S_a+S_r\), we have (LOWER_BOUND §II.1)
\[
F=4n(3d-n)-8n+4m_\Delta+6h. \tag{1}
\]
If \(d=(\tfrac13+\varepsilon)n\), then
\[
F\le 12\varepsilon n^2+O(n), \tag{2}
\]
and \(d\ge(\tfrac13+\alpha/12)n-O(1)\) if \(F\ge\alpha n^2-O(n)\)
(LOWER_BOUND §II.2). Therefore **LDC** (some \(\alpha>0\)) is equivalent to the
linear improvement.

We will also use the five unconditional lemmas of LOWER_BOUND §II.6:
(L1) degree 3 rigidity; (L2) Circle Defect Lemma; (L3) axis identity;
(L4) arc lemma for \(R>\Delta/\sqrt3\); (L5) Empty-Slab Lemma.

---

## 2. PROVEN conditional theorems with explicit constants

The following results are **unconditional under the geometric hypothesis
indicated**, not under a stability hypothesis. They are obtained from (1)–(2) and from
the lemmas of §II.6. The constants are verified with `Fraction` in
`scripts/ldc_attack_checks.py`.

### Theorem A (circle centred at a point of P)

If there exist \(p\in P\) and a distance \(R\) with \(r_{p,R}\ge c n\), then
\[
F(P)\ge (cn-3)(cn-4)=c^2n^2-O(n).
\]
Therefore
\[
d(P)\ge \Big(\frac13+\frac{c^2}{12}\Big)n-O(1).
\]
To exceed \(1/3+1/4400\) it is enough that \(c^2/12>1/4400\), that is
\(c^2>3/1100\), which holds for \(c\ge 0.053\) (since
\((53/1000)^2=0.002809>3/1100=0.002727\ldots\); \(0.052\) is not enough).
This sharpens the 0.06 of §II.6.

Proof. The circle centred at \(p\in P\) of radius \(R\) contains
\(r_{p,R}=r\ge cn\) points of \(P\). If \(R=\Delta\) (the maximum distance),
its contribution is in \(S_a\): \((r-2)(r-3)\ge(r-3)(r-4)\). If \(R<\Delta\),
it is a non-diametral column and contributes directly to \(S_r\) with
\((r-3)(r-4)\). In both cases \(F\ge(r-3)(r-4)\ge(cn-3)(cn-4)\). Apply
(1)–(2). ∎

### Theorem B (general circle not centred in P) *(audit-corrected 2026-12-21)*

> **Audit correction:** The first version claimed `F ≥ c(2c−1)n² − O(n)`
> because it assumed by mistake that a line `Op` with `O ∉ P` and *one* apex `p ∈ P`
> contains two points of `P`. In reality, only the pairs with **2** apexes in
> `P` determine a line through `O` with 2 points of `P` (`≤ ⌊n/2⌋` lines). The
> remaining pairs only guarantee `≤ 1` apex (contribution `≥ 1` to `D_T`, not `2`).
> Therefore the original constant of `LOWER_BOUND_1082.md` §II.6 is kept.

Let \(C\) be a circle with \(|P\cap C|=cn\), \(c>1/2\), and let \(O\) be its
centre. If \(O\notin P\), then
\[
F(P)\ge 2D_T\ge c\Big(c-\frac12\Big)n^2-O(n); \tag{3}
\]
therefore
\[
d(P)\ge \Big(\frac13+\frac{c(c-1/2)}{12}\Big)n-O(1).
\]
To exceed \(1/3+1/4400\) it is enough that \(c(c-1/2)>3/1100\), which holds for
\(c\ge 0.506\) (since \(0.506\cdot0.006=0.003036>3/1100=0.002727\ldots\);
\(0.505\) gives \(0.002525<3/1100\)).

Proof. Let \(Q=P\cap C\), \(|Q|=cn\). For each pair \(\{u,v\}\subset Q\), its
perpendicular bisector \(L_{uv}\) passes through \(O\). If \(\{u,v\}\) has **2 apexes**
\(p,q\in P\), then \(L_{uv}=\overline{pq}\) contains \(O\) and two points of
\(P\). Since no three are collinear, the pairs \(\{p,q\}\) on lines through
\(O\) are disjoint, so there are at most \(\lfloor n/2\rfloor\) such
lines. Each one bisects at most \(\lfloor cn/2\rfloor\) pairs of \(Q\). Hence
the total number of pairs of \(Q\) with **2 apexes** in \(P\) is at most
\[
\frac n2\cdot\frac{cn}{2}=\frac{c}{4}n^2.
\]
Thus the number \(B_{\mathrm{bad}}(Q)\) of pairs of \(Q\) with **\(\le1\) apex**
in \(P\) satisfies
\[
B_{\mathrm{bad}}(Q)\ge \binom{cn}{2}-\frac c4n^2
=\frac{c(2c-1)}4n^2-O(n).
\]
Each pair with \(\le1\) apex contributes at least \(1\) to \(D_T\), hence
\(D_T\ge B_{\mathrm{bad}}(Q)\ge \frac{c(2c-1)}4n^2-O(n)\), and
\(F\ge2D_T\ge c(c-1/2)n^2-O(n)\). ∎

*(Note: if one wanted to bound \(B_0\), the lines through \(O\) with **1** point of
\(P\) can be as many as \(n\), covering up to \(n\cdot cn/2=(c/2)n^2\ge\binom{cn}{2}\)
pairs, so that count alone does not give \(B_0>0\).)*

### Theorem C (Empty-Slab)

If \(P=A\sqcup B\) with \(A\subset \overline{B(a,r_A)}\),
\(B\subset\overline{B(b,r_B)}\) and \(|a-b|>3(r_A+r_B)\) (or
\(>2(r_A+r_B)\) if \(r_A=r_B\)), then
\[
F(P)\ge 2D_T\ge 4|A||B|,
\]
hence
\[
d(P)\ge \Big(\frac13+\frac{|A||B|}{3n^2}\Big)n-O(1).
\]
In particular, if \(|A||B|>3n^2/4400\) then \(1/3+1/4400\) is exceeded; for
\(|A|=|B|=n/2\) one obtains \(c\ge1/12\).

This is lemma (L5) of §II.6, included here for the record; the bound on \(c\)
is the immediate consequence of \(\alpha=4|A||B|/n^2\) and \(c=\alpha/12\).

---

## 3. Verification of the identities used

`scripts/ldc_attack_checks.py` checks exactly:
- The constants of Theorems A–C with rational fractions
  (\(0.053^2>3/1100\), \(0.506(0.506-1/2)>3/1100\), etc.).
- \((r-3)^2=(r-3)(r-4)+(r-3)\) and
  \(\sum_{p,j<d}(r_{p,j}-3)=n(n-3d+2)-2m_\Delta\).
- That two pairs symmetric with respect to a line, except for collinearity,
  lie on the same circle (exact algebra with rationals).
- The identity \(N_0=B_{\rm bad}\) when \(k_L\in\{0,1\}\).
- The short chord lemma of §5.

---

## 4. Route 1: additional hypothesis “no 4 concyclic”

Suppose now that \(P\) has no 3 collinear **and no 4 concyclic**.

### 4.1 What is gained (PROVEN)

1. **Bounded degrees:** every circle centred at \(p\in P\) contains at most
   3 points of \(P\) (4 would be concyclic), so
   \[
   r_{p,j}\le 3\quad\text{for all }p,j.
   \]
   In particular \(S_r=\sum_{j<d}\sum_p (3-r_{p,j})(4-r_{p,j})\).
2. **Bisector lines:** for a line \(L\) determined by two points of
   \(P\), let \(k_L\) be the number of pairs of \(P\) whose perpendicular bisector is \(L\). If
   \(k_L\ge2\), there are two pairs \(\{u,v\}\), \(\{u',v'\}\) symmetric with respect to
   \(L\); the four points are concyclic (or collinear if the two chords
   are on the same perpendicular), a contradiction. Therefore
   \[
   k_L\in\{0,1\}\quad\text{for all }L.
   \]
3. **Axis identity:** with \(N_0=\#\{L:k_L=0\}\) and
   \(B_{\rm bad}=\#\{\text{base pairs with }<2\text{ apexes}\}\),
   \[
   \sum_{L:k_L\ge2}(k_L-1)=N_0-B_{\rm bad}
   \]
   reduces to \(N_0=B_{\rm bad}\); equivalently, the map
   “base pair with 2 apexes \(\mapsto\) line through its two apexes” is a
   bijection onto the lines with \(k_L=1\), and the non-bisector lines are
   exactly as many as the pairs with fewer than 2 apexes.
4. **The LDC chain still holds:** if \(F\le12\varepsilon n^2+O(n)\)
   then \(B_{\rm bad}=O(\varepsilon n^2)\) and
   \[
   \#\{L\text{ determined by }P:\ L\text{ is NOT the bisector of any pair}\}
   =O(\varepsilon n^2).
   \]

### 4.2 Why this is NOT enough (FAILED)

The abstract 3-regular model of \(K_n\) with \((n-1)/3\) colours and 2 apexes
per pair satisfies \(r_{p,j}=3\) and can be labelled so that each base pair
has a distinct “abstract” bisector (\(k_L=1\)); therefore the
constraints \(r\le3\) and \(k_L\in\{0,1\}\) **do not exclude the abstract
model**. One needs to use that the bisectors are real Euclidean
lines.

The only immediate geometric consequence obtained from \(k_L\in\{0,1\}\)
is:

> If \(F=o(n^2)\) (with no 4 concyclic), then the multiset of
> **directions** of the \(\binom n2\) lines determined by \(P\) is
> almost invariant under rotation by \(90^\circ\): each (base) pair of direction
> \(\theta\) with 2 apexes produces a line (the bisector) of direction
> \(\theta+\pi/2\), and \(k_L\le1\) makes the map almost injective and
> almost surjective except for \(O(\varepsilon n^2)\) exceptions.

Formally: if \(n_\theta\) is the number of pairs of \(P\) with direction
\(\theta\) (equal to the number of lines of direction \(\theta\), since no
three are collinear), then \(n_\theta-n_{\theta+\pi/2}\le B_{\rm bad}(\theta)\)
and, since \(\sum_\theta (n_\theta-n_{\theta+\pi/2})=0\),
\[
\sum_{\theta}\bigl|n_\theta-n_{\theta+\pi/2}\bigr|\le 2B_{\rm bad}\le 2D_T\le 12\varepsilon n^2+O(n).
\]
No elementary geometric theorem was found that prevents a set
with no 3 collinear and no 4 concyclic from having its distribution of directions almost
invariant under \(90^\circ\), with the exception of \(O(\varepsilon n^2)\) pairs.
Examples with exact symmetry of directions with `col=0, conc=0` **do exist**
for small \(n\): \(A_{90}=0\) at n=4 and n=5 (exact) and at n=8 (numerical, 105
digits). For large \(n\) the smallest known value is \(A_{90}=(7/32)n^2\)
(see the update in §10 and `A90_ANALYSIS_1082.md`). Therefore:
- no bound \(A_{90}\ge cn^2\) with \(c>0\) holds for every \(n\);
- no bound \(A_{90}\ge cn^2-O(n)\) with \(c>7/32\) holds;
- whether \(A_{90}\ge cn^2-O(n)\) holds for some \(0<c\le7/32\) is **open**.

**This is the point where the conditional route stops.**

Nor was an elementary lower bound obtained for \(N_0\) (or for the asymmetry
of directions) of order \(c n^2\): the only lines that are immediately
seen not to be bisectors are the \(h\le n\) edges of the convex
hull.

---

## 5. Route 2: large arcs, short chords and counting (partial PROVEN, does not close)

From lemma (L4) of §II.6: if \(R=\ell_j>\Delta/\sqrt3\) and \(r_{p,j}\ge3\)
(with \(p\in P\), three neighbours on the circle \(C(p,R)\)), then the neighbours
are in an open arc of angle \(<2\pi/3\) (because otherwise two of them
would have central angle \(\ge2\pi/3\) and distance \(\ge\sqrt3R>\Delta\)).

**Short chord lemma (PROVEN).** Three points on a circle of radius \(R\)
contained in an arc of angle \(<2\pi/3\) have a pair whose distance
is \(<R\).

Proof. Let \(g_1,g_2\) be the two interior angular gaps between the three
points ordered on the arc; \(g_1+g_2<2\pi/3\), hence
\(\min(g_1,g_2)<\pi/3\). The corresponding chord has length
\(2R\sin(\min(g_1,g_2)/2)<2R\sin(\pi/6)=R\). ∎

Consequence: each good entry \((p,j)\) with \(R>\Delta/\sqrt3\) and
\(r_{p,j}=3\) produces at least one pair \(\{q,r\}\subset N_j(p)\) with
\(\ell(q,r)<R\). But this **contradicts nothing**: the number of large good
entries is at most the total number of entries
\(n(d-1)\approx n^2/3\), and each pair of \(P\) admits at most 2 apexes;
in fact
\[
\#\{(p,j):r_{p,j}=3\}\cdot 1 \le 2\binom n2=n(n-1)
\]
is slack (approx. \(n^2/3\) against \(n^2\)). For this route to close
one would also have to prove that a positive fraction of the short
pairs \(\{q,r\}\) is repeated too often or that the radii \(R\) cannot
be chained; no argument of this type was found.

Moreover, if \(\ell_{d-1}\le\Delta/\sqrt3\), all the non-diametral
distances are short and (L4) applies to none of them; there is no contradiction with
the counting lemmas (the second-distance graph could be sparse,
with contribution \(O(n)\) to \(S_r\)).

---

## 6. Route 3: Vesztergombi / second distance (FAILED quantitatively)

The structural lemma on the 2-core of the second-distance graph
(Vesztergombi 1987, external literature; not reproduced here) only controls
the column \(j=d-1\). For LDC one needs a lower bound for
\[
S_r=\sum_{j=1}^{d-1}\sum_p(r_{p,j}-3)(r_{p,j}-4)\ge\alpha n^2.
\]
A single column can contribute \(O(n)\) even if it is totally pathological:
for example the second column with all \(r_{p,d-1}=0\) contributes
\(12n=O(n)\), which is negligible against \(12\varepsilon n^2\). With
stability, a fraction \(1-O(\varepsilon)\) of the \(d-1\approx n/3\)
columns is good, but the second distance can be one of the
\(O(\varepsilon n)\) bad columns; there is no structural theorem for a
good column of arbitrary rank. The example “odd regular polygon +
centre” (LOWER_BOUND §II.4(a)) shows that the quadratic defect \(F\sim2n^2\)
can come spread over columns of middle/low rank, not in the second one.

**Conclusion:** the Vesztergombi route does not give \(\alpha n^2\).

---

## 7. Route 4: reflections, kites/rhombi, symmetry of directions (FAILED)

This was already summarised in §4.2. We add the exact form of the axis identity
(PROVEN):
\[
\sum_{L: k_L\ge2}(k_L-1)=N_0-B_{\rm bad}. \tag{axis}
\]
Without “no 4 concyclic” one cannot put \(k_L\le1\): the collisions
\(k_L\ge2\) can compensate \(N_0-B_{\rm bad}\). H8 has \(T=n(n-1)\),
\(D_T=0\), \(B_{\rm bad}=0\), and realises collisions through its 8 axes of
symmetry (with 4 concyclic points in the squares). Therefore any
general proof must control simultaneously \(N_0\), the collisions
\(k_L\ge2\) and the concyclic 4-point sets; no quadratic inequality
of that type was found.

---

## 8. Verdict and exact gap

| Route | Status | What exactly is missing |
|---|---|---|
| Theorem A (centred circle, \(r\ge cn\)) | **conditional PROVEN** | Having \(r_{p,j}\ge0.053n\) |
| Theorem B (general circle, \(|P\cap C|\ge cn\), \(O\notin P\)) | **conditional PROVEN** (\(c\ge0.506\), audit-corrected) | Having such a circle |
| Theorem C (Empty-Slab) | **conditional PROVEN** | Having separation \(>3(r_A+r_B)\) |
| No 4 concyclic | **FAILED** (exact reduction) | Proving \(N_0\) or asymmetry of directions \(\ge cn^2\) |
| Large arcs / short chords | **partial PROVEN, FAILED** | The count \(n^2/3\le n^2\) is not tight |
| Vesztergombi 2nd distance | **FAILED** | It only controls one column |
| Reflections / axes | **exact reduction, FAILED** | Collisions \(k_L\ge2\) not controlled |

**With these routes alone, no \(\alpha>0\) was obtained, either unconditionally or
conditionally under “no 4 concyclic”** (§11 and §12 obtain it later from external
theorems). The only positive constants proved are the
conditional ones of Theorems A–C. The Quadratic Defect Lemma
\[
F(P)\ge\alpha n^2-O(n)
\]
was the exact gap at this point; the Euclidean geometry used so far
(perpendicular bisectors, circles, arcs, convexity, diameter lemma) does not suffice to
exclude the abstract 3-regular model.

---

## 9. Weak points to audit first

1. Theorem B uses that the lines through \(O\) with \(\ge2\) points of \(P\)
   contain exactly 2 and are disjoint; this uses no 3 collinear and \(O\notin P\).
   Verify that \(O\) cannot be a point of \(P\) in the application (if
   \(O\in P\), apply Theorem A instead).
2. In Theorem B, “pairs of Q with at least one apex” is bounded by the number
   of line-pair incidences; a pair with 2 apexes is counted twice, which
   only makes the bound stronger (the upper bound on incidences is
   still valid).
3. The case “no 4 concyclic” uses that two pairs symmetric with respect to the
   same line are concyclic unless all four are collinear; this was
   verified algebraically in `ldc_attack_checks.py`, but the reduction to
   asymmetry of directions is only a reformulation, not a proof.
4. The conditions of Theorems A–C are strong and do not follow from the
   stability of LDC with the current tools; any unconditional
   use would require first proving that one of those configurations
   exists.

---

## 10. Exploratory test of asymmetry of directions at \(90^\circ\) (2026-12-21)

Verified in `scripts/dir_asym_test.py` (`ALL 90-DEG DIRECTION ASYMMETRY CHECKS PASSED.`).
Let \(A_{90}(P) := \sum_\theta |n_\theta - n_{\theta+\pi/2}|\). Under “no 3 collinear and no 4 concyclic” we have \(A_{90}(P) \le 2B_{\rm bad} \le 2D_T \le 12\varepsilon n^2 + O(n)\).

Explicit families with no 3 collinear and no 4 concyclic:
- **`ortho4` (\(n=4\), orthocentric system):** `col=0, conc=0`, exact **`A_90 = 0`** (the 6 pairs are matched at \(90^\circ\)), but **`D_T = 12` (\(T = 0\))**.
- **2 translated and rotated copies \(S \cup (iS + v)\):** `col=0, conc=0`, `A_90 / n² = 0.5000`.
- **4 scaled copies \(S \cup (\lambda i S) \cup (-\lambda^2 S) \cup (-\lambda^3 i S)\) (`n = 4m`, \(\lambda = 1.37\)):** `col=0, conc=0`, exact **`A_90 / n² = 1/4 = 0.2500`** (`A_90 = 4m²` for `m = 2, 4, 6`), and **`D_T / n² = 0.875, 0.9375, 0.9583 → 1`**. (It requires \(\lambda \neq 1\) to avoid 4 concyclic; if the 4 ratios close the cycle, \(\lambda^4 = 1 \Rightarrow \lambda = 1\).)
- **Logarithmic spiral of 1 turn \(z_k = \lambda^k e^{i\pi k/(2M)}\) (`k=0..4M-1`):** `col=0, conc=0`, **`A_90 / n² → 1/4`** (`0.2778 → 0.2569` for `M = 3..6`), and **`D_T / n² → 1`**. *(2 turns break `no 3 col`: `z_k, z_{k+2M}, z_{k+4M}` are collinear with the origin.)*

**Conclusion (historical; corrected by the following update):**
1. No bound `A_90(P) ≥ c n²` can exceed **`c = 1/4`** (even with `no 3 col, no 4 conc`).
2. We did **NOT** find any example with `n ≥ 5`, `col=0, conc=0` and `A_90 < 0.25 n²`. If `A_90(P) ≥ c n²` were proved for every `n ≥ 5` (under `no 4 conc`), it would give `d ≥ (1/3 + c/12)n` (for `c = 1/4`: **`1/3 + 1/48 ≈ 0.354n`**, almost equal to McKenna's `1/3 + 1/40`).
3. The proof of `A_90(P) ≥ c n²` (and its generalisation without the hypothesis “no 4 concyclic”) is still open.

### Update (2026-12-21, in the light of `A90_ANALYSIS_1082.md`): the conjecture `A_90 ≥ n²/4` is FALSE

Point 2 above is **refuted**, and point 1 is sharpened (no \(c>7/32\)), by the verified results
(see `A90_ANALYSIS_1082.md` and `scripts/verify_a90.py`):
- **n=5:** there exists \(P\subset\mathbb{Z}[\sqrt5]^2\), with no 3 collinear and no 4
  concyclic, with **\(A_{90}(P)=0\)**, \(D_T=19\) (\(T=1\)), \(d=9\)
  (also verified exactly by our own independent check:
  the 10 edge vectors are matched in 5 exact perpendicular pairs).
- **n=8:** high-precision numerical solution (105+ digits, 2 exact universal
  syzygies, Jacobian of rank 12) with \(A_{90}=0\),
  \(D_T=56\) (\(T=0\)), \(d=28\). (Rigour: high precision + syzygies; a rigorous
  interval/Newton certificate or an exact minimal polynomial is missing.)
- **Infinite families:** for every \(n=4m\ge8\), \(A_{90}\le\frac14 n^2-n+4
  <\frac14 n^2\) (adjusted phase `scaled 4-fold`), and for \(n=16k\),
  \(A_{90}=\frac{7}{32}n^2=0.21875n^2<\frac14 n^2\) (\(3:1\) mixture of
  spiral windows \(\{0,1,2,3\}\) and \(\{0,1,4,5\}\)). The second family has
  \(T=0\), \(D_T=n(n-1)\), \(d=\binom n2\).
- **Logical consequence:** under “no 3 collinear, no 4 concyclic” there is no
  bound \(A_{90}(P)\ge c n^2\) with \(c>0\) valid for every \(n\), and no bound
  \(A_{90}(P)\ge c n^2-O(n)\) with \(c>7/32\). For \(0<c\le7/32\) the second
  bound is **open** (`A90_ANALYSIS_1082.md` §4), and it would still be a
  sufficient condition for the LDC in this case. The constructions with small
  \(A_{90}\) found so far have \(D_T\sim n^2\) (almost no isosceles triangle),
  so they **do not threaten the LDC**: in them \(A_{90}\) is small because
  \(T\) is destroyed, not because \(F\) is reduced. When this was written, the
  proof of LDC (and of \(D_T\ge c n^2-O(n)\)) was still open; see §11.

---

## 11. Update (2026-12-21): Priority 1 resolved

See `PRIORITY1_LDC_1082.md` and `scripts/priority1_ldc_check.py`.

- **Conditional LDC under “no 3 collinear and no 4 concyclic” PROVEN:**
  using the exact identity \(F=4n(3d-n)-8n+4m_\Delta+6h\) and the
  computer-assisted theorem of A. McKenna (preprint 2026,
  DOI `10.5281/zenodo.23680960`: \(d>(\frac13+\frac1{40})n\) for
  \(n\ge10^4\) in general position), one obtains
  \[
    F(P)\ge \frac{3}{10}n^2-3000n\qquad\text{for all }n\ge2,
  \]
  that is \(\alpha=3/10,\ C=3000\). McKenna's Farkas certificate with 60 cases
  was reverified exactly locally (`VERIFIED`, minimum gap
  \(3.2604\cdot10^{-6}\)); the SHA-256 matches the published one.
- **The general case of #1082 is still open** (it allows 4 concyclic):
  it needs Priority 2 (reduction to the case with no 4 concyclic or control
  of concyclic quadruples; done in §12) and, for \(n=18\), the hull analysis of
  `H_BOUND_1082.md` (no longer needed: `N18_GENERAL_1082.md` closes \(n=18\)
  by another route).

---

## 12. Update (2026-12-21): Priority 2 resolved (unconditional LDC)

See `PRIORITY2_LDC_1082.md` and `scripts/priority2_audit.py`.

- **The unconditional LDC (with no hypothesis on concyclic points) is
  proved** using the pinned distances theorem
  `ErdosPinnedDistances.erdos_1987_general_position` (Solved Conjectures /
  Cinna Davis, verified in Lean 4.35.0, 22 modules, standard axioms):
  there exist \(\eta>0,N\) such that, if \(P\) has \(n\ge N\) points and **no
  three are collinear** (concyclic points are allowed), then
  \[
    \exists x\in P:\ d_P(x)>\Bigl(\frac13+\eta\Bigr)n
    \quad\Longrightarrow\quad
    d(P)>\Bigl(\frac13+\eta\Bigr)n.
  \]
  With the identity \(F=4n(3d-n)-8n+4m_\Delta+6h\) one obtains
  \[
    F(P)\ge 12\eta\,n^2-C\,n\qquad(C=\max\{8,12\eta N\}),
  \]
  that is \(\alpha=12\eta>0\), without the condition “no 4 concyclic”.
- Therefore **the reduction of Priority 2 to the case with no 4
  concyclic is not needed**: the external theorem gives directly the unconditional
  linear improvement (non-explicit constant \(\eta>0\)).
- **#1082 is still open**: the bound obtained is \((\frac13+\eta)n\), not
  \(\lfloor n/2\rfloor\). The case \(n=18\), pending when this was written, was
  closed later by `N18_GENERAL_1082.md`.
- Local evidence: 22/22 Lean modules with SHA-256 equal to the receipt
  `general_position_receipt.json`, without `sorry`/`axiom`/`native_decide`;
  `python -I scripts\priority2_audit.py` passes; see `PRIORITY2_LDC_1082.md`
  for the local Lean output and the summary of the proof.
