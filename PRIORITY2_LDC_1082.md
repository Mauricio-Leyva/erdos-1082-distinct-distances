# Priority 2 solved: unconditional LDC and linear improvement without “no 4 concyclic”

Date: 2026-12-21. Additive document.

Audit script: `scripts/priority2_audit.py`.
Downloaded material: `results/pinned_distance_audit/` and the 22 Lean modules
in `lean/` (copy of the 22-module closure from `solved-conjectures`).

---

## 0. Result

Priority 2 is solved **in a stronger form than the reduction to the
case with no 4 concyclic**: no reduction is needed; there is a
Lean-verified proof of an unconditional linear improvement for sets with **no three
collinear** (with as many concyclic points as one likes).

> **Theorem (Davis / Solved Conjectures, `erdos_1987_general_position`).**
> There exist absolute constants \(\eta>0\) and \(N\) such that, for every
> finite \(P\subset\mathbb R^2\) with \(n=|P|\ge N\) and **no three collinear
> points** (with no restriction on concyclic points),
> \[
>   \sum_{x\in P} d_P(x) > \Bigl(\frac13+\eta\Bigr)n^2,
>   \qquad
>   \exists\,x\in P:\ d_P(x)>\Bigl(\frac13+\eta\Bigr)n,
> \]
> where \(d_P(x)=|\{|x-y|:y\in P\setminus\{x\}\}|\).

Since \(d(P)\ge d_P(x)\) for all \(x\in P\), we obtain immediately
\[
  \boxed{\ d(P)>\Bigl(\frac13+\eta\Bigr)n\quad(n\ge N)\ }
\]
**without the hypothesis “no 4 concyclic”**. Moreover, inserting this in the
exact defect identity gives the **unconditional LDC**:
\[
  \boxed{\ F(P)=2D_T+S_a+S_r\ \ge\ 12\eta\,n^2-C\,n
  \qquad\text{for all }n\ge2,\ }
  \tag{LDC}
\]
with \(C=\max\{8,\,12\eta N\}\) (positive constants, possibly not
explicit). In particular, there is no longer any conditional hypothesis in the LDC.

**Status:** the pinned distances theorem is verified in Lean 4
(`ErdosPinnedDistances.erdos_1987_general_position`, 22 modules, standard
axioms `propext`, `Classical.choice`, `Quot.sound`). The implication to (LDC)
is exact algebra and is checked in `scripts/priority2_audit.py`. The
paper has not passed external review (the repository itself states this);
the constants \(\eta,N\) are not explicit. The proof is by an external
team (Cinna Davis / Solved Conjectures); here it is audited and translated into
our definitions.

---

## 1. Exact consequence for our definitions

Recall the exact identity of `LOWER_BOUND_1082.md` §II.1, valid for
every \(P\) with no three collinear (it requires nothing about circles):
\[
  F(P)=2D_T+S_a+S_r
      =4n(3d-n)-8n+4m_\Delta+6h. \tag{1}
\]

By the theorem, for \(n\ge N\),
\[
  d(P)\ge d_P(x)>\Bigl(\frac13+\eta\Bigr)n
  \quad\Longrightarrow\quad
  3d(P)-n>3\eta n .
\]
Inserting in (1), and using \(m_\Delta,h\ge0\),
\[
  F(P)>4n\cdot 3\eta n-8n
      =12\eta\,n^2-8n. \tag{2}
\]
For \(2\le n<N\) we have \(F(P)\ge0\): indeed, under “no 3
collinear” each pair has at most 2 apexes, so \(T\le2\binom n2=n(n-1)\)
and \(D_T=n(n-1)-T\ge0\); and \((r-3)(r-4)\ge0\) for every integer \(r\ge0\), so
\(S_r,S_a\ge0\). Hence, taking \(C=\max\{8,12\eta N\}\),
\[
  F(P)\ge 12\eta\,n^2-Cn
\]
for all \(n\ge2\). This is (LDC) with
\[
  \alpha=12\eta>0,\qquad C=\max\{8,12\eta N\}.
\]
By the equivalence of `LOWER_BOUND_1082.md` §II.2, also
\[
  d(P)\ge\Bigl(\frac13+\eta\Bigr)n-O(1).
\]

---

## 2. Audit of the proof of the theorem

The written proof is in `results/pinned_distance_audit/PROOF.md`
(12 KB, self-contained) and its independent review in `REVIEW.md`. Summary
of the verified steps:

1. **Double counting of radius classes.** For each pin \(x\in P\) and each occupied
   radius \(r>0\), let \(t=t(x,r)=|\{y\in P\setminus\{x\}:|x-y|=r\}|\).
   Then
   \[
     \sum t=n(n-1),\qquad \sum t(t-1)\le 2n(n-1),
   \]
   because the pins equidistant from an ordered pair \((y_1,y_2)\) lie on
   the perpendicular bisector and no 3 are collinear (at most 2). Hence
   \[
     0\le \sum(t-3)^2
       =\sum t(t-1)-5\sum t+9\sum_{x\in P}d_P(x)
       \le 9\sum_{x\in P}d_P(x)-3n(n-1). \tag{3}
   \]
   If one attempts a counterexample with \(\sum_x d_P(x)\le(1/3+o(1))n^2\),
   (3) gives \(\sum(t-3)^2=o(n^2)\). Since \(t\le4(t-3)^2\) for every positive
   integer \(t\ne3\), the number \(E\) of ordered pairs (pin, base) outside
   classes of size 3 is \(o(n^2)\).

2. **Good quadruples and marginals.** Ordered good quadruple:
   \((x;y_1,y_2,y_3)\) with \(x\) the pin and \(\{y_1,y_2,y_3\}\) exactly the
   radius class of \(x\). There are \(Q=2(n(n-1)-E)=2n^2-o(n^2)\). For
   any of the 6 projections to two coordinates, each pair has at
   most 2 completions. Hence, if \(q_n\) is the uniform law on the
   good quadruples and \(s_n\) the uniform empirical measure on \(P\), each
   two-dimensional marginal of \(q_n\) is at total variation distance
   \(o(1)\) from \(s_n\otimes s_n\).

3. **Minimal disc and compact limit.** Let \(B\) be a closed disc of minimum
   radius containing at least \(2n/3\) points; by similarity, \(B\) is the
   unit disc. Let \(A=P\setminus 3B\). The triangle inequality prevents
   the pin and another base from both being in \(B\) when one base is in \(A\).
   Counting good quadruples gives \(n|A|\le3(n+E)\), so
   \(|A|=o(n)\). We keep the points in \(3B\) and the good quadruples with
   all their coordinates in \(3B\); \(o(n^2)\) quadruples are lost. Moreover,
   by minimality of \(B\), every open disc of radius \(1/2\) has mass
   \(s_n\le3/4\). Passing to a weak subsequence, we obtain limit
   measures \(\mu\) (compact support \(K\subset3B\)) and \(q\) on \((3B)^4\), with
   all the two-dimensional marginals of \(q\) equal to \(\mu\otimes\mu\),
   and with the closed relation \(|X-Y_1|=|X-Y_2|=|X-Y_3|\). Moreover \(K\) is not
   a point.

4. **Distinct bases and support obstructions.** Since the marginals are
   \(\mu\otimes\mu\), collisions between bases only occur on the diagonal
   event \(X=Y_1\), which forces all four coordinates to be equal. Thus, if
   \(X\ne Y_1\), the three bases are distinct almost surely.
   - If \(K\) were finite, for every distinct pair \(x,y\in K\) the pin \(x\)
     would have at least 3 points of \(K\) at distance \(|x-y|\); in particular
     every endpoint of a diameter would have degree \(\ge3\) in the diameter
     graph, impossible in the plane (elementary diameter lemma).
   - If \(K\) were contained in a circle (together with its centre), a
     circle centred at \(x\) meets the supporting circle in at most 2
     points, except in the case of the centre, which also forces finite support.
   - If \(K\) were contained in a line, a circle centred at a pin \(x\in K\) would
     meet that line in at most 2 points, so there could not be three distinct
     bases, although \(X\ne Y_1\) has positive probability.

   Hence \(K\) is infinite and is contained neither in a line nor in a circle
   together with its centre.

5. **Lift to the paraboloid and normality.** Let
   \(F(y)=(y_1,y_2,\|y\|^2)\), \(m=\mathbb E_\mu F(Y)\),
   \(\Sigma=\operatorname{Cov}_\mu F(Y)\). If \(\Sigma\) were singular, \(K\)
   would lie on a line or a circle, already excluded; so \(\Sigma\succ0\).
   With \(G=T^{-1}(F-m)\), \(T=\Sigma^{1/2}\), and
   \(a_x=(-2x_1,-2x_2,1)\), we have
   \(a_x\cdot F(y)=\|y-x\|^2-\|x\|^2\); the equality of distances makes
   \(G(Y_1),G(Y_2),G(Y_3)\) have the same projection onto
   \(e_X=Ta_X/\|Ta_X\|\). For \(U=(G(Y_1)+G(Y_2)+G(Y_3))/3\):
   \[
     \mathbb E\|U\|^2=1,\qquad
     \mathbb E(U\cdot e_X)^2=1.
   \]
   The second equality uses that \(U\cdot e_X=G(Y_1)\cdot e_X\), that \(X\) is
   independent of \(Y_1\) and that \(\operatorname{Cov}G(Y_1)=I\). Since
   \((U\cdot e_X)^2\le\|U\|^2\), equality holds almost surely:
   \(U\parallel e_X\). Passing to the diagonal limit
   \(X,Y_1,Y_2,Y_3\to x\in K\) (possible because \(\mu\) gives positive mass to
   every neighbourhood of \(x\)), we get
   \[
     \Sigma^{-1}(F(x)-m)\parallel a_x
     \quad\Longleftrightarrow\quad
     \nabla q(x)=0,\qquad
     q(x)=(F(x)-m)^{\mathsf T}\Sigma^{-1}(F(x)-m).
   \]
   That is, every \(x\in K\) is a critical point of \(q\).

6. **Classification of the critical points of \(q\).** The leading term
   of \(q\) is \(a\|x\|^4\) with \(a>0\) and the cubic one is \((b\cdot x)\|x\|^2\).
   After translating to eliminate the cubic term and normalising, the critical
   equations are
   \[
     (s-b)x+my=u,\qquad mx+(s-c)y=v,\qquad s=x^2+y^2.
   \]
   With \(D(s)=(s-b)(s-c)-m^2\), every critical point satisfies
   \[
     sD(s)^2-(u(s-c)-mv)^2-(v(s-b)-mu)^2=0.
   \]
   The left-hand side is a monic polynomial of degree 5 in \(s\); hence
   there are finitely many values of \(s\), and for each one the intersection of
   two lines with the circle \(x^2+y^2=s\) gives at most 2 points, except in the
   rank 0 case (\(m=0,b=c,u=v=0\)), in which the critical locus is a
   circle (plus its centre). Thus the set of critical points is finite or
   is contained in a circle together with its centre: a contradiction with
   step 4. Hence the counterexample sequence does not exist and the theorem holds.

The algebraic steps 1 and 6 are checked exactly in
`scripts/priority2_audit.py`.

---

## 3. Verification run

### 3.1 Audit of sources and algebra

Command:
```
python -I scripts\priority2_audit.py
```
Output:
```
sources OK: 22/22 SHA-256 match receipt; no sorry/axiom/native_decide; endpoints present
counting algebra OK: (t-3)^2 = t(t-1)-5t+9; t <= 4(t-3)^2 for 1<=t<20000, t!=3
quartic elimination OK: monic degree-5 polynomial; identity verified on rational samples
LDC implication OK: F >= 12*eta*n^2 - C*n, C=max(8,12*eta*N), all n>=2
PRIORITY 2 AUDIT PASSED (source, algebra, implication)
```
The receipt `results/pinned_distance_audit/general_position_receipt.json`
(commit `7ab4f7d87840`) declares `status: PASS`, 22 modules, 270
declarations (216 theorems) and allowed axioms `propext`,
`Classical.choice`, `Quot.sound`. The 22 downloaded Lean files have
SHA-256 identical to the receipt.

The finite checker included in the repository was also run:
```
python -I results\pinned_distance_audit\verify_finite.py
```
Output:
```
4 x 4 grid, all subsets of size at least three with no collinear triple
  sets: 4675
  sets with triple classes: 736
  ordered quadruples: 4944
  diameter triples: 0
Two additional examples, including concentric classes of sizes 8 and 3
  ordered quadruples: 12
  diameter triples: 1
```

### 3.2 Local Lean verification

See section 4 (local rebuild with Lean 4.35.0 completed successfully).

---

## 4. Result of the local Lean check

The official toolchain `leanprover/lean4:v4.35.0` was used and the 22-module closure of the theorem was rebuilt
(with Mathlib v4.35.0, revision `56a005855e`).

Command:
```
lake build Conjectures.ErdosPinnedDistance
```
Result (`results/lean_build_priority2.log`):
```
✔ [3617/3617] Built Conjectures.ErdosPinnedDistance (15s)
Build completed successfully (3617 jobs).
lake build exit 0
```
Only Mathlib import warnings appear; there are no errors.

Check of axioms and exact statement (from `lean/`,
`CheckErdosPinned.lean`):
```
lake env lean -DwarningAsError=true CheckErdosPinned.lean
```
Output (`results/lean_check_priority2.log`):
```
'ErdosPinnedDistances.erdos_1987_general_position' depends on axioms: [propext, Classical.choice, Quot.sound]
ErdosPinnedDistances.erdos_1987_general_position : ∃ η N,
  0 < η ∧
    ∀ (P : Finset ErdosPinnedDistances.Plane),
      N ≤ P.card →
        ErdosPinnedDistances.NoThreeCollinear P →
          (1 / 3 + η) * ↑P.card ^ 2 < ∑ x ∈ P, ↑(ErdosPinnedDistances.pinnedCount P x) ∧
            ∃ x ∈ P, (1 / 3 + η) * ↑P.card < ↑(ErdosPinnedDistances.pinnedCount P x)
```
The quantified statement does not contain `NoFourCocircular`; only
`NoThreeCollinear P`. The only axioms are the three standard Lean ones;
there is no `sorry`, `admit`, `native_decide` or custom axiom in the 22
modules.

---

## 5. What changes for Erdős #1082 and what does not

**What is now closed:**
- Priority 2 is no longer a gap: the **unconditional LDC** (LDC) holds for
  every set with no three collinear, with no hypothesis at all on concyclic
  points.
- The **unconditional** linear improvement \(d(P)>(1/3+\eta)n\) for \(n\ge N\)
  is proved (with \(\eta>0\) absolute, not explicit).
- The reduction to the case with no 4 concyclic is no longer necessary; the
  pinned distances theorem proves the general case directly.

**What is NOT solved:**
- Erdős #1082 asks for \(d(P)\ge\lfloor n/2\rfloor\), far above
  \((1/3+\eta)n\). The theorem does not give a numerical constant and does not reach
  \(n/2\).
- The finite case \(n=18,d=8\) does not follow from this theorem either. It was
  open when this was written and was closed later in `N18_GENERAL_1082.md`.
- No explicit constant \(\eta\) is obtained from the proof (the proof gives
  existence by contradiction/compactness).

---

## 6. Files

- `scripts/priority2_audit.py`: audit of hashes, algebra and deduction.
- `results/pinned_distance_audit/`: `PROOF.md`, `REVIEW.md`, `README.md`,
  `FORMALIZATION.md`, `AUDIT.md`, receipt and `TargetAudit.lean`, downloaded.
- `lean/`: 22 modules from `1337isnot1337/solved-conjectures` (commit
  `7ab4f7d87840`, MIT licence in `lean/LICENSE-solved-conjectures`), with
  `lakefile.toml`, `lake-manifest.json`, `lean-toolchain` (Lean 4.35.0) and
  `CheckErdosPinned.lean`. The SHA-256 hashes match the receipt.
- `results/lean_build_priority2.log`: output of `lake build
  Conjectures.ErdosPinnedDistance` (exit 0, 3617 jobs).
- `results/lean_check_priority2.log`: output of
  `lake env lean ... CheckErdosPinned.lean` with `#print axioms` and `#check`.
- `results/pinned_distance_audit/verify_finite.py` and its output (4x4 grid,
  4675 sets, 4944 ordered quadruples).
