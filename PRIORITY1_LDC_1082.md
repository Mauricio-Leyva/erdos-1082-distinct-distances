# Priority 1 solved: conditional LDC under “no 4 concyclic” (Erdős #1082)

Date: 2026-12-21. `H_BOUND_1082.md`, `LOWER_BOUND_1082.md` §II.1–II.6 and
`rust/src/bin/min_f.rs` were not modified. Additive document.

Check script: `scripts/priority1_ldc_check.py`.
External certificate and verifier downloaded to `results/mckenna_verify/`.

---

## 0. Result

Let \(P\subset\mathbb R^2\) have \(n=|P|\) points, **with no 3 collinear and no 4
concyclic**. With the exact definitions of `LOWER_BOUND_1082.md` §II.1
(\(T,D_T,S_r,S_a,F\)), we have, for **all** \(n\ge 2\),
\[
  \boxed{\,F(P)=2D_T+S_a+S_r\ \ge\ \frac{3}{10}n^2-3000\,n\, } \tag{LDC-cond}
\]
and, as a consequence,
\[
  \boxed{\,d(P)\ \ge\ \Bigl(\frac13+\frac{1}{40}\Bigr)n-\frac{1501}{6}\, }
  \qquad(n\ge2),
\]
and, for \(n\ge10^4\),
\[
  d(P)\ \ge\ \Bigl(\frac13+\frac{1}{40}\Bigr)n-\frac56 .
\]

In particular the **Quadratic Defect Lemma conditional on “no 4
concyclic” is proved with**
\[
  \alpha=\frac{3}{10},\qquad C=3000.
\]

The proof is an exact combination of:
1. the defect identity already verified in `LOWER_BOUND_1082.md` §II.1, and
2. the computer-assisted theorem of A. McKenna (preprint 2026, DOI
   `10.5281/zenodo.23680960`):
   > If \(P\) has \(n\ge10^4\) points, with no 3 collinear and no 4 concyclic,
   > then \(d(P)>\bigl(\frac13+\frac{1}{40}\bigr)n\).

**Status:** (LDC-cond) is **PROVEN** modulo McKenna's theorem. The
algebraic implication is our own and is verified with `Fraction` in
`scripts/priority1_ldc_check.py`; McKenna's certificate (60 cases) was
reverified exactly on the local machine (`VERIFIED`, minimum gap
\(3.2604\cdot10^{-6}\), SHA-256 matching the README). McKenna's preprint is
not peer-reviewed; its Lean 4 formalisation is in the repository (we have read
the exact statement in `S4ConstantGain.lean`) but we did not rerun it
locally because `elan` has no toolchain configured. This is not a new
independent proof of McKenna's theorem, but the exact derivation of the
conditional LDC from it.

---

## 1. Derivation with explicit constants

We recall from `LOWER_BOUND_1082.md` §II.1: if \(r_{p,j}\) is the number of
points of \(P\) at the \(j\)-th distance from \(p\), \(d\) the number of
distances, \(m_\Delta\) the number of pairs at maximum distance and \(h\) the
number of vertices of the convex hull, then
\[
  F=2D_T+S_a+S_r=4n(3d-n)-8n+4m_\Delta+6h . \tag{1}
\]
Under “no 4 concyclic”, every circle centred at \(p\in P\) contains at
most 3 points of \(P\), so \(r_{p,j}\le3\) and
\[
  S_r=\sum_{j<d}\sum_{p\in P}(r_{p,j}-3)(r_{p,j}-4)\ge0,\qquad
  S_a=\sum_{p\in H}(a_p-2)(a_p-3)\ge0
\]
(\(a_p\in\mathbb Z_{\ge0}\) gives values \(6,2,0,0,2,\dots\)). Also
\(D_T\ge0\). Therefore
\[
  F(P)\ge0 . \tag{2}
\]

By McKenna's theorem, if \(n\ge10^4\),
\[
  d>\Bigl(\frac13+\frac{1}{40}\Bigr)n
  \quad\Longrightarrow\quad
  3d-n>\frac{3}{40}n .
\]
Inserting this into (1) and using \(m_\Delta\ge0,\ h\ge3\):
\[
  F=4n(3d-n)-8n+4m_\Delta+6h
   >4n\cdot\frac{3}{40}n-8n
   =\frac{3}{10}n^2-8n . \tag{3}
\]
If \(2\le n<10^4\), by (2) and since \(\frac{3}{10}n\le3000\):
\[
  F\ge0\ \ge\ \frac{3}{10}n^2-3000n . \tag{4}
\]
For \(n\ge10^4\), (3) also implies \(F>\frac{3}{10}n^2-3000n\) (since
\(3000\ge8\)). At \(n=10^4\) the right-hand side of (4) is \(0\), and (3) gives
\(F>29\,920\,000\). Therefore (LDC-cond) holds for all \(n\ge2\). \(\square\)

### Consequence for \(d\) (explicit constants)

The diameter graph in the plane has at most \(n\) edges
(Hopf–Pannwitz / Vázsonyi), so \(m_\Delta\le n\); and \(h\le n\). Then
\(4m_\Delta+6h\le10n\), and solving in (1):
\[
  12n\Bigl(d-\frac n3\Bigr)=F+8n-4m_\Delta-6h\ \ge\ F-2n .
\]
Using (LDC-cond):
\[
  d\ \ge\ \frac n3+\frac{F}{12n}-\frac16
    \ \ge\ \Bigl(\frac13+\frac{1}{40}\Bigr)n
       -\frac{3000}{12}-\frac16
    =\Bigl(\frac13+\frac{1}{40}\Bigr)n-\frac{1501}{6}.
\]
If (3) is used for \(n\ge10^4\), the loss is \(8/12+1/6=5/6\).
(McKenna directly gives the strict bound with no loss for \(n\ge10^4\).)

---

## 2. Verification performed

### 2.1 McKenna's exact verifier (rerun locally)

Command:
```
python -I results\mckenna_verify\verify_constant_gain_1_40.py results\mckenna_verify\constant-gain-1-40-K160-c60.json.gz
```
Output (summary; 60 cases):
```
verifier: delta = 1/40, n0 = 10000, xbar = 0.300400, s = 41821/50000, W = 0.300402
  chord table: 4000 cells, sup <= 0.77781
  Lemma AB side conditions: 32 thresholds OK (t_all <= lam, bands cover (e0, 2], e0 <= lam/2)
  60 cases cover [0, W]
  ...
  smallest gap = 3.2604e-06
  VERIFIED: in every case no profile satisfies the rows
```
The verifier recomputes each row from its label, checks the
side conditions (grid, chord bounds with `Fraction`/`isqrt`, bands,
cuts) and minimises the Farkas combination over the box in exact rational
arithmetic. The SHA-256 of the decompressed JSON matches the one published
in the README:
`0ce1bc6d77306573a2eccad01b75168a5faa6d6a058b91c8dcbbd0d1ce6e979a`.

### 2.2 Our own check of the constants and the derivation

Command:
```
python -I scripts\priority1_ldc_check.py
```
Output:
```
constants OK: delta=1/40, alpha=12*delta=3/10, C=3000, n0=10^4; F >= (3/10)n^2 - 3000 n for all n>=2; d-loss <= 1501/6 (all n), <= 5/6 for n>=10^4
certificate SHA-256 OK: 0ce1bc6d77306573a2eccad01b75168a5faa6d6a058b91c8dcbbd0d1ce6e979a (10379123 bytes uncompressed)
exact verifier OK: 60 cases, smallest exact gap = 3.2604e-06
PRIORITY 1 CHECKS PASSED: conditional LDC with alpha=3/10, C=3000
```

### 2.3 Audit of McKenna's document

`results/mckenna_verify/distinct-distances-general-position.tex` (and PDF)
contains the complete proof. Key points checked on reading it:
- apex identity and reduction to the distance profile (§2–§3);
- annulus \([\bar s,1]\), \(\bar s=41821/50000\), from
  \(Q=3D-n+1\), \(m_p\le12\delta+4/n\); the normalisation gives
  \(|p|^2=1-m_p\);
- same-side chord lemma (§4) and its bound by boxes;
- pair counts, apex range, averaged cap and second moment
  (§5);
- apex bands (§6) and bisector length gap (§7);
- 60-case certificate (§8), which is exactly what the exact
  verifier verifies;
- the Lean 4 formalisation (`lean/Esgk/S4ConstantGain.lean`,
  `numDistances_gt_one_third_add_kappa_image_gap`) states the same
  theorem for \(n\ge10000\).
No contradiction with our definitions of
\(F,D_T,S_r,S_a\) was found.

---

## 3. What changes for Erdős #1082 and what does not

**What is now closed (Priority 1):**
- The conditional LDC under “no 4 concyclic” is no longer a gap: it is
  (LDC-cond), with \(\alpha=3/10\), \(C=3000\).
- In fact, McKenna's theorem directly gives the linear improvement
  \(d>(1/3+1/40)n\) for \(n\ge10^4\) under “no 3 collinear and no 4
  concyclic”. Therefore the linear improvement branch under that
  hypothesis is also closed, with no need for LDC.
- The conjecture \(A_{90}\ge c n^2\) is still false (counterexamples with
  \(A_{90}=0\) at \(n=5,8\)) and plays no role here.

**What is NOT solved:**
- Problem #1082 Q1 allows 4 concyclic points. Priority 1 assumed
  “no 4 concyclic”; therefore **#1082 remains open**.
- The next bottleneck is **Priority 2**: reducing the general
  case (no 3 collinear, with 4 concyclic allowed) to the case with no 4
  concyclic, or else bounding the defect directly when there are many
  concyclic quadruples (using the Circle Defect Lemma / Theorems A–C and
  “peeling” of large circles).
- The finite case \(n=18,d=8\) depended on `H_BOUND_1082.md` and on
  the cases \(h\le15\) when this was written. It was closed later, by another
  route, in `N18_GENERAL_1082.md` (it is not a consequence of McKenna, which is asymptotic
  with \(n\ge10^4\)).

---

## 4. Files

- `scripts/priority1_ldc_check.py`: exact check of constants,
  SHA-256 of the certificate and rerun of the exact verifier.
- `results/mckenna_verify/README.md`, `verify_constant_gain_1_40.py`,
  `verify_constant_gain_5_239.py`,
  `constant-gain-1-40-K160-c60.json.gz`: McKenna's material (v1.0.2).
- `results/mckenna_verify/distinct-distances-general-position.tex` and `.pdf`:
  preprint.
- `results/mckenna_verify/CheckAxioms.lean`,
  `results/mckenna_verify/S4ConstantGain.lean`: Lean statements
  downloaded for comparison (not rerun).

---

## 5. Later note (Priority 2)

See `PRIORITY2_LDC_1082.md`: the pinned distances theorem
`ErdosPinnedDistances.erdos_1987_general_position` (Lean 4.35.0, 22 modules)
gives a linear improvement **without the “no 4 concyclic” hypothesis**, and by the same
defect identity it implies the unconditional LDC
\(F(P)\ge 12\eta n^2-Cn\) with \(\eta>0\). Therefore the “no 4
concyclic” condition of this document is no longer necessary.
