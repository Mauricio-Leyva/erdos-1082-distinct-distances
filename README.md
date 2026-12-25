# Distinct Distances with No Three Collinear — Defect Identity, Hull Reduction, and Linear-Improvement Bounds for Erdos Problem #1082

A verified partial result on [Erdos Problem #1082](https://www.erdosproblems.com/1082).

> **Problem #1082.** Let $P \subset \mathbb{R}^2$ be a set of $n$ points with **no three collinear**.
> - **Q1 (open):** Does $P$ determine at least $\lfloor n/2\rfloor$ distinct distances?
> - **Q2 (disproved):** Must there be a single point determining at least $\lfloor n/2\rfloor$ distinct distances? (No: Harborth's 8-point set, Xichuan's 42-point set, and a family for infinitely many $n$ in [`SINGLE_POINT_1082.md`](SINGLE_POINT_1082.md), preceded by Yifan Guo, Zenodo record `24564247`, 26 November 2026.)

> **Review status:** Rated **`PARTIAL`** by *Erdős Problem a Day* (reference `m5n27b`, 2026-12-25): [erdosproblemaday.com/submission/m5n27b](https://erdosproblemaday.com/submission/m5n27b). The reviewer verified the $4/11$ certificates and checked the Q2 family numerically for $n = 8, 16, 32$; the computations behind $n \le 25$ were not rerun. The reviewer also noted prior credit for the Q2 family (Yifan Guo, Zenodo `24564247`, 26 November 2026) and that the odd-equality statement for $n \le 15$ follows from known classifications (as noted in the table below).

The full conjecture Q1 remains **open**. This repository collects the verified partial results obtained up to 2026-12-23: an exact defect identity and its stability consequences, a computer-assisted proof of Q1 for $16\le n\le25$, the refutation of the $A_{90}$ route, and — most importantly — the resolution of both Priority 1 and Priority 2 of the linear-improvement program:

1. **Conditional linear improvement / LDC under no four concyclic** (explicit constants, via McKenna's exact certificate).
2. **Unconditional LDC and linear improvement** $d(P) > (1/3+\eta)n$ for all large sets with no three collinear, with **no restriction on concyclic points** (via a Lean-4-verified pinned-distance theorem).

---

## Main Results at a Glance

| Item | Status |
| --- | --- |
| Exact defect identity $F = 4n(3d-n)-8n+4m_\Delta+6h$ | **PROVEN** (unconditional, no three collinear) |
| Equivalence: LDC $F \ge \alpha n^2-O(n)$ $\iff$ linear improvement $d \ge (1/3+\alpha/12)n-O(1)$ | **PROVEN** |
| Conditional LDC under no four concyclic | **PROVEN**: $F \ge \frac{3}{10}n^2-3000n$ (Priority 1) |
| Unconditional LDC (no four-concyclic hypothesis removed) | **PROVEN**: $F \ge 12\eta n^2-Cn$, $\eta>0$ non-explicit (Priority 2) |
| Global lower bound $d(P) > (1/3+\eta)n$ for $n\ge N$, no three collinear | **PROVEN** (external Lean 4 theorem, independently rebuilt locally) |
| Pinned-distance bound $\sum_x d_P(x) > (1/3+\eta)n^2$ | **PROVEN** (same theorem) |
| Exact $A_{90} \ge n^2/4$ conjecture | **FALSE** (exact $n=5$ witness with $A_{90}=0$; infinite families) |
| Exact $\min D(P)=\lfloor n/2\rfloor$ for $n\le 15$ | Known literature |
| The same for $n\le23$ | Claimed by [Puniru (2026)](https://github.com/Puniru01/erdos-1082-note), computer-assisted, not reviewed. Proved here independently for $16\le n\le23$ |
| $n=16,17$: $\min D(P)=\lfloor n/2\rfloor$ | **PROVEN**, computer-assisted ([`N18_GENERAL_1082.md`](N18_GENERAL_1082.md)); earlier also modulo Amit–Claude (`hexagon:2610.00534v3`) + exact checks |
| Q1 for sets with rotational symmetry of order $k\ge17\sqrt n$ | **PROVEN** modulo Beukers–Smyth ([`SYMMETRY_THEOREM_1082.md`](SYMMETRY_THEOREM_1082.md)) |
| Q1 for at most 3 rotation orbits, $n\ge18$; hence an 18-point counterexample has rotational symmetry of order $\le3$ | **PROVEN** (hand proof for large $k$, exhaustive floating-point computation for small $k$) |
| $n=18,19$: a counterexample has **no rotational symmetry** (orders 2 and 3 excluded) | **PROVEN**, computer-assisted with exact integer arithmetic ([`N18_SYMMETRY_1082.md`](N18_SYMMETRY_1082.md)) |
| **$n=18$ and $n=19$**: at least 9 distances, so Q1 holds | **PROVEN**, computer-assisted: exact algebra and interval arithmetic; not formalized, not externally reviewed. Not the first proof (Puniru, $n\le23$, dated 2026-12-16), but independent of it ([`N18_GENERAL_1082.md`](N18_GENERAL_1082.md)) |
| **$20\le n\le25$**: Q1 holds ($n=24,25$ not claimed elsewhere as far as we know) | **PROVEN**, computer-assisted: exact algebra and interval arithmetic. The reduction to finitely many cases is verified in Lean 4; the finite computations are not. Not externally reviewed ([`N20_25_GENERAL_1082.md`](N20_25_GENERAL_1082.md)) |
| **Equality for odd $n\le15$**: for $n=7,\dots,15$, every set of $n$ points with no three collinear and $\frac{n-1}2$ distances is a regular $n$-gon. **Known**: it follows from published classifications of few-distance sets (the case $n=15$ from the unreviewed preprint of Amit and Claude); ours is an independent computer proof, and a reduction to convex sets that makes it take minutes | **PROVEN**, computer-assisted, not externally reviewed ([`EQUALITY_1082.md`](EQUALITY_1082.md)) |
| Q1 for every $n$ if some circle contains at least $\tfrac52n^{7/8}$ points (at least $n/2$ points suffice for $n\ge4\cdot10^4$, at least $n/3$ for $n\ge2\cdot10^6$); collinear triples allowed | **PROVEN**, with a short floating-point check. Method and exponent are Puniru's; only the constants are improved ($2.5$ instead of $9.08$). Not externally reviewed ([`RICH_CIRCLE_1082.md`](RICH_CIRCLE_1082.md)) |
| Q1 for every $n$ if the points, except possibly the centre, lie on at most $\tfrac18n^{1/4}$ **concentric circles** (non-vacuous for two or more circles from $n=65\,536$). In a counterexample, all circles with at least $8n^{3/4}$ points are concentric and hold fewer than $3n^{15/16}$ points together. Collinear triples allowed | **PROVEN**, relying on the previous row and on Ackerman's crossing lemma. Standard method (Sharir–Sheffer–Solymosi, Pach–de Zeeuw). Not externally reviewed ([`RINGS_1082.md`](RINGS_1082.md)) |
| Q1 for every $n$ for points on **two concentric circles** whose angle difference set is not invariant under a rotation (Kneser's theorem; collinear points allowed). A counterexample on two circles must be almost rotationally symmetric, with $R\le3r$, and not two incomplete regular $k$-gons (Proposition 5); high symmetry (Proposition 6) and rational angles with a ring of at least 117 points (Proposition 7) are also settled, and an exhaustive search finds nothing for angles in $\mathbb Z_N$, $N\le14$ | **PROVEN** (written proof, [`RINGS_1082.md`](RINGS_1082.md) §8; the geometric part of Theorem 4 is **verified in Lean**, with Kneser's theorem as a hypothesis; Proposition 5 also uses Beukers–Smyth and a floating-point computation for $k\le116$); the rest of the periodic case is open |
| Order-exchange bound without convexity: $D(p)+D(q)+I(p,q)+s(p,q)\ge n-1$ for all $p,q\in P$, and more than $0.35n$ distances if some closed path through the points has few contacts with the bisectors | **PROVEN** (short proof). Extends an idea Puniru uses for convex polygons (#982); does not reach $n/2$ ([`NEIGHBOURS_1082.md`](NEIGHBOURS_1082.md)) |
| No three collinear and points spread uniformly over a disc: at least $(0.388-o(1))\,n$ distances (more generally, a bound that improves $n/3$ according to how differently the points see the set) | **PROVEN** (short proof, integral evaluated numerically). This method alone does not reach $n/2$. Not reviewed ([`NEIGHBOURS_1082.md`](NEIGHBOURS_1082.md), section 5.3) |
| **Every set with no three collinear has more than $\tfrac4{11}(n-1)$ distances, for every $n\ge2$**. So at least $0.35n$ for $n\ge4$ and at least $0.36n$ for $n\ge65$. The best explicit bounds we knew were $0.345n$ for $n\ge4$ and $0.35n$ for $n\ge510\,000$ | **PROVEN**, computer-assisted: written proof and 36 certificates checked with interval arithmetic. This method cannot give more than $0.384n$. Not formalized, not externally reviewed ([`WEIGHTED_1082.md`](WEIGHTED_1082.md)) |
| **Q2 fails for infinitely many $n$**: for every $n=2^t\ge8$ there is a set with no three collinear in which every point sees exactly $\tfrac n2-1$ distances. Its case $n=8$ is Harborth's set; preceded by Yifan Guo, Zenodo record [`24564247`](https://zenodo.org/records/24564247) (26 November 2026) | **PROVEN**, written proof without computer; checked numerically for $n=8,16,32$ in review `m5n27b` ([`SINGLE_POINT_1082.md`](SINGLE_POINT_1082.md)) |
| **Q1 and Q2 for points whose coordinates lie in a field with a suitable 2-adic valuation**, for example $\mathbb Q(\sqrt{-2})$, $\mathbb Q(\zeta_{2^s})$ or $\mathbb Q(\sqrt{17},i)$: some point sees at least $n/2$ distances. A short extension of Wu–Peng (rational coordinates) | **PROVEN**, written proof; AI-checked, no human review ([`SINGLE_POINT_1082.md`](SINGLE_POINT_1082.md) §2.1) |
| First open case: $n=26$, target $d=12$ | **OPEN** |
| Full conjecture Q1 ($\lfloor n/2\rfloor$ distances) | **OPEN** |

**Caveats.** Two external results are used and audited here, both non-peer-reviewed at the time of writing:
- A. McKenna, *Distinct distances in general position: an explicit improvement of the bound $n/3$* (2026, DOI `10.5281/zenodo.23680960`), whose 60-case exact Farkas certificate is re-verified locally;
- the Solved Conjectures / Cinna Davis proof of the pinned-distance theorem `ErdosPinnedDistances.erdos_1987_general_position`, whose 22-module Lean 4.35.0 closure is copied under `lean/` and was rebuilt and axiom-audited locally.

The constants $\eta>0$ and $N$ from the pinned-distance theorem are non-explicit. The full #1082 conjecture asks for $n/2$, far beyond $(1/3+\eta)n$, and remains open.

## Related Work and Current State of Q1

Other recent work goes further than this repository on several points. None of it is peer-reviewed or formalized as far as we know, and we have not re-run its computations.

| Result | Source |
| --- | --- |
| Q1 for $2\le n\le23$; $D>0.345n$ for $n\ge4$; $D>0.35n$ for $n\ge510\,000$; Q1 whenever some circle contains more than $D$ points | [Puniru, `erdos-1082-note`](https://github.com/Puniru01/erdos-1082-note) (2026-12-16) |
| Q1 for all sufficiently large $n$, **without a numerical threshold** | Working paper in the same repository, adapting [Y. Wang, `hexagon:2612.02041`](https://hexagonmath.org/2612.02041v1). Its authors ask for independent review |
| Sets close to one circle | Yi Yu, [Zenodo 24730456](https://zenodo.org/records/24730456) |
| At least $\lfloor n/3\rfloor+1$ distances | Ágoston–Bhowmick, [arXiv:2611.25148](https://arxiv.org/abs/2611.25148) |
| Q1 and Q2 for points with **rational** coordinates (at least $n/2$ distances from some point) | Wu–Peng, [Hexagon 2612.00264](https://hexagonmath.org/2612.00264v1) (unreviewed; we checked the proof) |

[`WEIGHTED_1082.md`](WEIGHTED_1082.md) improves these explicit bounds to more than $\tfrac4{11}(n-1)$ for every $n$.

So the explicit bound $0.345n$ supersedes the non-explicit $(1/3+\eta)n$ quoted above, and the picture for Q1 is: proved with computer assistance for $n\le25$ (up to $n=23$ also by Puniru), claimed for $n\ge N_0$ with $N_0$ unknown, and **open for every $26\le n<N_0$**. A proof for large $n$ without an explicit $N_0$ cannot be completed by checking finitely many cases.

---

## Repository Layout

- [`PROOF.md`](PROOF.md) — Unified proof document: exact defect identity, LDC equivalence, Priority 1 and Priority 2 deductions, convex-hull reduction for $n=18$, and finite verification status.
- [`LOWER_BOUND_1082.md`](LOWER_BOUND_1082.md) — Detailed lower-bound analysis: defect identity, quantitative stability, why naive routes fail, structural lemmas (circle defect, empty slab, axis identities), and hull analysis for $n=18$.
- [`H_BOUND_1082.md`](H_BOUND_1082.md) — Convex-hull bounds modulo Altman/Fishburn: $h\ne 2d+1$, $h\le 2d-1$, exclusions of $(2d-1,d-1)$ and $(2d-2,d-1)$, and the $n=18$ corollary.
- [`LDC_ATTACK_1082.md`](LDC_ATTACK_1082.md) — Attack on the Quadratic Defect Lemma: conditional theorems with explicit constants, no-four-concyclic reductions, failed routes, axis/reflection identities, and final status updates (§11–§12).
- [`PRIORITY1_LDC_1082.md`](PRIORITY1_LDC_1082.md) — **Priority 1:** conditional LDC under no four concyclic, explicit constants ($\alpha=3/10$, $C=3000$), and verification of McKenna's certificate.
- [`PRIORITY2_LDC_1082.md`](PRIORITY2_LDC_1082.md) — **Priority 2:** unconditional LDC and linear improvement via the pinned-distance theorem; local Lean 4.35.0 rebuild and axiom audit.
- [`A90_ANALYSIS_1082.md`](A90_ANALYSIS_1082.md) — Analysis of $A_{90}(P)=\sum_\theta |n_\theta-n_{\theta+\pi/2}|$: exact $n=5$ witness in $\mathbb{Z}[\sqrt5]^2$, $n=8$ numerical/105-digit witness, infinite families with $A_{90}\approx(7/32)n^2$, and why small $A_{90}$ does not threaten the defect bound.
- [`SYMMETRY_THEOREM_1082.md`](SYMMETRY_THEOREM_1082.md) — Rotationally symmetric sets: overlap lemma, the $k\ge17\sqrt n$ theorem, exhaustive two- and three-orbit cases, consequence for $n=18$, and a cyclotomic counterexample search (`rust/src/bin/{two_orbits,three_orbits,orbit_search}.rs`, `scripts/verify_orbits.py`).
- [`N18_SYMMETRY_1082.md`](N18_SYMMETRY_1082.md) — The 18-point sets with at most 8 distances and a rotation of order 2 or 3: exactly two, both in the triangular lattice and with collinear triples (`rust/src/bin/{central_symmetry,threefold_symmetry}.rs`, `scripts/verify_{central,threefold}.py`).
- [`N18_GENERAL_1082.md`](N18_GENERAL_1082.md) — **Proof of Q1 for $n=18,19$** (and again for $n=16,17$): reduction to five cases, certified classification of 7-point patterns with at most 6 distances, certified extension (`rust/src/bin/n18_proof/`, `scripts/verify_n18_general.py`; earlier numerical search: `rust/src/bin/seed_search.rs`).
- [`N20_25_GENERAL_1082.md`](N20_25_GENERAL_1082.md) — **Proof of Q1 for $20\le n\le25$**: a chain of subsets with fewer and fewer distances, certified classification of 6-point patterns with at most 7 distances, coronas, and point-by-point extension (`rust/chains/`, `scripts/verify_n20_25.py`, logs in `results/n20_25/`).
- [`RICH_CIRCLE_1082.md`](RICH_CIRCLE_1082.md) — **Sets with many points on one circle**: Q1 for every $n$ from $\tfrac52n^{7/8}$ concyclic points, with explicit thresholds for a fixed fraction of the points (`scripts/verify_rich_circle.py`).
- [`RINGS_1082.md`](RINGS_1082.md) — **Sets on few circles**: Q1 for at most $\tfrac18n^{1/4}$ concentric circles, and what this says about a counterexample (`scripts/verify_rings.py`).
- [`NEIGHBOURS_1082.md`](NEIGHBOURS_1082.md) — **Neighbouring problems** (#93, #982, directions, large distances), the order-exchange lemma for arbitrary sets, and what is missing (`scripts/verify_exchange.py`, `rust/src/bin/large_distances.rs`, `rust/src/bin/mirror_pairs.rs`, `rust/src/bin/spread_sets.rs`).
- [`WEIGHTED_1082.md`](WEIGHTED_1082.md) — **More than $\tfrac4{11}(n-1)$ distances for every $n$**: a weighted count of isosceles triangles on the sphere, with certificates checked by interval arithmetic (`rust/weighted/`, `scripts/verify_weighted.py`, `results/weighted_certificates.txt`).
- [`SINGLE_POINT_1082.md`](SINGLE_POINT_1082.md) — **Distances seen from a single point**: infinitely many counterexamples to Q2, and two conjectures on the average that would almost give Q1 (`scripts/verify_single_point.py`, `rust/src/bin/pinned_sum.rs`, `rust/src/bin/partial_sums.rs`).
- [`EQUALITY_1082.md`](EQUALITY_1082.md) — **Equality in Q1 for odd $n\le15$**: only the regular polygon (`rust/chains/odd_gons.py`, logs in `results/odd_gons/`).
- [`QWEN_NOTES_1082.md`](QWEN_NOTES_1082.md) — Research log (search campaigns, exact constructions, records, failed attempts).
- [`verify_1082.py`](verify_1082.py) — Standalone exact integer verification of the $n=16,17$ classification closure (Amit–Claude sets $E_1,E_2$, palettes, collinear triples, maximum no-3-collinear subset, regular polygons).
- [`scripts/`](scripts/) — All Python verification and exploration scripts (standard library only), including:
  - `run_all_checks.py` — runs the full verification suite;
  - `stability_audit.py`, `lower_bound_audit.py`, `ldc_attack_checks.py` — defect identity, stability, structural lemmas;
  - `priority1_ldc_check.py` — re-runs the exact McKenna verifier and the constant conversion;
  - `priority2_audit.py` — audits the 22 Lean source hashes, counting/quartic algebra, and the LDC implication;
  - `verify_h_bound.py`, `verify_hull_n18.py` — convex-hull bounds;
  - `verify_a90.py`, `dir_asym_test.py` — $A_{90}$ candidates and exact constructions;
  - `verify_constructions_exact.py`, `verify_lattice.py`, `verify_lattice_opt.py`, `subset_search.py`, `extendability_test.py`, `stability_audit.py`, etc. — exact witnesses and lattice searches.
- [`rust/`](rust/) — Rust search/optimization sources (`anneal`, `rings`, `lattice`, `sym_hunt`, `min_f`, `min_a90`) with `Cargo.toml` / `Cargo.lock`.
- [`lean/`](lean/) — Minimal audit copy of the 22-module Lean 4.35.0 closure of `ErdosPinnedDistances.erdos_1987_general_position` (MIT, attribution to `1337isnot1337/solved-conjectures` commit `7ab4f7d87840`), with `CheckErdosPinned.lean` and reproduction instructions.
  - [`lean/chains/`](lean/chains/) — a separate Lean project of our own: the reduction used for $16\le n\le25$ (crossing diameters, coronas, the chain) and `q1_20_to_25`, with the finite computations as hypotheses.
- [`results/`](results/) — Saved exact-search data, candidate files, audit materials:
  - `results/mckenna_verify/` — McKenna's independent exact verifier, certificate (1.3 MB JSON.gz), and preprint source;
  - `results/pinned_distance_audit/` — solved-conjectures proof, review, receipt, finite checker, and Lean audit files;
  - `results/lean_build_priority2.log`, `results/lean_check_priority2.log` — local Lean build and axiom-check logs;
  - flat `*.txt` / `*.json` search logs and candidate data used by the scripts.

---

## Reproduction

Requires Python 3.10+ and standard library only for the Python checks.

```bash
# 1. All Python verification scripts (exact witnesses, algebra, priority 1 & 2 audits)
python scripts/run_all_checks.py

# 2. Standalone exact finite check (n = 16, 17 closure)
python verify_1082.py

# 3. Priority 1 audit: exact 60-case Farkas certificate + constant conversion
python -I scripts/priority1_ldc_check.py

# 4. Priority 2 audit: 22 source hashes + algebra + implication
python -I scripts/priority2_audit.py
python -I results/pinned_distance_audit/verify_finite.py

# 5. Lean 4 rebuild of the 22-module pinned-distance theorem (optional; needs Lean 4.35.0 + Mathlib cache)
cd lean
lake update
lake exe cache get
lake build Conjectures.ErdosPinnedDistance
lake env lean -DwarningAsError=true CheckErdosPinned.lean
```

The key local checks reported:

- `PRIORITY 1 CHECKS PASSED: conditional LDC with alpha=3/10, C=3000` (60-case verifier: smallest exact gap $3.2604\cdot10^{-6}$);
- `PRIORITY 2 AUDIT PASSED (source, algebra, implication)` (22/22 SHA-256 match the archived receipt; no `sorry`/`admit`/`native_decide`/custom axioms);
- Lean build: `Build completed successfully (3617 jobs)`, exit 0;
- axioms of `ErdosPinnedDistances.erdos_1987_general_position`: `[propext, Classical.choice, Quot.sound]`.

---

## License

MIT — see [`LICENSE`](LICENSE). The files under `lean/Conjectures/` are copied from `1337isnot1337/solved-conjectures` under its MIT license; see `lean/LICENSE-solved-conjectures`. McKenna's verifier and certificate under `results/mckenna_verify/` retain their original license/attribution in `results/mckenna_verify/README.md`.
