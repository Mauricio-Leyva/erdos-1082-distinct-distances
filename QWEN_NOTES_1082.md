# Erdős #1082 — search log (QWEN_NOTES_1082)

Working date: 2026-12-21. All the work was done exclusively inside
this repository.
No new repo was created and no `git push` was made.

## 0. Executive summary (honest)

### Update 2026-12-21 (lower-bound theory task, audit-corrected)
- **n=18 by hull size (Goal 2 of the task):** it was proved
  (modulo Altman 1963 and Fishburn 1995 Theorem 2 for h=16,17) that every
  hypothetical A of 18 points, with no 3 collinear and with D(A)≤8, must have
  **h≤15**, and if **h=15** then **d(H)=8 and H is NOT cyclic** (the
  first version of I.4 did not state explicitly the hypothesis that H is
  cyclic; a circle centred at x meets H in ≤2 vertices only if H is
  inscribed in a single circle). The cases closed were h=17 (R17), h=16
  (R16/R17−1: circle counting + axis of symmetry + exact trigonometric
  inequality in Q(ζ68)) and **cyclic h=15** (unconditional: an
  interior point does not realise Δ, and 7 values cover ≤14<15 vertices on a
  circle). Combined with `H_BOUND_1082.md`: **h≤15; if h=15 then
  d(H)=8 and H is not cyclic; if h=14 then d(H)=8** (and if h=14 is cyclic,
  H has ≥2 distinct axes of symmetry).
- **Linear improvement (Goal 1 of the task): NO complete independent proof was
  obtained.** The exact defect identity
  `F=2D_T+S_a+S_r=4n(3d−n)−8n+4m_Δ+6h` was derived, and it was proved that a linear improvement
  `D≥(1/3+c)n` is equivalent to a Quadratic Defect Lemma
  `F≥αn²−O(n)`. The stability was quantified (fractions of pairs with
  r∈{3,4}: 1−18ε; bisectors with 2 points: 1−12ε; interior points
  ≥(1/3−2ε)n). The exact gap was identified and counterexamples
  to naive routes were exhibited: H8 has T=n(n−1) but F=96; the odd polygon+centre
  has D_T=O(n) but S_r=Ω(n²); the 4-point triangle+centre breaks the
  “interior degree 2” outside the 2-core; Vesztergombi's second distance
  only controls one column (O(n)), not Ω(n²). Details in
  `LOWER_BOUND_1082.md`.
- **Attack on the LDC (new, `LDC_ATTACK_1082.md` + `scripts/ldc_attack_checks.py`):**
  no α>0 was obtained, neither unconditionally nor conditionally under “no 4 concyclic”.
  There are conditional theorems with explicit constants: a circle centred
  in P with ≥cn points gives F≥c²n²−O(n) (c≥0.053 is enough to beat 1/4400);
  a general circle with ≥cn points and centre O∉P gives F≥c(c−1/2)n²−O(n)
  (audit-corrected 2026-12-21; c≥0.506 is enough); Empty-Slab gives F≥4|A||B|. Under “no 4
  concyclic”: r≤3, k_L≤1 and N0=B_bad exactly, but the abstract
  3-regular model satisfies them; the route reduces to an asymmetry of directions
  under rotation by 90° that could not be bounded. Short-chord lemma on arcs:
  three neighbours in an arc<120° have a pair at distance<R; the count does not
  close. Vesztergombi and reflections/rhombi fail for the reasons already given.
- **In-depth analysis of `A_90(P)` under “no 3 collinear and no 4 concyclic”
  (new, `A90_ANALYSIS_1082.md` + `rust/src/bin/min_a90.rs` + `scripts/verify_a90.py`):**
  the threshold $A_{90}(P) \ge \tfrac14 n^2$ was **broken** both for every finite $n$
  tested ($n=5..24$) and **asymptotically**: (i) `A_90 = 0` exists not only at
  `n=4`, but also at **`n=5` (exact in $\mathbb{Z}[\sqrt{5}]^2$)** and at
  **`n=8` (numerical solution to 105+ digits, helped by 2 universal
  syzygies in $\mathrm{Sym}^2(\mathbb{R}^8)$)**; (ii) `n=6,7` reach the
  exact global minimum by parity `A_90 = 2`, and `n=12,16` go down to
  `A_90/n² = 1/12 ≈ 0.0833` and `1/8 = 0.1250`; (iii) mixing 3:1 the spiral
  windows `{0,1,2,3}` and `{0,1,4,5}` gives a **valid infinite family
  (`n = 16k`) with `A_90(P) = (7/32)n² = 0.21875 n² < (1/4)n²` exactly** (and it is
  proved by SOS that `7/32` is the universal minimum of every mixture of coupled
  spiral windows). However, all these configurations have almost no isosceles
  triangle (`T = 0`, so `D_T = n(n−1)`; only `T = 1` at `n=5`), so they do **not** break
  the LDC; proving `A_90 ≥ c n² − O(n)` (e.g. `c = 7/32` or `c > 0`) or `D_T ≥ c n²`
  unconditionally outside the spiral ansatz is still open.

- **No exact counterexample to #1082 was found** (neither for n=18 nor for
  any other n). The smallest candidate case is still the first open one:
  n=18 with ≤8 distances and no three collinear. *(True on 2026-12-21. Closed
  since: `N18_GENERAL_1082.md` and `N20_25_GENERAL_1082.md` prove Q1 for
  16≤n≤25, and the first open case is now n=26.)*
- **Goal 1 (continuous/off-lattice search):** two multi-threaded Rust
  searchers were built (annealing with a 1D k-means gradient + collinearity
  barrier; and search over concentric regular polygons). For n=18..32,
  with k=⌊n/2⌋−1, **no configuration with D≤k appeared**; the minimum
  observed is the regular n-gon with D=⌊n/2⌋ (and variants such as the
  regular (n−1)-gon + centre, also with D=⌊n/2⌋). The best non-convex
  candidates have D3 between 10 and 213; the only one with D3=10 is n=20 (a tie with
  ⌊20/2⌋=10, and at tolerance 10⁻⁶ it has 148 distances), not a counterexample. Nothing
  with D≤k.
- **Harborth H8 (exact in Q(ζ84)):** n=8, **4 global distances** (=⌊8/2⌋),
  3 local distances per point, 0 collinear triples. No point can be added to it
  while keeping the same palette of 4 distances (exhaustive circle
  intersections). Its supersets of sizes 10..17 with ≤⌊n/2⌋−1 distances
  are blocked by g(4), g(5), g(6), g(7) (up to minor checks).
- **Xichuan/eigensolver 42 points (exact in Q(ζ84)):** n=42, **29 global
  distances** (not 20; 20 is the local number per point), 20 local distances,
  0 collinear triples, r0=2cos(3π/7) an exact root of x³−x²−2x+1. The family
  N=42k+21 has D/N≈0.7 (>1/2). Heuristic subset search: the best
  D for n'=20,21 is 10 (=⌊n'/2⌋, a tie, not a counterexample); for n'=18,19 it is
  10 (>8,9). Exact bound (vertex cover per class, see below): deleting ≤21
  points cannot eliminate enough classes to go below ⌊n'/2⌋. A single
  new point cannot be added without creating some new distance (exhaustive
  numerical test over 524 circle intersections, minimum error 0.0235).
- **Goal 2 (arbitrary palettes in lattices, exact Rust):**
  - triangular Z[ω], k=7, M=14..30 norms: **exact maximum 10 points**
    (palette [1,3,7,9,12,13,19]); k=8..10, M=14..24 (also k=8 up to M=30,
    k=9 up to M=28 and k=10 up to M=26): **exact maximum 12 points**. For
    k=8,9,10 the optimum actually uses **8 distances**; there are at least two
    non-similar sets of 12 points (palettes [1,3,12,13,19,21,27,28] and
    [3,4,7,9,13,19,25,28]). This raises the previous record from 10 (non-standard
    palette) to 12.
  - square lattice Z², k=7,8: exact maximum 8; k=9: 9; k=10: 10
    (M=14, 18 and 22).
  - rectangular lattice Z[√2] (norm a²+2b²): k=7→6 (M=14) and 8 (M=18);
    k=8,9,10→8 (M=14 and M=18).
  - **None comes close to the targets 18/20/22**; there is no counterexample.
- **Goal 3 (lower bound):** the 2026 literature has already improved
  substantially on what was asked: Ágoston–Bhowmick (arXiv:2611.25148, 18 Nov 2026)
  prove D(A) ≥ ⌊n/3⌋+1 = ⌈(n+1)/3⌉ for n≥4 with no three collinear;
  Bhowmick (HAL hal-05864246, 2026) also proves
  **D(A) > (1/3+1/4400)n** for all n≥4 (and asymptotic coefficient
  1/3+1197/5000000−o(1)); McKenna (aiXiv 2610.02806, 2026) gives
  (1/3+1/40)n for n≥10⁴ but under *general position* (also no 4
  concyclic). We verified arithmetically the elementary round and the chain of
  inequalities of Ágoston–Bhowmick; counting isosceles triangles alone is
  **not** enough for n=18 (margins 180 and 173 against 306), and we did not obtain
  a new improvement by simple methods. For n=16..32 the best combined elementary
  bound (⌊n/3⌋+1 and h(7)=15⇒D≥8) leaves gaps 0..5 with respect to ⌊n/2⌋.

## 1. State of the art consulted (2026-12-21)

- `erdosproblems.com/1082` and forum: Q1 open; Q2 refuted (Harborth 8 pts;
  Xichuan/eigensolver 42 pts). Altman: every convex n-gon determines ≥⌊n/2⌋.
- `erdosproblemaday.com/report/1082` (Jul 2026): D(A)≥⌈n/3⌉; exact for
  n≤15; `verify_1082.py` + README of this directory: n=16,17 exact and
  g_no3(7)=15 modulo Theorem 1 of Amit–Claude (hexagon:2610.00534v3):
  g(7)=16 with unique E1,E2 (42 collinear triples each; maximum with no 3
  collinear =9).
- Ágoston–Bhowmick, arXiv:2611.25148v1 (18 Nov 2026): D(A)≥⌊n/3⌋+1.
- Bhowmick, HAL hal-05864246: > (1/3+1/4400)n for n≥4; HAL abstract:
  `(1/3+1197/5000000-o(1))n`, with no restriction on concyclic points.
- McKenna, aiXiv 2610.02806 (28 Oct 2026): > (1/3+1/40)n for n≥10⁴ with
  general position (no 3 collinear and no 4 concyclic).
- Wang, arXiv:2510.09800 (Oct 2025): g(k) (maximum size with ≤k total
  distances, with no collinearity restriction) satisfies
  g(k) ≍ k·sqrt(log k); this uses lattices with many collinear points and does not contradict
  the conjecture in general position.
- Bao–Yu, arXiv:2509.00880: conjectures/constructions in the triangular lattice
  with the first m distances; g(7)=16, g(8)=19 (full H2) in that setting.

## 2. Goal 1: finite counterexample (continuous and structured search)

### 2.1 Tools

- `rust/src/bin/anneal.rs`: free points in R² (2n variables). Objective:
  - 1D k-means loss over the C(n,2) Euclidean distances (relative
    residual L/Q),
  - smooth barrier on the normalised area of each triple
    h = area2/maxside2 (penalises h<0.004; analytic gradient),
  - collision repulsion (d<0.015).
  Adam descent with analytic gradients, 12 threads, restarts with ~11 initialisation
  modes (Gauss, disc, regular n-gon, 2–3 concentric rings,
  (n−2)-gon + 2 interior points, triangular H2 ± noise, (n−1)-gon+centre,
  12-point set + extra points, etc.).
- `rust/src/bin/rings.rs`: optimises parameters (radii, phases) of up to 4
  concentric regular polygons (partitions of n into parts ≥3, with/without
  centre; if there is a centre, even rings are omitted because centre+opposite pair is
  collinear). Gradient by the chain rule from the same objective.
- `scripts/analyze_candidates.py`: independent diagnosis of the point
  files (cluster count at several tolerances, min h, convex hull).
- `scripts/constructions_numeric.py`: numerical exploration of H8/Xichuan.

**Rule of rigour:** no numerical “near-hit” is reported as a counterexample.
In this campaign there was not even a candidate with D≤k at tolerance 3·10⁻⁴, so
there was nothing to reconstruct algebraically. Every verification of the
objects that are reported (H8, Xichuan, lattice witnesses) is exact
arithmetic (integers or Q(ζ84)).

**Why it is enough to look at even n:** if a set of odd n (n≥19) with D≤⌊n/2⌋−1
and no 3 collinear existed, deleting any point would leave a
set of even size n−1 (≥18) with no 3 collinear and with D'≤D≤⌊n/2⌋−1=(n−1)/2−1=
⌊(n−1)/2⌋−1. Hence the even targets 18,20,...,32 also cover the
intermediate odd values 19,21,...,31.

### 2.2 Results of the main batch (anneal 20 s + rings 8 s per n)

The following table is filled from `results/batch_anneal_rings_log.txt` and
`scripts/analyze_candidates.py`. In all cases `D3` is the number of
distance clusters at relative tolerance 3·10⁻⁴; `target k=⌊n/2⌋−1`.

| n | target k=⌊n/2⌋−1 | best D (regular n-gon) | anneal restarts | best non-convex D3 (maxrel/minh, hull) | rings tasks |
|---:|---:|---:|---:|---|---:|
| 18 | 8 | 9 | 5791 | 118 (maxrel 5.6e-4, minh 3.1e-2, hull17/18) | 34 |
| 20 | 9 | 10 | 4094 | 10 (maxrel 4.1e-4, minh 4.1e-2, hull19/20; D4=10, D6=148) | 46 |
| 22 | 10 | 11 | 3275 | 179 (maxrel 5.0e-4, minh 5.7e-3) | 62 |
| 24 | 11 | 12 | 2605 | 212 (maxrel 8.2e-4, minh 2.8e-2) | 81 |
| 26 | 12 | 13 | 2033 | 61 (maxrel 1.3e-14, minh 4.0e-3, Fcol=2.3e-6) | 103 |
| 28 | 13 | 14 | 1604 | 53 (maxrel 1.5e-4, minh 4.4e-3) | 130 |
| 30 | 14 | 15 | 1339 | 213 (maxrel 9.4e-4, minh 1.4e-2) | 161 |
| 32 | 15 | 16 | 1040 | 203 (maxrel 1.7e-3, minh 6.8e-3) | 196 |

(All anneal restarts with 12 threads; 20 s per n; rings with 8 s per n and
all partitions into ≤4 rings. The non-convex n=20 with D3=10 is a non-convex
local minimum with 10 coarse clusters, but D6=148 and it does not have D≤9; the
regular 20-gon also gives D=10. In the table “best D” means the minimum of
distinct distances verified exactly by the regular polygon; the
non-convex values are numerical diagnostics, not exact configurations.)

**Deep search specific to n=18 (the smallest open case at that time):**
`results/deep_n18_log.txt`:
- anneal 90 s, 24168 restarts: best D3=9 (regular 18-gon, maxrel 2.7e-15);
  best non-convex D3=113 (maxrel 6e-4, minh 3.2e-2).
- “soft” anneal 45 s with h0=0.01, wcol=0.03 (much weaker collinearity
  barrier, to try to pass close to H2), 12005 restarts: identical, D3=9;
  best non-convex D3=116.
- rings 25 s (34 partitions × 36 restarts): identical, D3=9.
In total >36 000 restarts for n=18 without a single candidate with D≤8.

Interpretation: for all n the best value is the regular n-gon
(D=⌊n/2⌋=k+1, maxrel ~1e-15, large minh). No annealing restart and
no family of rings produced D≤k. Except for the non-convex local minimum of
n=20 with 10 coarse clusters (D3=10=D_regular, but D6=148), the other
non-convex candidates (`BEST_NC`) have D3 between 53 and 213: the k-means landscape
has a very deep minimum at the regular polygon, and the collinearity
barrier prevents H2 (which does have 8 distances but 42+ collinear
triples) from getting close. For n=26 the best `BEST_NC` has Fcl=2.0e-4,
minh≈4e-3 and D3=61 (it is not a near-hit of 8/9/... distances; simply a
small maxrel with 61 clusters).

### 2.3 Harborth H8 and Xichuan 42 (exact)

`scripts/verify_constructions_exact.py` (uses `scripts/exact_algebra.py`, field
Q(ζ84), degree 24, exact integers):

| configuration | n | exact global D | local | collinear triples |
|---|---:|---:|---:|---:|
| Harborth H8 (square + 4 equilateral apexes) | 8 | **4** | 3..3 | 0 |
| Harborth H8 inwards | 8 | **4** | 3..3 | 0 |
| Xichuan/eigensolver 2×21-gons (r0, rotation π/21) | 42 | **29** | 20..20 | 0 |

Xichuan details:
- r0 = 2cos(3π/7) satisfies exactly r0³−r0²−2r0+1=0 (verified in
  Q(ζ84)); also r0 = ½(1−√(5−8cos(2π/7))).
- Equalities from the forum verified exactly:
  ‖A1A4‖=‖A1B4‖ and ‖B1B10‖=‖B1A5‖.
- Global multiplicities: 19 classes of 21 pairs, 9 classes of 42 pairs and 1
  class of 84 pairs (sum 861=C(42,2)). **D_global=29**, far above
  ⌊42/2⌋=21 and 20.
- The family N=42k+21 (same r0): numerically D≈29, 92, 155 for N=21,63,105
  (n=42,126,210), ratio D/n≈0.69–0.74 >1/2. It does not produce counterexamples to Q1.
- **Subsets:** `scripts/subset_search.py` (local search with bitmasks
  over the exact table of 29 classes) for each size n'=4..42. Best D
  found: n'=20→10 (=⌊20/2⌋), n'=21→10 (=⌊21/2⌋), n'=18,19→10 (>8,9),
  n'=22→20, n'≥24→21..29. Never D≤⌊n'/2⌋−1. Since the original set has no
  collinear triples, neither does any subset; the result is a strong
  indication (not an exhaustive proof) that removing points is not enough.
- **Exact deletion bound:** the 29 classes split into:
  18 “pure internal” classes (9 in the outer 21-gon and 9 in the inner one;
  each is a union of cycles C21, C7 or C3 with exact τ 11, 12 or 14),
  10 “pure cross” classes (τ=21) and 1 mixed class (outer+inner+cross,
  τ=27). For t≤21 there cannot be ≥11 deletions in both rings at once
  (that would need t≥22), so the internal classes that can be eliminated are in a single
  ring: at most 9. The cross classes need ≥21 deletions and the mixed one 27; even
  adding the 10 cross classes, at most 19 classes are eliminated. For t≤21 one
  needs ≥15 (t=12), ..., ≥19 (t=19,20), ≥20 (t=21) classes eliminated; 19<20
  and 15>9 (for t≤20 not even cross classes are eliminated, max 9). Hence
  **no subset with t≤21 deletions (n'≥21) can go below ⌊n'/2⌋**.
  For t=22..41 the τ bound is not enough; the heuristic subset search
  (`subset_search.py`) found nothing (best D for n'=20,21 is 10=⌊n'/2⌋).
- **Adding a point:** `scripts/extendability_test.py`. Any new point P
  with all its distances to the 42 points in the current palette (29 values)
  would have to be in the intersection of two circles centred at two fixed
  points with radii from the palette. We enumerate the 29×29×2=1682 intersections (524
  real) and check the 42 distances: no candidate other than the 42
  points has all its distances in the palette; the maximum minimum deviation is
  0.0235 (far above the double-precision error ~1e-12). Hence not even one
  point can be added without introducing new distances. To beat ⌊n/2⌋ by adding s
  points one needs s≥18 and, for s=18,19, zero new distances; impossible
  by this test. (For s≥20, 1 new distance could be allowed; not explored
  exhaustively.)

H8:
- Exact global palette in squares: {8, 16, 16+8√3, 32+16√3}, D=4=⌊8/2⌋.
- No point can be added to it while keeping the same palette (same
  circle-intersection test in `scripts/extendability_test.py`; 0 new
  candidates).
- Supersets with D≤⌊n/2⌋−1: n=10,11 would require D≤4, but g(4)=9;
  n=12 would require D≤5 and g(5)=12 with Shinohara's uniqueness (the only
  configuration of 12 points and 5 distances is the lattice one with collinear
  triples, not similar to H8); n=13 would require D≤5 and g(5)=12<13; n=14,15
  would require D≤6 and g(6)=13<14; n=16,17 would require D≤7 and g(7)=16 with
  E1,E2 (max with no 3 collinear 9<16). For n=18 (D≤8) there is no obstruction from
  g(8), but the general search above found nothing containing H8.

### 2.4 The positive exact finding (12 points, 8 distances, triangular lattice)

Although it is not a counterexample (for n=12 the minimum is 6 =⌊12/2⌋ via the 12-gon), it does
improve the maximum with no 3 collinear and 8 distances in the triangular lattice
over the 10 of the literature/report:

- Set A (12 pts, 8 dists, palette [1,3,12,13,19,21,27,28]):
  `(0,0),(1,0),(4,-6),(3,-6),(6,-4),(6,-3),(5,-2),(5,-3),(3,-5),(2,-5),(1,-1),(0,-1)`
- Set B (12 pts, 8 dists, palette [3,4,7,9,13,19,25,28], not similar to A
  because of the palettes):
  `(0,0),(1,1),(2,3),(3,1),(4,2),(5,0),(5,-2),(4,-3),(0,3),(3,-1),(2,-2),(-1,2)`

Both verified exactly (integers, determinants !=0, no 3 collinear)
by `scripts/verify_lattice.py`; they are not a counterexample to #1082 because
D=8 >⌊12/2⌋=6. In addition, for the set A it was checked numerically (exhaustive
test of intersections of two circles with the 8 radii of its palette)
that there is no new point with all its distances to A inside the
palette; that is, A cannot be extended even to 13 points while keeping 8
distances (minimum error >1e-7; the only valid points are the 12 of A).

## 3. Goal 2: arbitrary palettes in lattices (exact Rust)

### 3.1 Algorithm and guarantee of exhaustiveness

`rust/src/bin/lattice.rs`:
- For a palette S of k norms (a subset of the first M norms of the
  lattice), it generates V = {v≠0 : Q(v)∈S}.
- Compatibility graph: u~v if Q(u−v)∈S and det(u,v)≠0 (avoids collinearity
  with the origin). Exact maximum clique search with greedy colouring
  pruning (Tomita) and elimination of points collinear with already chosen pairs
  (exact line masks).
- Symmetry breaking: every non-empty set can be rotated/reflected by the
  dihedral group of the lattice (D6 triangular, D4 square) so that a vector
  falls in the fundamental wedge; each representative is anchored.
- Exhaustive enumeration of all palettes of k norms among the first M;
  the global lower bound is shared with atomics (if a palette cannot
  beat the global best, the pruning certifies it). Exact integer arithmetic;
  bitsets of up to 256 vectors.
- Independent verification: `scripts/verify_lattice.py` checks all the
  witnesses (distances in the palette, det!=0); `scripts/verify_lattice_opt.py`
  reimplements the search in Python and reproduces the standard table and winning
  palettes.

**Bug found and fixed (honesty):** the first version initialised
`best` (nonzero vectors) with `global_best` (total points including the origin),
an off-by-one that made it lose the optimum 12 at k=10. It was changed to
`global_best.saturating_sub(1)` and all the files were regenerated; the
independent Python verifier confirms the maxima.

### 3.2 Table of exact maxima (total points including the origin)

Triangular Z[ω], norms Q(a,b)=a²+ab+b². The first M norms are listed:
1,3,4,7,9,12,13,16,19,21,25,27,28,31,36,37,39,43,48,49,52,57,61,63,64,67,73,75,76,79,...

| k | M=14 | M=16 | M=20 | M=24 | M=28/M=30 | best palette / notes |
|---:|---:|---:|---:|---:|---:|---|
| 7 | 10 | 10 | 10 | 10 | —/**10** (M=30) | [1,3,7,9,12,13,19] (10 pts, 7 dists) |
| 8 | 12 | 12 | 12 | 12 | —/**12** (M=30) | [1,3,12,13,19,21,27,28] (12 pts, 8 dists) |
| 9 | 12 | 12 | 12 | 12 | **12** (M=28)/— | witness A/B; 8 effective dists |
| 10 | 12 | 12 | 12 | 12 | **12** (M=26)/— | same set of 12 pts |

(Times: M=24 k=8,9,10 ≈9.7s, 27.2s, 56.2s; M=26 k=10 141.9s (5.31M
palettes, 83M nodes); M=28 k=9 103.0s (6.91M palettes, 81M nodes); M=30 k=8
55.0s (5.85M palettes, 43M nodes), M=30 k=7 14.4s (2.04M palettes, 12M nodes);
12 threads Ryzen 5 5500.)

Square Z², Q=dx²+dy² (first 22 norms up to 45):

| k | M=14 | M=18 | M=22 | witness (palette / effective dists) |
|---:|---:|---:|---:|---|
| 7 | 8 | 8 | 8 | [1,2,4,5,8,9,10], 8 pts, 6 effective dists |
| 8 | 8 | 8 | 8 | [1,2,4,5,8,9,10,13], 8 pts, 6 dists |
| 9 | 9 | 9 | 9 | [1,2,4,5,8,10,13,17,18], 9 pts, 9 dists |
| 10 | 10 | 10 | 10 | [1,2,4,5,8,10,13,17,18,26], 10 pts, 10 dists |

Rectangular Z[√2] with Q=dx²+2dy²:

| k | M=14 | M=18 |
|---:|---:|---:|
| 7 | 6 | 8 |
| 8 | 8 | 8 |
| 9 | 8 | 8 |
| 10 | 8 | 8 |

No larger M was run in this lattice.

Exact witnesses (all verified by `verify_lattice.py`):
- tri k=9/10 (12 pts, 8 dists):
  `(0,0),(1,1),(2,3),(3,1),(4,2),(5,0),(5,-2),(4,-3),(0,3),(3,-1),(2,-2),(-1,2)`
- square k=10 (10 pts):
  `(0,0),(1,0),(4,1),(5,-1),(3,-3),(4,-1),(3,-2),(2,2),(2,1),(1,-2)`
- (all the others in `results/lat_*.txt`).

**Search space and limits:** the maxima are exact only for palettes
formed by k norms within the first M norms of the lattice indicated.
They do not cover palettes with arbitrarily large norms or non-similar
sublattices (although every subset of Z[ω] is already in Z[ω], palettes with
norms outside the list were not enumerated). M=30 at k=8 (5.85M palettes, 43M
nodes) did not go above 12, which suggests that 12 is the true maximum for k=8 in
Z[ω] with these small palettes, but it is not a proof for all palettes.

## 4. Goal 3: lower bound, audit and limits

### 4.1 What is already proved (2026 literature)

- Szemerédi (1975): D(A)≥⌈(n−1)/3⌉; report/1082: ≥⌈n/3⌉ (modulo the planar
  diameter theorem).
- Ágoston–Bhowmick (arXiv:2611.25148, 18 Nov 2026): for n≥4 with no 3 collinear,
  **D(A) ≥ ⌊n/3⌋+1 = ⌈(n+1)/3⌉**. It is exact for n=4,5,6,7 (regular n-gon).
  The proof uses: isosceles counting + integer inequalities (r−3)(r−4)≥0,
  (a−2)(a−3)≥0 + planar diameter theorem + Altman; d≤n/3 forces h≥4n/5
  and h≤2d+1, leaving only n≤7 and eliminating n=6 by an argument on the circle.
- Bhowmick (HAL hal-05864246, 2026): for n≥4 with no 3 collinear,
  **D(A) > (1/3+1/4400)n**, and asymptotically
  (1/3+1197/5000000−o(1))n; with no restriction on concyclic points.
- McKenna (aiXiv 2610.02806, 2026): for n≥10⁴ in *general position*
  (no 3 collinear and no 4 concyclic), D(A) > (1/3+1/40)n; verified in
  Lean 4 with an exact rational certificate (not reproduced here).
- Altman (1963): every convex set of n points satisfies D≥⌊n/2⌋; hence
  every counterexample must be non-convex (the convex hull has <n points).

### 4.2 Our own audit (`scripts/lower_bound_audit.py`)

Verified exactly:
- The function F(m,t) (minimum of Σ C(b_j,2) with ≤t classes) reproduces the thresholds
  of Szemerédi and the rounding D≥⌈n/3⌉ for n≤300; the equality case n=3k+1
  forces a 3-regular diameter graph, impossible (3n/2>n).
- The integer inequalities of Ágoston–Bhowmick and the reduction to n≤7:
  the only feasible tuple with d≤n/3, h≥4n/5, h≤2d+1 for n≥4 is (n,d,h)=(6,2,5).
- The bound ⌊n/3⌋+1 compared with h(7)=15 (⇒D≥8 for n≥16) and the linear bound:
  for n=16,17 it gives D=8=⌊n/2⌋ (closed); for n=18,19 LB=8 (gap 1);
  n=20,21 LB=8 (gap 2); ... n=32 LB=11 (gap 5).
- **Why isosceles counting does not close n=18:** if n=18 and D=d≤8,
  the per-point profile gives T≥F(17,d)·18; global convexity over
  multiplicities gives T≥(2/n)Σm_t²−C(n,2). For d=8: bounds 180 and 173 against
  T≤n(n−1)=306 (huge margin). For d=6,7 there is no contradiction either.
  Finer geometric restrictions are needed (rings/additive energy or
  classification of configurations), not just the count.

### 4.3 Ideas tried that did NOT work (failures)

- Improving ⌈n/3⌉ with only isosceles + diameter theorem: the method already gives
  exactly ⌊n/3⌋+1 and saturates at n=6; for n=18 it leaves a margin 180 vs 306.
- Using only “several large distances”/degree of the diameter graph: the bound
  Σa_p≤2h is too loose; no new integer inequality was found that
  eliminates d=8 at n=18.
- Bound by “removing 2 points that kill a distance class” to reduce a
  hypothetical 18-points/8-distances set to a 16-points/7-distances one (E1/E2):
  it was not proved that a class with vertex cover ≤2 always exists; it is an open
  idea, not a result.
- Continuous search: the k-means objective gets trapped at the regular
  n-gon (D=⌊n/2⌋); concentric rings do not improve it; there were no near-hits.
- For Xichuan, deleting points: the vertex cover bound plus the ring
  argument proves exactly t≤21 (n'≥21); for t=22..41 the heuristic
  search suggests that no subset goes below ⌊n'/2⌋, but it is not an exhaustive
  proof.

## 5. Reproducibility

From the folder `rust`:
```
cargo build --release
.\target\release\lattice.exe tri 8 24 12 ..\results\lat_tri_k8_M24.txt
.\target\release\lattice.exe square 9 18 12 ..\results\lat_sq_k9_M18.txt
.\target\release\anneal.exe 18 8 30 12 demo
.\target\release\rings.exe 18 8 10 12 demo
```
(In PowerShell, avoid `| Select-Object -First 1` because it closes stdout and the
binary panics when printing; redirect with `Out-Null` or to a file.)

From the root of the repository:
```
python verify_1082.py
python scripts\run_all_checks.py
python scripts\analyze_candidates.py
```
`scripts/run_all_checks.py` runs: exact verification of H8/Xichuan in
Q(ζ84), exact verification of all the lattice witnesses, audit of
lower bounds, and independent verification in Python of the lattice
maxima on standard and winning palettes. At the close of this session it finished
with `ALL PYTHON CHECKS COMPLETED` (log in `results/run_all_checks_log.txt`).

## 6. Weak points to audit

1. **No counterexample:** what is reported is empirical/exact negative; the
   targets 18/20/22 in lattices were not reached. The conjecture remains open.
2. **Continuous search not exhaustive:** anneal/rings are heuristic; the
   k-means objective and the barrier h0=0.004 may hide solutions with
   very close distances or with minh<1e-4. No algebraic reconstruction
   was done because there was not a single candidate with D≤k at tolerance 3·10⁻⁴.
3. **Lattices:** the exact maxima are only over palettes of k norms among
   the first M of the lattice; very large norms or arbitrary palettes that were not
   enumerated are left out. The optimality of the maxima rests on the
   Rust code (reviewed and cross-checked with Python on selected palettes,
   but not with a proof assistant). The off-by-one bug already fixed shows that
   the code should be audited.
4. **Xichuan subsets:** the subset search is heuristic; the
   exact vertex cover + rings bound covers t≤21 (n'≥21); for t=22..41
   there is only heuristic evidence. The “add a point” test is numerical,
   exhaustive over circle intersections (minimum error 0.0235, robust,
   but it is not a formal interval certificate in Q(ζ84)). For adding ≥20
   points not everything was ruled out.
5. **Lower bound:** the linear improvements are from the 2026 literature and their
   complete proofs were not re-proved (only the elementary arithmetic part of
   Ágoston–Bhowmick); McKenna/Bhowmick are cited as state of the art. The
   “elementary” bounds in the table may not be optimal for small n.
6. **Q(ζ84):** the exact verification uses Φ84 of degree 24 and a sparse
   representation; the basic tests (ζ⁸⁴=1, ζ⁴²=−1, i²=−1) pass and H8/Xichuan give
   the expected values, but an auditor should review the modular reduction
   of `exact_algebra.py`.

## 7. Files created (all inside this directory)

- `QWEN_NOTES_1082.md` (this file), `LOWER_BOUND_1082.md`,
  `LDC_ATTACK_1082.md`, `A90_ANALYSIS_1082.md`
- `rust/Cargo.toml`, `rust/Cargo.lock` (generated), `rust/src/bin/lattice.rs`,
  `rust/src/bin/anneal.rs`, `rust/src/bin/rings.rs`, `rust/src/bin/sym_hunt.rs`,
  `rust/src/bin/min_a90.rs`
- `scripts/exact_algebra.py`, `scripts/verify_constructions_exact.py`,
  `scripts/constructions_numeric.py`, `scripts/extendability_test.py`,
  `scripts/verify_lattice.py`, `scripts/verify_lattice_opt.py`,
  `scripts/lower_bound_audit.py`, `scripts/subset_search.py`,
  `scripts/analyze_candidates.py`, `scripts/run_all_checks.py`,
  `scripts/verify_hull_n18.py`, `scripts/stability_audit.py`,
  `scripts/ldc_attack_checks.py`, `scripts/verify_a90.py`
- `results/` (logs and witnesses; all reproducible with the commands above;
  includes `lat_*`, `anneal_*`, `rings_*`, `batch_anneal_rings_log.txt`,
  `deep_n18_log.txt`, `lattice_extra_log.txt`,
  `exact_constructions_log.txt`, `exact_constructions.json`,
  `xichuan_subset_search.json`, `xichuan42_pairs.txt`,
  `candidate_analysis.txt`, `run_all_checks_log.txt`)


## 8. Later update (2026-12-21)

See `PROOF.md`, `H_BOUND_1082.md`, `PRIORITY1_LDC_1082.md` and
`PRIORITY2_LDC_1082.md`: these added the hull bounds for n=18, the conditional
LDC with no 4 concyclic (explicit constants 3/10 and 3000) and the unconditional
LDC / linear improvement via the pinned distances theorem
verified in Lean 4 (`lean/`).

On 2026-12-22, `N18_GENERAL_1082.md` and `N20_25_GENERAL_1082.md` closed
16≤n≤25. The first open case is n=26.
