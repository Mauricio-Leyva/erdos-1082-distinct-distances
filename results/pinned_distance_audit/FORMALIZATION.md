# Lean proof of the one-third question in Erdős Problem 654

There are absolute constants $`c>0`$ and $`N`$ such that every set of $`n\ge N`$ points in the Euclidean plane with no four on a common circle has a point determining more than $`(1/3+c)n`$ distinct positive distances. The **average** over all points also exceeds this bound, with the same constant. Collinearities are unrestricted. The theorem proves existence of the constants without estimating their numerical values. [Erdős, 1987, p. 168](https://users.renyi.hu/~p_erdos/1987-27.pdf#page=2) · [Formal Conjectures, 654(ii)](https://github.com/google-deepmind/formal-conjectures/blob/339eb89fa3ccad70e71e864ec31b33ec5810345e/FormalConjectures/ErdosProblems/654.lean#L62-L64) · [Lean theorem](../../lean/Conjectures/ErdosPinnedDistanceTheorem.lean) · [Written proof](ARBITRARY-COLLINEARITIES.md).

The theorem `erdos_654_one_third` proves both inequalities. Its definition of a pinned distance removes the pin before counting the distinct radii. An independent Lean comparison proves equivalence between the circle cap and the Formal Conjectures definition using four-element cospherical subsets, proves equality of the two distance counts, and derives the upstream eventual single-pin statement. The comparison also derives the combined mean bound under either geometric hypothesis from `meanGap`. A second comparison checks the 1987 coefficient $`(1+c)/3`$ by substituting $`c=3\eta`$. The site-centered relaxation has a separate status on the result page. [Statement comparison](verification/complete/MissionMatch.lean) · [Combined theorem](../../lean/Conjectures/ErdosPinnedDistanceTheorem.lean) · [1987 geometric formulation](https://github.com/1337isnot1337/solved-conjectures/blob/910107781f37cc9857ff8e6dc561d05061f10007/results/erdos-general-position-pinned-distances/verification/statement/GeometricStatement.lean) · [Independent geometric-statement kernel replay](https://github.com/1337isnot1337/solved-conjectures/blob/9c68abb98df13872dc2bb9ec261bfed2c56f86d9/results/erdos-general-position-pinned-distances/verification/statement/receipt.json) · [Result and scope](README.md).

## Arbitrary collinearities

| Step in the written proof | Checked Lean declarations |
| --- | --- |
| Extract a near-extremal sequence, count its exceptional radius classes, and bound triples of bases in a local set | `nearExtremal_of_noFour_failure`, `local_three_base_bound_explicit`. [Local incidence bound](../../lean/Conjectures/ErdosPinnedDistanceIncidenceLocal.lean) |
| Bound the number of sites on a line using the degree-eight intersection bound and a grid count (Appendix A) | `collinear_sparsity_of_near_extremal`. [Planar incidence estimate](../../lean/Conjectures/ErdosPinnedDistanceIncidencePlane.lean) |
| Use farthest-site sampling, the eight orders and subsequence extraction to obtain a closed chain of positive mass in the original ranks | `farthest_sample_moment`, `positive_chain_of_iid`, `exists_marked_root`. [Sampling](../../lean/Conjectures/ErdosPinnedDistanceHullEstimate.lean) · [Marked root](../../lean/Conjectures/ErdosPinnedDistanceHullMarkedRoot.lean) |
| Bound reflected partners between line families by popular midpoints, small doubling, and a rich-ray estimate (Appendix B) | `euclidean_carrier_family_bound`. [Line-family estimate](../../lean/Conjectures/ErdosPinnedDistanceCarrierFamily.lean) |
| Control collisions using weighted finite quadruples and the line-family bound (Appendix C) | `terminal_collision_obstruction`, `NearExtremal.spatial_chain_zero`, `NearExtremal.rank_chain_complement`. [Terminal consequences](../../lean/Conjectures/ErdosPinnedDistanceCarrierTerminals.lean) |
| Normalize the node, extract a joint limit, and localize at a spatial atom while retaining the ranks and the strict chain inequality | `normalize_node_compact`, `node_marks_are_atomic`, `zoom_positive_atom`, `ChainNode.child_intervals`. [Normalization](../../lean/Conjectures/ErdosPinnedDistanceNodeCompact.lean) · [Child intervals](../../lean/Conjectures/ErdosPinnedDistanceDescentIntervals.lean) |
| Construct a child of strictly smaller width, use the fixed positive lower bound, and iterate to a contradiction | `ChainNode.smaller`, `ChainNode.width_lower`, `no_infinite_width_descent`. [Child construction](../../lean/Conjectures/ErdosPinnedDistanceDescentStep.lean) · [Width bound](../../lean/Conjectures/ErdosPinnedDistanceDescentStop.lean) · [Conclusion](../../lean/Conjectures/ErdosPinnedDistanceTheorem.lean) |

The 2 December 2026 revision gives the finite descent used by Lean. The ranks stay attached to sites in the original sets. At each step a child retains the strict inequality between the mass of the chain and that of its neighborhood outside the chain. Its width decreases by a uniform factor, whereas the terminal inequality gives every such node a fixed positive width. The contradiction occurs after finitely many steps. Project reviewers checked the translation of the incidence estimates, sampling, rank laws, terminal inequalities and descent. The planar incidence argument adapts the crossing-lemma formalization from Hongjin He's repository, with attribution and the upstream license in the module. [Descent](ARBITRARY-COLLINEARITIES.md#descent-inside-rank-intervals) · [Crossing-lemma source and license](../../lean/Conjectures/ErdosPinnedDistanceIncidenceCrossing.lean) · [Original written review](UNRESTRICTED-REVIEW.md).

## Reproduce the complete proof check

From the repository root, with the pinned Lean toolchain and mathlib available, run

```bash
python3 scripts/verify_lean_target.py --root Conjectures.ErdosPinnedDistanceTheorem \
  --require ErdosPinnedDistances.erdos_654_one_third \
  --require ErdosPinnedDistances.meanGap --out /tmp/erdos-654-audit
(cd lean && lake env lean -DwarningAsError=true \
  ../results/erdos-general-position-pinned-distances/verification/complete/MissionMatch.lean)
```

Under Lean 4.35.0, all 150 project modules in the final theorem’s import closure rebuilt from source with warnings treated as errors and replayed in the stock Lean kernel. The declaration audit covered all 1,787 project declarations in the 150-module proof, including 1,393 theorems and 399 private declarations. Its axiom allowlist was `propext`, `Classical.choice`, and `Quot.sound`. The separate statement comparison also reports just these axioms for the exact catalogue formulation. [Verification receipt and source hashes](verification/complete/receipt.json) · [All-declaration audit](verification/complete/TargetAudit.lean) · [Exact catalogue statement](verification/complete/MissionMatch.lean) · [Statement kernel replay](verification/complete/statement.json).

## No three collinear, with unrestricted circle multiplicities

For every sufficiently large finite set of points in the Euclidean plane with no three collinear, the mean number of distinct positive distances from a site exceeds one third of the set size by an absolute positive proportion. The same proportion works for the maximum. Lean proves this for unrestricted circle multiplicities. The theorem gives existence of both constants. [Theorem statement](../../lean/Conjectures/ErdosPinnedDistance.lean) · [Written proof](PROOF.md).

| Step in the written proof | Checked Lean declarations |
| --- | --- |
| Count ordered isosceles triangles in two ways and bound the deviation from classes of size three | `isosceles_double_count`, `squared_defect_le`, `counterexample_sequence` |
| Count the two ordered completions and control all six pair marginals | `quadrupleCount_eq`, `pinBase_discrepancy`, `baseBase_discrepancy` |
| Normalize a smallest disk, discard its far tail, extract a joint law on a compact disk, and identify each pair law with the independent product | `smallest_covering_disk`, `threefold_disk_tail`, `noThree_compact_limit` |
| Exclude finite support and a circle together with its center | `finite_diameter_obstruction`, `LimitLaw.distinct_bases`, `LimitLaw.normality_impossible` |
| Center the paraboloid lift, prove its covariance positive definite, whiten it, and force support normality | `LimitLaw.covariance_posDef`, `LimitLaw.whitened_support_parallel` |
| Classify the normal points of the quartic and rule out the limiting law | `normalSet_finite_or_circle`, `LimitLaw.impossible_of_compact_support` |
| Derive the strict average bound and select a pin with the same improvement | `noThree_meanGap`, `large_pin_of_mean`, `erdos_1987_general_position` |

The written argument follows Lean's two-dimensional Gram determinant proof of the diameter lemma and its elimination in the original coordinates for the quartic. On 2 December 2026 a second project agent compared the revised proof with the declarations above, including normalization, pair marginals, covariance, and the quantifiers in the final theorem. [Diameter proof](../../lean/Conjectures/ErdosPinnedDistanceDiameter.lean) · [Quartic elimination](../../lean/Conjectures/ErdosPinnedDistanceParaboloid.lean) · [Compactness](../../lean/Conjectures/ErdosPinnedDistanceWeakCompact.lean) · [Covariance](../../lean/Conjectures/ErdosPinnedDistanceCovariance.lean).

### General-position verification

The target check rebuilt all 22 project modules in the import closure with warnings treated as errors, audited all 270 declarations (216 theorems), and replayed the closure using the stock Lean kernel. Its axiom allowlist was `propext`, `Classical.choice`, and `Quot.sound`. From the repository root, after installing the pinned Lean and mathlib dependencies, run

```bash
python3 scripts/verify_lean_target.py --root Conjectures.ErdosPinnedDistance \
  --require ErdosPinnedDistances.erdos_1987_general_position \
  --require ErdosPinnedDistances.meanGap_iff_noFour --out /tmp/pinned-distance-audit
```

The archived run required 23 named endpoints. Its receipt lists every source hash and command. [Receipt](verification/general-position/receipt.json) · [Audit source](verification/general-position/TargetAudit.lean).
