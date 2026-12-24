# The reduction for $16\le n\le25$ in Lean 4

A Lean project of its own (Lean 4.35.0, Mathlib v4.35.0), apart from the audit copy in the parent folder.

| File | Content |
| --- | --- |
| `Erdos1082.lean` | Longest distances of a set with no three collinear: they cross, and either few points meet all of them or there is a *corona* (Lemmas 1–3 of `N18_GENERAL_1082.md`). One step of the chain (`step`). Growth of distances in a convex polygon (`strict_growth`, the core of Lemma 4) |
| `Order.lean` | A corona given by its edges is a strictly convex polygon whose opposite vertices are at the largest distance (`Diam.odd_corona`, `Diam.even_corona`) |
| `TwoRings.lean` | Theorem 4 of `RINGS_1082.md` §8: $n$ points on two concentric circles with angle sets $A$, $B$ determine at least $|A-B|/2$ distances (`card_sub_le_two_mul`), hence at least $\lfloor n/2\rfloor$ when $|A-B|\ge|A|+|B|-1$ (`two_rings`). That inequality is what Kneser's theorem gives when $A-B$ is aperiodic; Kneser's theorem is not in Mathlib and is a hypothesis here |
| `Chains.lean` | `q1_20_to_25`: every set of $n$ points with no three collinear, $20\le n\le25$, has at least $\lfloor n/2\rfloor$ distances, **if** the finite computations for 20, 22 and 24 points are right |

**What Lean does not check.** The finite computations (`rust/chains/`) are the hypotheses `Computations …` of `q1_20_to_25`; they say that none of the four cases of `N20_25_GENERAL_1082.md` occurs.
The step from the cyclic order to tables of ranks is in the note, not in Lean.

No `sorry`, no `native_decide`, no axioms beyond `propext`, `Classical.choice` and `Quot.sound` (`results/n20_25/lean_build.log`).

```bash
lake exe cache get
lake build
```
