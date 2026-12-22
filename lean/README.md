# Lean 4 audit of the pinned-distance theorem used in Priority 2

This directory is a **minimal audit copy** of the 22-module Lean 4 closure for
the theorem `ErdosPinnedDistances.erdos_1987_general_position` from

- repository: <https://github.com/1337isnot1337/solved-conjectures>
- commit: `7ab4f7d87840` (2 December 2026 verification receipt)
- original licence: MIT (see `LICENSE-solved-conjectures`)

The theorem states, with **no restriction on concyclic points**:

> There exist absolute constants `η > 0` and `N` such that every finite
> planar set `P` with `|P| ≥ N` and no three collinear points satisfies
> `∑ x ∈ P, pinnedCount P x > (1/3 + η) |P|²`, and some point `x ∈ P`
> satisfies `pinnedCount P x > (1/3 + η) |P|`.

The 22 files under `Conjectures/` are byte-identical (SHA-256) to the archived
verification receipt `results/pinned_distance_audit/general_position_receipt.json`.
No `sorry`, `admit`, `native_decide` or custom axioms occur in those files.
`CheckErdosPinned.lean` prints the axiom closure and the exact statement.

## Reproduction

Requires Lean `leanprover/lean4:v4.35.0` and network access for Mathlib
`v4.35.0` (cache).

```bash
cd lean
lake update
lake exe cache get
lake build Conjectures.ErdosPinnedDistance
lake env lean -DwarningAsError=true CheckErdosPinned.lean
```

Expected final line:

```text
'ErdosPinnedDistances.erdos_1987_general_position' depends on axioms: [propext, Classical.choice, Quot.sound]
```

The proof and its independent mathematical review are in
`../results/pinned_distance_audit/PROOF.md` and `REVIEW.md`.
