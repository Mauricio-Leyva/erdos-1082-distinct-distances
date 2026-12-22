import Conjectures.ErdosPinnedDistances

namespace Prove2MePinnedDistance

abbrev Plane := EuclideanSpace ℝ (Fin 2)

noncomputable def pinnedCount (P : Finset Plane) (p : Plane) : ℕ := by
  classical
  exact ((P.erase p).image (dist p)).card

def noFourCocircular (P : Finset Plane) : Prop :=
  ∀ (c : Plane) (r : ℝ), (P.filter (fun p => dist c p = r)).card ≤ 3

def noThreeCollinear (P : Finset Plane) : Prop :=
  ∀ a ∈ P, ∀ b ∈ P, ∀ c ∈ P, a ≠ b → a ≠ c → b ≠ c →
    ¬ Collinear ℝ ({a, b, c} : Set Plane)

end Prove2MePinnedDistance

open Prove2MePinnedDistance
open scoped BigOperators
example : ErdosPinnedDistances.MeanGap ↔ (∃ (η : ℝ) (N : ℕ), 0 < η ∧ ∀ P : Finset Plane, N ≤ P.card →
      (noThreeCollinear P ∨ noFourCocircular P) →
      (1 / 3 + η) * (P.card : ℝ)^2 < ∑ p ∈ P, (pinnedCount P p : ℝ)) := Iff.rfl
