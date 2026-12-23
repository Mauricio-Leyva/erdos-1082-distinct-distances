import Erdos1082
/-!
# The chains for 20, 22 and 24 points

`step` (proved in `Erdos1082.lean`) turns a set with `N` points and at most `k + 1` distances and without a corona of `2t + 2` or
`2t + 1` points into a subset with `N - t` points and at most `k` distances.  Three or four such steps reduce the statement
"`N` points have at least `N / 2` distances" to finitely many patterns.  The finite computations are the hypotheses below.
-/
namespace Erdos1082
open Finset

/-- What the computations show for one chain: sizes `n₀ > n₁ > n₂ > n₃`, at most `d + 3, d + 2, d + 1, d` distances. -/
structure Computations (n₀ n₁ n₂ n₃ d t₀ : ℕ) : Prop where
  s1 : ∀ X, GP X → Few X n₀ (d + 3) → ¬ HasCorona X (t₀ + 1)
  s2 : ∀ X, GP X → Few X n₀ (d + 3) → ∀ P1 ⊆ X, Few P1 n₁ (d + 2) → ¬ HasCorona P1 5
  s3 : ∀ X, GP X → Few X n₀ (d + 3) → ∀ P1 ⊆ X, Few P1 n₁ (d + 2) → ∀ P2 ⊆ P1, Few P2 n₂ (d + 1) →
    ∀ Z ⊆ P2, ¬ HasCorona Z 4
  main : ∀ X, GP X → Few X n₀ (d + 3) → ∀ P1 ⊆ X, Few P1 n₁ (d + 2) → ∀ P2 ⊆ P1, Few P2 n₂ (d + 1) →
    ∀ P3 ⊆ P2, Few P3 n₃ d → n₃ = 9 → ∀ S ⊆ P3, ¬ Few S 6 (d - 1)
  main' : ∀ X, GP X → Few X n₀ (d + 3) → ∀ P1 ⊆ X, Few P1 n₁ (d + 2) → ∀ P2 ⊆ P1, Few P2 n₂ (d + 1) →
    ∀ P3 ⊆ P2, n₃ ≠ 9 → ¬ Few P3 n₃ d

theorem Computations.bound {n₀ n₁ n₂ n₃ d t₀ : ℕ} (c : Computations n₀ n₁ n₂ n₃ d t₀) (h0 : n₁ + t₀ ≤ n₀) (h1 : n₂ + 4 ≤ n₁)
    (h2 : n₃ + 3 ≤ n₂) (hd : 1 ≤ d) (X : Finset Pt) (hX : GP X) (hn : n₀ ≤ X.card) : d + 4 ≤ (dists X).card := by
  by_contra k
  obtain ⟨X', hX', e⟩ := exists_subset_card_eq hn
  have hF : Few X' n₀ (d + 3) := ⟨e, (card_le_card (dists_mono hX')).trans (by omega)⟩
  have g0 := hX.mono hX'
  obtain ⟨P1, a1, f1⟩ := step (n := n₁) (k := d + 2) g0 hF (by omega) h0 (c.s1 X' g0 hF)
  obtain ⟨P2, a2, f2⟩ := step (n := n₂) (k := d + 1) (g0.mono a1) f1 (by omega) h1 (c.s2 X' g0 hF P1 a1 f1)
  have s3' := c.s3 X' g0 hF P1 a1 f1 P2 a2 f2
  obtain ⟨P3, a3, f3⟩ := step (n := n₃) (k := d) (g0.mono (a2.trans a1)) f2 (by omega) h2 (s3' P2 subset_rfl)
  by_cases h9 : n₃ = 9
  · obtain ⟨S, a4, f4⟩ := step (n := 6) (k := d - 1) (g0.mono (a3.trans (a2.trans a1)))
      (by rw [Nat.sub_add_cancel hd]; exact f3) (by omega) (by omega) (s3' P3 a3)
    exact c.main X' g0 hF P1 a1 f1 P2 a2 f2 P3 a3 f3 h9 S a4 f4
  · exact c.main' X' g0 hF P1 a1 f1 P2 a2 f2 P3 a3 h9 f3

/-- **Q1 for `20 ≤ n ≤ 25`**, from the three sets of finite computations. -/
theorem q1_20_to_25 (c20 : Computations 20 14 10 7 6 6) (c22 : Computations 22 16 12 9 7 6)
    (c24 : Computations 24 16 12 9 8 8) (X : Finset Pt) (hX : GP X) (h1 : 20 ≤ X.card) (h2 : X.card ≤ 25) :
    X.card / 2 ≤ (dists X).card := by
  rcases Nat.lt_or_ge X.card 22 with h | h
  · have := c20.bound (by norm_num) (by norm_num) (by norm_num) (by norm_num) X hX h1; omega
  · rcases Nat.lt_or_ge X.card 24 with h' | h'
    · have := c22.bound (by norm_num) (by norm_num) (by norm_num) (by norm_num) X hX h; omega
    · have := c24.bound (by norm_num) (by norm_num) (by norm_num) (by norm_num) X hX h'; omega

#print axioms q1_20_to_25
end Erdos1082
