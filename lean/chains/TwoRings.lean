import Mathlib

/-!
# Two concentric circles (Theorem 4 of `RINGS_1082.md`, section 8)

Points `pt r a = r · e^{ia}` on a circle of radius `r` and `pt R b` on a circle of radius `R`, with angle sets
`A B : Finset Real.Angle`. We prove:

* `card_sub_le_two_mul`: the difference set `A - B` has at most twice as many elements as the set of distances;
* `two_rings`: if `|A| + |B| ≤ |A - B| + 1`, the `|A| + |B|` points determine at least `⌊(|A| + |B|)/2⌋`
  distances.

The hypothesis of `two_rings` is what Kneser's theorem gives when no nontrivial rotation leaves `A - B` invariant.
Kneser's theorem is not in Mathlib, so it is not proved here: it is an explicit hypothesis.
No hypothesis on collinearity is needed.
-/

open Finset Pointwise

namespace TwoRings

/-- The point of angle `θ` on the circle of radius `ρ` centred at `0`. -/
noncomputable def pt (ρ : ℝ) (θ : Real.Angle) : ℂ := (ρ : ℂ) * (θ.toCircle : ℂ)

/-- The distance between the points of angles `γ` and `0` on the circles of radii `r` and `R`. -/
noncomputable def h (r R : ℝ) (γ : Real.Angle) : ℝ := ‖(r : ℂ) * (γ.toCircle : ℂ) - R‖

/-- The set of distances determined by a finite set of points. -/
noncomputable def distances (P : Finset ℂ) : Finset ℝ := P.offDiag.image fun p => dist p.1 p.2

lemma norm_pt {ρ : ℝ} (hρ : 0 ≤ ρ) (θ : Real.Angle) : ‖pt ρ θ‖ = ρ := by
  simp [pt, abs_of_nonneg hρ]

lemma dist_pt (r R : ℝ) (a b : Real.Angle) : dist (pt r a) (pt R b) = h r R (a - b) := by
  have hb : (b.toCircle : ℂ) ≠ 0 := Circle.coe_ne_zero _
  have key : pt r a - pt R b = (b.toCircle : ℂ) * ((r : ℂ) * ((a - b).toCircle : ℂ) - R) := by
    rw [sub_eq_add_neg a b, Real.Angle.toCircle_add, Real.Angle.toCircle_neg, Circle.coe_mul,
      Circle.coe_inv]
    simp only [pt]
    field_simp
  rw [dist_eq_norm, key, norm_mul, Circle.norm_coe, one_mul]
  rfl

lemma h_sq (r R : ℝ) (γ : Real.Angle) :
    h r R γ ^ 2 = r ^ 2 + R ^ 2 - 2 * r * R * Real.Angle.cos γ := by
  have hc := Real.Angle.cos_sq_add_sin_sq γ
  rw [h, Complex.sq_norm, Complex.normSq_apply, Real.Angle.coe_toCircle]
  simp only [Complex.sub_re, Complex.sub_im, Complex.mul_re, Complex.mul_im, Complex.add_re,
    Complex.add_im, Complex.ofReal_re, Complex.ofReal_im, Complex.I_re, Complex.I_im]
  nlinarith [hc]

lemma h_eq {r R : ℝ} (hr : 0 < r) (hR : 0 < R) {γ γ' : Real.Angle} (e : h r R γ' = h r R γ) :
    γ' = γ ∨ γ' = -γ := by
  have e2 : h r R γ' ^ 2 = h r R γ ^ 2 := by rw [e]
  rw [h_sq, h_sq] at e2
  have hc : Real.Angle.cos γ' = Real.Angle.cos γ := by
    have : 2 * r * R ≠ 0 := by positivity
    have := mul_left_cancel₀ this (by linarith : 2 * r * R * Real.Angle.cos γ' = 2 * r * R * Real.Angle.cos γ)
    exact this
  exact Real.Angle.cos_eq_iff_eq_or_eq_neg.mp hc

lemma pt_injective {ρ : ℝ} (hρ : ρ ≠ 0) : Function.Injective (pt ρ) := by
  intro a b e
  have : (a.toCircle : ℂ) = (b.toCircle : ℂ) := by
    simp only [pt] at e
    exact mul_left_cancel₀ (by exact_mod_cast hρ) e
  have hab : a.toCircle = b.toCircle := Circle.ext this
  rw [← Real.Angle.arg_toCircle a, ← Real.Angle.arg_toCircle b, hab]

open Classical in
noncomputable instance : DecidableEq Real.Angle := Classical.decEq _

variable (r R : ℝ) (A B : Finset Real.Angle)

/-- The point set: `A` on the circle of radius `r`, `B` on the circle of radius `R`. -/
noncomputable def P : Finset ℂ := A.image (pt r) ∪ B.image (pt R)

theorem card_P (hr : 0 < r) (hrR : r < R) : (P r R A B).card = A.card + B.card := by
  have hR : 0 < R := hr.trans hrR
  rw [P, card_union_of_disjoint, card_image_of_injective _ (pt_injective hr.ne'),
    card_image_of_injective _ (pt_injective hR.ne')]
  rw [Finset.disjoint_left]
  intro x hx hx'
  obtain ⟨a, -, rfl⟩ := mem_image.mp hx
  obtain ⟨b, -, e⟩ := mem_image.mp hx'
  have := congrArg norm e
  rw [norm_pt hr.le, norm_pt hR.le] at this
  linarith

theorem card_sub_le_two_mul (hr : 0 < r) (hrR : r < R) :
    (A - B).card ≤ 2 * (distances (P r R A B)).card := by
  have hR : 0 < R := hr.trans hrR
  have step1 : (A - B).card ≤ 2 * ((A - B).image (h r R)).card := by
    apply card_le_mul_card_image
    intro v hv
    obtain ⟨γ, -, rfl⟩ := mem_image.mp hv
    calc ((A - B).filter fun x => h r R x = h r R γ).card ≤ ({γ, -γ} : Finset Real.Angle).card := by
          apply card_le_card
          intro x hx
          rcases h_eq hr hR (mem_filter.mp hx).2 with rfl | rfl <;> simp
      _ ≤ 2 := card_le_two
  have step2 : (A - B).image (h r R) ⊆ distances (P r R A B) := by
    intro v hv
    obtain ⟨γ, hγ, rfl⟩ := mem_image.mp hv
    obtain ⟨a, ha, b, hb, rfl⟩ := mem_sub.mp hγ
    rw [distances, mem_image]
    refine ⟨(pt r a, pt R b), ?_, dist_pt r R a b⟩
    rw [mem_offDiag]
    refine ⟨mem_union_left _ (mem_image_of_mem _ ha), mem_union_right _ (mem_image_of_mem _ hb), ?_⟩
    intro e
    have := congrArg norm e
    rw [norm_pt hr.le, norm_pt hR.le] at this
    linarith
  exact step1.trans (Nat.mul_le_mul_left 2 (card_le_card step2))

/-- **Theorem 4** (two circles), with Kneser's inequality as a hypothesis. -/
theorem two_rings (hr : 0 < r) (hrR : r < R) (hK : A.card + B.card ≤ (A - B).card + 1) :
    (P r R A B).card / 2 ≤ (distances (P r R A B)).card := by
  have := card_sub_le_two_mul r R A B hr hrR
  rw [card_P r R A B hr hrR]
  omega

end TwoRings
