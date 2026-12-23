import Mathlib.Tactic
import Mathlib.Basic.Real.Basic
import Mathlib.Data.Finset.Prod

/-! Erdős problem 1082: the geometric lemmas behind the finite cases. -/

open Finset

namespace Erdos1082

abbrev Pt := ℝ × ℝ

/-- squared distance -/
def sq (p q : Pt) : ℝ := (p.1 - q.1) ^ 2 + (p.2 - q.2) ^ 2

/-- twice the signed area of `abc` -/
def cr (a b c : Pt) : ℝ := (b.1 - a.1) * (c.2 - a.2) - (b.2 - a.2) * (c.1 - a.1)

/-- no three collinear -/
def GP (X : Finset Pt) : Prop :=
  ∀ a ∈ X, ∀ b ∈ X, ∀ c ∈ X, a ≠ b → a ≠ c → b ≠ c → cr a b c ≠ 0

/-- the set of (squared) distances of `X` -/
noncomputable def dists (X : Finset Pt) : Finset ℝ := by
  classical exact X.offDiag.image fun p => sq p.1 p.2

theorem sq_comm (p q : Pt) : sq p q = sq q p := by unfold sq; ring

theorem sq_pos {p q : Pt} (h : p ≠ q) : 0 < sq p q := by
  unfold sq
  rcases lt_or_eq_of_le (add_nonneg (sq_nonneg (p.1 - q.1)) (sq_nonneg (p.2 - q.2))) with h1 | h1
  · exact h1
  · exfalso; apply h
    have h2 : p.1 - q.1 = 0 := by nlinarith [sq_nonneg (p.1 - q.1), sq_nonneg (p.2 - q.2)]
    have h3 : p.2 - q.2 = 0 := by nlinarith [sq_nonneg (p.1 - q.1), sq_nonneg (p.2 - q.2)]
    exact Prod.ext (by linarith) (by linarith)

theorem mem_dists {X : Finset Pt} {d : ℝ} : d ∈ dists X ↔ ∃ p ∈ X, ∃ q ∈ X, p ≠ q ∧ sq p q = d := by
  classical
  unfold dists
  rw [mem_image]
  constructor
  · rintro ⟨⟨p, q⟩, h, e⟩
    rw [mem_offDiag] at h
    exact ⟨p, h.1, q, h.2.1, h.2.2, e⟩
  · rintro ⟨p, hp, q, hq, h, e⟩
    exact ⟨(p, q), mem_offDiag.2 ⟨hp, hq, h⟩, e⟩

/-- Coordinates along `w`: if `c` is not lower than `d` above the line `ab`, then `|cd| = |ab|` is impossible. -/
theorem same_side_aux {ex ey dx dy wx wy M : ℝ} (hM : ex ^ 2 + ey ^ 2 = M) (hw : wx ^ 2 + wy ^ 2 = M)
    (hM0 : 0 < M) (hd : 0 < ex * dy - ey * dx) (hwy : 0 ≤ ex * wy - ey * wx)
    (d1 : dx ^ 2 + dy ^ 2 ≤ M) (d2 : (dx - ex) ^ 2 + (dy - ey) ^ 2 ≤ M)
    (c1 : (dx + wx) ^ 2 + (dy + wy) ^ 2 ≤ M) (c2 : (dx + wx - ex) ^ 2 + (dy + wy - ey) ^ 2 ≤ M) : False := by
  -- p = d·e, q = w·e, r = e×d, s = e×w
  set p := ex * dx + ey * dy with hp
  set q := ex * wx + ey * wy with hq
  set r := ex * dy - ey * dx with hr
  set s := ex * wy - ey * wx with hs
  have e1 : p ^ 2 + r ^ 2 = M * (dx ^ 2 + dy ^ 2) := by rw [hp, hr, ← hM]; ring
  have e2 : p * q + r * s = M * (dx * wx + dy * wy) := by rw [hp, hq, hr, hs, ← hM]; ring
  have e3 : (p - M) ^ 2 + r ^ 2 = M * ((dx - ex) ^ 2 + (dy - ey) ^ 2) := by rw [hp, hr, ← hM]; ring
  have e4 : (p - M) * q + r * s = M * ((dx - ex) * wx + (dy - ey) * wy) := by
    rw [hp, hq, hr, hs, ← hM]; ring
  have hr2 : 0 < r ^ 2 := by positivity
  have hrs : 0 ≤ r * s := mul_nonneg hd.le hwy
  have f1 : 2 * (dx * wx + dy * wy) + (dx ^ 2 + dy ^ 2) ≤ 0 := by
    have : (dx + wx) ^ 2 + (dy + wy) ^ 2 = 2 * (dx * wx + dy * wy) + (dx ^ 2 + dy ^ 2) + (wx ^ 2 + wy ^ 2) := by ring
    linarith
  have f2 : 2 * ((dx - ex) * wx + (dy - ey) * wy) + ((dx - ex) ^ 2 + (dy - ey) ^ 2) ≤ 0 := by
    have : (dx + wx - ex) ^ 2 + (dy + wy - ey) ^ 2 =
      2 * ((dx - ex) * wx + (dy - ey) * wy) + ((dx - ex) ^ 2 + (dy - ey) ^ 2) + (wx ^ 2 + wy ^ 2) := by ring
    linarith
  have g1 : p * q < 0 := by
    have m := mul_nonpos_of_nonneg_of_nonpos hM0.le f1
    rw [mul_add, ← e1, mul_left_comm, ← e2] at m
    linarith [sq_nonneg p]
  have g2 : (p - M) * q < 0 := by
    have m := mul_nonpos_of_nonneg_of_nonpos hM0.le f2
    rw [mul_add, ← e3, mul_left_comm, ← e4] at m
    linarith [sq_nonneg (p - M)]
  have hdd : 0 < dx ^ 2 + dy ^ 2 := by
    by_contra h
    have := mul_nonpos_of_nonneg_of_nonpos hM0.le (not_lt.1 h)
    linarith [sq_nonneg p]
  have h1 : 0 < p := by
    have : (dx - ex) ^ 2 + (dy - ey) ^ 2 = dx ^ 2 + dy ^ 2 - 2 * p + (ex ^ 2 + ey ^ 2) := by rw [hp]; ring
    linarith
  have h2 : p < M := by
    have : M * (dx ^ 2 + dy ^ 2) ≤ M * M := mul_le_mul_of_nonneg_left d1 hM0.le
    by_contra h
    have := mul_self_le_mul_self hM0.le (not_lt.1 h)
    nlinarith
  rcases lt_trichotomy q 0 with h | h | h
  · linarith [mul_pos_of_neg_of_neg (sub_neg.2 h2) h]
  · rw [h, mul_zero] at g1; exact lt_irrefl _ g1
  · linarith [mul_pos h1 h]

/-- Lemma 1: two disjoint pairs at the largest distance cross: `c`, `d` are not strictly on the same side of `ab`. -/
theorem not_same_side {a b c d : Pt} {M : ℝ} (hM0 : 0 < M) (ab : sq a b = M) (cd : sq c d = M)
    (ac : sq a c ≤ M) (ad : sq a d ≤ M) (bc : sq b c ≤ M) (bd : sq b d ≤ M) :
    ¬ (0 < cr a b c ∧ 0 < cr a b d) := by
  have key : ∀ c d : Pt, sq c d = M → sq a c ≤ M → sq a d ≤ M → sq b c ≤ M → sq b d ≤ M →
      0 < cr a b d → cr a b d ≤ cr a b c → False := by
    intro c d cd ac ad bc bd hd hle
    unfold sq at *; unfold cr at hd hle
    exact same_side_aux (ex := b.1 - a.1) (ey := b.2 - a.2) (dx := d.1 - a.1) (dy := d.2 - a.2)
      (wx := c.1 - d.1) (wy := c.2 - d.2) (M := M) (by linarith) (by linarith) hM0 (by linarith)
      (by linarith) (by linarith) (by linarith) (by ring_nf; ring_nf at ac; linarith) (by ring_nf; ring_nf at bc; linarith)
  rintro ⟨hc, hd⟩
  rcases le_total (cr a b d) (cr a b c) with h | h
  · exact key c d cd ac ad bc bd hd h
  · exact key d c (by rw [sq_comm]; exact cd) ad ac bd bc hc h

theorem cr_swap (a b c : Pt) : cr b a c = - cr a b c := by unfold cr; ring

theorem cross {X : Finset Pt} (hX : GP X) {M : ℝ} (hM : ∀ p ∈ X, ∀ q ∈ X, sq p q ≤ M) {a b c d : Pt}
    (ha : a ∈ X) (hb : b ∈ X) (hc : c ∈ X) (hd : d ∈ X) (hab : a ≠ b) (hac : a ≠ c) (had : a ≠ d)
    (hbc : b ≠ c) (hbd : b ≠ d) (ab : sq a b = M) (cd : sq c d = M) : cr a b c * cr a b d < 0 := by
  have hM0 : 0 < M := ab ▸ sq_pos hab
  have h1 := not_same_side hM0 ab cd (hM a ha c hc) (hM a ha d hd) (hM b hb c hc) (hM b hb d hd)
  have h2 := not_same_side hM0 (by rw [sq_comm]; exact ab) cd (hM b hb c hc) (hM b hb d hd) (hM a ha c hc)
    (hM a ha d hd)
  rw [cr_swap a b c, cr_swap a b d] at h2
  have n1 := hX a ha b hb c hc hab hac hbc
  have n2 := hX a ha b hb d hd hab had hbd
  rcases lt_or_gt_of_ne n1 with x | x <;> rcases lt_or_gt_of_ne n2 with y | y
  · exact absurd ⟨by linarith, by linarith⟩ h2
  · exact mul_neg_of_neg_of_pos x y
  · exact mul_neg_of_pos_of_neg x y
  · exact absurd ⟨x, y⟩ h1

/-- Removing a set that meets every pair at the largest distance removes that distance. -/
theorem card_dists_sdiff [DecidableEq Pt] {X C : Finset Pt} {M : ℝ} (hM : M ∈ dists X)
    (hC : ∀ p ∈ X, ∀ q ∈ X, sq p q = M → p ≠ q → p ∈ C ∨ q ∈ C) : (dists (X \ C)).card + 1 ≤ (dists X).card := by
  classical
  have h : dists (X \ C) ⊆ (dists X).erase M := by
    intro d hd
    obtain ⟨p, hp, q, hq, hpq, e⟩ := mem_dists.1 hd
    rw [mem_sdiff] at hp hq
    refine mem_erase.2 ⟨fun he => ?_, mem_dists.2 ⟨p, hp.1, q, hq.1, hpq, e⟩⟩
    rcases hC p hp.1 q hq.1 (e.trans he) hpq with h | h
    · exact hp.2 h
    · exact hq.2 h
  have := card_le_card h
  rw [card_erase_of_mem hM] at this
  have : 0 < (dists X).card := card_pos.2 ⟨M, hM⟩
  omega

/-- Three points with the same value of `|pa|² - |pb|²` are collinear.  This gives both incidence rules used for patterns: at most
two points of `X` have prescribed distances to `a` and `b`, and at most two are equidistant from `a` and `b`. -/
theorem collinear_of_same_difference {a b p q r : Pt} {s : ℝ} (hab : a ≠ b) (hp : sq p a - sq p b = s)
    (hq : sq q a - sq q b = s) (hr : sq r a - sq r b = s) : cr p q r = 0 := by
  unfold sq at *; unfold cr
  set u := b.1 - a.1 with hu
  set v := b.2 - a.2 with hv
  have h1 : (q.1 - p.1) * u + (q.2 - p.2) * v = 0 := by rw [hu, hv]; linarith
  have h2 : (r.1 - p.1) * u + (r.2 - p.2) * v = 0 := by rw [hu, hv]; linarith
  have huv : u ≠ 0 ∨ v ≠ 0 := by
    by_contra h
    push Not at h
    exact hab (Prod.ext (by linarith [h.1]) (by linarith [h.2]))
  rcases huv with h | h
  · have : u * ((q.1 - p.1) * (r.2 - p.2) - (q.2 - p.2) * (r.1 - p.1)) = 0 := by
      linear_combination (r.2 - p.2) * h1 - (q.2 - p.2) * h2
    exact (mul_eq_zero.1 this).resolve_left h
  · have : v * ((q.1 - p.1) * (r.2 - p.2) - (q.2 - p.2) * (r.1 - p.1)) = 0 := by
      linear_combination (q.1 - p.1) * h2 - (r.1 - p.1) * h1
    exact (mul_eq_zero.1 this).resolve_left h

theorem two_circles {X : Finset Pt} (hX : GP X) {a b p q r : Pt} {s t : ℝ} (hab : a ≠ b) (hp : p ∈ X) (hq : q ∈ X)
    (hr : r ∈ X) (hpq : p ≠ q) (hpr : p ≠ r) (hqr : q ≠ r) (pa : sq p a = s) (qa : sq q a = s) (ra : sq r a = s)
    (pb : sq p b = t) (qb : sq q b = t) (rb : sq r b = t) : False :=
  hX p hp q hq r hr hpq hpr hqr
    (collinear_of_same_difference (s := s - t) hab (by rw [pa, pb]) (by rw [qa, qb]) (by rw [ra, rb]))

theorem bisector {X : Finset Pt} (hX : GP X) {a b p q r : Pt} (hab : a ≠ b) (hp : p ∈ X) (hq : q ∈ X)
    (hr : r ∈ X) (hpq : p ≠ q) (hpr : p ≠ r) (hqr : q ≠ r) (h1 : sq p a = sq p b) (h2 : sq q a = sq q b)
    (h3 : sq r a = sq r b) : False :=
  hX p hp q hq r hr hpq hpr hqr
    (collinear_of_same_difference (s := 0) hab (by linarith) (by linarith) (by linarith))

/-- The inequality used for the rank tables of coronas.  `a b c d` is a convex quadrilateral (its diagonals meet: `l1 a + l3 c =
l2 b + l4 d` with positive weights).  No quadruple `p q r s` has all sides at most as long and both diagonals at least as long,
unless all six lengths agree. -/
theorem convex_quadruple {a b c d p q r s : Pt} {l1 l2 l3 l4 : ℝ} (h1 : 0 < l1) (h2 : 0 < l2) (h3 : 0 < l3) (h4 : 0 < l4)
    (hs : l1 + l3 = l2 + l4) (hx : l1 * a.1 + l3 * c.1 = l2 * b.1 + l4 * d.1)
    (hy : l1 * a.2 + l3 * c.2 = l2 * b.2 + l4 * d.2) (ab : sq p q ≤ sq a b) (bc : sq q r ≤ sq b c)
    (cd : sq r s ≤ sq c d) (da : sq s p ≤ sq d a) (ac : sq a c ≤ sq p r) (bd : sq b d ≤ sq q s) :
    sq a b = sq p q ∧ sq b c = sq q r ∧ sq c d = sq r s ∧ sq d a = sq s p ∧ sq a c = sq p r ∧ sq b d = sq q s := by
  have key : ∀ a b c d : Pt, l1 * l2 * sq a b + l2 * l3 * sq b c + l3 * l4 * sq c d + l4 * l1 * sq d a
      - l1 * l3 * sq a c - l2 * l4 * sq b d
      = (l1 * a.1 + l3 * c.1 - l2 * b.1 - l4 * d.1) ^ 2 + (l1 * a.2 + l3 * c.2 - l2 * b.2 - l4 * d.2) ^ 2 := by
    intro a b c d
    have e : l4 = l1 + l3 - l2 := by linarith
    unfold sq; rw [e]; ring
  have k1 := key a b c d
  have k2 := key p q r s
  have z1 : l1 * a.1 + l3 * c.1 - l2 * b.1 - l4 * d.1 = 0 := by linarith
  have z2 : l1 * a.2 + l3 * c.2 - l2 * b.2 - l4 * d.2 = 0 := by linarith
  rw [z1, z2] at k1
  have t1 : 0 ≤ l1 * l2 * (sq a b - sq p q) := mul_nonneg (mul_pos h1 h2).le (sub_nonneg.2 ab)
  have t2 : 0 ≤ l2 * l3 * (sq b c - sq q r) := mul_nonneg (mul_pos h2 h3).le (sub_nonneg.2 bc)
  have t3 : 0 ≤ l3 * l4 * (sq c d - sq r s) := mul_nonneg (mul_pos h3 h4).le (sub_nonneg.2 cd)
  have t4 : 0 ≤ l4 * l1 * (sq d a - sq s p) := mul_nonneg (mul_pos h4 h1).le (sub_nonneg.2 da)
  have t5 : 0 ≤ l1 * l3 * (sq p r - sq a c) := mul_nonneg (mul_pos h1 h3).le (sub_nonneg.2 ac)
  have t6 : 0 ≤ l2 * l4 * (sq q s - sq b d) := mul_nonneg (mul_pos h2 h4).le (sub_nonneg.2 bd)
  have tot : l1 * l2 * (sq a b - sq p q) + l2 * l3 * (sq b c - sq q r) + l3 * l4 * (sq c d - sq r s)
      + l4 * l1 * (sq d a - sq s p) + l1 * l3 * (sq p r - sq a c) + l2 * l4 * (sq q s - sq b d) ≤ 0 := by
    linarith [sq_nonneg (l1 * p.1 + l3 * r.1 - l2 * q.1 - l4 * s.1),
      sq_nonneg (l1 * p.2 + l3 * r.2 - l2 * q.2 - l4 * s.2)]
  have fin : ∀ {l x y : ℝ}, 0 < l → l * (x - y) = 0 → x = y := fun hl h =>
    sub_eq_zero.1 ((mul_eq_zero.1 h).resolve_left hl.ne')
  exact ⟨fin (mul_pos h1 h2) (by linarith), fin (mul_pos h2 h3) (by linarith), fin (mul_pos h3 h4) (by linarith),
    fin (mul_pos h4 h1) (by linarith), (fin (mul_pos h1 h3) (by linarith)).symm,
    (fin (mul_pos h2 h4) (by linarith)).symm⟩

/-- Lemma 4 (strict growth in a corona): in a convex quadrilateral `a b c d` with `|db| ≤ |dc|` one has `|ab| < |ac|`.
It is applied with `a = u₀`, `b = uⱼ`, `c = uⱼ₊₁` and `d` the vertex at the largest distance from `c`. -/
theorem strict_growth {a b c d : Pt} {l1 l2 l3 l4 : ℝ} (h1 : 0 < l1) (h2 : 0 < l2) (h3 : 0 < l3) (h4 : 0 < l4)
    (hs : l1 + l3 = l2 + l4) (hx : l1 * a.1 + l3 * c.1 = l2 * b.1 + l4 * d.1)
    (hy : l1 * a.2 + l3 * c.2 = l2 * b.2 + l4 * d.2) (hbc : b ≠ c) (hd : sq d b ≤ sq d c) : sq a b < sq a c := by
  have e : l1 * (sq a c - sq a b) = l2 * sq b c + l3 * sq b c + l4 * (sq d c - sq d b) := by
    unfold sq
    linear_combination (2 * (b.1 - c.1)) * hx + (2 * (b.2 - c.2)) * hy
      + (c.1 ^ 2 + c.2 ^ 2 - b.1 ^ 2 - b.2 ^ 2) * hs
  have p := sq_pos hbc
  have : 0 < l1 * (sq a c - sq a b) := by
    rw [e]
    have := mul_nonneg h4.le (sub_nonneg.2 hd)
    have := mul_pos h2 p
    have := mul_pos h3 p
    linarith
  exact sub_pos.1 ((pos_iff_pos_of_mul_pos this).1 h1)

/-- At most `t` points of `Y` meet every pair at some distance `M` of `Y` (in the application the largest one). -/
def SmallCover (Y : Finset Pt) (t : ℕ) : Prop :=
  ∃ C ⊆ Y, C.card ≤ t ∧ ∃ M ∈ dists Y, ∀ p ∈ Y, ∀ q ∈ Y, sq p q = M → p ≠ q → p ∈ C ∨ q ∈ C

theorem dists_mono {Y Z : Finset Pt} (h : Z ⊆ Y) : dists Z ⊆ dists Y := by
  intro d hd
  obtain ⟨p, hp, q, hq, hpq, e⟩ := mem_dists.1 hd
  exact mem_dists.2 ⟨p, h hp, q, h hq, hpq, e⟩

/-- One step down: a small cover leaves `n` points with one distance less. -/
theorem descent {Y : Finset Pt} {t n k : ℕ} (hn : n + t ≤ Y.card) (hd : (dists Y).card ≤ k + 1)
    (hc : SmallCover Y t) : ∃ Z ⊆ Y, Z.card = n ∧ (dists Z).card ≤ k := by
  classical
  obtain ⟨C, hC, ht, M, hM, h⟩ := hc
  have h1 := card_dists_sdiff hM h
  have h2 : n ≤ (Y \ C).card := by rw [card_sdiff_of_subset hC]; omega
  obtain ⟨Z, hZ, hZn⟩ := exists_subset_card_eq h2
  refine ⟨Z, hZ.trans sdiff_subset, hZn, ?_⟩
  have := card_le_card (dists_mono hZ)
  omega

/-! ## The graph of the largest distance -/

/-- `Y` has no three collinear points and no distance above `M` (all distances are squared). -/
structure Diam (Y : Finset Pt) (M : ℝ) : Prop where
  gp : GP Y
  pos : 0 < M
  le : ∀ p ∈ Y, ∀ q ∈ Y, sq p q ≤ M

theorem Diam.ne {Y : Finset Pt} {M : ℝ} (h : Diam Y M) {p q : Pt} (e : sq p q = M) : p ≠ q := by
  rintro rfl
  have := h.pos
  unfold sq at e
  linarith [show (p.1 - p.1) ^ 2 + (p.2 - p.2) ^ 2 = 0 by ring]

theorem Diam.cross {Y : Finset Pt} {M : ℝ} (h : Diam Y M) {a b c d : Pt}
    (ha : a ∈ Y) (hb : b ∈ Y) (hc : c ∈ Y) (hd : d ∈ Y) (ab : sq a b = M) (cd : sq c d = M) (hac : a ≠ c)
    (had : a ≠ d) (hbc : b ≠ c) (hbd : b ≠ d) : cr a b c * cr a b d < 0 :=
  Erdos1082.cross h.gp h.le ha hb hc hd (h.ne ab) hac had hbc hbd ab cd

theorem cr_flip (a b c : Pt) : cr a c b = - cr a b c := by unfold cr; ring

/-- A partner `b` of `v` that lies between two other partners `a`, `c` has no partner except `v`. -/
theorem Diam.between {Y : Finset Pt} {M : ℝ} (h : Diam Y M) {v a b c w : Pt} (hv : v ∈ Y) (ha : a ∈ Y) (hb : b ∈ Y)
    (hc : c ∈ Y) (hw : w ∈ Y) (va : sq v a = M) (vb : sq v b = M) (vc : sq v c = M) (h1 : 0 < cr v a b)
    (h2 : 0 < cr v b c) (bw : sq b w = M) : w = v := by
  by_contra hwv
  have hM := h.pos
  have lab := h.le a ha b hb
  have lbc := h.le b hb c hc
  have hab : a ≠ b := by rintro rfl; unfold cr at h1; linarith [mul_comm (a.1 - v.1) (a.2 - v.2)]
  have hbc : b ≠ c := by rintro rfl; unfold cr at h2; linarith [mul_comm (b.1 - v.1) (b.2 - v.2)]
  have dab : 0 < (a.1 - v.1) * (b.1 - v.1) + (a.2 - v.2) * (b.2 - v.2) := by unfold sq at *; nlinarith
  have dcb : 0 < (c.1 - v.1) * (b.1 - v.1) + (c.2 - v.2) * (b.2 - v.2) := by unfold sq at *; nlinarith
  have hac : 0 < cr v a c := by
    have e : cr v a c * sq v b = cr v b c * ((a.1 - v.1) * (b.1 - v.1) + (a.2 - v.2) * (b.2 - v.2))
        + cr v a b * ((c.1 - v.1) * (b.1 - v.1) + (c.2 - v.2) * (b.2 - v.2)) := by unfold cr sq; ring
    have p : 0 < cr v a c * sq v b := by rw [e]; exact add_pos (mul_pos h2 dab) (mul_pos h1 dcb)
    rw [vb] at p
    exact (pos_iff_pos_of_mul_pos p).2 hM
  have hacne : a ≠ c := by rintro rfl; unfold cr at hac; linarith [mul_comm (a.1 - v.1) (a.2 - v.2)]
  by_cases hwa : w = a
  · subst hwa
    have := h.cross hv hc hb hw vc bw (h.ne vb) (h.ne va) hbc.symm hacne.symm
    rw [cr_flip v b c, cr_flip v w c, neg_mul_neg] at this
    exact absurd (mul_pos h2 hac) (not_lt.2 this.le)
  by_cases hwc : w = c
  · subst hwc
    have := h.cross hv ha hb hw va bw (h.ne vb) (h.ne vc) hab hacne
    exact absurd (mul_pos h1 hac) (not_lt.2 this.le)
  have k1 : cr v a w < 0 := by
    have := h.cross hv ha hb hw va bw (h.ne vb) (Ne.symm hwv) hab (Ne.symm hwa)
    by_contra k
    exact absurd (mul_nonneg h1.le (not_lt.1 k)) (not_le.2 this)
  have k2 : cr v w c < 0 := by
    have := h.cross hv hc hb hw vc bw (h.ne vb) (Ne.symm hwv) hbc.symm (Ne.symm hwc)
    rw [cr_flip v b c, cr_flip v w c, neg_mul_neg] at this
    by_contra k
    exact absurd (mul_nonneg h2.le (not_lt.1 k)) (not_le.2 this)
  have e : cr v a c * ((w.1 - v.1) * (b.1 - v.1) + (w.2 - v.2) * (b.2 - v.2))
      = cr v w c * ((a.1 - v.1) * (b.1 - v.1) + (a.2 - v.2) * (b.2 - v.2))
        + cr v a w * ((c.1 - v.1) * (b.1 - v.1) + (c.2 - v.2) * (b.2 - v.2)) := by unfold cr; ring
  have k3 : (w.1 - v.1) * (b.1 - v.1) + (w.2 - v.2) * (b.2 - v.2) < 0 := by
    by_contra k
    have := mul_nonneg hac.le (not_lt.1 k)
    rw [e] at this
    linarith [mul_neg_of_neg_of_pos k2 dab, mul_neg_of_neg_of_pos k1 dcb]
  have e2 : sq b w = sq v b + sq v w - 2 * ((w.1 - v.1) * (b.1 - v.1) + (w.2 - v.2) * (b.2 - v.2)) := by
    unfold sq; ring
  have := sq_pos (Ne.symm hwv)
  linarith

/-- If `v` has three partners, one of them has no other partner. -/
theorem Diam.leaf {Y : Finset Pt} {M : ℝ} (h : Diam Y M) {v a b c : Pt} (hv : v ∈ Y) (ha : a ∈ Y) (hb : b ∈ Y)
    (hc : c ∈ Y) (hab : a ≠ b) (hac : a ≠ c) (hbc : b ≠ c) (va : sq v a = M) (vb : sq v b = M) (vc : sq v c = M) :
    ∃ q, (q = a ∨ q = b ∨ q = c) ∧ ∀ w ∈ Y, sq q w = M → w = v := by
  have n1 := h.gp v hv a ha b hb (h.ne va) (h.ne vb) hab
  have n2 := h.gp v hv b hb c hc (h.ne vb) (h.ne vc) hbc
  have n3 := h.gp v hv a ha c hc (h.ne va) (h.ne vc) hac
  have f1 := cr_flip v a b
  have f2 := cr_flip v b c
  have f3 := cr_flip v a c
  rcases lt_or_gt_of_ne n1 with x | x <;> rcases lt_or_gt_of_ne n2 with y | y
  · exact ⟨b, by simp, fun w hw e => h.between hv hc hb ha hw vc vb va (by linarith) (by linarith) e⟩
  · rcases lt_or_gt_of_ne n3 with z | z
    · exact ⟨c, by simp, fun w hw e => h.between hv hb hc ha hw vb vc va (by linarith) (by linarith) e⟩
    · exact ⟨a, by simp, fun w hw e => h.between hv hb ha hc hw vb va vc (by linarith) (by linarith) e⟩
  · rcases lt_or_gt_of_ne n3 with z | z
    · exact ⟨a, by simp, fun w hw e => h.between hv hc ha hb hw vc va vb (by linarith) (by linarith) e⟩
    · exact ⟨c, by simp, fun w hw e => h.between hv ha hc hb hw va vc vb (by linarith) (by linarith) e⟩
  · exact ⟨b, by simp, fun w hw e => h.between hv ha hb hc hw va vb vc (by linarith) (by linarith) e⟩

/-- If `xx'` and `yy'` are disjoint pairs at the largest distance, `x'` and `y'` are on the same side of `xy`. -/
theorem Diam.same_side {Y : Finset Pt} {M : ℝ} (h : Diam Y M) {x y x' y' : Pt} (hx : x ∈ Y) (hy : y ∈ Y)
    (hx' : x' ∈ Y) (hy' : y' ∈ Y) (hxy : x ≠ y) (xx : sq x x' = M) (yy : sq y y' = M) (h1 : x' ≠ y) (h2 : y' ≠ x)
    (h3 : x' ≠ y') : 0 < cr x y x' * cr x y y' := by
  have c1 := h.cross hx hx' hy hy' xx yy hxy h2.symm h1 h3
  have c2 := h.cross hy hy' hx hx' yy xx hxy.symm h1.symm h2 h3.symm
  have i1 : cr x x' y = - cr x y x' := by unfold cr; ring
  have i2 : cr y y' x = cr x y y' := by unfold cr; ring
  have i3 : cr x y y' - cr x y x' = cr x x' y' + cr y y' x' := by unfold cr; ring
  have n1 := h.gp x hx y hy x' hx' hxy (h.ne xx) h1.symm
  have n2 := h.gp x hx y hy y' hy' hxy h2.symm (h.ne yy)
  rw [i1] at c1
  rw [i2] at c2
  rcases lt_or_gt_of_ne n1 with a | a <;> rcases lt_or_gt_of_ne n2 with b | b
  · exact mul_pos_of_neg_of_neg a b
  · have : cr x x' y' < 0 := by by_contra k; nlinarith [not_lt.1 k]
    have : cr y y' x' < 0 := by by_contra k; nlinarith [not_lt.1 k]
    linarith
  · have : 0 < cr x x' y' := by by_contra k; nlinarith [not_lt.1 k]
    have : 0 < cr y y' x' := by by_contra k; nlinarith [not_lt.1 k]
    linarith
  · exact mul_pos a b

/-! ## Covers, matchings and odd coronas -/

open Classical in
/-- the partners of `p` in `S` -/
noncomputable def nb (S : Finset Pt) (M : ℝ) (p : Pt) : Finset Pt := S.filter fun q => sq p q = M

theorem mem_nb {S : Finset Pt} {M : ℝ} {p q : Pt} : q ∈ nb S M p ↔ q ∈ S ∧ sq p q = M := by
  unfold nb; exact mem_filter

theorem count_pairs (A B : Finset Pt) (M : ℝ) : ∑ a ∈ A, (nb B M a).card = ∑ b ∈ B, (nb A M b).card := by
  classical
  unfold nb
  simp_rw [card_filter]
  rw [sum_comm]
  refine sum_congr rfl fun b _ => sum_congr rfl fun a _ => ?_
  rw [sq_comm a b]

/-- `T` consists of `n` disjoint pairs at distance `M`. -/
inductive Paired (M : ℝ) : Finset Pt → ℕ → Prop
  | nil : Paired M ∅ 0
  | cons {T : Finset Pt} {n : ℕ} {p q : Pt} (hp : p ∉ T) (hq : q ∉ T) (hpq : p ≠ q) (e : sq p q = M)
      (hT : Paired M T n) : Paired M (open Classical in insert p (insert q T)) (n + 1)

theorem Paired.card {M : ℝ} {T : Finset Pt} {n : ℕ} (h : Paired M T n) : T.card = 2 * n := by
  classical
  induction h with
  | nil => simp
  | cons hp hq hpq e _ ih =>
    rw [card_insert_of_notMem, card_insert_of_notMem hq, ih]
    · ring
    · rw [mem_insert]; exact fun h => h.elim hpq hp

theorem Paired.union [DecidableEq Pt] {M : ℝ} {T U : Finset Pt} {n m : ℕ} (h : Paired M T n) (k : Paired M U m)
    (d : Disjoint T U) : Paired M (T ∪ U) (n + m) := by
  classical
  induction h with
  | nil => simpa using k
  | @cons T n p q hp hq hpq e _ ih =>
    have d' : Disjoint T U := disjoint_left.2 fun x hx => disjoint_left.1 d (by simp [hx])
    have p' : p ∉ U := disjoint_left.1 d (by simp)
    have q' : q ∉ U := disjoint_left.1 d (by simp)
    have := Paired.cons (p := p) (q := q) (by rw [mem_union]; tauto) (by rw [mem_union]; tauto) hpq e (ih d')
    convert this using 1
    · ext x; simp only [mem_union, mem_insert]; tauto
    · ring

theorem Paired.sub {M : ℝ} {T : Finset Pt} {n : ℕ} (h : Paired M T n) : ∀ k ≤ n, ∃ U ⊆ T, Paired M U k := by
  classical
  induction h with
  | nil => intro k hk; obtain rfl : k = 0 := by omega
           exact ⟨∅, subset_rfl, .nil⟩
  | @cons T n p q hp hq hpq e hT ih =>
    intro k hk
    rcases Nat.lt_or_ge k (n + 1) with h | h
    · obtain ⟨U, hU, hk⟩ := ih k (by omega)
      exact ⟨U, fun x hx => by simp [hU hx], hk⟩
    · obtain rfl : k = n + 1 := by omega
      exact ⟨_, subset_rfl, .cons hp hq hpq e hT⟩

/-- every point of `R` has exactly two partners in `R` -/
def Two (R : Finset Pt) (M : ℝ) : Prop := ∀ x ∈ R, (nb R M x).card = 2

/-- A pair at the largest distance outside `R` splits `R` into halves. -/
theorem Diam.even {Y R : Finset Pt} {M : ℝ} (h : Diam Y M) (hR : R ⊆ Y) (h2 : Two R M) {x y : Pt} (hx : x ∈ Y)
    (hy : y ∈ Y) (xR : x ∉ R) (yR : y ∉ R) (e : sq x y = M) : Even R.card := by
  classical
  set A := R.filter fun z => 0 < cr x y z with hA
  set B := R.filter fun z => ¬ 0 < cr x y z with hB
  have hne : ∀ z ∈ R, x ≠ z ∧ y ≠ z := fun z hz => ⟨fun e => xR (e ▸ hz), fun e => yR (e ▸ hz)⟩
  have cross : ∀ z ∈ R, ∀ w ∈ R, sq z w = M → cr x y z * cr x y w < 0 := fun z hz w hw e' =>
    h.cross hx hy (hR hz) (hR hw) e e' (hne z hz).1 (hne w hw).1 (hne z hz).2 (hne w hw).2
  have n1 : ∀ z ∈ A, nb B M z = nb R M z := by
    intro z hz
    rw [hA, mem_filter] at hz
    ext w
    rw [mem_nb, mem_nb, hB, mem_filter]
    exact ⟨fun k => ⟨k.1.1, k.2⟩, fun k => ⟨⟨k.1, fun p => by nlinarith [cross z hz.1 w k.1 k.2, mul_pos hz.2 p]⟩, k.2⟩⟩
  have n2 : ∀ z ∈ B, nb A M z = nb R M z := by
    intro z hz
    rw [hB, mem_filter] at hz
    ext w
    rw [mem_nb, mem_nb, hA, mem_filter]
    refine ⟨fun k => ⟨k.1.1, k.2⟩, fun k => ⟨⟨k.1, ?_⟩, k.2⟩⟩
    by_contra p
    exact absurd (mul_nonneg_of_nonpos_of_nonpos (not_lt.1 hz.2) (not_lt.1 p)) (not_le.2 (cross z hz.1 w k.1 k.2))
  have c := count_pairs A B M
  rw [sum_congr rfl fun z hz => (congrArg card (n1 z hz)).trans (h2 z (mem_filter.1 hz).1),
    sum_congr rfl fun z hz => (congrArg card (n2 z hz)).trans (h2 z (mem_filter.1 hz).1)] at c
  simp only [sum_const, smul_eq_mul] at c
  have t : A.card + B.card = R.card := card_filter_add_card_filter_not _
  exact ⟨A.card, by omega⟩

/-- If every point of `R` has exactly two partners in `R`, a pair `x`, `y` at the largest distance has `a` points of `R` on one
side and `a + 1` on the other. -/
theorem Diam.odd_sides {Y R : Finset Pt} {M : ℝ} (h : Diam Y M) (hR : R ⊆ Y) (h2 : Two R M) {x y : Pt} (hx : x ∈ R)
    (hy : y ∈ R ∧ sq x y = M) : ∃ a, ((R.filter fun z => cr x y z < 0).card = a ∨ (R.filter fun z => cr x y z < 0).card = a + 1) ∧
      ((R.filter fun z => 0 < cr x y z).card = a ∨ (R.filter fun z => 0 < cr x y z).card = a + 1) ∧ R.card = 2 * a + 3 := by
  classical
  have hxy := h.ne hy.2
  have yx : sq y x = M := by rw [sq_comm]; exact hy.2
  obtain ⟨x', hx', ux⟩ : ∃ x', x' ≠ y ∧ nb R M x = {y, x'} := by
    obtain ⟨a, b, hab, e⟩ := card_eq_two.1 (h2 x hx)
    have : y ∈ nb R M x := mem_nb.2 hy
    rw [e, mem_insert, mem_singleton] at this
    rcases this with rfl | rfl
    · exact ⟨b, hab.symm, e⟩
    · exact ⟨a, hab, by rw [e, pair_comm]⟩
  obtain ⟨y', hy', uy⟩ : ∃ y', y' ≠ x ∧ nb R M y = {x, y'} := by
    obtain ⟨a, b, hab, e⟩ := card_eq_two.1 (h2 y hy.1)
    have : x ∈ nb R M y := mem_nb.2 ⟨hx, yx⟩
    rw [e, mem_insert, mem_singleton] at this
    rcases this with rfl | rfl
    · exact ⟨b, hab.symm, e⟩
    · exact ⟨a, hab, by rw [e, pair_comm]⟩
  have mx : x' ∈ R ∧ sq x x' = M := mem_nb.1 (by rw [ux]; simp)
  have my : y' ∈ R ∧ sq y y' = M := mem_nb.1 (by rw [uy]; simp)
  have side : 0 < cr x y x' * cr x y y' := by
    by_cases e : x' = y'
    · rw [← e]
      exact mul_self_pos.2 (h.gp x (hR hx) y (hR hy.1) x' (hR mx.1) hxy (h.ne mx.2) hx'.symm)
    · exact h.same_side (hR hx) (hR hy.1) (hR mx.1) (hR my.1) hxy mx.2 my.2 hx' hy' e
  -- `s z`: `z` is on the side of `x'` and `y'`
  set A := R.filter fun z => 0 < cr x y x' * cr x y z with hA
  set B := R.filter fun z => cr x y x' * cr x y z < 0 with hB
  have cxx : cr x y x = 0 := by unfold cr; ring
  have cyy : cr x y y = 0 := by unfold cr; ring
  have xA : x ∉ A := by rw [hA, mem_filter, cxx]; simp
  have yA : y ∉ A := by rw [hA, mem_filter, cyy]; simp
  have xB : x ∉ B := by rw [hB, mem_filter, cxx]; simp
  have yB : y ∉ B := by rw [hB, mem_filter, cyy]; simp
  have n0 : cr x y x' ≠ 0 := by rintro e; rw [e, zero_mul] at side; exact lt_irrefl _ side
  have split : ∀ z ∈ R, z ∈ A ∨ z ∈ B ∨ z = x ∨ z = y := by
    intro z hz
    by_cases k1 : z = x
    · simp [k1]
    by_cases k2 : z = y
    · simp [k2]
    have := mul_ne_zero n0 (h.gp x (hR hx) y (hR hy.1) z (hR hz) hxy (Ne.symm k1) (Ne.symm k2))
    rcases lt_or_gt_of_ne this with k | k
    · right; left; rw [hB, mem_filter]; exact ⟨hz, k⟩
    · left; rw [hA, mem_filter]; exact ⟨hz, k⟩
  have x'A : x' ∈ A := by rw [hA, mem_filter]; exact ⟨mx.1, mul_self_pos.2 n0⟩
  have y'A : y' ∈ A := by rw [hA, mem_filter]; exact ⟨my.1, side⟩
  have cross : ∀ z ∈ R, ∀ w ∈ R, z ≠ x → z ≠ y → w ≠ x → w ≠ y → sq z w = M →
      (cr x y x' * cr x y z) * (cr x y x' * cr x y w) < 0 := by
    intro z hz w hw a b c d e
    have k := h.cross (hR hx) (hR hy.1) (hR hz) (hR hw) hy.2 e a.symm c.symm b.symm d.symm
    have p := mul_self_pos.2 n0
    have := mul_neg_of_pos_of_neg p k
    calc _ = cr x y x' * cr x y x' * (cr x y z * cr x y w) := by ring
      _ < 0 := this
  have nA : ∀ z ∈ A, nb (insert x (insert y B)) M z = nb R M z := by
    intro z hz
    have zR := (mem_filter.1 hz).1
    ext w
    rw [mem_nb, mem_nb]
    constructor
    · rintro ⟨k, e⟩
      rw [mem_insert, mem_insert] at k
      rcases k with rfl | rfl | k
      · exact ⟨hx, e⟩
      · exact ⟨hy.1, e⟩
      · exact ⟨(mem_filter.1 k).1, e⟩
    · rintro ⟨k, e⟩
      refine ⟨?_, e⟩
      rw [mem_insert, mem_insert]
      rcases split w k with a | a | a | a
      · exfalso
        have := cross z zR w k (fun e => xA (e ▸ hz)) (fun e => yA (e ▸ hz)) (fun e => xA (e ▸ a))
          (fun e => yA (e ▸ a)) e
        linarith [mul_pos (mem_filter.1 hz).2 (mem_filter.1 a).2]
      · exact Or.inr (Or.inr a)
      · exact Or.inl a
      · exact Or.inr (Or.inl a)
  have nB : ∀ z ∈ B, nb A M z = nb R M z := by
    intro z hz
    have zR := (mem_filter.1 hz).1
    have zx : z ≠ x := fun e => xB (e ▸ hz)
    have zy : z ≠ y := fun e => yB (e ▸ hz)
    ext w
    rw [mem_nb, mem_nb]
    refine ⟨fun k => ⟨(mem_filter.1 k.1).1, k.2⟩, fun k => ⟨?_, k.2⟩⟩
    rcases split w k.1 with a | a | a | a
    · exact a
    · exfalso
      have := cross z zR w k.1 zx zy (fun e => xB (e ▸ a)) (fun e => yB (e ▸ a)) k.2
      linarith [mul_pos_of_neg_of_neg (mem_filter.1 hz).2 (mem_filter.1 a).2]
    · exfalso
      have : z ∈ nb R M x := mem_nb.2 ⟨zR, by rw [sq_comm, ← a]; exact k.2⟩
      rw [ux, mem_insert, mem_singleton] at this
      rcases this with e | e
      · exact zy e
      · rw [e] at hz; linarith [(mem_filter.1 hz).2, (mem_filter.1 x'A).2]
    · exfalso
      have : z ∈ nb R M y := mem_nb.2 ⟨zR, by rw [sq_comm, ← a]; exact k.2⟩
      rw [uy, mem_insert, mem_singleton] at this
      rcases this with e | e
      · exact zx e
      · rw [e] at hz; linarith [(mem_filter.1 hz).2, (mem_filter.1 y'A).2]
  have one : ∀ {u v v' : Pt}, v ∉ A → v' ∈ A → nb R M u = {v, v'} → (nb A M u).card = 1 := by
    intro u v v' hv hv' e
    rw [card_eq_one]
    refine ⟨v', ?_⟩
    ext w
    rw [mem_nb, mem_singleton]
    constructor
    · rintro ⟨k, l⟩
      have : w ∈ nb R M u := mem_nb.2 ⟨(mem_filter.1 k).1, l⟩
      rw [e, mem_insert, mem_singleton] at this
      exact this.resolve_left fun e => hv (e ▸ k)
    · rintro rfl
      have : w ∈ nb R M u := by rw [e]; simp
      exact ⟨hv', (mem_nb.1 this).2⟩
  have xyB : x ∉ insert y B := by rw [mem_insert]; exact fun k => k.elim hxy xB
  have c := count_pairs A (insert x (insert y B)) M
  rw [sum_congr rfl fun z hz => (congrArg card (nA z hz)).trans (h2 z (mem_filter.1 hz).1), sum_insert xyB,
    sum_insert yB, one yA x'A ux, one xA y'A uy,
    sum_congr rfl fun z hz => (congrArg card (nB z hz)).trans (h2 z (mem_filter.1 hz).1)] at c
  simp only [sum_const, smul_eq_mul] at c
  have t : R = A ∪ insert x (insert y B) := by
    ext z
    simp only [mem_union, mem_insert]
    constructor
    · intro hz; rcases split z hz with a | a | a | a <;> tauto
    · rintro (a | rfl | rfl | a)
      · exact (mem_filter.1 a).1
      · exact hx
      · exact hy.1
      · exact (mem_filter.1 a).1
  have d : Disjoint A (insert x (insert y B)) := by
    rw [disjoint_left]
    intro z hz k
    rw [mem_insert, mem_insert] at k
    rcases k with rfl | rfl | k
    · exact xA hz
    · exact yA hz
    · linarith [(mem_filter.1 hz).2, (mem_filter.1 k).2]
  have : R.card = A.card + (B.card + 1 + 1) := by
    conv_lhs => rw [t]
    rw [card_union_of_disjoint d, card_insert_of_notMem xyB, card_insert_of_notMem yB]
  refine ⟨B.card, ?_⟩
  rcases lt_or_gt_of_ne n0 with k | k
  · have e1 : R.filter (fun z => cr x y z < 0) = A := by
      rw [hA]; ext z; rw [mem_filter, mem_filter]
      exact and_congr_right fun _ => ⟨fun p => mul_pos_of_neg_of_neg k p, fun p => by by_contra q; nlinarith [not_lt.1 q]⟩
    have e2 : R.filter (fun z => 0 < cr x y z) = B := by
      rw [hB]; ext z; rw [mem_filter, mem_filter]
      exact and_congr_right fun _ => ⟨fun p => mul_neg_of_neg_of_pos k p, fun p => by by_contra q; nlinarith [not_lt.1 q]⟩
    rw [e1, e2]; omega
  · have e1 : R.filter (fun z => 0 < cr x y z) = A := by
      rw [hA]; ext z; rw [mem_filter, mem_filter]
      exact and_congr_right fun _ => ⟨fun p => mul_pos k p, fun p => by by_contra q; nlinarith [not_lt.1 q]⟩
    have e2 : R.filter (fun z => cr x y z < 0) = B := by
      rw [hB]; ext z; rw [mem_filter, mem_filter]
      exact and_congr_right fun _ => ⟨fun p => mul_neg_of_pos_of_neg k p, fun p => by by_contra q; nlinarith [not_lt.1 q]⟩
    rw [e1, e2]; omega

/-- A nonempty set in which every point has exactly two partners has an odd number of points. -/
theorem Diam.odd {Y R : Finset Pt} {M : ℝ} (h : Diam Y M) (hR : R ⊆ Y) (h2 : Two R M) (hn : R.Nonempty) :
    Odd R.card := by
  obtain ⟨x, hx⟩ := hn
  obtain ⟨y, hy⟩ : (nb R M x).Nonempty := card_pos.1 (by rw [h2 x hx]; norm_num)
  rw [mem_nb] at hy
  obtain ⟨a, _, _, c⟩ := h.odd_sides hR h2 hx hy
  exact ⟨a + 1, by omega⟩

/-- `C` meets every pair of `S` at distance `M`. -/
def Covers (C S : Finset Pt) (M : ℝ) : Prop := ∀ p ∈ S, ∀ q ∈ S, sq p q = M → p ∈ C ∨ q ∈ C

/-- Removing points with a single partner, together with that partner, leads to a set in which everybody has two partners. -/
theorem Diam.peel {Y : Finset Pt} {M : ℝ} (h : Diam Y M) : ∀ n, ∀ S ⊆ Y, S.card ≤ n →
    ∃ T ⊆ S, ∃ C ⊆ S, ∃ R ⊆ S, ∃ m, Disjoint T R ∧ Paired M T m ∧ C.card ≤ m ∧ Two R M ∧
      ∀ p ∈ S, ∀ q ∈ S, sq p q = M → p ∈ C ∨ q ∈ C ∨ (p ∈ R ∧ q ∈ R) := by
  classical
  intro n
  induction n with
  | zero =>
    intro S _ hn
    obtain rfl : S = ∅ := card_eq_zero.1 (by omega)
    exact ⟨∅, subset_rfl, ∅, subset_rfl, ∅, subset_rfl, 0, disjoint_empty_left _, .nil, by simp,
      fun x hx => absurd hx (notMem_empty x), fun p hp => absurd hp (notMem_empty p)⟩
  | succ n ih =>
    intro S hS hn
    by_cases k : ∃ x ∈ S, (nb S M x).card = 1
    · obtain ⟨x, hx, c⟩ := k
      obtain ⟨p, hp⟩ := card_eq_one.1 c
      have hp' : p ∈ S ∧ sq x p = M := mem_nb.1 (by rw [hp]; simp)
      have hxp := h.ne hp'.2
      have sub : (S.erase x).erase p ⊆ S := (erase_subset _ _).trans (erase_subset _ _)
      obtain ⟨T, hT, C, hC, R, hR, m, d, hP, hc, h2, cov⟩ := ih ((S.erase x).erase p) (sub.trans hS) (by
        have := card_le_card (erase_subset p (S.erase x))
        have := card_erase_lt_of_mem hx
        omega)
      have ex : ∀ {U : Finset Pt}, U ⊆ (S.erase x).erase p → x ∉ U ∧ p ∉ U := fun hU =>
        ⟨fun k => by simpa using hU k, fun k => by simpa using hU k⟩
      refine ⟨insert x (insert p T), ?_, insert p C, ?_, R, hR.trans sub, m + 1, ?_,
        .cons (ex hT).1 (ex hT).2 hxp hp'.2 hP, (card_insert_le _ _).trans (by omega), h2, ?_⟩
      · intro z hz
        rw [mem_insert, mem_insert] at hz
        rcases hz with rfl | rfl | hz
        · exact hx
        · exact hp'.1
        · exact sub (hT hz)
      · intro z hz
        rw [mem_insert] at hz
        rcases hz with rfl | hz
        · exact hp'.1
        · exact sub (hC hz)
      · rw [disjoint_left]
        intro z hz hz'
        rw [mem_insert, mem_insert] at hz
        rcases hz with rfl | rfl | hz
        · exact (ex hR).1 hz'
        · exact (ex hR).2 hz'
        · exact disjoint_left.1 d hz hz'
      · intro y hy z hz e
        by_cases yp : y = p
        · left; rw [yp]; exact mem_insert_self _ _
        by_cases zp : z = p
        · right; left; rw [zp]; exact mem_insert_self _ _
        have yx : y ≠ x := by
          rintro rfl
          have : z ∈ nb S M y := mem_nb.2 ⟨hz, e⟩
          rw [hp, mem_singleton] at this
          exact zp this
        have zx : z ≠ x := by
          rintro rfl
          have : y ∈ nb S M z := mem_nb.2 ⟨hy, by rw [sq_comm]; exact e⟩
          rw [hp, mem_singleton] at this
          exact yp this
        rcases cov y (mem_erase.2 ⟨yp, mem_erase.2 ⟨yx, hy⟩⟩) z (mem_erase.2 ⟨zp, mem_erase.2 ⟨zx, hz⟩⟩) e with a | a | a
        · exact Or.inl (mem_insert_of_mem a)
        · exact Or.inr (Or.inl (mem_insert_of_mem a))
        · exact Or.inr (Or.inr a)
    · -- nobody has exactly one partner: then nobody has three
      have three : ∀ x ∈ S, (nb S M x).card = 0 ∨ (nb S M x).card = 2 := by
        intro v hv
        by_contra c
        have : 2 < (nb S M v).card := by
          have : (nb S M v).card ≠ 1 := fun e => k ⟨v, hv, e⟩
          omega
        obtain ⟨a, b, c, ha, hb, hc, hab, hac, hbc⟩ := two_lt_card_iff.1 this
        rw [mem_nb] at ha hb hc
        obtain ⟨q, hq, l⟩ := h.leaf (hS hv) (hS ha.1) (hS hb.1) (hS hc.1) hab hac hbc ha.2 hb.2 hc.2
        have hq' : q ∈ S ∧ sq v q = M := by rcases hq with rfl | rfl | rfl <;> assumption
        apply k
        refine ⟨q, hq'.1, card_eq_one.2 ⟨v, ?_⟩⟩
        ext w
        rw [mem_nb, mem_singleton]
        exact ⟨fun k => l w (hS k.1) k.2, by rintro rfl; exact ⟨hv, by rw [sq_comm]; exact hq'.2⟩⟩
      have pos : ∀ p ∈ S, ∀ q ∈ S, sq p q = M → p ∈ S.filter fun x => (nb S M x).card = 2 := by
        intro p hp q hq e
        rw [mem_filter]
        refine ⟨hp, (three p hp).resolve_left fun c => ?_⟩
        have : q ∈ nb S M p := mem_nb.2 ⟨hq, e⟩
        rw [card_eq_zero.1 c] at this
        exact notMem_empty _ this
      refine ⟨∅, empty_subset _, ∅, empty_subset _, S.filter fun x => (nb S M x).card = 2, filter_subset _ _, 0,
        disjoint_empty_left _, .nil, by simp, ?_, ?_⟩
      · intro x hx
        rw [mem_filter] at hx
        refine Eq.trans (congrArg card ?_) hx.2
        ext w
        rw [mem_nb, mem_nb]
        exact ⟨fun k => ⟨(mem_filter.1 k.1).1, k.2⟩,
          fun k => ⟨pos w k.1 x hx.1 (by rw [sq_comm]; exact k.2), k.2⟩⟩
      · intro p hp q hq e
        exact Or.inr (Or.inr ⟨pos p hp q hq e, pos q hq p hp (by rw [sq_comm]; exact e)⟩)

/-- `t` disjoint pairs at the largest distance `M` of `Y` (they cross each other: `Diam.cross`): a `2t`-corona. -/
def EvenCorona (Y : Finset Pt) (M : ℝ) (t : ℕ) : Prop := ∃ T ⊆ Y, Paired M T t

/-- `2t-1` points of `Y`, each at the largest distance `M` from exactly two of the others: a `(2t-1)`-corona. -/
def OddCorona (Y : Finset Pt) (M : ℝ) (t : ℕ) : Prop := ∃ R ⊆ Y, R.card + 1 = 2 * t ∧ Two R M

/-- Lemma 3: if fewer than `t` points never meet all pairs at the largest distance, there is a `2t`- or a `(2t-1)`-corona. -/
theorem Diam.corona {Y : Finset Pt} {M : ℝ} (h : Diam Y M) {t : ℕ}
    (nc : ∀ C ⊆ Y, Covers C Y M → t ≤ C.card) : EvenCorona Y M t ∨ OddCorona Y M t := by
  classical
  obtain ⟨T, hT, C, hC, R, hR, m, d, hP, hc, h2, cov⟩ := h.peel Y.card Y subset_rfl le_rfl
  rcases R.eq_empty_or_nonempty with rfl | hn
  · left
    have := nc C hC fun p hp q hq e => by
      rcases cov p hp q hq e with a | a | a
      · exact Or.inl a
      · exact Or.inr a
      · exact absurd a.1 (notMem_empty _)
    obtain ⟨U, hU, k⟩ := hP.sub t (by omega)
    exact ⟨U, hU.trans hT, k⟩
  have odd := h.odd hR h2 hn
  obtain ⟨x, hx⟩ := hn
  obtain ⟨T1, hT1, C1, hC1, R1, hR1, m1, d1, hP1, hc1, h21, cov1⟩ :=
    h.peel (R.erase x).card (R.erase x) ((erase_subset _ _).trans hR) le_rfl
  have R1R : R1 ⊆ R := hR1.trans (erase_subset _ _)
  have R10 : R1 = ∅ := by
    by_contra k
    have hn := nonempty_iff_ne_empty.2 k
    have o := h.odd (R1R.trans hR) h21 hn
    obtain ⟨y, hy⟩ : (nb R M x).Nonempty := card_pos.1 (by rw [h2 x hx]; norm_num)
    rw [mem_nb] at hy
    have xR : x ∉ R1 := fun k => by simpa using hR1 k
    have yR : y ∉ R1 := by
      intro k
      have sub : insert x (nb R1 M y) ⊆ nb R M y := by
        intro z hz
        rw [mem_insert] at hz
        rcases hz with rfl | hz
        · exact mem_nb.2 ⟨hx, by rw [sq_comm]; exact hy.2⟩
        · exact mem_nb.2 ⟨R1R (mem_nb.1 hz).1, (mem_nb.1 hz).2⟩
      have := card_le_card sub
      rw [card_insert_of_notMem fun k => xR (mem_nb.1 k).1, h21 y k, h2 y hy.1] at this
      omega
    have e := h.even (R1R.trans hR) h21 (hR hx) (hR hy.1) xR yR hy.2
    exact (Nat.not_even_iff_odd.2 o) e
  subst R10
  -- `insert x C1` meets every pair of `R`
  have covR : Covers (insert x C1) R M := by
    intro p hp q hq e
    by_cases px : p = x
    · left; rw [px]; exact mem_insert_self _ _
    by_cases qx : q = x
    · right; rw [qx]; exact mem_insert_self _ _
    rcases cov1 p (mem_erase.2 ⟨px, hp⟩) q (mem_erase.2 ⟨qx, hq⟩) e with a | a | a
    · exact Or.inl (mem_insert_of_mem a)
    · exact Or.inr (mem_insert_of_mem a)
    · exact absurd a.1 (notMem_empty _)
  have C1R : insert x C1 ⊆ R := insert_subset hx (hC1.trans (erase_subset _ _))
  have c1 : (insert x C1).card ≤ m1 + 1 := (card_insert_le _ _).trans (by omega)
  have big := nc (C ∪ insert x C1) (union_subset hC (C1R.trans hR)) fun p hp q hq e => by
    rcases cov p hp q hq e with a | a | a
    · exact Or.inl (mem_union_left _ a)
    · exact Or.inr (mem_union_left _ a)
    · exact (covR p a.1 q a.2 e).imp (mem_union_right _) (mem_union_right _)
  have cu := card_union_le C (insert x C1)
  have T1R : T1 ⊆ R := hT1.trans (erase_subset _ _)
  by_cases k : t ≤ m + m1
  · left
    obtain ⟨U, hU, k⟩ := (hP.union hP1 (disjoint_of_subset_right T1R d)).sub t k
    exact ⟨U, hU.trans (union_subset hT (T1R.trans hR)), k⟩
  right
  have m0 : m = 0 := by
    cases hP with
    | nil => rfl
    | @cons T n p q hp hq hpq e hT' =>
      exfalso
      have pR : p ∉ R := disjoint_left.1 d (by simp)
      have qR : q ∉ R := disjoint_left.1 d (by simp)
      exact (Nat.not_even_iff_odd.2 odd) (h.even hR h2 (hT (by simp)) (hT (by simp)) pR qR e)
  refine ⟨R, hR, ?_, h2⟩
  have low : 2 * m1 + 1 ≤ R.card := by
    have := card_le_card hT1
    rw [hP1.card] at this
    have := card_erase_add_one hx
    omega
  have up : R.card ≤ 2 * (m1 + 1) := by
    -- the points outside the cover have both partners in it
    set K := insert x C1 with hK
    have a : ∀ z ∈ R \ K, nb K M z = nb R M z := by
      intro z hz
      rw [mem_sdiff] at hz
      ext w
      rw [mem_nb, mem_nb]
      exact ⟨fun k => ⟨C1R k.1, k.2⟩, fun k => ⟨(covR z hz.1 w k.1 k.2).resolve_left hz.2, k.2⟩⟩
    have b : ∀ w ∈ K, (nb (R \ K) M w).card ≤ 2 := by
      intro w hw
      rw [← h2 w (C1R hw)]
      exact card_le_card fun z hz => mem_nb.2 ⟨(mem_sdiff.1 (mem_nb.1 hz).1).1, (mem_nb.1 hz).2⟩
    have c := count_pairs (R \ K) K M
    rw [sum_congr rfl fun z hz => (congrArg card (a z hz)).trans (h2 z (mem_sdiff.1 hz).1)] at c
    have c' := sum_le_sum b
    rw [← c] at c'
    simp only [sum_const, smul_eq_mul] at c'
    have := card_sdiff_add_card_eq_card C1R
    omega
  obtain ⟨r, hr⟩ := odd
  omega

/-- the largest distance of `Y` -/
theorem exists_diam {Y : Finset Pt} (hY : GP Y) (h2 : 2 ≤ Y.card) : ∃ M ∈ dists Y, Diam Y M := by
  obtain ⟨p, hp, q, hq, hpq⟩ := one_lt_card.1 h2
  have ne : (dists Y).Nonempty := ⟨_, mem_dists.2 ⟨p, hp, q, hq, hpq, rfl⟩⟩
  refine ⟨(dists Y).max' ne, max'_mem _ _, hY, ?_, ?_⟩
  · exact lt_of_lt_of_le (sq_pos hpq) (le_max' _ _ (mem_dists.2 ⟨p, hp, q, hq, hpq, rfl⟩))
  · intro a ha b hb
    by_cases e : a = b
    · subst e
      refine le_trans ?_ (sq_pos hpq |>.le.trans (le_max' _ _ (mem_dists.2 ⟨p, hp, q, hq, hpq, rfl⟩)))
      unfold sq; linarith [show (a.1 - a.1) ^ 2 + (a.2 - a.2) ^ 2 = 0 by ring]
    · exact le_max' _ _ (mem_dists.2 ⟨a, ha, b, hb, e, rfl⟩)

/-- `Y` contains a corona with `2t` or `2t-1` points: `M` is its largest distance. -/
def HasCorona (Y : Finset Pt) (t : ℕ) : Prop := ∃ M ∈ dists Y, Diam Y M ∧ (EvenCorona Y M t ∨ OddCorona Y M t)

theorem smallCover_or_corona {Y : Finset Pt} (hY : GP Y) (h2 : 2 ≤ Y.card) (t : ℕ) :
    SmallCover Y t ∨ HasCorona Y (t + 1) := by
  obtain ⟨M, hM, d⟩ := exists_diam hY h2
  by_cases k : ∃ C ⊆ Y, Covers C Y M ∧ C.card ≤ t
  · obtain ⟨C, hC, cov, c⟩ := k
    exact Or.inl ⟨C, hC, c, M, hM, fun p hp q hq e _ => cov p hp q hq e⟩
  · push Not at k
    exact Or.inr ⟨M, hM, d, d.corona fun C hC cov => k C hC cov⟩

theorem GP.mono {Y Z : Finset Pt} (h : GP Y) (s : Z ⊆ Y) : GP Z :=
  fun a ha b hb c hc => h a (s ha) b (s hb) c (s hc)

/-- A set with `n` points and at most `k` distances. -/
def Few (P : Finset Pt) (n k : ℕ) : Prop := P.card = n ∧ (dists P).card ≤ k

theorem step {Y : Finset Pt} (hY : GP Y) {N k t n : ℕ} (hF : Few Y N (k + 1)) (h2 : 2 ≤ N) (hn : n + t ≤ N)
    (nc : ¬ HasCorona Y (t + 1)) : ∃ Z ⊆ Y, Few Z n k := by
  obtain ⟨Z, h, a, b⟩ := descent (n := n) (by rw [hF.1]; exact hn) hF.2
    ((smallCover_or_corona hY (by rw [hF.1]; exact h2) t).resolve_right nc)
  exact ⟨Z, h, a, b⟩

/-- **Reduction for 24 points.**  The four hypotheses are the finite computations; everything else is proved here.  For a set
`X` of 24 points without collinear triples and with at most 11 distances they say:
* `s1`: `X` has no corona with 18 or 17 points;
* `s2`: a 16-point subset `P1` with at most 10 distances has no corona with 10 or 9 points;
* `s3`: a 12-point subset `P2` of such a `P1` with at most 9 distances has no subset with a corona of 8 or 7 points;
* `main`: there is no chain of 6, 9, 12, 16 points with at most 7, 8, 9, 10 distances. -/
theorem q1_24_of_computations
    (s1 : ∀ X, GP X → Few X 24 11 → ¬ HasCorona X 9)
    (s2 : ∀ X, GP X → Few X 24 11 → ∀ P1 ⊆ X, Few P1 16 10 → ¬ HasCorona P1 5)
    (s3 : ∀ X, GP X → Few X 24 11 → ∀ P1 ⊆ X, Few P1 16 10 → ∀ P2 ⊆ P1, Few P2 12 9 → ∀ Z ⊆ P2, ¬ HasCorona Z 4)
    (main : ∀ X, GP X → Few X 24 11 → ∀ P1 ⊆ X, Few P1 16 10 → ∀ P2 ⊆ P1, Few P2 12 9 → ∀ P3 ⊆ P2, Few P3 9 8 →
      ∀ S ⊆ P3, ¬ Few S 6 7)
    (X : Finset Pt) (hX : GP X) (hn : 24 ≤ X.card) : 12 ≤ (dists X).card := by
  by_contra k
  obtain ⟨X', hX', c⟩ := exists_subset_card_eq hn
  have hF : Few X' 24 11 := ⟨c, (card_le_card (dists_mono hX')).trans (by omega)⟩
  have h0 := hX.mono hX'
  obtain ⟨P1, a1, f1⟩ := step (n := 16) h0 hF (by norm_num) (by norm_num) (s1 X' h0 hF)
  obtain ⟨P2, a2, f2⟩ := step (n := 12) (h0.mono a1) f1 (by norm_num) (by norm_num) (s2 X' h0 hF P1 a1 f1)
  have s3' := s3 X' h0 hF P1 a1 f1 P2 a2 f2
  obtain ⟨P3, a3, f3⟩ := step (n := 9) (h0.mono (a2.trans a1)) f2 (by norm_num) (by norm_num) (s3' P2 subset_rfl)
  obtain ⟨S, a4, f4⟩ := step (n := 6) (h0.mono (a3.trans (a2.trans a1))) f3 (by norm_num) (by norm_num) (s3' P3 a3)
  exact main X' h0 hF P1 a1 f1 P2 a2 f2 P3 a3 f3 S a4 f4

#print axioms q1_24_of_computations

end Erdos1082
