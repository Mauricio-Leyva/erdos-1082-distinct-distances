import Erdos1082

open Finset

namespace Erdos1082

/-- a finite set listed by increasing values of `f` -/
theorem list_by {α : Type*} [DecidableEq α] (f : α → ℝ) (z0 : α) : ∀ n, ∀ S : Finset α, S.card = n → (∀ x ∈ S, ∀ y ∈ S, f x = f y → x = y) →
    ∃ u : ℕ → α, (∀ i < n, u i ∈ S) ∧ (∀ i j, i < j → j < n → f (u i) < f (u j)) ∧ ∀ z ∈ S, ∃ i < n, u i = z := by
  intro n
  induction n with
  | zero => exact fun S hS _ => ⟨fun _ => z0, fun i hi => absurd hi (Nat.not_lt_zero i),
      fun i j _ hj => absurd hj (Nat.not_lt_zero j), fun z hz => by rw [card_eq_zero.1 hS] at hz; exact absurd hz (notMem_empty z)⟩
  | succ n ih =>
    intro S hS inj
    obtain ⟨m, hm, mx⟩ := exists_max_image S f (card_pos.1 (by omega))
    obtain ⟨u, h1, h2, h3⟩ := ih (S.erase m) (by rw [card_erase_of_mem hm, hS]; rfl) fun x hx y hy =>
      inj x (mem_of_mem_erase hx) y (mem_of_mem_erase hy)
    refine ⟨fun i => if i < n then u i else m, ?_, ?_, ?_⟩
    · intro i _
      by_cases k : i < n
      · simp only [k, ite_true]; exact mem_of_mem_erase (h1 i k)
      · simp only [k, ite_false]; exact hm
    · intro i j hij hj
      by_cases k : j < n
      · simp only [k, hij.trans k, ite_true]; exact h2 i j hij k
      · have ki : i < n := by omega
        simp only [k, ki, ite_true, ite_false]
        have := h1 i ki
        exact lt_of_le_of_ne (mx _ (mem_of_mem_erase this)) fun e =>
          (mem_erase.1 this).1 (inj _ (mem_of_mem_erase this) _ hm e)
    · intro z hz
      by_cases k : z = m
      · exact ⟨n, by omega, by simp [k]⟩
      · obtain ⟨i, hi, e⟩ := h3 z (mem_erase.2 ⟨k, hz⟩)
        exact ⟨i, by omega, by simp only [hi, ite_true]; exact e⟩

/-- All points of `Y` lie strictly in front of `x`, seen towards a partner `v`. -/
theorem Diam.front {Y : Finset Pt} {M : ℝ} (h : Diam Y M) {x v z : Pt} (hv : v ∈ Y) (hz : z ∈ Y)
    (e : sq x v = M) (hxz : x ≠ z) : 0 < (z.1 - x.1) * (v.1 - x.1) + (z.2 - x.2) * (v.2 - x.2) := by
  have l := h.le v hv z hz
  have p := sq_pos hxz
  have i : sq v z = sq x v + sq x z - 2 * ((z.1 - x.1) * (v.1 - x.1) + (z.2 - x.2) * (v.2 - x.2)) := by unfold sq; ring
  linarith

/-- `S` is listed counterclockwise as a strictly convex polygon. -/
def Convex' (u : ℕ → Pt) (N : ℕ) : Prop := ∀ i j k, i < j → j < k → k < N → 0 < cr (u i) (u j) (u k)

/-- Lemma 1, second part: points that all have a partner at the largest distance are the vertices of a strictly convex polygon. -/
theorem Diam.polygon {Y S : Finset Pt} {M : ℝ} (h : Diam Y M) (hS : S ⊆ Y) (part : ∀ x ∈ S, ∃ v ∈ Y, sq x v = M)
    (hn : S.Nonempty) : ∃ u : ℕ → Pt, (∀ i < S.card, u i ∈ S) ∧ Convex' u S.card ∧ ∀ z ∈ S, ∃ i < S.card, u i = z := by
  classical
  obtain ⟨o, ho⟩ := hn
  obtain ⟨v, hv, ov⟩ := part o ho
  set dt : Pt → ℝ := fun z => (z.1 - o.1) * (v.1 - o.1) + (z.2 - o.2) * (v.2 - o.2) with hdt
  have front : ∀ z ∈ S, z ≠ o → 0 < dt z := fun z hz e => h.front hv (hS hz) ov e.symm
  set f : Pt → ℝ := fun z => cr o v z / dt z with hf
  have comp : ∀ a b, cr o v b * dt a - cr o v a * dt b = sq o v * cr o a b := by
    intro a b; rw [hdt]; unfold cr sq; ring
  have ovp : 0 < sq o v := by rw [ov]; exact h.pos
  have key : ∀ a ∈ S, ∀ b ∈ S, a ≠ o → b ≠ o → f a < f b → 0 < cr o a b := by
    intro a ha b hb ao bo l
    rw [hf] at l
    have := (div_lt_div_iff₀ (front a ha ao) (front b hb bo)).1 l
    have c := comp a b
    have : 0 < sq o v * cr o a b := by linarith
    exact (pos_iff_pos_of_mul_pos this).1 ovp
  obtain ⟨w, w1, w2, w3⟩ := list_by f o (S.erase o).card (S.erase o) rfl (by
    intro a ha b hb e
    by_contra ab
    rw [mem_erase] at ha hb
    rw [hf] at e
    have := (div_eq_div_iff (front a ha.2 ha.1).ne' (front b hb.2 hb.1).ne').1 e
    have c := comp a b
    have : sq o v * cr o a b = 0 := by linarith
    exact (mul_ne_zero ovp.ne' (h.gp o (hS ho) a (hS ha.2) b (hS hb.2) ha.1.symm hb.1.symm ab)) this)
  have cS : (S.erase o).card + 1 = S.card := card_erase_add_one ho
  have wS : ∀ i < (S.erase o).card, w i ∈ S ∧ w i ≠ o := fun i hi => ⟨mem_of_mem_erase (w1 i hi), (mem_erase.1 (w1 i hi)).1⟩
  have c0 : ∀ i j, i < j → j < (S.erase o).card → 0 < cr o (w i) (w j) := fun i j hij hj =>
    key _ (wS i (hij.trans hj)).1 _ (wS j hj).1 (wS i (hij.trans hj)).2 (wS j hj).2 (w2 i j hij hj)
  refine ⟨fun i => match i with | 0 => o | i + 1 => w i, ?_, ?_, ?_⟩
  · intro i hi
    cases i with
    | zero => exact ho
    | succ i => exact (wS i (by omega)).1
  · intro i j k hij hjk hk
    obtain ⟨j, rfl⟩ : ∃ j', j = j' + 1 := ⟨j - 1, by omega⟩
    obtain ⟨k, rfl⟩ : ∃ k', k = k' + 1 := ⟨k - 1, by omega⟩
    cases i with
    | zero => exact c0 j k (by omega) (by omega)
    | succ i =>
      show 0 < cr (w i) (w j) (w k)
      have hi := wS i (by omega)
      have hj := wS j (by omega)
      have hk' := wS k (by omega)
      have a1 := c0 i j (by omega) (by omega)
      have a2 := c0 j k (by omega) (by omega)
      have a3 := c0 i k (by omega) (by omega)
      have nij : w i ≠ w j := by intro e; rw [e] at a1; unfold cr at a1; linarith [mul_comm ((w j).1 - o.1) ((w j).2 - o.2)]
      have njk : w j ≠ w k := by intro e; rw [e] at a2; unfold cr at a2; linarith [mul_comm ((w k).1 - o.1) ((w k).2 - o.2)]
      have nik : w i ≠ w k := by intro e; rw [e] at a3; unfold cr at a3; linarith [mul_comm ((w k).1 - o.1) ((w k).2 - o.2)]
      by_contra neg
      have neg : cr (w i) (w j) (w k) < 0 :=
        lt_of_le_of_ne (not_lt.1 neg) (h.gp _ (hS hi.1) _ (hS hj.1) _ (hS hk'.1) nij nik njk)
      -- `w j` would lie inside the triangle `o`, `w i`, `w k`
      obtain ⟨p, hp, e⟩ := part (w j) hj.1
      have f1 := h.front hp (hS ho) e hj.2
      have f2 := h.front hp (hS hi.1) e nij.symm
      have f3 := h.front hp (hS hk'.1) e njk
      have b : -cr (w i) (w j) (w k) * ((o.1 - (w j).1) * (p.1 - (w j).1) + (o.2 - (w j).2) * (p.2 - (w j).2))
          + cr o (w j) (w k) * (((w i).1 - (w j).1) * (p.1 - (w j).1) + ((w i).2 - (w j).2) * (p.2 - (w j).2))
          + cr o (w i) (w j) * (((w k).1 - (w j).1) * (p.1 - (w j).1) + ((w k).2 - (w j).2) * (p.2 - (w j).2)) = 0 := by
        unfold cr; ring
      linarith [mul_pos (neg_pos.2 neg) f1, mul_pos a2 f2, mul_pos a1 f3]
  · intro z hz
    by_cases k : z = o
    · exact ⟨0, by omega, k.symm⟩
    · obtain ⟨i, hi, e⟩ := w3 z (mem_erase.2 ⟨k, hz⟩)
      exact ⟨i + 1, by omega, e⟩

/-- the points strictly between two vertices are the ones on the right of the line through them -/
theorem right_side {S : Finset Pt} {u : ℕ → Pt} (h1 : ∀ i < S.card, u i ∈ S) (c : Convex' u S.card)
    (h3 : ∀ z ∈ S, ∃ i < S.card, u i = z) {i j : ℕ} (hij : i < j) (hj : j < S.card) :
    (S.filter fun z => cr (u i) (u j) z < 0).card = j - i - 1 := by
  classical
  have cyc : ∀ a b d : Pt, cr a b d = cr b d a := by intro a b d; unfold cr; ring
  have inj : ∀ a b, a < b → b < S.card → u a ≠ u b := by
    -- a third vertex exists, or there are only two points
    intro a b hab hb e
    have hcard : S.card ≤ (S.image fun z => z).card := by simp
    have im : S ⊆ ((range S.card).erase b).image u := by
      intro z hz
      obtain ⟨k, hk, rfl⟩ := h3 z hz
      by_cases kb : k = b
      · exact mem_image.2 ⟨a, mem_erase.2 ⟨by omega, mem_range.2 (by omega)⟩, by rw [kb, e]⟩
      · exact mem_image.2 ⟨k, mem_erase.2 ⟨kb, mem_range.2 hk⟩, rfl⟩
    have := (card_le_card im).trans card_image_le
    rw [card_erase_of_mem (mem_range.2 hb), card_range] at this
    omega
  have e : S.filter (fun z => cr (u i) (u j) z < 0) = (Ioo i j).image u := by
    ext z
    rw [mem_filter, mem_image]
    constructor
    · rintro ⟨hz, l⟩
      obtain ⟨k, hk, rfl⟩ := h3 z hz
      refine ⟨k, ?_, rfl⟩
      rw [mem_Ioo]
      by_contra q
      have self1 : cr (u i) (u j) (u i) = 0 := by unfold cr; ring
      have self2 : cr (u i) (u j) (u j) = 0 := by unfold cr; ring
      rcases lt_trichotomy k i with a | a | a
      · have := c k i j a hij hj
        rw [cyc] at this; linarith
      · rw [a] at l; linarith
      · rcases lt_trichotomy k j with b | b | b
        · exact q ⟨a, b⟩
        · rw [b] at l; linarith
        · have := c i j k hij b hk; linarith
    · rintro ⟨k, hk, rfl⟩
      rw [mem_Ioo] at hk
      refine ⟨h1 k (by omega), ?_⟩
      have := c i k j hk.1 hk.2 hj
      rw [cr_flip]; linarith
  rw [e, card_image_of_injOn, Nat.card_Ioo]
  intro a ha b hb e
  rw [mem_coe, mem_Ioo] at ha hb
  rcases lt_trichotomy a b with k | k | k
  · exact absurd e (inj a b k (by omega))
  · exact k
  · exact absurd e.symm (inj b a k (by omega))

/-- An odd corona is a strictly convex polygon `u 0, …, u (2r)` in which all pairs at cyclic distance `r` have the largest distance. -/
theorem Diam.odd_corona {Y : Finset Pt} {M : ℝ} (h : Diam Y M) {t : ℕ} (ht : 2 ≤ t) (hc : OddCorona Y M t) :
    ∃ u : ℕ → Pt, (∀ i < 2 * t - 1, u i ∈ Y) ∧ Convex' u (2 * t - 1) ∧
      ∀ i j, i < j → j < 2 * t - 1 → (sq (u i) (u j) = M ↔ (j = i + (t - 1) ∨ j = i + t)) := by
  classical
  obtain ⟨R, hR, card, h2⟩ := hc
  have cR : R.card = 2 * t - 1 := by omega
  have partner : ∀ x ∈ R, ∃ v ∈ R, sq x v = M := fun x hx => by
    obtain ⟨y, hy⟩ : (nb R M x).Nonempty := card_pos.1 (by rw [h2 x hx]; norm_num)
    exact ⟨y, mem_nb.1 hy⟩
  obtain ⟨u, h1, c, h3⟩ := h.polygon hR (fun x hx => (partner x hx).imp fun v k => ⟨hR k.1, k.2⟩) (card_pos.1 (by omega))
  have pos : ∀ i j, i < j → j < R.card → sq (u i) (u j) = M → j = i + (t - 1) ∨ j = i + t := by
    intro i j hij hj e
    obtain ⟨a, ha, _, hc⟩ := h.odd_sides hR h2 (h1 i (by omega)) ⟨h1 j hj, e⟩
    rw [right_side h1 c h3 hij hj] at ha
    omega
  refine ⟨u, fun i hi => hR (h1 i (by omega)), by rw [← cR]; exact c, fun i j hij hj => ⟨pos i j hij (by omega), ?_⟩⟩
  -- each vertex has two partners, and there are only two places for them
  have two : ∀ i < R.card, ∀ p q, (∀ k < R.card, sq (u i) (u k) = M → k = p ∨ k = q) → p < R.card → q < R.card →
      sq (u i) (u p) = M ∧ sq (u i) (u q) = M := by
    intro i hi p q all hp hq
    have sub : nb R M (u i) ⊆ {u p, u q} := by
      intro z hz
      rw [mem_nb] at hz
      obtain ⟨k, hk, rfl⟩ := h3 z hz.1
      rcases all k hk hz.2 with rfl | rfl <;> simp
    have eq := eq_of_subset_of_card_le sub (by rw [h2 _ (h1 i hi)]; exact card_le_two)
    exact ⟨(mem_nb.1 (by rw [eq]; simp)).2, (mem_nb.1 (by rw [eq]; simp)).2⟩
  have self : ∀ i, sq (u i) (u i) ≠ M := fun i e => h.ne e rfl
  have place : ∀ i < R.card, ∀ k < R.card, sq (u i) (u k) = M →
      k = i + (t - 1) ∨ k = i + t ∨ i = k + (t - 1) ∨ i = k + t := by
    intro i hi k hk e
    rcases lt_trichotomy i k with a | a | a
    · rcases pos i k a hk e with b | b <;> tauto
    · rw [a] at e; exact absurd e (self k)
    · rcases pos k i a hi (by rw [sq_comm]; exact e) with b | b <;> tauto
  intro hj'
  have hi : i < t := by omega
  by_cases k : i = t - 1
  · -- the middle vertex sees the first and the last one
    have w := two i (by omega) 0 (2 * t - 2) (fun k hk e => by have := place i (by omega) k hk e; omega) (by omega) (by omega)
    have : j = 2 * t - 2 := by omega
    rw [this]; exact w.2
  · have w := two i (by omega) (i + (t - 1)) (i + t) (fun k hk e => by have := place i (by omega) k hk e; omega)
      (by omega) (by omega)
    rcases hj' with rfl | rfl
    · exact w.1
    · exact w.2

/-- An even corona is a strictly convex polygon `u 0, …, u (2t-1)` in which opposite vertices have the largest distance. -/
theorem Diam.even_corona {Y : Finset Pt} {M : ℝ} (h : Diam Y M) {t : ℕ} (ht : 1 ≤ t) (hc : EvenCorona Y M t) :
    ∃ u : ℕ → Pt, (∀ i < 2 * t, u i ∈ Y) ∧ Convex' u (2 * t) ∧ ∀ i < t, sq (u i) (u (i + t)) = M := by
  classical
  obtain ⟨T, hT, hP⟩ := hc
  have cT := hP.card
  have partner : ∀ {T : Finset Pt} {n : ℕ}, Paired M T n → ∀ x ∈ T, ∃ v ∈ T, sq x v = M := by
    intro T n hP
    induction hP with
    | nil => exact fun x hx => absurd hx (notMem_empty x)
    | @cons T n p q hp hq hpq e _ ih =>
      intro x hx
      rw [mem_insert, mem_insert] at hx
      rcases hx with rfl | rfl | hx
      · exact ⟨q, by simp, e⟩
      · exact ⟨p, by simp, by rw [sq_comm]; exact e⟩
      · obtain ⟨v, hv, k⟩ := ih x hx
        exact ⟨v, by simp [hv], k⟩
  -- a partner that splits the other points into halves
  have halves : ∀ {T : Finset Pt} {n : ℕ}, Paired M T n → T ⊆ Y → ∀ x ∈ Y, ∀ y ∈ Y, x ∉ T → y ∉ T → sq x y = M →
      (T.filter fun z => cr x y z < 0).card = n := by
    intro T n hP
    induction hP with
    | nil => intros; simp
    | @cons T n p q hp hq hpq e _ ih =>
      intro hT x hx y hy xT yT exy
      have pY : p ∈ Y := hT (by simp)
      have qY : q ∈ Y := hT (by simp)
      have xp : x ≠ p := fun k => xT (by simp [k])
      have xq : x ≠ q := fun k => xT (by simp [k])
      have yp : y ≠ p := fun k => yT (by simp [k])
      have yq : y ≠ q := fun k => yT (by simp [k])
      have k := h.cross hx hy pY qY exy e xp xq yp yq
      have ih := ih (fun z hz => hT (by simp [hz])) x hx y hy (fun k => xT (by simp [k])) (fun k => yT (by simp [k])) exy
      rcases mul_neg_iff.1 k with ⟨a, b⟩ | ⟨a, b⟩
      · rw [filter_insert, if_neg (not_lt.2 a.le), filter_insert, if_pos b, card_insert_of_notMem, ih]
        exact fun k => hq (mem_filter.1 k).1
      · rw [filter_insert, if_pos a, filter_insert, if_neg (not_lt.2 b.le), card_insert_of_notMem, ih]
        exact fun k => hp (mem_filter.1 k).1
  -- remove the pair of a point
  have remove : ∀ {T : Finset Pt} {n : ℕ}, Paired M T n → ∀ x ∈ T, ∃ v ∈ T, sq x v = M ∧ ∃ U, ∃ m, m + 1 = n ∧ Paired M U m ∧
      x ∉ U ∧ v ∉ U ∧ T = insert x (insert v U) := by
    intro T n hP
    induction hP with
    | nil => exact fun x hx => absurd hx (notMem_empty x)
    | @cons T n p q hp hq hpq e hT ih =>
      intro x hx
      rw [mem_insert, mem_insert] at hx
      by_cases xp : x = p
      · subst xp
        exact ⟨q, by simp, e, T, n, rfl, hT, hp, hq, rfl⟩
      by_cases xq : x = q
      · subst xq
        exact ⟨p, by simp, by rw [sq_comm]; exact e, T, n, rfl, hT, hq, hp, by rw [insert_comm]⟩
      obtain ⟨v, hv, k, U, m, hm, hU, xU, vU, eT⟩ := ih x (by tauto)
      have pU : p ∉ U := fun k => hp (by rw [eT]; simp [k])
      have qU : q ∉ U := fun k => hq (by rw [eT]; simp [k])
      have vp : v ≠ p := fun k => hp (k ▸ hv)
      have vq : v ≠ q := fun k => hq (k ▸ hv)
      refine ⟨v, by simp [hv], k, insert p (insert q U), m + 1, by omega, .cons pU qU hpq e hU, ?_, ?_, ?_⟩
      · rw [mem_insert, mem_insert]; tauto
      · rw [mem_insert, mem_insert]; tauto
      · rw [eT]; ext z; simp only [mem_insert]; tauto
  obtain ⟨u, h1, c, h3⟩ := h.polygon hT (fun x hx => (partner hP x hx).imp fun v k => ⟨hT k.1, k.2⟩) (card_pos.1 (by omega))
  refine ⟨u, fun i hi => hT (h1 i (by omega)), by rw [← cT]; exact c, fun i hi => ?_⟩
  have main : ∀ i < T.card, ∀ j < T.card, i < j → sq (u i) (u j) = M → (∃ U, ∃ m, m + 1 = t ∧ Paired M U m ∧
      u i ∉ U ∧ u j ∉ U ∧ T = insert (u i) (insert (u j) U)) → j = i + t := by
    rintro i hi j hj hij e ⟨U, m, hm, hU, iU, jU, eT⟩
    have r := right_side h1 c h3 hij hj
    have s := halves hU (fun z hz => hT (by rw [eT]; simp [hz])) (u i) (hT (h1 i hi)) (u j) (hT (h1 j hj)) iU jU e
    have a : cr (u i) (u j) (u i) = 0 := by unfold cr; ring
    have b : cr (u i) (u j) (u j) = 0 := by unfold cr; ring
    have q : T.filter (fun z => cr (u i) (u j) z < 0) = U.filter fun z => cr (u i) (u j) z < 0 := by
      conv_lhs => rw [eT]
      rw [filter_insert, if_neg (by rw [a]; exact lt_irrefl _), filter_insert, if_neg (by rw [b]; exact lt_irrefl _)]
    rw [q, s] at r
    omega
  obtain ⟨v, hv, e, U, m, hm, hU, iU, vU, eT⟩ := remove hP (u i) (h1 i (by omega))
  obtain ⟨j, hj, rfl⟩ := h3 v hv
  rcases lt_trichotomy i j with k | k | k
  · have := main i (by omega) j hj k e ⟨U, m, hm, hU, iU, vU, eT⟩
    rw [← this]; exact e
  · rw [k] at e; exact absurd rfl (h.ne e)
  · have := main j hj i (by omega) k (by rw [sq_comm]; exact e) ⟨U, m, hm, hU, vU, iU, by rw [eT, insert_comm]⟩
    omega

#print axioms Diam.odd_corona
#print axioms Diam.even_corona

end Erdos1082
