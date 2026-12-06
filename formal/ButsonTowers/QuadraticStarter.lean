import ButsonTowers.QuadraticPaley

/-! On the square elements of a finite field, the two symmetric blocks
have entries χ(x−y) and χ(xy−d), where d is a nonsquare. -/

namespace ButsonTowers.QuadraticStarter
open scoped BigOperators
variable {F : Type} [Field F] [Fintype F] [DecidableEq F]

abbrev Rep (F : Type) [Field F] [Fintype F] [DecidableEq F] :=
  {x : F // quadraticChar F x ≠ -1}

private lemma char_div (x y : F) :
    quadraticChar F (x/y) = quadraticChar F x * quadraticChar F y := by
  have h := congrArg (fun ψ : MulChar F ℤ => ψ y) (quadraticChar_isQuadratic F).inv
  rw [MulChar.inv_apply'] at h
  simp [div_eq_mul_inv, map_mul, h]

private lemma nonsquare_ne_zero (d : F) (hd : quadraticChar F d = -1) : d ≠ 0 := by
  rintro rfl
  simp at hd

/-- The map t ↦ d/t pairs the nonzero squares with the nonsquares. Its value
at zero contributes the second copy of f(0) on the left. -/
theorem sum_pairs (d : F) (hd : quadraticChar F d = -1) (f : F → ℤ) :
    ∑ t : Rep F, (f t + f (d / t)) = (∑ t : F, f t) + f 0 := by
  classical
  let P := fun x : F => quadraticChar F x ≠ -1
  let e := Equiv.divLeft₀ d (nonsquare_ne_zero d hd)
  have hc : ∀ t : F, quadraticChar F (d/t) = -quadraticChar F t := by
    intro t
    rw [char_div, hd, neg_one_mul]
  have hchange : (∑ t : F, if P t then f (d/t) else 0) =
      ∑ t : F, if P (d/t) then f t else 0 := by
    apply Fintype.sum_equiv e
    intro t
    change (if P t then f (d/t) else 0) = if P (d/(d/t)) then f (d/t) else 0
    rw [div_div_cancel₀ (nonsquare_ne_zero d hd)]
  have expand (v : F → ℤ) : (∑ t : Rep F, v t) = ∑ t : F, if P t then v t else 0 := by
    rw [← Finset.sum_filter]
    exact (Finset.sum_subtype _ (by intro t; simp [P]) v).symm
  rw [Finset.sum_add_distrib, expand f, expand (fun t => f (d/t))]
  change (∑ t : F, if P t then f t else 0) + (∑ t : F, if P t then f (d/t) else 0) = _
  rw [hchange, ← Finset.sum_add_distrib]
  calc
    _ = ∑ t : F, (f t + if t = 0 then f 0 else 0) := by
      apply Finset.sum_congr rfl
      intro t _
      dsimp only [P]
      rw [hc t]
      by_cases h : t = 0
      · simp [h]
      · rcases quadraticChar_dichotomy h with h' | h' <;> simp [h, h']
    _ = _ := by simp [Finset.sum_add_distrib]

theorem twice_card (d : F) (hd : quadraticChar F d = -1) :
    2 * Fintype.card (Rep F) = Fintype.card F + 1 := by
  have h := sum_pairs d hd (fun _ => 1)
  simp only [Finset.sum_const, Finset.card_univ, nsmul_eq_mul] at h
  omega

private lemma rep_char {x : Rep F} (hx : (x : F) ≠ 0) : quadraticChar F (x : F) = 1 :=
  (quadraticChar_dichotomy hx).resolve_right x.property

private lemma mul_ne_d (d : F) (hd : quadraticChar F d = -1) (x y : Rep F) :
    (x : F) * y ≠ d := by
  intro h
  have hxy : (x : F) * y ≠ 0 := h ▸ nonsquare_ne_zero d hd
  rw [← h, map_mul, rep_char (left_ne_zero_of_mul hxy),
    rep_char (right_ne_zero_of_mul hxy)] at hd
  norm_num at hd

private lemma char_neg (hneg : quadraticChar F (-1) = 1) (x : F) :
    quadraticChar F (-x) = quadraticChar F x := by
  rw [← neg_one_mul x, map_mul, hneg, one_mul]

private lemma sub_swap (hneg : quadraticChar F (-1) = 1) (x y : F) :
    quadraticChar F (x-y) = quadraticChar F (y-x) := by
  rw [← neg_sub y x, char_neg hneg]

private lemma translated_corr (hchar : ringChar F ≠ 2) (x y : F) :
    ∑ t : F, quadraticChar F (t-x) * quadraticChar F (t-y) =
      if x=y then (Fintype.card F : ℤ)-1 else -1 := by
  have shift : (∑ t : F, quadraticChar F (t-x) * quadraticChar F (t-y)) =
      ∑ z : F, quadraticChar F z * quadraticChar F (z+(x-y)) := by
    apply Fintype.sum_equiv (Equiv.subRight x)
    intro t
    change _ = quadraticChar F (t-x) * quadraticChar F ((t-x)+(x-y))
    rw [show t-x+(x-y)=t-y by ring]
  rw [shift]
  split_ifs with h
  · subst y
    simp only [sub_self, add_zero]
    calc
      _ = ∑ z : F, if z=0 then (0 : ℤ) else 1 := by
        apply Finset.sum_congr rfl
        intro z _
        split_ifs with hz
        · simp [hz]
        · simpa [pow_two] using quadraticChar_sq_one hz
      _ = _ := by
          simp_rw [show ∀ x : F, (if x=0 then (0 : ℤ) else 1) =
            1 - (if x=0 then 1 else 0) by intro x; split_ifs <;> norm_num]
          simp [Finset.sum_sub_distrib]
  · exact quadraticChar_off_correlation F hchar _ (sub_ne_zero.mpr h)

private def a (x t : F) : ℤ := quadraticChar F (x-t)
private def b (d x t : F) : ℤ := quadraticChar F (x*t-d)

private lemma b_at_zero (d x : F) (hd : quadraticChar F d = -1)
    (hneg : quadraticChar F (-1) = 1) : b d x 0 = -1 := by
  simp [b, char_neg hneg, hd]

private lemma b_to_a (d x t : F) (ht : t ≠ 0) :
    b d x t = quadraticChar F t * a x (d/t) := by
  unfold a b
  rw [← map_mul]
  congr 1
  field_simp

private lemma folded_sum (d : F) (hd : quadraticChar F d = -1) (f g : F → ℤ)
    (h : ∀ t : Rep F, (t : F) ≠ 0 → g t = f (d/t)) :
    ∑ t : Rep F, (f t + g t) = (∑ t : F, f t) + g 0 := by
  let zero : Rep F := ⟨0, by simp⟩
  have hz (t : Rep F) : (t : F)=0 ↔ t=zero := by
    change (t.val = zero.val) ↔ t = zero
    exact Subtype.ext_iff.symm
  have hr (t : Rep F) : f t + g t =
      (f t + f (d/t)) + if t=zero then g 0 - f 0 else 0 := by
    by_cases ht : (t : F)=0
    · simp [(hz t).mp ht, zero]
    · simp [h t ht, mt (hz t).mpr ht]
  simp_rw [hr]
  rw [Finset.sum_add_distrib, sum_pairs d hd f]
  simp

/-- The symmetric blocks have complementary squared norms. -/
theorem diagonal_blocks (d : F) (hd : quadraticChar F d = -1)
    (hchar : ringChar F ≠ 2) (hneg : quadraticChar F (-1) = 1) (x y : Rep F) :
    ∑ t : Rep F, (a (x : F) t * a (y : F) t + b d (x : F) t * b d (y : F) t) =
      if x=y then (Fintype.card F : ℤ) else 0 := by
  rw [folded_sum d hd (fun t => a (x : F) t * a (y : F) t)
    (fun t => b d (x : F) t * b d (y : F) t) (by
      intro t ht
      simp only [b_to_a d _ _ ht, rep_char ht, one_mul])]
  simp only [b_at_zero d _ hd hneg, a, sub_swap hneg (x : F), sub_swap hneg (y : F)]
  rw [translated_corr hchar]
  by_cases h : x=y
  · simp [h]
  · simp [h, show (x : F) ≠ y from fun h' => h (Subtype.ext h')]

/-- The mixed terms cancel on the two halves of the projective line. -/
theorem cross_blocks (d : F) (hd : quadraticChar F d = -1) (hchar : ringChar F ≠ 2)
    (hneg : quadraticChar F (-1) = 1) (x y : Rep F) :
    ∑ t : Rep F, (a (x : F) t * b d (y : F) t + -(b d (x : F) t * a (y : F) t)) = 0 := by
  have hd0 := nonsquare_ne_zero d hd
  rw [folded_sum d hd (fun t => a (x : F) t * b d (y : F) t)
    (fun t => -(b d (x : F) t * a (y : F) t)) (by
      intro t ht
      have ht' : d/(t : F) ≠ 0 := div_ne_zero hd0 ht
      rw [b_to_a d (x : F) _ ht, b_to_a d (y : F) _ ht',
        char_div, hd, rep_char ht, div_div_cancel₀ hd0]
      ring)]
  simp only [b_at_zero d _ hd hneg, a, sub_zero, neg_one_mul, neg_neg]
  by_cases hy : (y : F)=0
  · simp only [hy, b, zero_mul, zero_sub, char_neg hneg, hd,
      mul_neg, mul_one, Finset.sum_neg_distrib, quadraticChar_zero, add_zero, neg_eq_zero]
    simpa using ((Equiv.subLeft (x : F)).sum_comp (quadraticChar F)).trans (quadraticChar_sum_zero hchar)
  · have hxy : (x : F) ≠ d/y := fun h =>
      mul_ne_d d hd x y ((eq_div_iff hy).mp h)
    have hb (t : F) : b d (y : F) t = quadraticChar F (y : F) * quadraticChar F (t-d/y) := by
      unfold b
      rw [← map_mul]
      congr 1
      field_simp
    simp_rw [hb, sub_swap hneg (x : F)]
    simp_rw [show ∀ t : F, quadraticChar F (t-x) * (quadraticChar F (y : F) *
      quadraticChar F (t-d/y)) = quadraticChar F (y : F) * (quadraticChar F (t-x) *
      quadraticChar F (t-d/y)) by intro t; ring]
    rw [← Finset.mul_sum, translated_corr hchar, if_neg hxy]
    ring


/-- The zero-diagonal block and its sign companion. -/
def firstBlock : Matrix (Rep F) (Rep F) ℚ := fun x y => (a (x : F) (y : F) : ℚ)
def secondBlock (d : F) : Matrix (Rep F) (Rep F) ℚ := fun x y => (b d (x : F) (y : F) : ℚ)

def repeated (d : F) : Fin 4 → Matrix (Rep F) (Rep F) ℚ :=
  ![secondBlock d, secondBlock d, firstBlock + 1, firstBlock - 1]

theorem repeated_strong (hcard : Fintype.card F % 4 = 1) (d : F) (hd : quadraticChar F d = -1) :
    SpenceMatrix.Strong (Fintype.card F) 0 (repeated d) := by
  have hchar : ringChar F ≠ 2 := fun h => by
    have he := FiniteField.even_card_of_char_two h
    omega
  have hneg : quadraticChar F (-1) = 1 :=
    (quadraticChar_one_iff_isSquare (neg_ne_zero.mpr (one_ne_zero' F))).2
      (FiniteField.isSquare_neg_one_iff.mpr (by omega))
  let A : Matrix (Rep F) (Rep F) ℚ := firstBlock
  let B := secondBlock d
  have hAa (x y : Rep F) : A x y = (a (x : F) (y : F) : ℚ) := rfl
  have hBb (x y : Rep F) : B x y = (b d (x : F) (y : F) : ℚ) := rfl
  have ha : A.transpose = A := by
    ext x y
    simp only [Matrix.transpose_apply, hAa, a]
    exact_mod_cast sub_swap hneg (y : F) x
  have hb : B.transpose = B := by ext x y; simp [B, secondBlock, b, Matrix.transpose_apply, mul_comm]
  have ha' (x y : Rep F) : a (y : F) (x : F) = a (x : F) (y : F) := sub_swap hneg _ _
  have hb' (x y : Rep F) : b d (y : F) (x : F) = b d (x : F) (y : F) := by simp [b, mul_comm]
  have hnorm : A^2 + B^2 = (Fintype.card F : ℚ) • 1 := by
    ext x y
    simp only [pow_two, Matrix.add_apply, Matrix.mul_apply, hAa, hBb,
      Matrix.smul_apply, Matrix.one_apply, smul_eq_mul, mul_ite, mul_one, mul_zero,
      ← Finset.sum_add_distrib]
    simp_rw [ha' y, hb' y]
    exact_mod_cast diagonal_blocks d hd hchar hneg x y
  have hcomm : A * B = B * A := by
    ext x y
    simp only [Matrix.mul_apply, hAa, hBb]
    simp_rw [ha' y, hb' y]
    have hh := cross_blocks d hd hchar hneg x y
    rw [Finset.sum_add_distrib, Finset.sum_neg_distrib, ← sub_eq_add_neg, sub_eq_zero] at hh
    exact_mod_cast hh
  have signB : IsSignMatrix B := by
    intro x y
    simp only [hBb, b]
    exact_mod_cast quadraticChar_dichotomy (sub_ne_zero.mpr (mul_ne_d d hd x y))
  have a0 (x : Rep F) : A x x = 0 := by simp [hAa, a]
  have signA (x y : Rep F) (h : x ≠ y) : A x y = 1 ∨ A x y = -1 := by
    have hh : (x : F) ≠ (y : F) := fun he => h (Subtype.ext he)
    simp only [hAa, a]
    exact_mod_cast quadraticChar_dichotomy (sub_ne_zero.mpr hh)
  have signP : IsSignMatrix (A+1) := by
    intro x y
    by_cases h : x=y
    · subst y; simp [Matrix.add_apply, a0]
    · simpa [Matrix.add_apply, Matrix.one_apply, h] using signA x y h
  have signM : IsSignMatrix (A-1) := by
    intro x y
    by_cases h : x=y
    · subst y; simp [Matrix.sub_apply, a0]
    · simpa [Matrix.sub_apply, Matrix.one_apply, h] using signA x y h
  change SpenceMatrix.Strong _ 0 ![B,B,A+1,A-1]
  constructor
  · intro i; fin_cases i <;> first | exact signB | exact signP | exact signM
  · intro i; fin_cases i <;> simp [ha,hb]
  · intro i j
    fin_cases i <;> fin_cases j <;>
      simp [add_mul, mul_add, sub_mul, mul_sub, hcomm] <;> abel
  · simp
    noncomm_ring
    module
  · simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val, zero_add, pow_one]
    have he : (B+B)^2 + ((A+1)+(A-1))^2 = (4 : ℚ) • (A^2+B^2) := by
      simp only [pow_two, add_mul, mul_add, sub_mul, mul_sub, one_mul, mul_one]
      module
    rw [he, hnorm, smul_smul]

end ButsonTowers.QuadraticStarter
