import ButsonTowers.FixedProductsCounting

namespace ButsonTowers.MultiplicativeOrders

/-- A geometric sequence of positive integer parameters is a thin source.
The bound is uniform in its starting term and in every base at least two. -/
theorem thin_geometric (u b : ℕ) (hu : 0 < u) (hb : 2 ≤ b) :
    ThinSources {n | ∃ r : ℕ, n = u * b ^ r} := by
  classical
  refine ⟨8, by norm_num, ?_⟩
  intro x hx
  have hx0 : 0 < x := by linarith
  have logx := Real.log_nonneg hx
  have log2 := Real.log_pos (by norm_num : (1:ℝ) < 2)
  let R := ⌊Real.log x / Real.log 2⌋₊ + 1
  have subset : sourceSlice {n | ∃ r : ℕ, n = u * b ^ r} x ⊆
      (Finset.range R).image (fun r : ℕ => u * b^r) := by
    intro n hn
    obtain ⟨⟨r, rfl⟩, hbound⟩ := (mem_sourceSlice hx0.le).mp hn
    refine Finset.mem_image.mpr ⟨r, Finset.mem_range.mpr (Nat.lt_succ_of_le ?_), rfl⟩
    have powle : (2:ℕ)^r ≤ u*b^r :=
      (Nat.pow_le_pow_left hb r).trans (Nat.le_mul_of_pos_left _ hu)
    have realle : (2:ℝ)^r ≤ x :=
      (show (2:ℝ)^r ≤ (↑(u*b^r) : ℝ) by exact_mod_cast powle).trans hbound
    have logs := Real.log_le_log (by positivity) realle
    rw [Real.log_pow] at logs
    exact (Nat.le_floor_iff (div_nonneg logx log2.le)).mpr ((le_div_iff₀ log2).mpr logs)
  have card : (sourceSlice {n | ∃ r : ℕ, n = u * b ^ r} x).card ≤ R :=
    (Finset.card_le_card subset).trans (Finset.card_image_le.trans_eq (Finset.card_range R))
  have realcard : ((sourceSlice {n | ∃ r : ℕ, n = u*b^r} x).card:ℝ) ≤ R := by
    exact_mod_cast card
  have floor_le := Nat.floor_le (div_nonneg logx log2.le)
  have lower : (1:ℝ)/2 ≤ Real.log 2 := by
    have h := Real.one_sub_inv_le_log_of_pos (by norm_num : 0 < (2:ℝ))
    norm_num at h ⊢
    linarith
  have upper : Real.log 2 ≤ 1 := by
    have h := Real.log_le_sub_one_of_pos (by norm_num : 0 < (2:ℝ))
    norm_num at h
    exact h
  have divbound : Real.log x / Real.log 2 ≤ 2 * Real.log x := by
    apply (div_le_iff₀ log2).mpr
    nlinarith [mul_nonneg logx (sub_nonneg.mpr lower)]
  have root := Real.sqrt_pos.2 hx0
  have logroot := Real.log_le_sub_one_of_pos root
  have logeq : Real.log x = 2 * Real.log (Real.sqrt x) := by
    calc
      Real.log x = Real.log ((Real.sqrt x)^2) := congrArg Real.log (Real.sq_sqrt hx0.le).symm
      _ = _ := by rw [Real.log_pow]; norm_num
  have cardroot : ((sourceSlice {n | ∃ r : ℕ, n = u*b^r} x).card:ℝ) ≤ 4 * Real.sqrt x := by
    dsimp [R] at realcard
    push_cast at realcard
    linarith
  have logbound : Real.log (2*x) ≤ 2*Real.sqrt x := by
    rw [Real.log_mul (by norm_num) hx0.ne']
    linarith
  have posden := Real.log_pos (show 1 < 2*x by linarith)
  apply (le_div_iff₀ posden).mpr
  calc
    _ ≤ (4*Real.sqrt x) * (2*Real.sqrt x) :=
      mul_le_mul cardroot logbound posden.le (by positivity)
    _ = 8*x := by nlinarith [Real.sq_sqrt hx0.le]

end ButsonTowers.MultiplicativeOrders
