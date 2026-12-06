import ButsonTowers.LinearBinSparsity

namespace ButsonTowers.MultiplicativeOrders
open Filter Topology

/-- Positive orders divisible by four. -/
def admissibleMultiples : Set ℕ := (fun n : ℕ => 2^2*n) '' Set.Ioi 0

private theorem admissible_lower {c : ℝ} (hc : 1<c) :
    ∀ᶠ x : ℝ in atTop, (c-1)/8 ≤ linearBin admissibleMultiples c x := by
  have cd : 0<c-1 := sub_pos.mpr hc
  filter_upwards [eventually_ge_atTop (8/(c-1)),eventually_gt_atTop (0:ℝ)] with x hx hx0
  let y := x/4
  have hy : 0≤y := by dsimp [y]; positivity
  have hcy : y≤c*y := by nlinarith
  have sub : Set.Ioc ⌊y⌋₊ ⌊c*y⌋₊ ⊆ closedOrders (Set.Ioi 0) c y := by
    rintro n ⟨hn,hn'⟩
    exact ⟨(Nat.zero_le _).trans_lt hn,(Nat.lt_of_floor_lt hn).le,(Nat.le_floor_iff (by linarith)).mp hn'⟩
  have hb := Set.ncard_le_ncard sub (closedOrders_finite _ _ _)
  rw [Set.ncard_Ioc_nat] at hb
  have hf := Nat.floor_mono hcy
  have count : (⌊c*y⌋₊:ℝ)-(⌊y⌋₊:ℝ)≤(closedOrders (Set.Ioi 0) c y).ncard := by
    simpa [Nat.cast_sub hf] using (show ((⌊c*y⌋₊-⌊y⌋₊:ℕ):ℝ)≤(closedOrders (Set.Ioi 0) c y).ncard by exact_mod_cast hb)
  have fl := Nat.lt_floor_add_one (c*y)
  have fr := Nat.floor_le hy
  have g := (div_le_iff₀ cd).mp hx
  rw [linearBin,admissibleMultiples,scaled_bin]
  norm_num only [show (2:ℝ)^2=4 by norm_num]
  change (c-1)/8 ≤ (closedOrders (Set.Ioi 0) c y).ncard/x
  apply (le_div_iff₀ hx0).mpr
  dsimp [y] at fl fr
  nlinarith

theorem LinearSparse.admissible_proportion {S : Set ℕ} {c : ℝ}
    (h : LinearSparse S c) (hc : 1<c) :
    Tendsto (fun x : ℝ => ((closedOrders S c x).ncard : ℝ)/(closedOrders admissibleMultiples c x).ncard)
      atTop (𝓝 0) := by
  let d := (c-1)/8
  have hd : 0<d := by dsimp [d]; linarith
  have lim := h.div_const d
  rw [zero_div] at lim
  apply squeeze_zero' _ _ lim
  · exact Filter.Eventually.of_forall (fun _ => div_nonneg (Nat.cast_nonneg _) (Nat.cast_nonneg _))
  · filter_upwards [admissible_lower hc,eventually_gt_atTop (0:ℝ)] with x hb hx
    rw [linearBin] at hb ⊢
    change d≤_ at hb
    rw [div_div]
    apply div_le_div_of_nonneg_left (Nat.cast_nonneg _) (mul_pos hx hd)
    linarith [(le_div_iff₀ hx).mp hb]

end ButsonTowers.MultiplicativeOrders
