import ButsonTowers.FixedProductsCounting

namespace ButsonTowers.MultiplicativeOrders
noncomputable section

private theorem slices_mono (A : Set ℕ) {x y : ℝ} (hx : 0≤x) (hxy : x≤y) :
    sourceSlice A x ⊆ sourceSlice A y := by
  intro a ha
  obtain ⟨atA,le⟩ := (mem_sourceSlice hx).mp ha
  exact (mem_sourceSlice (hx.trans hxy)).mpr ⟨atA,le.trans hxy⟩

private theorem reciprocal_mono (A : Set ℕ) {x y : ℝ} (hx : 0≤x) (hxy : x≤y) :
    sourceReciprocal A x≤sourceReciprocal A y :=
  Finset.sum_le_sum_of_subset_of_nonneg (slices_mono A hx hxy) (by intros; positivity)

/-- Each dyadic block contributes at most its number of sources times
the reciprocal of its lower endpoint. -/
private theorem dyadic_increment (A : Set ℕ) {C : ℝ}
    (count : ∀ x : ℝ,1≤x → ((sourceSlice A x).card:ℝ)≤C*x/Real.log (2*x)) (j : ℕ) :
    sourceReciprocal A (2^(j+1)) ≤ sourceReciprocal A (2^j)+(2*C/Real.log 2)/(j+2:ℝ) := by
  classical
  let x := (2:ℝ)^j
  have px : 0<x := by dsimp [x]; positivity
  have one : 1≤x := one_le_pow₀ (by norm_num : 1≤(2:ℝ))
  let S := sourceSlice A x
  let T := sourceSlice A (2*x)
  let U := T \ S
  have sub : S⊆T := slices_mono A px.le (by linarith)
  have le (a) (ha : a∈U) : ((a:ℝ)⁻¹)≤x⁻¹ := by
    obtain ⟨t,absent⟩ := Finset.mem_sdiff.mp ha
    obtain ⟨atA,_⟩ := (mem_sourceSlice (by positivity : 0≤2*x)).mp t
    have cut : x<(a:ℝ) := by
      by_contra! h
      exact absent ((mem_sourceSlice px.le).mpr ⟨atA,h⟩)
    exact inv_anti₀ px cut.le
  have terms : (∑a ∈ U,(a:ℝ)⁻¹)≤(T.card:ℝ)/x := by
    calc
      _ ≤ ∑ _ ∈ U,x⁻¹ := Finset.sum_le_sum le
      _ = (U.card:ℝ)/x := by simp [div_eq_mul_inv]
      _ ≤ _ := by
        apply div_le_div_of_nonneg_right _ px.le
        exact_mod_cast (Finset.card_le_card (Finset.sdiff_subset (s:=T) (t:=S)))
  have scale : Real.log (2*(2*x))=(j+2:ℝ)*Real.log 2 := by
    rw [show 2*(2*x)=(2:ℝ)^(j+2) by dsimp [x]; rw [pow_add]; ring,Real.log_pow]
    push_cast
    ring
  have lc : 0<Real.log 2 := Real.log_pos (by norm_num)
  have inc : (∑a ∈ U,(a:ℝ)⁻¹)≤(2*C/Real.log 2)/(j+2:ℝ) := by
    calc
      _ ≤ (T.card:ℝ)/x := terms
      _ ≤ (C*(2*x)/Real.log (2*(2*x)))/x := div_le_div_of_nonneg_right (count (2*x) (by linarith)) px.le
      _ = _ := by rw [scale]; field_simp
  rw [show (2:ℝ)^(j+1)=2*x by dsimp [x]; ring]
  change (∑a ∈ T,(a:ℝ)⁻¹)≤(∑a ∈ S,(a:ℝ)⁻¹)+_
  have total := Finset.sum_sdiff sub (f:=fun a:ℕ=>(a:ℝ)⁻¹)
  change (∑a ∈ U,(a:ℝ)⁻¹)+(∑a ∈ S,(a:ℝ)⁻¹)=_ at total
  linarith

private theorem harmonic_step (j : ℕ) :
    1/(j+2:ℝ)≤Real.log (j+2:ℝ)-Real.log (j+1:ℝ) := by
  have pos : 0<(j:ℝ)+1 := by positivity
  have next : 0<(j:ℝ)+2 := by positivity
  have h := Real.log_le_sub_one_of_pos (div_pos pos next)
  rw [Real.log_div pos.ne' next.ne'] at h
  have eq : ((j:ℝ)+1)/((j:ℝ)+2)-1= -(1/((j:ℝ)+2)) := by field_simp; ring
  linarith

theorem sourceReciprocal_le (A : Set ℕ) (_positive : ∀a∈A,0<a) (thin : ThinSources A) :
    ∃ D:ℝ, 0<D ∧ ∀ x:ℝ,2≤x → sourceReciprocal A x ≤ D*(1+Real.log (1+Real.log x)) := by
  obtain ⟨C,c,count⟩ := thin
  let K := 2*C/Real.log 2
  let base := sourceReciprocal A 1
  have lp : 0<Real.log 2 := Real.log_pos (by norm_num)
  have kp : 0<K := by dsimp [K]; positivity
  have bp : 0≤base := Finset.sum_nonneg (by intros; positivity)
  have cut (j : ℕ) : sourceReciprocal A (2^j)≤base+K*Real.log (j+1:ℝ) := by
    induction j with
    | zero => simp [base]
    | succ j ih =>
      have inc := dyadic_increment A count j
      have step := mul_le_mul_of_nonneg_left (harmonic_step j) kp.le
      change sourceReciprocal A (2^(j+1)) ≤ sourceReciprocal A (2^j)+K/(j+2:ℝ) at inc
      rw [mul_one_div] at step
      push_cast
      rw [show (j:ℝ)+1+1=j+2 by ring]
      linarith
  refine ⟨base+K,by linarith,fun x hx=>?_⟩
  let z := Real.log x / Real.log 2
  let j := ⌈z⌉₊
  have ln : 0≤Real.log x := Real.log_nonneg (by linarith)
  have zp : 0≤z := div_nonneg ln lp.le
  have low : z≤(j:ℝ) := Nat.le_ceil _
  have up : (j:ℝ)<z+1 := Nat.ceil_lt_add_one zp
  have y : x≤(2:ℝ)^j := by
    apply (Real.log_le_log_iff (by linarith) (by positivity)).mp
    rw [Real.log_pow]
    exact (div_le_iff₀ lp).mp low
  have lb : (1/2:ℝ)≤Real.log 2 := by
    have h := Real.one_sub_inv_le_log_of_pos (by norm_num : 0<(2:ℝ))
    norm_num at h ⊢
    exact h
  have upper : z≤2*Real.log x := by
    apply (div_le_iff₀ lp).mpr
    nlinarith [mul_nonneg ln (sub_nonneg.mpr lb)]
  have bound : Real.log (j+1:ℝ) ≤ 1+Real.log (1+Real.log x) := by
    have mono := Real.log_le_log (by positivity : 0<(j:ℝ)+1)
      (show (j:ℝ)+1≤2*(1+Real.log x) by linarith)
    rw [Real.log_mul (by norm_num) (by positivity)] at mono
    have log2 := Real.log_le_sub_one_of_pos (by norm_num : 0<(2:ℝ))
    linarith
  have lift := mul_le_mul_of_nonneg_left bound kp.le
  have zlog : 0≤Real.log (1+Real.log x) := Real.log_nonneg (by linarith)
  calc
    _ ≤ sourceReciprocal A (2^j) := reciprocal_mono A (by linarith) y
    _ ≤ _ := cut j
    _ ≤ _ := by nlinarith [mul_nonneg bp zlog]

end
end ButsonTowers.MultiplicativeOrders
