import ButsonTowers.FixedProductsLargest

namespace ButsonTowers.MultiplicativeOrders
open Filter Topology

/-- The harmless shifts in the reciprocal estimate do not affect decay. -/
theorem iterated_log_power_div_log (k : ℕ) {c : ℝ} (hc : 1<c) :
    Tendsto (fun x : ℝ => (1+Real.log (1+Real.log (c*x)))^k/Real.log x) atTop (𝓝 0) := by
  let e := Real.exp 1
  have he : 0<e := Real.exp_pos _
  let u (x : ℝ) := e*((1+Real.log c)+Real.log x)
  have hu : Tendsto u atTop atTop :=
    (tendsto_atTop_add_const_left atTop (1+Real.log c) Real.tendsto_log_atTop).const_mul_atTop he
  have lim := (Real.tendsto_pow_log_div_mul_add_atTop e⁻¹ (-(1+Real.log c)) k (inv_ne_zero he.ne')).comp hu
  apply lim.congr'
  filter_upwards [eventually_gt_atTop (1:ℝ)] with x hx
  have product : 1<c*x := one_lt_mul_of_lt_of_le hc hx.le
  have hcx : 0<1+Real.log (c*x) := by linarith [Real.log_pos product]
  have lg : Real.log (c*x) = Real.log c+Real.log x :=
    Real.log_mul (by linarith) (by linarith)
  have lu : Real.log (u x) = 1+Real.log (1+Real.log (c*x)) := by
    rw [show u x=e*(1+Real.log (c*x)) by dsimp [u]; rw [lg]; ring,
      Real.log_mul he.ne' hcx.ne',show Real.log e=1 from Real.log_exp _]
  have du : e⁻¹*u x + -(1+Real.log c)=Real.log x := by
    dsimp only [u]; rw [←mul_assoc,inv_mul_cancel₀ he.ne',one_mul]; ring
  simp only [Function.comp_apply,lu,du]

/-- Separate the finite counting step from the estimate for reciprocal sums. -/
theorem fixedProducts_sparse_of_reciprocal (A : Set ℕ) (positive : ∀a∈A,0<a)
    (thin : ThinSources A) (recip : ∃ D : ℝ, 0<D ∧ ∀x : ℝ, 2≤x →
        sourceReciprocal A x ≤ D*(1+Real.log (1+Real.log x)))
    (k : ℕ) {c : ℝ} (hc : 1<c) :
    Tendsto (fun x : ℝ => ((closedOrders (fixedProducts A k) c x).ncard:ℝ)/x) atTop (𝓝 0) := by
  classical
  cases k with
  | zero =>
    apply tendsto_const_nhds.congr'
    filter_upwards [eventually_gt_atTop (1:ℝ)] with x hx
    have empty : closedOrders (fixedProducts A 0) c x=∅ := by
      apply Set.eq_empty_iff_forall_notMem.mpr
      rintro n ⟨⟨l,hl,_,rfl⟩,low,_⟩
      have e : l=[] := List.length_eq_zero_iff.mp hl
      simp [e] at low; linarith
    simp [empty]
  | succ k =>
    obtain ⟨C,hC,thin'⟩ := thin
    obtain ⟨D,hD,rec⟩ := recip
    let K := C*c*(k+1)*D^k
    have lim : Tendsto (fun x : ℝ => K*((1+Real.log (1+Real.log (c*x)))^k/Real.log x)) atTop (𝓝 0) := by
      simpa using (iterated_log_power_div_log k hc).const_mul K
    apply squeeze_zero' _ _ lim
    · filter_upwards [eventually_gt_atTop (0:ℝ)] with x hx
      exact div_nonneg (Nat.cast_nonneg _) hx.le
    · filter_upwards [eventually_gt_atTop (2:ℝ)] with x hx
      have hcx : 2≤c*x := by nlinarith [mul_pos (sub_pos.mpr hc) (show 0<x by linarith)]
      have hr : 0≤sourceReciprocal A (c*x) := Finset.sum_nonneg fun _ _ => inv_nonneg.mpr (Nat.cast_nonneg _)
      have up := fixedProducts_largest A positive hC thin' k (show 1<x by linarith) hc
      have cp : 0<c := by linarith
      have xp : 0<x := by linarith
      have lp : 0<Real.log x := Real.log_pos (by linarith)
      have wf : 0≤C*(c*x)*(k+1)/Real.log x := by positivity
      have step := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hr (rec _ hcx) k) wf
      calc
        _ ≤ (C*(c*x)*(k+1)/Real.log x)*(D*(1+Real.log (1+Real.log (c*x))))^k/x :=
          div_le_div_of_nonneg_right (up.trans step) (by linarith)
        _ = _ := by dsimp [K]; rw [mul_pow]; field_simp

end ButsonTowers.MultiplicativeOrders
