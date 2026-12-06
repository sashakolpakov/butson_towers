import ButsonTowers.FixedProductsDecay
import ButsonTowers.FixedProductsReciprocal

namespace ButsonTowers.MultiplicativeOrders
open Filter Topology

/-- Products of a fixed number of positive source parameters have zero
relative density on each fixed-ratio interval. -/
theorem fixedProducts_sparse (A : Set ℕ) (positive : ∀a∈A,0<a) (thin : ThinSources A)
    (k : ℕ) {c : ℝ} (hc : 1<c) :
    Tendsto (fun x : ℝ => ((closedOrders (fixedProducts A k) c x).ncard:ℝ)/x) atTop (𝓝 0) :=
  fixedProducts_sparse_of_reciprocal A positive thin (sourceReciprocal_le A positive thin) k hc

/-- The quantitative form for (k+1) factors, with the printed exponent k
of log log x. The constant may depend on the source set, k and c. -/
theorem fixedProducts_count (A : Set ℕ) (positive : ∀a∈A,0<a) (thin : ThinSources A)
    (k : ℕ) {c : ℝ} (hc : 1<c) :
    ∃ K : ℝ, 0<K ∧ ∀ᶠ x : ℝ in atTop,
      ((closedOrders (fixedProducts A (k+1)) c x).ncard:ℝ) ≤
        K*(x/Real.log x)*(Real.log (Real.log x))^k := by
  obtain ⟨D,hD,rec⟩ := sourceReciprocal_le A positive thin
  obtain ⟨C,hC,count⟩ := thin
  have cp : 0<c := by linarith
  refine ⟨C*c*(k+1)*(3*D)^k,by positivity,?_⟩
  have tt := Real.tendsto_log_atTop.comp Real.tendsto_log_atTop
  filter_upwards [eventually_gt_atTop (2:ℝ),Real.tendsto_log_atTop.eventually_ge_atTop (1:ℝ),
    Real.tendsto_log_atTop.eventually_ge_atTop (Real.log c),tt.eventually_ge_atTop (1:ℝ),
    tt.eventually_ge_atTop (Real.log 3)] with x hx lt1 lc llt1 llt3
  change 1≤Real.log (Real.log x) at llt1
  change Real.log 3≤Real.log (Real.log x) at llt3
  have xp : 0<x := by linarith
  have lp : 0<Real.log x := by linarith
  have tx : 2≤c*x := by nlinarith [mul_pos (sub_pos.mpr hc) xp]
  have cxlog := Real.log_nonneg (show 1≤c*x by linarith)
  have arg : 1+Real.log (c*x)≤3*Real.log x := by rw [Real.log_mul cp.ne' xp.ne']; linarith
  have tlog := Real.log_le_log (by linarith : 0<1+Real.log (c*x)) arg
  rw [Real.log_mul (by norm_num) lp.ne'] at tlog
  have factor : sourceReciprocal A (c*x)≤(3*D)*Real.log (Real.log x) := calc
    _ ≤ D*(1+Real.log (1+Real.log (c*x))) := rec _ tx
    _ ≤ D*(3*Real.log (Real.log x)) := by gcongr; linarith
    _ = _ := by ring
  have nonneg : 0≤sourceReciprocal A (c*x) :=
    Finset.sum_nonneg fun _ _ => inv_nonneg.mpr (Nat.cast_nonneg _)
  calc
    _ ≤ (C*(c*x)*(k+1)/Real.log x)*(sourceReciprocal A (c*x))^k :=
      fixedProducts_largest A positive hC count k (by linarith) hc
    _ ≤ (C*(c*x)*(k+1)/Real.log x)*((3*D)*Real.log (Real.log x))^k :=
      mul_le_mul_of_nonneg_left (pow_le_pow_left₀ nonneg factor k) (by positivity)
    _ = _ := by rw [mul_pow]; ring

end ButsonTowers.MultiplicativeOrders
