import Mathlib.Analysis.Normed.Group.Tannery
import Mathlib.Analysis.SpecificLimits.Normed
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Tactic

/-! A closed interval at each dyadic scale can be summed whenever the base
count has a prime-number-theorem limit and the elementary linear bound.
The majorant is uniform even when the scaled interval approaches zero. -/
namespace ButsonTowers.MultiplicativeOrders
open Filter Topology

private theorem global_bin_majorant (B : ℝ → ℝ) {a c : ℝ} (hc : 0<c)
    (positive : ∀ x, 0<x → 0≤B x) (trivial : ∀ x, 0<x → B x≤c*x)
    (asymptotic : Tendsto (fun x => B x/(x/Real.log x)) atTop (𝓝 a)) :
    ∃ C : ℝ, 0≤C ∧ ∀ y, 0<y → B y * max 1 (Real.log y) ≤ C*y := by
  obtain ⟨Y,hY⟩ := eventually_atTop.mp (asymptotic.eventually_le_const (lt_add_one a))
  let L := max Y (Real.exp 1)
  have hp : 0<L := (Real.exp_pos 1).trans_le (le_max_right _ _)
  have hl : 1≤Real.log L := by simpa using Real.log_le_log (Real.exp_pos _) (le_max_right Y (Real.exp 1))
  let C := max (a+1) (c*Real.log L)
  have hC : 0≤C := (mul_nonneg hc.le (by linarith : 0≤Real.log L)).trans (le_max_right _ _)
  refine ⟨C,hC,?_⟩
  intro y hy
  by_cases hly : L≤y
  · have logy := hl.trans (Real.log_le_log hp hly)
    rw [max_eq_right logy]
    have hi := hY y ((le_max_left _ _).trans hly)
    have poslog : 0<Real.log y := by linarith
    have h1 := (le_div_iff₀ poslog).mp (show B y ≤ (a+1)*y / Real.log y by
      rw [mul_div_assoc]; exact (div_le_iff₀ (div_pos hy poslog)).mp hi)
    exact h1.trans (mul_le_mul_of_nonneg_right (le_max_left _ _) hy.le)
  · have logy := Real.log_le_log hy (le_of_not_ge hly)
    have hmax : max 1 (Real.log y) ≤ Real.log L := max_le hl logy
    calc
      _ ≤ B y*Real.log L := mul_le_mul_of_nonneg_left hmax (positive y hy)
      _ ≤ (c*y)*Real.log L := mul_le_mul_of_nonneg_right (trivial y hy) (by linarith)
      _ = (c*Real.log L)*y := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_right (le_max_right _ _) hy.le

/-- A summable bound for the contribution of every dyadic layer. -/
theorem dyadic_bin_majorant (B : ℝ → ℝ) {a c : ℝ} (hc : 0<c)
    (positive : ∀ x, 0<x → 0≤B x) (trivial : ∀ x, 0<x → B x≤c*x)
    (asymptotic : Tendsto (fun x => B x/(x/Real.log x)) atTop (𝓝 a)) :
    ∃ C : ℝ, 0≤C ∧ ∀ x, 1<x → ∀ d : ℕ,
      ‖B (x/2^d)/(x/Real.log x)‖ ≤ C*((1+(d:ℝ))*(1/2:ℝ)^d) := by
  obtain ⟨C,hC,major⟩ := global_bin_majorant B hc positive trivial asymptotic
  refine ⟨C,hC,?_⟩
  intro x hx d
  let y := x/(2:ℝ)^d
  have hp : (0:ℝ)<2^d := by positivity
  have hxp : 0<x := by linarith
  have hy : 0<y := div_pos hxp hp
  have hxy : y*2^d=x := div_mul_cancel₀ _ hp.ne'
  let L := max 1 (Real.log y)
  have hl : 1≤L := le_max_left _ _
  have hd : 0≤(d:ℝ) := by positivity
  have hlogTwo : Real.log 2≤1 := by linarith [Real.log_le_sub_one_of_pos (by norm_num : (0:ℝ)<2)]
  have hlog : Real.log x ≤ L*(1+d) := by
    rw [←hxy, Real.log_mul hy.ne' hp.ne',Real.log_pow]
    have hdl := mul_le_mul_of_nonneg_left hlogTwo hd
    have hil := mul_le_mul_of_nonneg_right hl hd
    nlinarith [le_max_right (1:ℝ) (Real.log y)]
  have h1 := major y hy
  change B y * L ≤ C*y at h1
  have h2 : B y*Real.log x ≤ (C*y)*(1+d) := calc
    _ ≤ B y*(L*(1+d)) := mul_le_mul_of_nonneg_left hlog (positive y hy)
    _ ≤ _ := by rw [←mul_assoc]; exact mul_le_mul_of_nonneg_right h1 (by positivity)
  change ‖B y/(x/Real.log x)‖ ≤ _
  rw [Real.norm_eq_abs,abs_of_nonneg (div_nonneg (positive y hy)
    (div_nonneg hxp.le (Real.log_nonneg hx.le))),div_div_eq_mul_div]
  apply (div_le_iff₀ hxp).mpr
  calc
    _ ≤ C*y*(1+d) := h2
    _ = C*((1+d)*(1/2:ℝ)^d)*x := by
      dsimp [y]; rw [one_div_pow]; ring

/-- Interchange the large-width limit and the sum over all dyadic scales.
The per-layer limit can come directly from a construction with the scaled
integer parameter. -/
theorem sum_dyadic_bins (B : ℝ → ℝ) {a c : ℝ} (hc : 0<c)
    (positive : ∀ x, 0<x → 0≤B x) (trivial : ∀ x, 0<x → B x≤c*x)
    (asymptotic : Tendsto (fun x => B x/(x/Real.log x)) atTop (𝓝 a))
    (scaled : ∀ d : ℕ, Tendsto (fun x => B (x/2^d)/(x/Real.log x))
      atTop (𝓝 (a*(1/2:ℝ)^d))) :
    Tendsto (fun x => ∑' d : ℕ, B (x/2^d)/(x/Real.log x)) atTop (𝓝 (2*a)) := by
  obtain ⟨C,_,h⟩ := dyadic_bin_majorant B hc positive trivial asymptotic
  have sg : Summable (fun d : ℕ => (1/2:ℝ)^d) := summable_geometric_of_lt_one (by norm_num) (by norm_num)
  have sw : Summable (fun d : ℕ => (d:ℝ)*(1/2:ℝ)^d) := by
    simpa using summable_pow_mul_geometric_of_norm_lt_one (R:=ℝ) 1 (r:=1/2) (by norm_num)
  have sb : Summable (fun d : ℕ => C*((1+(d:ℝ))*(1/2:ℝ)^d)) := by
    simpa [add_mul] using (sg.add sw).mul_left C
  have lim := tendsto_tsum_of_dominated_convergence sb scaled
    ((eventually_gt_atTop (1:ℝ)).mono (fun x hx d => h x hx d))
  rw [tsum_mul_left,tsum_geometric_two] at lim
  simpa [mul_comm] using lim

end ButsonTowers.MultiplicativeOrders
