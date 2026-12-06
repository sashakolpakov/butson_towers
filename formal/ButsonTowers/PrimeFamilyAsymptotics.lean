import ButsonTowers.PrimeFamilyCounts
import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics
import Mathlib.Analysis.SpecialFunctions.Log.Base

namespace ButsonTowers.MultiplicativeOrders
open Filter Asymptotics Topology

private def primeUpTo (x : ℝ) : Set ℕ := {p | p ∈ primesOneModFour ∧ (p:ℝ)≤x}

noncomputable def primeCountOneFour (x : ℝ) : ℝ := (primeUpTo x).ncard

/-- The classical prime number theorem in the progression 1 modulo 4. -/
def PrimeNumberTheoremOneFour : Prop :=
  Tendsto (fun x : ℝ => primeCountOneFour x/(x/Real.log x)) atTop (𝓝 (1/2))

private theorem prime_bin_difference {x y : ℝ} (hxy : x≤y) :
    ((orderBin primesOneModFour x y).ncard : ℝ) = primeCountOneFour y-primeCountOneFour x := by
  have finiteY : (primeUpTo y).Finite := (Set.finite_le_nat ⌊y⌋₊).subset fun _ hp => Nat.le_floor hp.2
  have hset : orderBin primesOneModFour x y = primeUpTo y \ primeUpTo x := by
    ext p
    constructor
    · rintro ⟨hp, hx, hy⟩
      exact ⟨⟨hp,hy⟩, fun hc => hx.not_ge hc.2⟩
    · rintro ⟨⟨hp,hy⟩,hx⟩
      exact ⟨hp,lt_of_not_ge (fun h => hx ⟨hp,h⟩),hy⟩
  have incl : primeUpTo x ⊆ primeUpTo y := fun _ h => ⟨h.1,h.2.trans hxy⟩
  rw [hset,eq_sub_iff_add_eq]
  unfold primeCountOneFour
  exact_mod_cast Set.ncard_sdiff_add_ncard_of_subset incl finiteY

/-- Scale transfer for the PNT normalization, also valid for a rounded
argument. Only its limiting ratio to the original variable is required. -/
theorem pnt_scale {f : ℝ→ℝ} {a : ℝ} (ha : 0<a)
    (hr : Tendsto (fun x => f x/x) atTop (𝓝 a)) (hf : Tendsto f atTop atTop) :
    Tendsto (fun x => (f x/Real.log (f x))/(x/Real.log x)) atTop (𝓝 a) := by
  have hlogs := (Real.continuousAt_log ha.ne').tendsto.comp hr
  have hsmall : Tendsto (fun x => Real.log (f x/x)/Real.log x) atTop (𝓝 0) :=
    hlogs.div_atTop Real.tendsto_log_atTop
  have h1 : Tendsto (fun x => Real.log (f x)/Real.log x) atTop (𝓝 1) := by
    have he : (fun x => Real.log (f x)/Real.log x) =ᶠ[atTop]
        fun x => 1 + Real.log (f x/x)/Real.log x := by
      filter_upwards [eventually_gt_atTop (1:ℝ), hf.eventually (eventually_gt_atTop (1:ℝ))] with x hx ht
      rw [Real.log_div (by linarith) (by linarith)]
      field_simp [(Real.log_pos hx).ne']; ring
    exact (tendsto_congr' he).mpr (by simpa using (tendsto_const_nhds (x:=(1:ℝ))).add hsmall)
  have he : (fun x => (f x/Real.log (f x))/(x/Real.log x)) =ᶠ[atTop]
      fun x => (f x/x)/(Real.log (f x)/Real.log x) := by
    filter_upwards [eventually_gt_atTop (1:ℝ), hf.eventually (eventually_gt_atTop (1:ℝ))] with x hx ht
    field_simp
  apply (tendsto_congr' he).mpr
  have hlim := hr.div h1 one_ne_zero
  change Tendsto (fun x => (f x/x)/(Real.log (f x)/Real.log x)) atTop (𝓝 (a/1)) at hlim
  simpa only [div_one] using hlim

theorem affine_count_of_half_limit (π : ℝ → ℝ)
    (pnt : Tendsto (fun x : ℝ => π x/(x/Real.log x)) atTop (𝓝 (1/2))) {a : ℝ} (ha : 0<a) :
    Tendsto (fun x : ℝ => π (a*x-1)/(x/Real.log x)) atTop (𝓝 (a/2)) := by
  have ht : Tendsto (fun x : ℝ => a*x-1) atTop atTop := by
    apply tendsto_atTop.2
    intro b
    filter_upwards [eventually_ge_atTop ((b+1)/a)] with x hx
    nlinarith [(div_le_iff₀ ha).mp hx]
  have hrat : Tendsto (fun x : ℝ => (a*x-1)/x) atTop (𝓝 a) := by
    have he : (fun x : ℝ => (a*x-1)/x) =ᶠ[atTop] fun x => a-x⁻¹ := by
      filter_upwards [eventually_gt_atTop (0:ℝ)] with x hx
      field_simp
    exact (tendsto_congr' he).mpr (by simpa using (tendsto_const_nhds (x:=a)).sub tendsto_inv_atTop_zero)
  have hp := Filter.Tendsto.comp pnt ht
  have hs := pnt_scale ha hrat ht
  have he : (fun x : ℝ => π (a*x-1)/(x/Real.log x)) =ᶠ[atTop]
      fun x => (π (a*x-1)/((a*x-1)/Real.log (a*x-1))) *
        (((a*x-1)/Real.log (a*x-1))/(x/Real.log x)) := by
    filter_upwards [eventually_gt_atTop (1:ℝ), ht.eventually (eventually_gt_atTop (1:ℝ))] with x hx hf
    change 1<a*x-1 at hf
    have hpos : 0<(a*x-1)/Real.log (a*x-1) := div_pos (by linarith) (Real.log_pos hf)
    field_simp [hpos.ne',(Real.log_pos hf).ne',(Real.log_pos hx).ne',show a*x-1≠0 by linarith]
  exact (tendsto_congr' he).mpr (by convert hp.mul hs using 1 <;> first | rfl | ring)

private theorem affine_prime_count (pnt : PrimeNumberTheoremOneFour) {a : ℝ} (ha : 0<a) :
    Tendsto (fun x : ℝ => primeCountOneFour (a*x-1)/(x/Real.log x)) atTop (𝓝 (a/2)) :=
  affine_count_of_half_limit primeCountOneFour pnt ha

/-- The prime core has the exact leading coefficient from the manuscript,
under the usual one-variable PNT in the progression 1 modulo 4. -/
theorem firstPrimeCore_asymptotic (pnt : PrimeNumberTheoremOneFour) {t : ℕ} (ht : 0<t)
    {c : ℝ} (hc : 1<c) :
    Tendsto (fun x : ℝ => ((orderBin (firstPrimeCore t) x (c*x)).ncard:ℝ)/(x/Real.log x))
      atTop (𝓝 ((c-1)/(4*t))) := by
  have ht' : 0<(2:ℝ)*t := by positivity
  have hi := affine_prime_count pnt (div_pos (show 0<c by linarith) ht')
  have lo := affine_prime_count pnt (one_div_pos.mpr ht')
  have he : (fun x : ℝ => ((orderBin (firstPrimeCore t) x (c*x)).ncard:ℝ)/(x/Real.log x)) =ᶠ[atTop]
      fun x => primeCountOneFour (c/(2*t)*x-1)/(x/Real.log x) -
        primeCountOneFour (1/(2*t)*x-1)/(x/Real.log x) := by
    filter_upwards [eventually_gt_atTop (0:ℝ)] with x hx
    rw [firstPrimeCore_bin t ht, prime_bin_difference (by
      apply sub_le_sub_right; apply div_le_div_of_nonneg_right _ ht'.le; nlinarith), sub_div]
    ring_nf
  apply (tendsto_congr' he).mpr
  have hcst : c/(2*(t:ℝ))/2 - (1/(2*t))/2 = (c-1)/(4*t) := by field_simp; ring
  rw [← hcst]
  exact hi.sub lo

noncomputable def exceptionBound (X : ℕ) : ℝ :=
  1 + 2*((X.sqrt:ℝ)+1)*((Nat.log 2 X:ℝ)+1)

/-- The finite error estimate is negligible on the prime-counting scale. -/
theorem negligible_exceptions {c : ℝ} (hc : 1<c) :
    Tendsto (fun x : ℝ => exceptionBound ⌈c*x⌉₊ /(x/Real.log x)) atTop (𝓝 0) := by
  let M := c+1
  let B := Real.sqrt M+1
  let A := (Real.log M+1)/Real.log 2 + 1
  let K := 1+2*B*A
  have hM : 1<M := by dsimp [M]; linarith
  have hM0 : 0<M := by linarith
  have h2 : 0<Real.log 2 := Real.log_pos (by norm_num)
  have hlogM : 0≤Real.log M := Real.log_nonneg hM.le
  have hA : 0<A := by dsimp [A]; positivity
  have hB : 0<B := by dsimp [B]; positivity
  have hz : Tendsto (fun x : ℝ => (Real.log x)^2/Real.sqrt x) atTop (𝓝 0) := by
    simpa only [Real.rpow_two, ← Real.sqrt_eq_rpow] using
      (isLittleO_log_rpow_rpow_atTop 2 (by norm_num : 0<(1:ℝ)/2)).tendsto_div_nhds_zero
  have scaled : Tendsto (fun x : ℝ => K*((Real.log x)^2/Real.sqrt x)) atTop (𝓝 0) := by
    simpa using hz.const_mul K
  refine squeeze_zero' ?_ ?_ scaled
  · filter_upwards [eventually_gt_atTop (1:ℝ)] with x hx
    dsimp [exceptionBound]; have := Real.log_pos hx; positivity
  · filter_upwards [eventually_gt_atTop (1:ℝ),
      Real.tendsto_log_atTop.eventually (eventually_gt_atTop (1:ℝ))] with x hx hxlog
    let X := ⌈c*x⌉₊
    have hx0 : 0<x := by linarith
    have hcx : 0<c*x := mul_pos (by linarith) hx0
    have hX : (X:ℝ)≤M*x := by
      have hu := Nat.ceil_lt_add_one hcx.le
      change ((⌈c*x⌉₊:ℕ):ℝ)≤(c+1)*x
      linarith
    have hX0 : 0<(X:ℝ) := hcx.trans_le (Nat.le_ceil _)
    have hr : (X.sqrt:ℝ) ≤ Real.sqrt (X:ℝ) :=
      Real.le_sqrt_of_sq_le (by exact_mod_cast Nat.sqrt_le' X)
    have hs := Real.sqrt_le_sqrt hX
    rw [Real.sqrt_mul hM0.le] at hs
    have hxroot := Real.one_le_sqrt.mpr hx.le
    have roots : (X.sqrt:ℝ)+1 ≤ B*Real.sqrt x := by dsimp [B]; nlinarith
    have hl := Real.log_le_log hX0 hX
    rw [Real.log_mul hM0.ne' hx0.ne'] at hl
    have hN : (Nat.log 2 X:ℝ) ≤ Real.log (X:ℝ)/Real.log 2 := by
      simpa [Real.logb] using Real.natLog_le_logb X 2
    have logs : (Nat.log 2 X:ℝ)+1 ≤ A*Real.log x := by
      dsimp [A]
      have hlog := (le_div_iff₀ h2).mp hN
      field_simp
      nlinarith [mul_nonneg hlogM (sub_nonneg.mpr hxlog.le),mul_nonneg h2.le (sub_nonneg.mpr hxlog.le)]
    have mult := mul_le_mul roots logs (show 0≤(Nat.log 2 X:ℝ)+1 by positivity) (by positivity)
    have heg : 1≤Real.sqrt x*Real.log x := one_le_mul_of_one_le_of_one_le hxroot hxlog.le
    have bound : exceptionBound X ≤ K*Real.sqrt x*Real.log x := by
      dsimp [exceptionBound,K]
      nlinarith [mult]
    change exceptionBound X /(x/Real.log x) ≤ _
    calc
      _ ≤ (K*Real.sqrt x*Real.log x)/(x/Real.log x) :=
        div_le_div_of_nonneg_right bound (div_nonneg hx0.le (Real.log_nonneg hx.le))
      _ = _ := by
        have identity (k z L v : ℝ) (hv : v=z^2) (hz : z≠0) (hL : L≠0) :
            k*z*L/(v/L) = k*(L^2/z) := by
          subst v
          field_simp
        exact identity K (Real.sqrt x) (Real.log x) x (Real.sq_sqrt hx0.le).symm
          (Real.sqrt_pos.mpr hx0).ne' (Real.log_pos hx).ne'

/-- The first-family asymptotic, including both endpoints and every
prime-power parameter and recurrence stage, from the AP prime number theorem. -/
theorem firstFamily_asymptotic (pnt : PrimeNumberTheoremOneFour) {t : ℕ} (ht : 0<t)
    {c : ℝ} (hc : 1<c) :
    Tendsto (fun x : ℝ => ({n : ℕ | n ∈ firstFamily t ∧ x≤(n:ℝ) ∧ (n:ℝ)≤c*x}.ncard:ℝ)
      /(x/Real.log x)) atTop (𝓝 ((c-1)/(4*t))) := by
  have low := firstPrimeCore_asymptotic pnt ht hc
  have high := low.add (negligible_exceptions hc)
  rw [add_zero] at high
  apply tendsto_of_tendsto_of_tendsto_of_le_of_le' low high
  · filter_upwards [eventually_gt_atTop (1:ℝ)] with x hx
    apply div_le_div_of_nonneg_right _ (div_nonneg (by linarith) (Real.log_nonneg hx.le))
    have count := firstFamily_interval_estimate t ⌈c*x⌉₊ ht x (c*x) (Nat.le_ceil _)
    rw [firstPrimeCore_bin t ht]
    exact_mod_cast count.1
  · filter_upwards [eventually_gt_atTop (1:ℝ)] with x hx
    rw [← add_div]
    apply div_le_div_of_nonneg_right _ (div_nonneg (by linarith) (Real.log_nonneg hx.le))
    have count := firstFamily_interval_estimate t ⌈c*x⌉₊ ht x (c*x) (Nat.le_ceil _)
    rw [firstPrimeCore_bin t ht]
    dsimp only [exceptionBound]
    have normalize (z u v : ℕ) : z+1+2*(u*v)=z+(1+2*u*v) := by ring
    exact_mod_cast count.2.trans_eq (normalize _ _ _)

end ButsonTowers.MultiplicativeOrders
