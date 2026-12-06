import ButsonTowers.MultiplicativeOrders
import Mathlib.Analysis.PSeries
import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics
import Mathlib.Data.Nat.Factorization.Basic
import Mathlib.Tactic

/-! Verification of Ford's hypotheses and transfer to scaled closed intervals
in *New Hadamard orders via multiplicative functions*. The external estimates
are Theorems 1, 4, and 14 of K. Ford, *The distribution of totients*,
https://www.ford126.web.illinois.edu/wwwpapers/totients.pdf. -/

namespace ButsonTowers.MultiplicativeOrders
open Filter Finset
open scoped Topology

/-- Positive square-full integers, including one. -/
def SquareFull (n : ℕ) : Prop :=
  0 < n ∧ ∀ p : ℕ, p.Prime → p ∣ n → p^2 ∣ n

/-- Take one factor of each prime of odd valuation for the cubic part. -/
def squareCubePair (n : ℕ) : ℕ × ℕ :=
  ((∏ p ∈ n.primeFactors, p ^ ((n.factorization p - 3*(n.factorization p%2))/2)),
   (∏ p ∈ n.primeFactors, p ^ (n.factorization p%2)))

theorem squareFull_square_cube {n : ℕ} (hn : SquareFull n) :
    n = (squareCubePair n).1^2 * (squareCubePair n).2^3 := by
  change n = (∏ p ∈ n.primeFactors, _ : ℕ)^2 * (∏ p ∈ n.primeFactors, _ : ℕ)^3
  rw [← Finset.prod_pow, ← Finset.prod_pow, ← Finset.prod_mul_distrib]
  calc
    n = _ := Nat.prod_primeFactors_pow_factorization hn.1.ne'
    _ = _ := by
      apply Finset.prod_congr rfl
      intro p hp
      obtain ⟨hpp, hpd, _⟩ := Nat.mem_primeFactors.mp hp
      have ht : 2 ≤ n.factorization p :=
        (hpp.pow_dvd_iff_le_factorization hn.1.ne').mp (hn.2 p hpp hpd)
      rw [← pow_mul, ← pow_mul, ← pow_add]
      congr 1
      omega

/-- The square-full series in Ford's hypothesis, for the whole
admissible interval of exponents. -/
theorem ford_squareFull_summable {δ : ℝ} (hd : δ < 1/2) :
    Summable (fun n : {n : ℕ // SquareFull n} => ((n : ℕ) : ℝ)^δ / fordValue n) := by
  let q := δ-1
  have hs2 : Summable (fun a : ℕ => (a : ℝ)^(2*q)) :=
    Real.summable_nat_rpow.mpr (by dsimp [q]; linarith)
  have hs3 : Summable (fun b : ℕ => (b : ℝ)^(3*q)) :=
    Real.summable_nat_rpow.mpr (by dsimp [q]; linarith)
  have hprod := hs2.mul_of_nonneg hs3 (fun a => Real.rpow_nonneg (Nat.cast_nonneg a) _)
                                        (fun b => Real.rpow_nonneg (Nat.cast_nonneg b) _)
  let embed (n : {n : ℕ // SquareFull n}) := squareCubePair n
  have hinj : Function.Injective embed := by
    intro n m he
    apply Subtype.ext
    calc
      (n : ℕ) = (embed n).1^2*(embed n).2^3 := squareFull_square_cube n.2
      _ = (embed m).1^2*(embed m).2^3 := by rw [he]
      _ = m := (squareFull_square_cube m.2).symm
  apply Summable.of_nonneg_of_le (fun n => by positivity) _ (hprod.comp_injective hinj)
  intro n
  have hn : (0 : ℝ) < (n.1 : ℝ) := by exact_mod_cast n.2.1
  have hle : (n.1 : ℝ) ≤ fordValue n.1 := by exact_mod_cast fordValue_ge n.2.1.ne'
  calc
    (n.1 : ℝ)^δ / fordValue n.1 ≤ (n.1 : ℝ)^δ / n.1 :=
      div_le_div_of_nonneg_left (Real.rpow_nonneg hn.le _) hn hle
    _ = (n.1 : ℝ)^q := by simp [q, Real.rpow_sub hn]
    _ = ((embed n).1 : ℝ)^(2*q) * ((embed n).2 : ℝ)^(3*q) := by
      have he : (n.1 : ℝ) = ((embed n).1 : ℝ)^2*((embed n).2 : ℝ)^3 := by
        exact_mod_cast squareFull_square_cube n.2
      rw [he, Real.mul_rpow (by positivity) (by positivity)]
      simp [Real.rpow_mul (Nat.cast_nonneg _)]

def fordRange : Set ℕ := {n | ∃ j : ℕ, 0 < j ∧ fordValue j=n}

private def upTo (x : ℝ) : Set ℕ := {n | n ∈ fordRange ∧ (n : ℝ) ≤ x}

private theorem finite_upTo (x : ℝ) : (upTo x).Finite :=
  (Set.finite_le_nat ⌊x⌋₊).subset (fun _ hn => Nat.le_floor hn.2)

/-- Number of distinct positive values up to a real endpoint. -/
noncomputable def valueCount (x : ℝ) : ℝ := (upTo x).ncard

private theorem count_nonneg (x : ℝ) : 0 ≤ valueCount x := Nat.cast_nonneg _

private theorem count_mono : Monotone valueCount := by
  intro x y hxy
  apply Nat.cast_le.mpr
  exact Set.ncard_le_ncard (fun _ hn => ⟨hn.1, hn.2.trans hxy⟩) (finite_upTo y)

private theorem bin_count (x y : ℝ) (hxy : x ≤ y) :
    ((orderBin fordRange x y).ncard : ℝ) = valueCount y - valueCount x := by
  have hset : orderBin fordRange x y = upTo y \ upTo x := by
    ext n
    constructor
    · rintro ⟨hn, hx, hy⟩
      exact ⟨⟨hn, hy⟩, fun h => hx.not_ge h.2⟩
    · rintro ⟨⟨hn, hy⟩, h⟩
      exact ⟨hn, lt_of_not_ge (fun hx => h ⟨hn, hx⟩), hy⟩
  have hsub : upTo x ⊆ upTo y := fun _ h => ⟨h.1, h.2.trans hxy⟩
  rw [hset, eq_sub_iff_add_eq]
  unfold valueCount
  exact_mod_cast Set.ncard_sdiff_add_ncard_of_subset hsub (finite_upTo y)

/-- Local comparison supplied by Ford's Theorems 4 and 14. One threshold
for x works for every admissible y and both implied constants are fixed. -/
def LocalValueEstimate (V : ℝ → ℝ) (θ lower upper : ℝ) : Prop :=
  ∀ᶠ x : ℝ in atTop, ∀ y : ℝ, x^θ ≤ y →
    lower*(y/(x+y))*V (x+y) ≤ V (x+y)-V x ∧
    V (x+y)-V x ≤ upper*(y/(x+y))*V (x+y)

abbrev FordLocalEstimate := LocalValueEstimate valueCount

private theorem power_fits {θ r : ℝ} (ht : θ < 1) (hr : 0 < r) :
    ∀ᶠ x : ℝ in atTop, x^θ ≤ r*x := by
  have lim := tendsto_rpow_neg_atTop (sub_pos.mpr ht)
  filter_upwards [lim.eventually (gt_mem_nhds hr), eventually_gt_atTop (0 : ℝ)] with x h hx
  have hpow : x^(-(1-θ)) = x^θ/x := by
    rw [show -(1-θ)=θ-1 by ring, Real.rpow_sub hx, Real.rpow_one]
  exact ((div_lt_iff₀ hx).mp (hpow ▸ h)).le

private theorem local_at_ratio {θ l u ε : ℝ} (ht : θ < 1) (he : 0 < ε)
    (hloc : FordLocalEstimate θ l u) :
    ∀ᶠ x : ℝ in atTop,
      l*(ε/(1+ε))*valueCount ((1+ε)*x) ≤ valueCount ((1+ε)*x)-valueCount x ∧
      valueCount ((1+ε)*x)-valueCount x ≤ u*(ε/(1+ε))*valueCount ((1+ε)*x) := by
  filter_upwards [hloc, power_fits ht he, eventually_gt_atTop (0:ℝ)] with x h hpow hx
  have hs : x + ε*x = (1+ε)*x := by ring
  have hfrac : ε*x/((1+ε)*x)=ε/(1+ε) := by
    exact mul_div_mul_right ε (1+ε) hx.ne'
  simpa [hs, hfrac] using h (ε*x) hpow

/-- A small fixed multiplicative step controls every fixed dilation by
iteration. The proof uses Ford's local upper bound and monotonicity. -/
private theorem dilation_bound {θ l u : ℝ} (ht : θ < 1) (hu : 0 < u)
    (hloc : FordLocalEstimate θ l u) (c : ℝ) :
    ∃ A : ℝ, 0 < A ∧ ∀ᶠ x : ℝ in atTop, valueCount (c*x) ≤ A*valueCount x := by
  let ε : ℝ := 1/(2*u)
  have he : 0 < ε := by positivity
  have hfrac : u*(ε/(1+ε)) ≤ 1/2 := by
    rw [← mul_div_assoc, div_le_iff₀ (by linarith : 0 < 1+ε)]
    have hue : u*ε=1/2 := by dsimp [ε]; field_simp
    linarith
  have step : ∀ᶠ x : ℝ in atTop, valueCount ((1+ε)*x) ≤ 2*valueCount x := by
    filter_upwards [local_at_ratio ht he hloc] with x hx
    have h := mul_le_mul_of_nonneg_right hfrac (count_nonneg ((1+ε)*x))
    linarith [hx.2]
  have repeatStep (k : ℕ) : ∀ᶠ x : ℝ in atTop,
      valueCount ((1+ε)^k*x) ≤ 2^k*valueCount x := by
    induction k with
    | zero => simp
    | succ k ih =>
      have htend : Tendsto (fun x : ℝ => (1+ε)^k*x) atTop atTop :=
        tendsto_id.const_mul_atTop (by positivity)
      filter_upwards [ih, htend.eventually step] with x h₁ h₂
      change valueCount ((1+ε)*((1+ε)^k*x)) ≤ _ at h₂
      calc
        valueCount ((1+ε)^(k+1)*x) = valueCount ((1+ε)*((1+ε)^k*x)) := by
          rw [pow_succ']; ring_nf
        _ ≤ 2*valueCount ((1+ε)^k*x) := h₂
        _ ≤ _ := by rw [pow_succ']; linarith
  obtain ⟨k, hk⟩ := pow_unbounded_of_one_lt c (by linarith : 1 < 1+ε)
  refine ⟨2^k, by positivity, ?_⟩
  filter_upwards [repeatStep k, eventually_gt_atTop (0:ℝ)] with x h hx
  exact (count_mono (mul_le_mul_of_nonneg_right hk.le hx.le)).trans h

def closedBin (h : ℕ) (x y : ℝ) : Set ℕ :=
  {n | n ∈ ScaledOrders h ∧ x ≤ (n : ℝ) ∧ (n : ℝ) ≤ y}

noncomputable def closedCount (h : ℕ) (x y : ℝ) : ℝ := (closedBin h x y).ncard

private theorem closedCount_bounds {h : ℕ} (hh : 0 < h) (x y : ℝ) (hxy : x ≤ y) :
    valueCount (y/h)-valueCount (x/h) ≤ closedCount h x y ∧
    closedCount h x y ≤ valueCount (y/h) := by
  have hr : (0 : ℝ) < h := by exact_mod_cast hh
  have hf : (closedBin h x y).Finite :=
    (Set.finite_le_nat ⌊y⌋₊).subset (fun _ hn => Nat.le_floor hn.2.2)
  constructor
  · rw [← bin_count _ _ (div_le_div_of_nonneg_right hxy hr.le)]
    change ((orderBin {n | ∃ j : ℕ, 0 < j ∧ fordValue j=n} _ _).ncard : ℝ) ≤ _
    rw [← scaledOrders_bin _ hh]
    apply Nat.cast_le.mpr
    exact Set.ncard_le_ncard (fun _ hn => ⟨hn.1, hn.2.1.le, hn.2.2⟩) hf
  · let f (m : ℕ) := h*m
    have hs : closedBin h x y ⊆ f '' upTo (y/h) := by
      rintro n ⟨⟨m, hm, rfl⟩, _, hhi⟩
      refine ⟨m, ⟨(shiftedProduct_iff_fordValue m).mp hm, (le_div_iff₀ hr).mpr ?_⟩, rfl⟩
      simpa [mul_comm] using hhi
    have hcard := Set.ncard_le_ncard hs ((finite_upTo _).image f)
    have hinj : Function.Injective f := fun _ _ eq => Nat.eq_of_mul_eq_mul_left hh eq
    rwa [hinj.injOn.ncard_image, ← @Nat.cast_le ℝ] at hcard

open Asymptotics

/-- The paper's explicit counting benchmark with Ford's two constants. -/
noncomputable def fordBenchmark (C D x : ℝ) : ℝ :=
  let log₃ := Real.log (Real.log (Real.log x))
  let log₄ := Real.log log₃
  x/Real.log x * Real.exp (C*(log₃-log₄)^2 + D*log₃ - (D+1/2-2*C)*log₄)

/-- The precise fixed-ratio conclusion, including both endpoints. The global
and local analytic estimates from Ford are the two explicit inputs. No
regular-variation assumption on the benchmark is needed. -/
theorem ford_scaled_interval {h : ℕ} (hh : 0 < h) {ratio θ l u C D : ℝ}
    (hratio : 1 < ratio) (ht : θ < 1) (hl : 0 < l) (hu : 0 < u)
    (hglobal : valueCount =Θ[atTop] fordBenchmark C D)
    (hlocal : FordLocalEstimate θ l u) :
    (fun x : ℝ => closedCount h x (ratio*x)) =Θ[atTop] fordBenchmark C D := by
  apply IsTheta.trans _ hglobal
  have hr : (0:ℝ) < h := by exact_mod_cast hh
  have he : 0 < ratio-1 := by linarith
  let b := l*((ratio-1)/ratio)
  have hb : 0 < b := by dsimp [b]; positivity
  have htend : Tendsto (fun x : ℝ => x/h) atTop atTop := by
    simpa [div_eq_mul_inv] using tendsto_id.atTop_mul_const (inv_pos.mpr hr)
  obtain ⟨A, hA, ha⟩ := dilation_bound ht hu hlocal (ratio/h)
  obtain ⟨K, hK, hk⟩ := dilation_bound ht hu hlocal (h : ℝ)
  constructor
  · apply isBigO_iff.mpr
    refine ⟨A, ?_⟩
    filter_upwards [ha, eventually_gt_atTop (0:ℝ)] with x hx hxpos
    have hxy : x ≤ ratio*x := by nlinarith
    have hC : 0 ≤ closedCount h x (ratio*x) := Nat.cast_nonneg _
    simp only [Real.norm_eq_abs, abs_of_nonneg hC, abs_of_nonneg (count_nonneg x)]
    have scale : ratio*x/h=(ratio/h)*x := by ring
    exact (closedCount_bounds hh x (ratio*x) hxy).2.trans (by rw [scale]; exact hx)
  · apply isBigO_iff.mpr
    refine ⟨K/b, ?_⟩
    filter_upwards [htend.eventually hk, htend.eventually (local_at_ratio ht he hlocal),
      eventually_gt_atTop (0:ℝ)] with x hx hxlocal hxpos
    have hxy : x ≤ ratio*x := by nlinarith
    have hC : 0 ≤ closedCount h x (ratio*x) := Nat.cast_nonneg _
    simp only [Real.norm_eq_abs, abs_of_nonneg hC, abs_of_nonneg (count_nonneg x)]
    have htop : valueCount x ≤ K*valueCount (x/h) := by
      have heq : (h:ℝ)*(x/h) = x := by field_simp
      change valueCount ((h:ℝ)*(x/h)) ≤ _ at hx
      rwa [heq] at hx
    have hlo : b*valueCount (ratio*x/h) ≤ valueCount (ratio*x/h)-valueCount (x/h) := by
      simpa only [show 1+(ratio-1)=ratio by ring, ← mul_div_assoc, b] using hxlocal.1
    have hm := count_mono (div_le_div_of_nonneg_right hxy hr.le)
    have hc := (mul_le_mul_of_nonneg_left hm hb.le).trans
      (hlo.trans (closedCount_bounds hh x (ratio*x) hxy).1)
    calc
      valueCount x ≤ K*valueCount (x/h) := htop
      _ ≤ K*(closedCount h x (ratio*x)/b) :=
        mul_le_mul_of_nonneg_left ((le_div_iff₀ hb).mpr (by linarith)) hK.le
      _ = _ := by ring

/-- These are the arithmetic hypotheses of Ford's Theorem 14, stated
on the positive integers. Prime differences here are signed. -/
structure FordInputs (f : ℕ → ℕ) : Prop where
  positive : ∀ n, 0 < n → 0 < f n
  atOne : f 1 = 1
  multiplicative : ∀ a b, 0 < a → 0 < b → a.Coprime b → f (a*b) = f a*f b
  finiteDifferences : {z : ℤ | ∃ p : ℕ, p.Prime ∧ (f p : ℤ)-p=z}.Finite
  nonzeroDifferences : ∀ p : ℕ, p.Prime → (f p : ℤ)-p ≠ 0
  squareFullSeries : ∃ δ : ℝ, 0 < δ ∧
    Summable (fun n : {n : ℕ // SquareFull n} => ((n : ℕ) : ℝ)^δ / f n)

theorem fordValue_satisfies_inputs : FordInputs fordValue := by
  have hdiff (p : ℕ) (hp : p.Prime) : (fordValue p : ℤ)-p=1 ∨ (fordValue p : ℤ)-p=2 := by
    rw [fordValue_prime hp]
    by_cases h : p=2 <;> simp [primeValue, h]
  refine ⟨fun n hn => lt_of_lt_of_le hn (fordValue_ge hn.ne'), fordValue_one,
    fun a b ha hb _ => fordValue_mul ha.ne' hb.ne', ?_, ?_,
    ⟨1/4, by norm_num, ford_squareFull_summable (by norm_num)⟩⟩
  · apply (Set.toFinite ({1,2} : Set ℤ)).subset
    rintro z ⟨p, hp, rfl⟩
    simpa using hdiff p hp
  · intro p hp
    rcases hdiff p hp with h | h <;> omega

/-- The published analytic estimates, quantified over the functions
covered by Ford's hypotheses. The prime-interval exponent is fixed. -/
def FordEstimates (θ C D : ℝ) : Prop :=
  ∀ f : ℕ → ℕ, FordInputs f →
    let V := fun x : ℝ => ({n : ℕ | (∃ j : ℕ, 0 < j ∧ f j=n) ∧ (n : ℝ) ≤ x}.ncard : ℝ)
    V =Θ[atTop] fordBenchmark C D ∧
    ∃ l u : ℝ, 0 < l ∧ 0 < u ∧ LocalValueEstimate V θ l u

/-- The fixed-ratio counting conclusion with only the classical *general*
Ford estimates as input. In particular it does not assume an interval
bound about shifted-prime products or Hadamard orders. -/
theorem ford_interval_from_general_estimates {θ C D : ℝ} (ht : θ < 1)
    (ford : FordEstimates θ C D) {h : ℕ} (hh : 0 < h) {ratio : ℝ} (hratio : 1 < ratio) :
    (fun x : ℝ => closedCount h x (ratio*x)) =Θ[atTop] fordBenchmark C D := by
  obtain ⟨hglobal, l, u, hl, hu, hlocal⟩ := ford fordValue fordValue_satisfies_inputs
  exact ford_scaled_interval hh hratio ht hl hu hglobal hlocal

/-- The existence and counting statements concern the same set of distinct
integers. The construction starts from a supplied genuine Hadamard matrix. -/
theorem shifted_prime_hadamard_orders {θ C D : ℝ} (ht : θ < 1)
    (ford : FordEstimates θ C D)
    (paley : ∀ p : ℕ, p.Prime → p ≠ 2 → HadamardExists (2*(p+1)))
    (binary : ∀ a b : ℕ, 0 < a → 0 < b → HadamardExists (4*a) →
      HadamardExists (4*b) → HadamardExists (8*a*b))
    {h : ℕ} (hh : 0 < h) (h4 : 4 ∣ h) (base : HadamardExists h) :
    (∀ n ∈ ScaledOrders h, HadamardExists n) ∧
    ∀ ratio : ℝ, 1 < ratio →
      (fun x : ℝ => closedCount h x (ratio*x)) =Θ[atTop] fordBenchmark C D := by
  exact ⟨fun _ hn => hadamard_of_mem_scaledOrders paley binary hh h4 base hn,
         fun _ hr => ford_interval_from_general_estimates ht ford hh hr⟩

end ButsonTowers.MultiplicativeOrders
