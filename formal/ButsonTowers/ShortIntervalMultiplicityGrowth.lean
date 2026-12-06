import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Analysis.Complex.Exponential
import Mathlib.Tactic

namespace ButsonTowers.ShortIntervalMultiplicity

private theorem log_factorial_lower (m : ℕ) (hm : 0<m) :
    (m:ℝ)*Real.log m - m ≤ Real.log (m.factorial:ℝ) := by
  have hp : (0:ℝ)<m := by exact_mod_cast hm
  have hf : (0:ℝ)<m.factorial := by exact_mod_cast Nat.factorial_pos m
  have h := Real.log_le_log (div_pos (pow_pos hp m) hf) (Real.pow_div_factorial_le_exp (m:ℝ) hp.le m)
  rw [Real.log_div (pow_ne_zero _ hp.ne') hf.ne', Real.log_pow, Real.log_exp] at h
  linarith

/-- The factorial estimate supplied by the design count gives the full
coefficient one half in the logarithmic matrix-class bound. -/
theorem log_count_of_factorial {u K : ℕ} (hu : 2<u)
    (h : (16*u-2).factorial ≤ 2^11*u^3*(32*u)^2*K) :
    (1/2:ℝ)*(32*(u:ℝ))*Real.log (32*(u:ℝ)) - 8*(32*(u:ℝ)) ≤ Real.log (K:ℝ) := by
  let t := 16*u-2
  have ht : 16*u=t+2 := by dsimp [t]; omega
  have h₁ : t+2≤32*u := by omega
  have h₂ : t+1≤32*u := by omega
  have h₃ : u≤32*u := by omega
  have fac : (16*u).factorial ≤ 2^11*(32*u)^7*K := by
    calc
      (16*u).factorial = (t+2)*((t+1)*t.factorial) := by
        rw [ht, Nat.factorial_succ, Nat.factorial_succ]
      _ ≤ (32*u)*((32*u)*(2^11*(32*u)^3*(32*u)^2*K)) := by
        apply Nat.mul_le_mul h₁
        apply Nat.mul_le_mul h₂
        exact le_trans h (by gcongr)
      _ = _ := by ring
  have hK : 0<K := by
    by_contra! hz
    have eq : K=0 := by omega
    simp [eq] at fac
    exact (Nat.factorial_ne_zero _) fac
  have uPos : (0:ℝ) < u := by exact_mod_cast (by omega : 0<u)
  have kPos : (0:ℝ) < K := by exact_mod_cast hK
  have fPos : (0:ℝ) < (16*u).factorial := by exact_mod_cast Nat.factorial_pos _
  have facReal : ((16*u).factorial:ℝ) ≤ (2:ℝ)^11*(32*(u:ℝ))^7*K := by exact_mod_cast fac
  have upper := Real.log_le_log fPos facReal
  have nPos : (0:ℝ)<32*(u:ℝ) := by positivity
  rw [Real.log_mul (by positivity) kPos.ne', Real.log_mul (by norm_num) (pow_ne_zero _ nPos.ne'),
    Real.log_pow, Real.log_pow] at upper
  have lower := log_factorial_lower (16*u) (by omega)
  push_cast at lower
  have split : Real.log (32*(u:ℝ)) = Real.log (16*(u:ℝ)) + Real.log 2 := by
    rw [← Real.log_mul (by positivity) (by norm_num)]; congr 1; ring
  have log2 : Real.log 2 ≤ 1 := by linarith [Real.log_le_sub_one_of_pos (by norm_num : (0:ℝ)<2)]
  have logN : Real.log (32*(u:ℝ)) ≤ 16*(u:ℝ) := by
    linarith [Real.log_le_sub_one_of_pos (show (0:ℝ)<16*(u:ℝ) by positivity)]
  have hup : (3:ℝ)≤u := by exact_mod_cast hu
  have scaled := mul_le_mul_of_nonneg_left log2 (show 0 ≤ 16*(u:ℝ) by positivity)
  norm_num at upper
  have logLoss : 11 * Real.log 2 + 7 * Real.log (32*(u:ℝ)) ≤ 11+112*(u:ℝ) := by linarith
  have hs : 16*(u:ℝ)*Real.log (32*(u:ℝ)) =
      16*(u:ℝ)*Real.log (16*(u:ℝ))+16*(u:ℝ)*Real.log 2 := by
    conv_lhs => rw [split]
    ring
  linarith only [upper, lower, logLoss, scaled, hup, hs]

end ButsonTowers.ShortIntervalMultiplicity
