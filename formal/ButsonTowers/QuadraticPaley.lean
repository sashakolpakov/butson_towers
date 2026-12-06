import ButsonTowers.Data.PaleyChecks
import Mathlib.NumberTheory.LegendreSymbol.QuadraticChar.Basic
import Mathlib.NumberTheory.JacobiSum.Basic

/-! The symmetric Paley core over an arbitrary finite field of size 1 modulo 4. -/

namespace ButsonTowers
open scoped BigOperators

variable (F : Type) [Field F] [Fintype F] [DecidableEq F]

/-- The quadratic character has correlation −1 at every nonzero translation. -/
theorem quadraticChar_off_correlation (hchar : ringChar F ≠ 2) (s : F) (hs : s ≠ 0) :
    ∑ x : F, quadraticChar F x * quadraticChar F (x + s) = -1 := by
  let χ := quadraticChar F
  have hsq : χ (-1) ^ 2 = 1 := quadraticChar_sq_one (neg_ne_zero.mpr (one_ne_zero' F))
  have hs₂ : χ s ^ 2 = 1 := quadraticChar_sq_one hs
  have hj := jacobiSum_nontrivial_inv (quadraticChar_ne_one hchar)
  rw [(quadraticChar_isQuadratic F).inv] at hj
  calc
    _ = ∑ y : F, χ (-s * y) * χ (-s * y + s) := by
      symm
      exact Fintype.sum_equiv (Equiv.mulLeft₀ (-s) (neg_ne_zero.mpr hs)) _ _ (fun _ => rfl)
    _ = χ (-1) * jacobiSum χ χ := by
      rw [jacobiSum, Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro y _
      rw [show -s * y + s = s * (1-y) by ring, show -s = (-1) * s by ring]
      simp only [map_mul]
      linear_combination (χ (-1) * χ y * χ (1-y)) * hs₂
    _ = -1 := by
      change χ (-1) * jacobiSum (quadraticChar F) (quadraticChar F) = -1
      rw [hj]
      change χ (-1) * -χ (-1) = -1
      linear_combination -hsq

/-- The field, its quadratic character, and its cardinality supply every Paley identity. -/
theorem quadraticChar_isPaley (hcard : Fintype.card F % 4 = 1) :
    SpenceMatrix.IsPaley (GroupAlgebra.regular (fun x : F => (quadraticChar F x : ℚ))) := by
  have hchar : ringChar F ≠ 2 := by
    intro h
    have he := FiniteField.even_card_of_char_two h
    omega
  have hneg : quadraticChar F (-1) = 1 :=
    (quadraticChar_one_iff_isSquare (neg_ne_zero.mpr (one_ne_zero' F))).2
      (FiniteField.isSquare_neg_one_iff.mpr (by omega))
  apply Data.paley_of_integer_rows (quadraticChar F) quadraticChar_zero
  · intro x
    rw [show -x = (-1) * x by ring, map_mul, hneg, one_mul]
  · exact fun _ hx => quadraticChar_dichotomy hx
  · exact quadraticChar_sum_zero hchar
  · intro s
    split_ifs with h
    · subst s
      simp only [add_zero]
      calc
        _ = ∑ x : F, (if x = 0 then (0 : ℤ) else 1) := by
          apply Finset.sum_congr rfl
          intro x _
          split_ifs with hx
          · simp [hx]
          · simpa [pow_two] using quadraticChar_sq_one hx
        _ = _ := by
          simp_rw [show ∀ x : F, (if x=0 then (0 : ℤ) else 1) =
            1 - (if x=0 then 1 else 0) by intro x; split_ifs <;> norm_num]
          simp [Finset.sum_sub_distrib]
    · exact quadraticChar_off_correlation F hchar s h

end ButsonTowers
