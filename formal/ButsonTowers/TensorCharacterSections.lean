import ButsonTowers.ScalarFrame
import Mathlib.Algebra.CharP.Two
import Mathlib.NumberTheory.LegendreSymbol.AddCharacter
import Mathlib.Tactic.Ring

/-! Real coordinate sections of a finite-field product tensor. The parameter `a`
is the product of all fixed coordinates. -/

namespace ButsonTowers.TensorCharacterSections

variable {F : Type*} [Field F] [Fintype F] [DecidableEq F] [CharP F 2]

def characterSection (ψ : AddChar F ℚ) (a : F) : Matrix F F ℚ :=
  fun x y => ψ (y * (a * x))

omit [Fintype F] [DecidableEq F] in
theorem character_is_sign (ψ : AddChar F ℚ) (z : F) :
    ψ z = 1 ∨ ψ z = -1 := by
  apply mul_self_eq_one_iff.mp
  rw [← AddChar.map_add_eq_mul, CharTwo.add_self_eq_zero, AddChar.map_zero_eq_one]

omit [CharP F 2] in
theorem section_gram_entry (ψ : AddChar F ℚ) (hψ : ψ ≠ 1) (a x x' : F) :
    (characterSection ψ a * (characterSection ψ a).transpose) x x' =
      if a * (x + x') = 0 then (Fintype.card F : ℚ) else 0 := by
  simp only [Matrix.mul_apply, Matrix.transpose_apply, characterSection]
  calc
    ∑ y : F, ψ (y * (a * x)) * ψ (y * (a * x')) =
        ∑ y : F, ψ (y * (a * (x + x'))) := by
      apply Finset.sum_congr rfl
      intro y _
      rw [← AddChar.map_add_eq_mul]
      congr 1
      ring
    _ = _ := by
      rw [AddChar.sum_mulShift _ (AddChar.IsPrimitive.of_ne_one hψ)]
      split <;> simp_all

theorem section_isHadamard_iff (ψ : AddChar F ℚ) (hψ : ψ ≠ 1) (a : F) :
    IsHadamard (characterSection ψ a) ↔ a ≠ 0 := by
  constructor
  · intro h ha
    subst a
    have entry := congrArg (fun M : Matrix F F ℚ => M 0 1) h.2.2
    change (characterSection ψ 0 * (characterSection ψ 0).transpose) 0 1 = _ at entry
    rw [section_gram_entry ψ hψ] at entry
    simp [Matrix.smul_apply] at entry
  · intro ha
    refine ⟨Fintype.card_pos, fun x y => character_is_sign ψ _, ?_⟩
    ext x x'
    rw [section_gram_entry ψ hψ]
    by_cases h : x = x'
    · subst x'
      simp [CharTwo.add_self_eq_zero, Matrix.smul_apply]
    · have hsum : x + x' ≠ 0 := by
        intro hz
        apply h
        calc
          x = x + (x' + x') := by rw [CharTwo.add_self_eq_zero, add_zero]
          _ = (x + x') + x' := (add_assoc _ _ _).symm
          _ = x' := by rw [hz, zero_add]
      simp [ha, hsum, h, Matrix.smul_apply]

theorem fixed_coordinates_iff {k : Type*} [Fintype k]
    (ψ : AddChar F ℚ) (hψ : ψ ≠ 1) (z : k → F) :
    IsHadamard (characterSection ψ (∏ j, z j)) ↔ ∀ j, z j ≠ 0 := by
  rw [section_isHadamard_iff ψ hψ, Finset.prod_ne_zero_iff]
  simp

end ButsonTowers.TensorCharacterSections
