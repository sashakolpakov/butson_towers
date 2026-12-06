import ButsonTowers.ScalarFrame
import Mathlib.GroupTheory.PGroup

namespace ButsonTowers.TensorCharacterSections

/-- A single multiplicative coordinate already forces every row label to
square to the identity. The other coordinate need not be a character. -/
theorem row_group_exponent_two {G : Type*} [Group G] [Fintype G] [DecidableEq G]
    (S : Matrix G G ℚ) (h : IsHadamard S)
    (hmul : ∀ x z y, S (x*z) y = S x y * S z y) (x : G) : x*x = 1 := by
  have rowSquare (z y : G) : S (z*z) y = 1 := by
    rw [hmul]
    rcases h.2.1 z y with e | e <;> rw [e] <;> norm_num
  have rowOne (y : G) : S 1 y = 1 := by simpa using rowSquare 1 y
  by_contra hx
  have entry := congrArg (fun M : Matrix G G ℚ => M (x*x) 1) h.2.2
  change (S * S.transpose) (x*x) 1 = _ at entry
  simp [Matrix.mul_apply, Matrix.transpose_apply, Matrix.smul_apply,
    rowSquare, rowOne, hx] at entry

/-- No choice of the remaining tensor coordinates can produce an exact sign
Hadamard section at an order with an odd prime divisor if the free row
coordinate is multiplicative. -/
theorem sign_character_order {G : Type*} [Group G] [Fintype G] [DecidableEq G]
    (S : Matrix G G ℚ) (h : IsHadamard S)
    (hmul : ∀ x z y, S (x*z) y = S x y * S z y) :
    ∃ r : ℕ, Fintype.card G = 2^r := by
  have hp : IsPGroup 2 G := fun x =>
    ⟨1, by simpa only [pow_one, pow_two] using row_group_exponent_two S h hmul x⟩
  simpa only [Nat.card_eq_fintype_card] using hp.exists_card_eq

end ButsonTowers.TensorCharacterSections
