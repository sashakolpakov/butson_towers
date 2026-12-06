import ButsonTowers.ScalarFrame
import Mathlib.GroupTheory.PGroup
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic

namespace ButsonTowers.TensorCharacterSections

private theorem square_entry {G : Type*} [Group G] (S : Matrix G G ℚ)
    (hs : IsSignMatrix S) (hmul : ∀ x z y, S (x*z) y = S x y * S z y) (x y : G) :
    S (x*x) y = 1 := by
  rw [hmul]
  rcases hs x y with e | e <;> simp [e]

/-- A single multiplicative coordinate already forces every row label to
square to the identity. The other coordinate need not be a character. -/
theorem row_group_exponent_two {G : Type*} [Group G] [Fintype G] [DecidableEq G]
    (S : Matrix G G ℚ) (h : IsHadamard S)
    (hmul : ∀ x z y, S (x*z) y = S x y * S z y) (x : G) : x*x = 1 := by
  have rowSquare := square_entry S h.2.1 hmul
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

/-- In every other order these sections are singular. This obstruction applies
even if the proposed signal transform needs only a finite condition number. -/
theorem singular_of_non_binary_order {G : Type*} [Group G] [Fintype G] [DecidableEq G]
    (S : Matrix G G ℚ) (hs : IsSignMatrix S)
    (hmul : ∀ x z y, S (x*z) y = S x y * S z y)
    (hn : ¬ ∃ r : ℕ, Fintype.card G = 2^r) : S.det = 0 := by
  by_contra hdet
  apply hn
  have rowSquare := square_entry S hs hmul
  have hp : IsPGroup 2 G := by
    intro x
    refine ⟨1, ?_⟩
    rw [pow_one, pow_two]
    by_contra hne
    apply hdet
    apply Matrix.det_zero_of_row_eq hne
    funext y
    rw [rowSquare]
    simpa using (rowSquare (1:G) y).symm
  simpa only [Nat.card_eq_fintype_card] using hp.exists_card_eq

end ButsonTowers.TensorCharacterSections
