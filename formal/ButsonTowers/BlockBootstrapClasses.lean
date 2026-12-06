import ButsonTowers.ShortIntervalMatrixClasses
import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.Algebra.Field.ZMod

namespace ButsonTowers.ShortIntervalMultiplicity

variable {n k : ℕ}
private abbrev IntSquare (n : ℕ) := Matrix (Fin n) (Fin n) ℤ

/-- Lift the two rational row and column sign functions to integers before
passing to the residue field. This also works for general integral entries. -/
private theorem signed_rank_le (A B : IntSquare n)
    (rel : Signed (A.map (Int.cast : ℤ → ℚ)) (B.map (Int.cast : ℤ → ℚ))) :
    (B.map (Int.cast : ℤ → ZMod 3)).rank ≤ (A.map (Int.cast : ℤ → ZMod 3)).rank := by
  classical
  obtain ⟨p,q,a,b,sa,sb,rel⟩ := rel
  let sign (x : ℚ) : ℤ := if x=1 then 1 else -1
  have lift (x : ℚ) (h : IsSign x) : (sign x : ℚ)=x := by rcases h with rfl|rfl <;> norm_num [sign]
  have eq (i j) : B i j = sign (a i)*sign (b j)*A (p i) (q j) := by
    apply Int.cast_injective (α:=ℚ)
    simpa only [Matrix.map_apply,Int.cast_mul,lift _ (sa i),lift _ (sb j)] using rel i j
  let X := (A.map (Int.cast : ℤ → ZMod 3)).submatrix p q
  let D := Matrix.diagonal (fun i => (sign (a i) : ZMod 3))
  let E := Matrix.diagonal (fun i => (sign (b i) : ZMod 3))
  have modEq : B.map (Int.cast : ℤ → ZMod 3) = D*X*E := by
    ext i j
    simp only [D,E,X,Matrix.mul_diagonal,Matrix.diagonal_mul,Matrix.map_apply,
      Matrix.submatrix_apply,eq i j,Int.cast_mul]
    ring
  rw [modEq]
  exact (Matrix.rank_mul_le_left _ _).trans ((Matrix.rank_mul_le_right _ _).trans
    (le_of_eq (Matrix.rank_submatrix _ p q)))

/-- Ternary rank is invariant under the manuscript's matrix equivalence,
including transposition. -/
theorem ternary_rank_equivalent (A B : IntSquare n)
    (rel : MatrixEquivalent (A.map (Int.cast : ℤ → ℚ)) (B.map (Int.cast : ℤ → ℚ))) :
    (A.map (Int.cast : ℤ → ZMod 3)).rank = (B.map (Int.cast : ℤ → ZMod 3)).rank := by
  have same (X Y : IntSquare n)
      (h : Signed (X.map (Int.cast : ℤ → ℚ)) (Y.map (Int.cast : ℤ → ℚ))) :
      (X.map (Int.cast : ℤ → ZMod 3)).rank = (Y.map (Int.cast : ℤ → ZMod 3)).rank :=
    le_antisymm (signed_rank_le Y X h.symm) (signed_rank_le X Y h)
  rcases rel with h|h
  · exact same A B h
  · have eq := same A.transpose B h
    change (A.map (Int.cast : ℤ → ZMod 3)).transpose.rank=_ at eq
    exact (Matrix.rank_transpose (A.map (Int.cast : ℤ → ZMod 3))).symm.trans eq

theorem rank_family_le_class_count (M : Fin k → Matrix (Fin n) (Fin n) ℤ)
    (had : ∀ i, IsHadamard ((M i).map (Int.cast : ℤ → ℚ)))
    (distinct : Function.Injective (fun i => ((M i).map (Int.cast : ℤ → ZMod 3)).rank)) :
    k ≤ matrixClassCount n := by
  apply family_le_class_count _ had
  intro i j ne h
  exact ne (distinct (ternary_rank_equivalent (M i) (M j) h))

end ButsonTowers.ShortIntervalMultiplicity
