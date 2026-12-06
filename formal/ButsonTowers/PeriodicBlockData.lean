import ButsonTowers.Existence
import Mathlib.Tactic

/-! Input matrices for the four-block periodic T-substitution. -/
namespace ButsonTowers.PeriodicBlockSubstitution
variable {κ : Type} [Fintype κ] [DecidableEq κ]

/-- An involutive permutation is represented in the row-to-column convention. -/
def reversal (r : κ → κ) : Matrix κ κ ℚ := fun i j => if j=r i then 1 else 0

/-- The precise algebraic input from the negacyclic 4-by-4 presentation. -/
structure Blocks (κ : Type) [Fintype κ] [DecidableEq κ] where
  N : Fin 4 → Fin 4 → Matrix κ κ ℚ
  r : κ → κ
  involution : Function.Involutive r
  signs : ∀ i j, IsSignMatrix (N i j)
  gram : ∀ k l, ∑ j, N k j*(N l j).transpose =
    if k=l then (4*(Fintype.card κ:ℚ)) • 1 else 0
  commute : ∀ i j k l, N i j*N k l=N k l*N i j
  transposeCommute : ∀ i j k l, (N i j).transpose*N k l=N k l*(N i j).transpose
  reverse : ∀ i j, reversal r*(N i j).transpose=N i j*reversal r

def subblock (H : Matrix (Fin 4 × κ) (Fin 4 × κ) ℚ) (i j : Fin 4) : Matrix κ κ ℚ :=
  fun u v => H (i,u) (j,v)

/-- A full Hadamard matrix on four block indices supplies all row norm
identities of the blocks by separating the two column indices. -/
theorem extract_gram (H : Matrix (Fin 4 × κ) (Fin 4 × κ) ℚ) (h : IsHadamard H) (k l : Fin 4) :
    ∑ j : Fin 4, subblock H k j * (subblock H l j).transpose =
      if k=l then (4*(Fintype.card κ:ℚ)) • 1 else 0 := by
  ext u v
  have g := congrArg (fun T : Matrix (Fin 4 × κ) _ ℚ => T (k,u) (l,v)) h.2.2
  by_cases he : k=l <;> simpa [Matrix.sum_apply, Matrix.mul_apply, Matrix.transpose_apply,
    Matrix.smul_apply, Matrix.one_apply, Fintype.sum_prod_type, subblock, he, Prod.ext_iff] using g

end ButsonTowers.PeriodicBlockSubstitution
